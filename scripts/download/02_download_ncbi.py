#!/usr/bin/env python3
"""Download SRA RunInfo and BioProject metadata for GTDB accessions only."""

import argparse
import csv
import gzip
import hashlib
import io
import os
import re
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import requests

PROJECT_FIELDS = [
    'BioProject', 'ProjectID', 'Title', 'Description', 'Organism',
    'TaxID', 'ProjectType', 'DataType', 'SampleScope', 'SubmissionDate',
    'metadata_xml',
]

BASE = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'


class BatchDownloadError(Exception):
    """An NCBI request failed after the configured attempts."""


def accessions(paths, limit):
    samples, projects = set(), set()
    for path in paths:
        opener = gzip.open if path.suffix == '.gz' else open
        with opener(path, 'rt', encoding='utf-8', newline='') as f:
            reader = csv.DictReader(f, delimiter='\t')
            required = {'ncbi_biosample', 'ncbi_bioproject'}
            if not required.issubset(reader.fieldnames or []):
                raise ValueError(f'Missing GTDB columns in {path}: {required}')
            for row in reader:
                samples.update(re.findall(r'\bSAM(?:N|EA|D)\d+\b', row['ncbi_biosample'] or ''))
                projects.update(re.findall(r'\bPRJ(?:NA|EB|DB)\d+\b', row['ncbi_bioproject'] or ''))
    return sorted(samples)[:limit], sorted(projects)[:limit]


class NCBI:
    def __init__(self, email, api_key):
        self.session = requests.Session()
        self.common = {'email': email, 'tool': 'GenOP'}
        if api_key:
            self.common['api_key'] = api_key
        self.delay = 0.12 if api_key else 0.4

    def request(self, endpoint, parse, **params):
        for attempt in range(2):
            time.sleep(self.delay)
            try:
                with self.session.post(BASE + endpoint + '.fcgi',
                                       data={**self.common, **params},
                                       headers={'Connection': 'close'} if attempt else {},
                                       timeout=(20, 180)) as response:
                    response.raise_for_status()
                    return parse(response.content)
            except (requests.RequestException, ValueError, ET.ParseError, csv.Error) as exc:
                # Do not silently skip permanent configuration/authentication errors.
                if isinstance(exc, requests.HTTPError) and exc.response is not None:
                    if 400 <= exc.response.status_code < 500 and exc.response.status_code not in (408, 429):
                        raise
                self.session.close()  # Discard pooled connections after a failed request.
                if attempt == 1:
                    raise BatchDownloadError(f'{endpoint}: {type(exc).__name__}: {exc}') from exc
                delay = 2
                print(f'[RETRY] {type(exc).__name__}; retry in {delay}s', flush=True)
                time.sleep(delay)

    def search(self, db, batch):
        field = 'PRJA' if db == 'bioproject' else 'All Fields'
        term = ' OR '.join(f'"{acc}"[{field}]' for acc in batch)

        def parse(data):
            root = ET.fromstring(data)
            if root.tag != 'eSearchResult' or root.find('.//ERROR') is not None:
                raise ValueError('Invalid ESearch response')
            count = int(root.findtext('Count', '-1'))
            env, key = root.findtext('WebEnv'), root.findtext('QueryKey')
            if count < 0 or (count and not (env and key)):
                raise ValueError('Incomplete ESearch response')
            return count, env, key

        return self.request('esearch', parse, db=db, term=term,
                            usehistory='y', retmax=0, retmode='xml')

    def fetch_page(self, db, env, key, start, size, parse):
        """Fetch one EFetch page; failed requests are handled at batch level."""
        params = dict(db=db, WebEnv=env, query_key=key,
                      retstart=start, retmax=size)
        if db == 'sra':
            params.update(rettype='runinfo', retmode='text')
        else:
            params.update(rettype='xml', retmode='xml')
        yield self.request('efetch', parse, **params)

    def pages(self, db, batch, parse):
        count, env, key = self.search(db, batch)
        for start in range(0, count, 200):
            yield from self.fetch_page(db, env, key, start,
                                       min(200, count-start), parse)


def parse_sra(data):
    reader = csv.DictReader(io.StringIO(data.decode('utf-8-sig')), strict=True)
    if not {'Run', 'BioSample'}.issubset(reader.fieldnames or []):
        raise ValueError('Invalid SRA CSV header')
    rows = list(reader)
    if any(None in row or None in row.values() or
           not re.fullmatch(r'[SED]RR\d+', row['Run']) for row in rows):
        raise ValueError('Invalid or incomplete SRA CSV row')
    return reader.fieldnames, rows


def parse_projects(data):
    root = ET.fromstring(data)
    records = root.findall('./DocumentSummary')
    if root.tag != 'RecordSet' or not records:
        raise ValueError('Unexpected BioProject XML response')
    for record in records:
        if record.find('./Project/ProjectID/ArchiveID') is None:
            raise ValueError('Missing BioProject accession')
    return records


def project_row(record):
    project = record.find('./Project')
    archive = project.find('./ProjectID/ArchiveID')
    description = project.find('./ProjectDescr')
    project_type = project.find('./ProjectType')
    target = project.find('./ProjectType/ProjectTypeSubmission/Target')
    organism = target.find('./Organism') if target is not None else None
    submission = record.find('./Submission')

    def text(node, path):
        item = node.find(path) if node is not None else None
        return ' '.join(''.join(item.itertext()).split()) if item is not None else ''

    def attribute(node, key):
        return node.get(key, '') if node is not None else ''

    return {
        'BioProject': archive.get('accession', ''),
        'ProjectID': archive.get('id', ''),
        'Title': text(description, './Title'),
        'Description': text(description, './Description'),
        'Organism': text(organism, './OrganismName'),
        'TaxID': attribute(organism, 'taxID'),
        'ProjectType': ';'.join(child.tag for child in project_type) if project_type is not None else '',
        'DataType': ';'.join(sorted({node.get('data_type') for node in project.findall('.//Data') if node.get('data_type')})),
        'SampleScope': attribute(target, 'sample_scope'),
        'SubmissionDate': attribute(submission, 'submitted'),
        # Preserve the complete record in a quoted TSV cell (no separate XML files).
        'metadata_xml': ET.tostring(record, encoding='unicode'),
    }


def download(client, db, items, out, batch_size):
    out.mkdir(parents=True, exist_ok=True)
    total = (len(items) + batch_size - 1) // batch_size
    ext = 'tsv'
    batch_files = []
    failed_count = 0
    failure_report = out.parent / f'{db}_failed.tsv'
    # The report is rebuilt for the current run. Flush each failure immediately.
    with failure_report.open('w', encoding='utf-8', newline='') as report:
        failed = csv.writer(report, delimiter='\t', lineterminator='\n')
        failed.writerow(['batch', 'accession', 'error'])
        report.flush()
        for start in range(0, len(items), batch_size):
            batch = items[start:start+batch_size]
            # Keep the original batch identity so existing files are reused.
            digest = hashlib.sha256('\n'.join(batch).encode()).hexdigest()[:20]
            target = out / f'batch_{start//batch_size+1:06d}_{digest}.{ext}'
            if target.exists():
                batch_files.append(target)
                continue
            number = start//batch_size+1
            print(f'[{db}] {number}/{total}', flush=True)
            allowed = set(batch)
            tmp = target.with_suffix(target.suffix + '.tmp')
            try:
                if db == 'sra':
                    with tmp.open('w', newline='', encoding='utf-8') as f:
                        writer = None
                        seen = set()
                        for fields, rows in client.pages(db, batch, parse_sra):
                            if writer is None:
                                writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
                                writer.writeheader()
                            elif fields != writer.fieldnames:
                                raise ValueError('SRA columns changed between pages')
                            for row in rows:
                                if row['BioSample'] in allowed and row['Run'] not in seen:
                                    writer.writerow(row)
                                    seen.add(row['Run'])
                        if writer is None:
                            f.write('Run\tBioSample\tBioProject\n')
                else:
                    with tmp.open('w', newline='', encoding='utf-8') as f:
                        writer = csv.DictWriter(f, fieldnames=PROJECT_FIELDS,
                                                delimiter='\t', lineterminator='\n')
                        writer.writeheader()
                        seen = set()
                        for records in client.pages(db, batch, parse_projects):
                            for record in records:
                                row = project_row(record)
                                acc = row['BioProject']
                                if acc in allowed and acc not in seen:
                                    writer.writerow(row)
                                    seen.add(acc)
                tmp.replace(target)
            except BatchDownloadError as exc:
                failed_count += 1
                for acc in batch:
                    failed.writerow([target.name, acc, str(exc)])
                report.flush()
                print(f'[SKIP] {db} batch {number}/{total}: {len(batch)} accessions; {exc}', flush=True)
                continue
            finally:
                tmp.unlink(missing_ok=True)
            batch_files.append(target)
    print(f'[INFO] {db}: {len(batch_files):,} completed batches; '
          f'{failed_count:,} failed batches; report: {failure_report}', flush=True)
    return batch_files, failed_count


def merge_batches(db, batch_files, output):
    """Merge completed TSV batches without loading all records into RAM."""
    csv.field_size_limit(2**31 - 1)  # BioProject XML cells can exceed 128 KiB.
    # Empty SRA batches have a minimal header; prefer a full header if present.
    fields = ['Run', 'BioSample', 'BioProject'] if db == 'sra' else list(PROJECT_FIELDS)
    headers = []
    for path in batch_files:
        with path.open(encoding='utf-8', newline='') as f:
            header = next(csv.reader(f, delimiter='\t', strict=True), None)
            if not header or not set(fields[:3] if db == 'sra' else PROJECT_FIELDS).issubset(header):
                raise ValueError(f'Invalid batch header: {path}')
            if len(header) != len(set(header)):
                raise ValueError(f'Duplicate columns in batch: {path}')
            headers.append(header)
    if db == 'sra' and headers:
        fields = list(max(headers, key=len))
        known = set(fields)
        for header in headers:
            for field in header:
                if field not in known:
                    fields.append(field)
                    known.add(field)

    output.parent.mkdir(parents=True, exist_ok=True)
    tmp = output.with_suffix(output.suffix + '.tmp')
    count = 0
    try:
        with tmp.open('w', encoding='utf-8', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            for path in batch_files:
                with path.open(encoding='utf-8', newline='') as source:
                    reader = csv.DictReader(source, delimiter='\t', strict=True)
                    for row in reader:
                        if None in row or None in row.values():
                            raise ValueError(f'Invalid TSV row in {path}: {reader.line_num}')
                        writer.writerow(row)
                        count += 1
        tmp.replace(output)
    finally:
        tmp.unlink(missing_ok=True)
    print(f'[MERGE] {output}: {count:,} rows from {len(batch_files):,} batches', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('gtdb', nargs='*', type=Path, help='GTDB TSV or TSV.GZ files (default: bac120 and ar53 metadata in data/gtdb/, if present)')
    parser.add_argument('--email', required=True)
    parser.add_argument('--out', type=Path, default=Path('data/ncbi'))
    parser.add_argument('--batch-size', type=int, default=100)
    parser.add_argument('--limit', type=int, help='First N unique accessions per database')
    parser.add_argument('--db', choices=['all', 'sra', 'bioproject'], default='all')
    args = parser.parse_args()
    if args.batch_size < 1 or (args.limit is not None and args.limit < 1):
        parser.error('Batch size and limit must be positive')
    if not args.gtdb:
        for name in ('bac120_metadata.tsv', 'ar53_metadata.tsv'):
            for path in (Path('data/gtdb') / (name + '.gz'), Path('data/gtdb') / name):
                if path.is_file():
                    args.gtdb.append(path)
                    break
        if not args.gtdb:
            parser.error('No GTDB metadata found in data/gtdb/. Specify the input file(s).')
    print('[INFO] GTDB input: ' + ', '.join(map(str, args.gtdb)), flush=True)
    samples, projects = accessions(args.gtdb, args.limit)
    out = args.out if args.limit is None else args.out / f'test_{args.limit}'
    # Stable output paths; test runs stay separate from production.
    # Batch filenames already include an accession digest, and merging uses
    # only the batch paths returned for the current accession list.
    print(f'[INFO] BioSamples: {len(samples):,}; BioProjects: {len(projects):,}', flush=True)
    print(f'[INFO] Output: {out}', flush=True)
    client = NCBI(args.email, os.getenv('NCBI_API_KEY'))
    failed_total = 0
    if args.db in ('all', 'sra'):
        batches, failures = download(client, 'sra', samples, out / 'sra', args.batch_size)
        merge_batches('sra', batches, out / 'sra.tsv')
        failed_total += failures
    if args.db in ('all', 'bioproject'):
        batches, failures = download(client, 'bioproject', projects, out / 'bioproject', args.batch_size)
        merge_batches('bioproject', batches, out / 'bioproject.tsv')
        failed_total += failures
    if failed_total:
        print(f'[PARTIAL] {failed_total:,} failed batches. Merged tables are incomplete. '
              'Restart with the same arguments to retry missing batches.', flush=True)
        raise SystemExit(2)
    print('[DONE]', flush=True)


if __name__ == '__main__':
    main()

