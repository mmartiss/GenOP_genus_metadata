#!/usr/bin/env python3
"""Download SRA RunInfo, BioProject and BioSample metadata for GTDB accessions only."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import re
import time
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

import requests

PROJECT_FIELDS = [
    'BioProject', 'ProjectID', 'Title', 'Description', 'Organism',
    'TaxID', 'ProjectType', 'DataType', 'SampleScope', 'SubmissionDate',
    'metadata_xml',
]

# Keep the original BioProject cache schema; omit the XML blob only in the
# final TSV so previously downloaded XML batches can still be reused.
PROJECT_OUTPUT_FIELDS = [f for f in PROJECT_FIELDS if f != 'metadata_xml']
BASE = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
EBI_SAMPLE_API = 'https://www.ebi.ac.uk/biosamples/samples/'
ATTRIBUTE_FIELDS = ['BioSample', 'attribute_name', 'harmonized_name', 'value']
MISSING_FIELDS = ['BioSample']

FIELDS = {
    "sample_name": ("sample_name", "sample_alias"),
    "strain": ("strain",),
    "isolate": ("isolate", "isolate_name_alias"),
    "isolation_source": ("isolation_source", "isolation_site"),
    "geo_loc_name": ("geo_loc_name", "geographic_location", "country"),
    "lat_lon": ("lat_lon", "latitude_and_longitude", "latitude_longitude"),
    "collection_date": ("collection_date", "sampling_date"),
    "host": ("host", "host_scientific_name"),
    "host_disease": ("host_disease",),
    "env_broad_scale": ("env_broad_scale", "environmental_biome"),
    "env_local_scale": ("env_local_scale", "environmental_feature"),
    "env_medium": ("env_medium", "environmental_material"),
    "environment": ("environment",),
    "sample_type": ("sample_type",),
    "tissue": ("tissue",),
    "body_site": ("body_site",),
    "host_tissue_sampled": ("host_tissue_sampled",),
}
ECOLOGY_FIELDS = (
    "isolation_source", "geo_loc_name", "lat_lon", "host",
    "env_broad_scale", "env_local_scale", "env_medium", "environment",
    "tissue", "body_site", "host_tissue_sampled",
)
MISSING_VALUES = {
    "", "missing", "not provided", "not collected", "not available",
    "not applicable", "not determined", "not reported", "not known",
    "not recorded", "not supplied", "unspecified", "unknown", "n/a",
    "na", "null", "no data", "no information", "unavailable",
}
BASE_FIELDS = (
    "BioSample", "organism", "taxid", "title", "description", "package",
    "bioproject", "submission_date", "publication_date", "last_update",
    "metadata_source",
)
OUTPUT_FIELDS = (*BASE_FIELDS, *FIELDS, "has_location", "has_ecology")


def tidy(value):
    return " ".join(str(value or "").split())


def key(value):
    return re.sub(r"[^a-z0-9]+", "_", tidy(value).lower()).strip("_")


def clean_value(value):
    value = tidy(value)
    return "" if value.lower() in MISSING_VALUES else value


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
                samples.update(re.findall(r'\bSAM(?:N|D|E(?:A|G)?)\d+\b', row['ncbi_biosample'] or ''))
                projects.update(re.findall(r'\bPRJ(?:NA|EB|DB)\d+\b', row['ncbi_bioproject'] or ''))
    return sorted(samples)[:limit], sorted(projects)[:limit]


class NCBI:
    def __init__(self, email, api_key):
        self.session = requests.Session()
        self.common = {'email': email, 'tool': 'GenOP'}
        if api_key:
            self.common['api_key'] = api_key
        self.delay = 0.12 if api_key else 0.4

    def request(self, endpoint, parse, *, ebi_accession=None, **params):
        for attempt in range(2):
            time.sleep(0.4 if ebi_accession else self.delay)
            try:
                headers = {'Connection': 'close'} if attempt else {}
                if ebi_accession:
                    # Never send the NCBI API key to EBI.
                    response = self.session.get(
                        EBI_SAMPLE_API + ebi_accession,
                        headers={**headers, 'Accept': 'application/json', 'User-Agent': 'GenOP/1.1'},
                        timeout=(20, 90))
                else:
                    response = self.session.post(BASE + endpoint + '.fcgi',
                                                 data={**self.common, **params},
                                                 headers=headers, timeout=(20, 180))
                with response:
                    if ebi_accession and response.status_code == 404:
                        return None
                    if response.status_code == 400 and params.get('db') == 'biosample':
                        # A rejected BioSample request is a batch failure, not a
                        # reason to terminate a multi-day run. Do not mark missing.
                        body = ' '.join(response.text[:1000].split())
                        for secret in (self.common.get('api_key'), self.common.get('email')):
                            if secret:
                                body = body.replace(secret, '[redacted]')
                        raise ValueError(f'HTTP 400 ({endpoint}, biosample): {body}')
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

    def biosamples(self, batch):
        # Resolve accession strings to Entrez UIDs via the history server,
        # just like SRA and BioProject.
        for records in self.pages('biosample', batch, parse_biosamples):
            yield from records

    def ebi_sample(self, accession):
        def parse(data):
            record = json.loads(data)
            if not isinstance(record, dict) or tidy(record.get('accession')).upper() != accession:
                raise ValueError(f'Unexpected EBI accession for {accession}')
            return record

        return self.request('ebi', parse, ebi_accession=accession)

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
        elif db == 'biosample':
            params.update(retmode='xml')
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


def parse_biosamples(data):
    root = ET.fromstring(data)
    if root.tag == "BioSample":
        if not root.get("accession"):
            raise ValueError("Missing BioSample accession")
        return [root]
    if root.tag != "BioSampleSet":
        raise ValueError(f"Unexpected NCBI XML root: {root.tag!r}")
    records = root.findall("./BioSample")
    if root.find(".//ERROR") is not None or any(not r.get("accession") for r in records):
        raise ValueError("Invalid BioSample XML response")
    return records


def normalize_attributes(attributes, row):
    lookup = defaultdict(list)
    for _, name, harmonized, value in attributes:
        usable = clean_value(value)
        if usable:
            for attribute_key in {key(name), key(harmonized)} - {""}:
                if usable not in lookup[attribute_key]:
                    lookup[attribute_key].append(usable)
    for field, aliases in FIELDS.items():
        values = []
        for alias in aliases:
            for value in lookup.get(alias, []):
                if value not in values:
                    values.append(value)
        row[field] = " | ".join(values)
    row["has_location"] = int(bool(row["geo_loc_name"] or row["lat_lon"]))
    row["has_ecology"] = int(any(row[field] for field in ECOLOGY_FIELDS))
    return row, attributes


def decode_ncbi(sample):
    accession = tidy(sample.get("accession")).upper()
    organism = sample.find("./Description/Organism")
    comment = sample.find("./Description/Comment")
    links = []
    for link in sample.findall("./Links/Link"):
        if link.get("target", "").lower() == "bioproject":
            links.append(tidy(link.get("label") or link.text))
    row = {
        "BioSample": accession,
        "organism": tidy(organism.get("taxonomy_name") or organism.findtext("OrganismName")) if organism is not None else "",
        "taxid": tidy(organism.get("taxonomy_id")) if organism is not None else "",
        "title": tidy(sample.findtext("./Description/Title")),
        "description": tidy(" ".join(comment.itertext())) if comment is not None else "",
        "package": tidy(sample.findtext("./Package")),
        "bioproject": " | ".join(dict.fromkeys(filter(None, links))),
        "submission_date": tidy(sample.get("submission_date")),
        "publication_date": tidy(sample.get("publication_date")),
        "last_update": tidy(sample.get("last_update")),
        "metadata_source": "NCBI",
    }
    attrs = []
    for attr in sample.findall("./Attributes/Attribute"):
        attrs.append((accession, tidy(attr.get("attribute_name")),
                      tidy(attr.get("harmonized_name")), tidy(" ".join(attr.itertext()))))
    return normalize_attributes(attrs, row)


def decode_ebi(sample):
    accession = tidy(sample["accession"]).upper()
    attrs = []
    for name, entries in (sample.get("characteristics") or {}).items():
        if not isinstance(entries, list):
            entries = [entries]
        for entry in entries:
            value = entry.get("text", "") if isinstance(entry, dict) else entry
            attrs.append((accession, tidy(name), "", tidy(value)))
    attr_index = defaultdict(list)
    for _, name, _, value in attrs:
        if clean_value(value):
            attr_index[key(name)].append(tidy(value))

    def first(*names):
        for name in names:
            if attr_index.get(key(name)):
                return attr_index[key(name)][0]
        return ""

    refs = []
    for ref in sample.get("externalReferences", []) or []:
        url = ref.get("url", "") if isinstance(ref, dict) else ""
        refs.extend(re.findall(r"PRJ(?:NA|EB|DB)\d+", url, re.IGNORECASE))
    row = {
        "BioSample": accession,
        "organism": first("organism", "scientific name") or tidy(sample.get("organism")),
        "taxid": tidy(sample.get("taxId")) or first("NCBI taxon id", "taxon id"),
        "title": first("title", "sample title") or tidy(sample.get("name")),
        "description": first("description", "sample description"),
        "package": first("model", "biosample package"),
        "bioproject": " | ".join(dict.fromkeys(refs)),
        "submission_date": tidy(sample.get("create")),
        "publication_date": tidy(sample.get("release")),
        "last_update": tidy(sample.get("update")),
        "metadata_source": "EBI",
    }
    return normalize_attributes(attrs, row)


def sample_sidecars(target):
    return (target.with_name(target.stem + '_attributes.tsv'),
            target.with_name(target.stem + '_missing.tsv'))


def write_biosample_batch(client, batch, target, tmp, ebi_fallback):
    """Commit sidecars first; the main batch file is the completion marker."""
    allowed = set(batch)
    rows = {}
    for record in client.biosamples(batch):
        acc = tidy(record.get('accession')).upper()
        if acc in allowed and acc not in rows:
            rows[acc] = decode_ncbi(record)
    found_ncbi = len(rows)
    if ebi_fallback:
        for acc in batch:
            if acc not in rows:
                record = client.ebi_sample(acc)
                if record is not None:
                    rows[acc] = decode_ebi(record)
    attr_target, missing_target = sample_sidecars(target)
    attr_tmp = attr_target.with_suffix('.tsv.tmp')
    missing_tmp = missing_target.with_suffix('.tsv.tmp')
    try:
        with (tmp.open('w', encoding='utf-8', newline='') as main,
              attr_tmp.open('w', encoding='utf-8', newline='') as attrs,
              missing_tmp.open('w', encoding='utf-8', newline='') as missing):
            writer = csv.DictWriter(main, fieldnames=OUTPUT_FIELDS,
                                    delimiter='\t', lineterminator='\n')
            attr_writer = csv.writer(attrs, delimiter='\t', lineterminator='\n')
            missing_writer = csv.writer(missing, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            attr_writer.writerow(ATTRIBUTE_FIELDS)
            missing_writer.writerow(MISSING_FIELDS)
            for acc in batch:
                if acc in rows:
                    row, attributes = rows[acc]
                    writer.writerow(row)
                    attr_writer.writerows(attributes)
                else:
                    missing_writer.writerow([acc])
        attr_tmp.replace(attr_target)
        missing_tmp.replace(missing_target)
        print(f'[biosample] NCBI: {found_ncbi}/{len(batch)}; '
              f'EBI: {len(rows)-found_ncbi}; missing: {len(batch)-len(rows)}', flush=True)
    finally:
        attr_tmp.unlink(missing_ok=True)
        missing_tmp.unlink(missing_ok=True)


def download(client, db, items, out, batch_size, *, ebi_fallback=True, merge_only=False):
    out.mkdir(parents=True, exist_ok=True)
    total = (len(items) + batch_size - 1) // batch_size
    ext = 'tsv'
    batch_files = []
    failed_count = 0
    failure_report = out.parent / f'{db}_failed.tsv'
    # Merge-only must not touch the previous report/output if any batch is absent.
    if merge_only:
        for start in range(0, len(items), batch_size):
            batch = items[start:start+batch_size]
            digest = hashlib.sha256('\n'.join(batch).encode()).hexdigest()[:20]
            target = out / f'batch_{start//batch_size+1:06d}_{digest}.{ext}'
            required = (target, *sample_sidecars(target)) if db == 'biosample' else (target,)
            if not all(p.is_file() for p in required):
                raise SystemExit(f'[ERROR] Missing cache for {db}: {target}. '
                                 'Run without --merge-only to download missing batches.')
            batch_files.append(target)
        return batch_files, 0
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
            required = (target, *sample_sidecars(target)) if db == 'biosample' else (target,)
            if all(p.is_file() for p in required):
                batch_files.append(target)
                continue
            if db == 'biosample':
                # Incomplete cache: remove its completion marker before rebuilding.
                target.unlink(missing_ok=True)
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
                elif db == 'biosample':
                    write_biosample_batch(client, batch, target, tmp, ebi_fallback)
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
    schemas = {'sra': ['Run', 'BioSample', 'BioProject'],
               'bioproject': PROJECT_OUTPUT_FIELDS,
               'biosample': list(OUTPUT_FIELDS),
               'biosample_attributes': ATTRIBUTE_FIELDS,
               'biosample_missing': MISSING_FIELDS}
    fields = list(schemas[db])
    headers = []
    for path in batch_files:
        with path.open(encoding='utf-8', newline='') as f:
            header = next(csv.reader(f, delimiter='\t', strict=True), None)
            if not header or not set(fields).issubset(header):
                raise ValueError(f'Invalid batch header: {path}. '
                                 'For legacy BioProject JSON caches, inspect the original header before conversion.')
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
            writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n',
                                    extrasaction='ignore' if db == 'bioproject' else 'raise')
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
    parser.add_argument('--db', choices=['all', 'sra', 'bioproject', 'biosample'], default='all')
    parser.add_argument('--merge-only', action='store_true',
                        help='Merge existing complete batch caches; never call NCBI or EBI')
    parser.add_argument('--no-ebi-fallback', action='store_true',
                        help='Only query NCBI for BioSample; uses a separate batch cache')
    args = parser.parse_args()
    csv.field_size_limit(2**31 - 1)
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
        batches, failures = download(client, 'sra', samples, out / 'sra', args.batch_size, merge_only=args.merge_only)
        merge_batches('sra', batches, out / 'sra.tsv')
        failed_total += failures
    if args.db in ('all', 'bioproject'):
        batches, failures = download(client, 'bioproject', projects, out / 'bioproject', args.batch_size, merge_only=args.merge_only)
        merge_batches('bioproject', batches, out / 'bioproject.tsv')
        failed_total += failures
    if args.db in ('all', 'biosample'):
        cache_dir = 'biosample_ncbi_only' if args.no_ebi_fallback else 'biosample'
        batches, failures = download(client, 'biosample', samples, out / cache_dir,
                                     args.batch_size, ebi_fallback=not args.no_ebi_fallback,
                                     merge_only=args.merge_only)
        merge_batches('biosample', batches, out / 'biosample.tsv')
        merge_batches('biosample_attributes', [sample_sidecars(p)[0] for p in batches],
                      out / 'biosample_attributes.tsv')
        merge_batches('biosample_missing', [sample_sidecars(p)[1] for p in batches],
                      out / 'biosample_missing.tsv')
        failed_total += failures
    if failed_total:
        print(f'[PARTIAL] {failed_total:,} failed batches. Merged tables are incomplete. '
              'Restart with the same arguments to retry missing batches.', flush=True)
        raise SystemExit(2)
    print('[DONE]', flush=True)


if __name__ == '__main__':
    main()
