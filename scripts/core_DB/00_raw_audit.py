#!/usr/bin/env python3
"""
DISCLAIMER: AI written

Read-only DuckDB RAW audit for GenOP. Requires Python 3.9+ and duckdb.

Example: python scripts/core/00_raw_audit.py --db data/genop.duckdb --out logs/audit
"""
import argparse
import csv
import re
import sys
import tempfile
from pathlib import Path


ALIASES = {
    'assembly': ['accession', 'gtdb_accession', 'assembly_accession',
                 'assembly_accessions', 'ncbi_assembly_accession',
                 'ncbi_genbank_assembly_accession', 'genbank_assembly_accession',
                 'refseq_assembly_accession', 'genome_accession', 'genome_accessions',
                 'assembly_id', 'assembly_ids', 'assembly', 'assemblies',
                 'assemblyaccession', 'assemblyaccessions'],
    'biosample': ['ncbi_biosample', 'biosample', 'biosample_accession',
                  'biosample_accessions', 'biosample_id', 'biosample_ids'],
    'bioproject': ['ncbi_bioproject', 'bioproject', 'bioproject_accession',
                   'bioproject_accessions', 'bioproject_id', 'bioproject_ids'],
    'sra_run': ['run', 'run_accession', 'sra_run', 'sra_run_accession', 'run_id'],
    'ani_cluster': ['ani_cluster_id', 'ani_cluster', 'cluster_id', 'cluster'],
}
MISSING = ['na', 'n/a', 'null', 'none', 'nan', 'not available', 'not applicable',
           'not provided', 'missing', 'unknown', 'not collected', 'unspecified', '-']
SEPARATORS = r'''[;,|\s\[\]"\x27]+'''
PATTERNS = {
    'assembly': r'(?:RS_|GB_)?(?:GCA|GCF)_[0-9]+(?:\.[0-9]+)?',
    'biosample': r'SAM(?:N|EA|D)[0-9]+',
    'bioproject': r'PRJ(?:NA|EB|DB)[0-9]+',
    'sra_run': r'(?:SRR|ERR|DRR)[0-9]+',
}


def qi(s):
    return '"' + s.replace('"', '""') + '"'


def qs(s):
    return "'" + s.replace("'", "''") + "'"


def canonical(s):
    return re.sub(r'[^a-z0-9]', '', s.lower())


def source(table):
    t = table.lower()
    if 'gtdb' in t or re.search(r'(?:bac120|ar53)', t):
        return 'GTDB'
    if 'pg4' in t or 'progenomes' in t:
        return 'pG4'
    if 'ncbi' in t or re.search(r'biosample|bioproject|sra', t):
        return 'NCBI'
    return 'other'


def role(table, column, src):
    c = canonical(column)
    if c == 'accession':
        if 'biosample' in table.lower():
            return 'biosample'
        if 'bioproject' in table.lower():
            return 'bioproject'
        if 'sra' in table.lower():
            return 'sra_run'
        if src in ('GTDB', 'pG4') or 'assembly' in table.lower():
            return 'assembly'
        return 'identifier'
    for key, aliases in ALIASES.items():
        if c in {canonical(x) for x in aliases}:
            if key == 'ani_cluster' and c in ('cluster', 'clusterid') and 'ani' not in table.lower():
                return 'identifier'
            return key
    if c.endswith(('accession', 'accessions')) or column.lower().endswith('_id') or c == 'id':
        return 'identifier'
    return None


def clean(col):
    return f'trim(CAST({qi(col)} AS VARCHAR))'


def valid(col):
    x = clean(col)
    return f"CASE WHEN {x} IS NULL OR {x} = '' OR lower({x}) IN ({','.join(map(qs, MISSING))}) THEN NULL ELSE {x} END"


def norm(expr, kind):
    x = f'upper({expr})'
    if kind == 'assembly':
        x = f"regexp_replace({x}, '^(RS_|GB_)', '')"
    return x


def key_rows(table, col, kind, schema):
    """One key per source occurrence. Lists and scalar IDs both supported.

    Extract only complete tokens; arbitrary strings containing IDs are not
    considered valid tokens. No GCA/GCF equivalence is inferred.
    """
    tbl = f'{qi(schema)}.{qi(table)}'
    # Projection UNNEST avoids a correlated lateral join on long source cells.
    split = f"regexp_split_to_array(coalesce({valid(col)}, ''), {qs(SEPARATORS)})"
    return (f'SELECT {norm("token", kind)} AS key FROM '
            f'(SELECT unnest({split}) AS token FROM {tbl}) AS tokens '
            f'WHERE regexp_full_match(upper(token), {qs(PATTERNS[kind])})')


def contains_token(col, kind):
    """Test for a complete valid token without expanding or joining a list."""
    pattern = f'(?:^|{SEPARATORS})(?:{PATTERNS[kind]})(?:$|{SEPARATORS})'
    return f"regexp_matches(upper(coalesce({valid(col)}, '')), {qs(pattern)})"


def choose(cols, kind, table, src):
    found = [c for c in cols if role(table, c, src) == kind]
    priority = {canonical(x): i for i, x in enumerate(ALIASES[kind])}
    return min(found, key=lambda x: priority.get(canonical(x), 999)) if found else None


def tsv(out, name, headers, rows):
    with (out / name).open('w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(headers)
        writer.writerows(rows)


def ratio(n, d):
    return round(100 * n / d, 4) if d else None


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--db', required=True, type=Path)
    p.add_argument('--out', type=Path, default=Path('logs/audit'))
    p.add_argument('--schema', default='raw')
    p.add_argument('--gtdb-table', action='append', help='GTDB baseline table; repeat for multiple tables')
    p.add_argument('--gtdb-assembly-column', help='Override baseline assembly column (all selected tables)')
    p.add_argument('--expect', action='append', default=[], metavar='TABLE=ROWS', help='Expected raw row count; repeat as needed')
    p.add_argument('--all-distinct', action='store_true', help='Exact distinct counts for non-ID columns as well (slower)')
    p.add_argument('--duplicate-limit', type=int, default=25, help='Maximum duplicate examples per ID column')
    p.add_argument('--threads', type=int, default=2)
    p.add_argument('--memory-limit', default='4GB', help='DuckDB memory limit, e.g. 4GB')
    p.add_argument('--temp-directory', type=Path, help='Parent directory for temporary DuckDB spill files (default: report directory)')
    p.add_argument('--fail-on-warning', action='store_true', help='Return exit code 1 if warnings were recorded')
    args = p.parse_args()
    if not args.db.is_file():
        p.error(f'Database not found: {args.db}')
    if args.threads < 1 or args.duplicate_limit < 0:
        p.error('--threads must be positive and --duplicate-limit nonnegative')
    expected = {}
    for item in args.expect:
        try:
            name, count = item.rsplit('=', 1)
            count = int(count)
            if not name or count < 0:
                raise ValueError()
            expected[name] = count
        except ValueError:
            p.error(f'Invalid --expect: {item}; use TABLE=ROWS')
    try:
        import duckdb
    except ImportError:
        p.error('Install dependency: python -m pip install duckdb')
    args.out.mkdir(parents=True, exist_ok=True)
    warnings = []
    notes = []
    def warn(msg):
        warnings.append(msg)
        print(f'[WARN] {msg}', flush=True)
    def log(msg):
        print(f'[INFO] {msg}', flush=True)
    temp_parent = (args.temp_directory or args.out).resolve()
    temp_parent.mkdir(parents=True, exist_ok=True)
    spill = tempfile.TemporaryDirectory(prefix='genop_audit_', dir=temp_parent)
    con = None
    try:
        con = duckdb.connect(str(args.db), read_only=True)
        con.execute(f'SET temp_directory = {qs(spill.name)}')
        con.execute('SET preserve_insertion_order = false')
        con.execute(f'SET threads = {args.threads}')
        if args.memory_limit:
            con.execute(f'SET memory_limit = {qs(args.memory_limit)}')
        log(f'Resources: threads={args.threads}; memory_limit={args.memory_limit}; spill={spill.name}')
        tables = [r[0] for r in con.execute('''SELECT table_name FROM information_schema.tables
            WHERE table_catalog = current_database() AND table_schema = ? AND table_type = 'BASE TABLE'
            ORDER BY table_name''', [args.schema]).fetchall()]
        if not tables:
            raise RuntimeError(f'No base tables found in schema {args.schema}')
        cols = {t: con.execute('''SELECT column_name, data_type FROM information_schema.columns
            WHERE table_catalog = current_database() AND table_schema = ? AND table_name = ? ORDER BY ordinal_position''',
            [args.schema, t]).fetchall() for t in tables}
        names = {t: [c for c, _ in cols[t]] for t in tables}
        sources = {t: source(t) for t in tables}
        if args.gtdb_table:
            missing_tables = set(args.gtdb_table) - set(tables)
            if missing_tables:
                raise RuntimeError(f'GTDB table(s) not found: {sorted(missing_tables)}')
            baselines = list(dict.fromkeys(args.gtdb_table))
            for t in baselines:
                sources[t] = 'GTDB'
        else:
            candidates = [t for t in tables if sources[t] == 'GTDB' and choose(names[t], 'assembly', t, 'GTDB')]
            preferred = [t for t in candidates if 'metadata' in t.lower() or any(canonical(c) == 'gtdbtaxonomy' for c in names[t])]
            baselines = preferred or candidates
        if not baselines:
            warn('GTDB baseline could not be detected; use --gtdb-table and optionally --gtdb-assembly-column. Overlap audit skipped.')
        log(f'Found {len(tables)} RAW tables; GTDB baseline: {baselines}')
        table_report, column_report, duplicate_report = [], [], []
        counts = {}
        for table in tables:
            tbl = f'{qi(args.schema)}.{qi(table)}'
            n = con.execute(f'SELECT count(*) FROM {tbl}').fetchone()[0]
            counts[table] = n
            status = 'not_checked' if table not in expected else ('match' if n == expected[table] else 'mismatch')
            table_report.append([table, sources[table], n, len(cols[table]), expected.get(table), status])
            log(f'{table}: {n:,} rows, {len(cols[table])} columns')
            if not n:
                warn(f'{table} is empty')
            if status == 'mismatch':
                warn(f'{table}: expected {expected[table]:,}, found {n:,}')
            # Batch simple per-column statistics to avoid a query per field.
            for start in range(0, len(cols[table]), 24):
                batch = cols[table][start:start+24]
                exprs = []
                for c, _ in batch:
                    x = clean(c)
                    exprs.extend([f'count(*) FILTER (WHERE {qi(c)} IS NULL)',
                                  f"count(*) FILTER (WHERE {x} = '')",
                                  f"count(*) FILTER (WHERE lower({x}) IN ({','.join(map(qs, MISSING))}))"])
                vals = con.execute(f'SELECT {", ".join(exprs)} FROM {tbl}').fetchone()
                for j, (c, dtype) in enumerate(batch):
                    null, blank, placeholder = vals[3*j:3*j+3]
                    k = role(table, c, sources[table])
                    present = n-null-blank-placeholder
                    distinct = dup_keys = extra_rows = None
                    if k or args.all_distinct:
                        if k:
                            distinct, dup_keys, extra_rows = con.execute(f'''WITH g AS (
                                SELECT {valid(c)} AS key, count(*) AS n FROM {tbl} GROUP BY 1
                            ) SELECT count(*), count(*) FILTER (WHERE n > 1),
                            coalesce(sum(n-1) FILTER (WHERE n > 1), 0) FROM g WHERE key IS NOT NULL''').fetchone()
                            if dup_keys and args.duplicate_limit:
                                examples = con.execute(f'''SELECT {valid(c)} AS key, count(*) AS n FROM {tbl}
                                    GROUP BY 1 HAVING key IS NOT NULL AND count(*) > 1
                                    ORDER BY n DESC, key LIMIT {args.duplicate_limit}''').fetchall()
                                duplicate_report.extend([table, c, k, v, f] for v, f in examples)
                        else:
                            distinct = con.execute(f'SELECT count(DISTINCT {valid(c)}) FROM {tbl}').fetchone()[0]
                    column_report.append([table, c, dtype, k, n, null, blank, placeholder, present,
                                          ratio(n-present, n), distinct, dup_keys, extra_rows])
        for table in sorted(set(expected)-set(tables)):
            warn(f'Expected table not found: {table}')
        for s in ('GTDB', 'NCBI', 'pG4'):
            if s not in sources.values():
                warn(f'No {s} tables detected by table name')
        tsv(args.out, 'raw_table_summary.tsv', ['table','source','rows','columns','expected_rows','row_count_status'], table_report)
        tsv(args.out, 'raw_column_summary.tsv', ['table','column','type','identifier_role','rows','null_rows','blank_rows','placeholder_rows','present_rows','missing_pct','distinct_present_raw','duplicate_raw_values','excess_duplicate_raw_rows'], column_report)
        tsv(args.out, 'identifier_duplicates.tsv', ['table','column','role','raw_value','frequency'], duplicate_report)

        overlap, coverage, key_stats, ani_stats, ani_duplicates = [], [], [], [], []
        if baselines:
            parts = []
            for table in baselines:
                a = args.gtdb_assembly_column or choose(names[table], 'assembly', table, 'GTDB')
                if a not in names[table]:
                    raise RuntimeError(f'GTDB assembly column not found in {table}: {a}')
                b = choose(names[table], 'biosample', table, 'GTDB')
                pcol = choose(names[table], 'bioproject', table, 'GTDB')
                alt = next((c for c in names[table] if c != a and canonical(c) in ('ncbigenbankassemblyaccession', 'genbankassemblyaccession', 'refseqassemblyaccession', 'ncbirefseqassemblyaccession')), None)
                def scalar(c, kind):
                    if not c:
                        return 'CAST(NULL AS VARCHAR)'
                    v = valid(c)
                    return f'CASE WHEN regexp_full_match(upper({v}), {qs(PATTERNS[kind])}) THEN {norm(v, kind)} END'
                tbl = f'{qi(args.schema)}.{qi(table)}'
                parts.append(f'SELECT {scalar(a,"assembly")} AS genome, {scalar(b,"biosample")} AS biosample, {scalar(pcol,"bioproject")} AS bioproject, {scalar(alt,"assembly")} AS assembly_alias, {qs(table)} AS baseline_table FROM {tbl}')
                notes.append(f'GTDB baseline {table}: assembly={a}; biosample={b}; bioproject={pcol}; explicit_assembly_alias={alt}')
            con.execute('CREATE TEMP TABLE audit_gtdb AS ' + ' UNION ALL '.join(parts))
            total, invalid, genomes = con.execute('SELECT count(*), count(*) FILTER (WHERE genome IS NULL), count(DISTINCT genome) FROM audit_gtdb').fetchone()
            if invalid:
                warn(f'GTDB baseline: {invalid:,} rows have missing or invalid assembly identifiers')
            if total-invalid > genomes:
                warn(f'GTDB baseline: {total-invalid-genomes:,} repeated normalized assembly rows')
            notes.append(f'GTDB baseline rows={total}; missing/invalid assembly rows={invalid}; distinct normalized genomes={genomes}')
            log(f'GTDB baseline: {genomes:,} distinct genomes')
            con.execute('CREATE TEMP TABLE audit_links AS SELECT DISTINCT genome, biosample, bioproject, assembly_alias FROM audit_gtdb WHERE genome IS NOT NULL')
            con.execute('CREATE TEMP TABLE audit_hits (source VARCHAR, role VARCHAR, mode VARCHAR, genome VARCHAR)')
            con.execute('DROP TABLE audit_gtdb')
            for table in tables:
                if table in baselines:
                    continue
                tbl = f'{qi(args.schema)}.{qi(table)}'
                for c in names[table]:
                    k = role(table, c, sources[table])
                    if k not in PATTERNS:
                        continue
                    log(f'Identifier audit: {table}.{c} ({k})')
                    con.execute('CREATE OR REPLACE TEMP TABLE audit_keys AS ' + key_rows(table, c, k, args.schema))
                    occ, unique = con.execute('SELECT count(*), count(DISTINCT key) FROM audit_keys').fetchone()
                    # No correlated UNNEST: test token boundaries directly.
                    bad = con.execute(f'SELECT count(*) FROM {tbl} WHERE {valid(c)} IS NOT NULL AND NOT {contains_token(c, k)}').fetchone()[0]
                    key_stats.append([table, c, k, occ, unique, occ-unique, bad])
                    if bad:
                        warn(f'{table}.{c}: {bad:,} nonmissing source cells contain no recognized {k} token')
                    if k == 'sra_run':
                        con.execute('DROP TABLE audit_keys')
                        continue  # GTDB has no SRA-run baseline
                    for mode in (['exact','versionless','explicit_alias'] if k == 'assembly' else ['exact']):
                        gcol = ('assembly_alias' if mode == 'explicit_alias' else 'genome') if k == 'assembly' else k
                        gexpr, sexpr = qi(gcol), 'key'
                        if mode == 'versionless':
                            gexpr = f"regexp_replace({gexpr}, '\\.[0-9]+$', '')"
                            sexpr = "regexp_replace(key, '\\.[0-9]+$', '')"
                        con.execute(f'CREATE OR REPLACE TEMP TABLE audit_target AS SELECT DISTINCT {sexpr} AS key FROM audit_keys')
                        base_keys, eligible = con.execute(f'SELECT count(DISTINCT {gexpr}), count(DISTINCT genome) FILTER (WHERE {gexpr} IS NOT NULL) FROM audit_links').fetchone()
                        target_keys = con.execute('SELECT count(*) FROM audit_target').fetchone()[0]
                        matched_keys, matched_genomes = con.execute(f'''SELECT count(DISTINCT t.key), count(DISTINCT g.genome)
                            FROM audit_links g JOIN audit_target t ON {gexpr} = t.key''').fetchone()
                        overlap.append([sources[table],table,c,k,mode,base_keys,target_keys,matched_keys,base_keys-matched_keys,target_keys-matched_keys,genomes,eligible,matched_genomes,ratio(matched_genomes,genomes),ratio(matched_genomes,eligible)])
                        con.execute(f'''INSERT INTO audit_hits SELECT DISTINCT {qs(sources[table])}, {qs(k)}, {qs(mode)}, g.genome
                            FROM audit_links g JOIN audit_target t ON {gexpr} = t.key''')
                        con.execute('DROP TABLE audit_target')
                    con.execute('DROP TABLE audit_keys')
                # ANI-specific membership checks (all recognized assembly tokens per cluster).
                cluster = choose(names[table], 'ani_cluster', table, sources[table])
                assembly = choose(names[table], 'assembly', table, sources[table])
                if sources[table] == 'pG4' and cluster and assembly:
                    sep = qs(SEPARATORS)
                    con.execute(f'''CREATE OR REPLACE TEMP TABLE audit_ani AS
                        SELECT cluster_id, {norm('token','assembly')} AS assembly
                        FROM (SELECT {valid(cluster)} AS cluster_id,
                            unnest(regexp_split_to_array(coalesce({valid(assembly)},''), {sep})) AS token
                            FROM {tbl}) AS tokens
                        WHERE regexp_full_match(upper(token), {qs(PATTERNS['assembly'])})''')
                    members, assemblies, clusters, pairs, missing_cluster = con.execute('''SELECT count(*), count(DISTINCT assembly),
                        count(DISTINCT cluster_id), count(DISTINCT (cluster_id, assembly)) FILTER (WHERE cluster_id IS NOT NULL),
                        count(*) FILTER (WHERE cluster_id IS NULL) FROM audit_ani''').fetchone()
                    multi = con.execute('''SELECT count(*) FROM (SELECT assembly FROM audit_ani WHERE cluster_id IS NOT NULL
                        GROUP BY assembly HAVING count(DISTINCT cluster_id)>1)''').fetchone()[0]
                    empty_clusters = con.execute(f'SELECT count(*) FROM {tbl} WHERE {valid(cluster)} IS NOT NULL AND NOT {contains_token(assembly, "assembly")}').fetchone()[0]
                    matched = con.execute('''SELECT count(DISTINCT a.assembly) FROM audit_ani a JOIN audit_links g ON a.assembly=g.genome WHERE a.cluster_id IS NOT NULL''').fetchone()[0]
                    duplicate_pairs = members-missing_cluster-pairs
                    ani_stats.append([table,cluster,assembly,counts[table],clusters,members,assemblies,pairs,duplicate_pairs,missing_cluster,empty_clusters,multi,matched,ratio(matched,genomes)])
                    if duplicate_pairs or missing_cluster or empty_clusters or multi:
                        warn(f'{table}: ANI membership anomalies (duplicate pairs={duplicate_pairs}, missing cluster tokens={missing_cluster}, cluster rows without valid members={empty_clusters}, assemblies in multiple clusters={multi}); inspect report')
                    if args.duplicate_limit:
                        ani_duplicates.extend([table,*r] for r in con.execute(f'''SELECT cluster_id, assembly, count(*) AS n FROM audit_ani WHERE cluster_id IS NOT NULL
                            GROUP BY 1,2 HAVING count(*)>1 ORDER BY n DESC, cluster_id, assembly LIMIT {args.duplicate_limit}''').fetchall())
                    con.execute('DROP TABLE audit_ani')
            for s,k,m,n in con.execute('SELECT source, role, mode, count(DISTINCT genome) FROM audit_hits GROUP BY 1,2,3 ORDER BY 1,2,3').fetchall():
                coverage.append([s,k,m,n,genomes,ratio(n,genomes)])
            for s in sorted({r[0] for r in overlap}):
                # Include zero-hit roles and source totals; never add row counts across paths.
                existing = {(r[0],r[1],r[2]) for r in coverage}
                for r in overlap:
                    if r[0] == s and (s,r[3],r[4]) not in existing:
                        coverage.append([s,r[3],r[4],0,genomes,ratio(0,genomes)])
                        existing.add((s,r[3],r[4]))
                n = con.execute("SELECT count(DISTINCT genome) FROM audit_hits WHERE source=? AND mode='exact'", [s]).fetchone()[0]
                coverage.append([s,'any_key','exact',n,genomes,ratio(n,genomes)])
                if any(r[0] == s and r[3] == 'assembly' for r in overlap):
                    n = con.execute("SELECT count(DISTINCT genome) FROM audit_hits WHERE source=? AND role='assembly' AND mode IN ('exact','explicit_alias')", [s]).fetchone()[0]
                    coverage.append([s,'assembly','exact_or_explicit_alias',n,genomes,ratio(n,genomes)])
                    n = con.execute("SELECT count(DISTINCT genome) FROM audit_hits WHERE source=? AND mode IN ('exact','explicit_alias')", [s]).fetchone()[0]
                    coverage.append([s,'any_key','exact_or_explicit_alias',n,genomes,ratio(n,genomes)])
            coverage.sort(key=lambda r: (r[0],r[1],r[2]))
            if not ani_stats:
                warn('No pG4 ANI membership table detected (cluster and assembly columns required)')
        tsv(args.out,'identifier_key_summary.tsv',['table','column','role','token_occurrences','distinct_normalized_keys','repeated_token_occurrences','present_cells_without_valid_token'],key_stats)
        tsv(args.out,'source_overlap.tsv',['source','table','column','role','match_mode','gtdb_distinct_keys','source_distinct_keys','shared_keys','gtdb_only_keys','source_only_keys','gtdb_genomes','eligible_gtdb_genomes','matched_gtdb_genomes','coverage_all_pct','coverage_eligible_pct'],overlap)
        tsv(args.out,'genome_coverage.tsv',['source','role','match_mode','matched_gtdb_genomes','gtdb_genomes','coverage_pct'],coverage)
        tsv(args.out,'pg4_ani_summary.tsv',['table','cluster_column','assembly_column','raw_rows','clusters_with_valid_members','membership_occurrences','distinct_assemblies','distinct_cluster_assembly_pairs','duplicate_membership_occurrences','memberships_missing_cluster','cluster_rows_without_valid_members','assemblies_in_multiple_clusters','matched_gtdb_genomes_exact','gtdb_coverage_pct'],ani_stats)
        tsv(args.out,'pg4_ani_duplicate_memberships.tsv',['table','cluster_id','assembly','frequency'],ani_duplicates)
        summary = ['GenOP RAW audit', f'Database: {args.db}', f'Schema: {args.schema}',
                   f'Tables: {len(tables)}', f'Expected row counts supplied: {len(expected)}',
                   'Import completeness is NOT verified for tables without --expect.',
                   'RAW duplicate values are not automatically errors (e.g. BioSample in SRA).',
                   'Exact assembly matches remove GTDB RS_/GB_ prefixes, preserve GCA/GCF and version.',
                   'Versionless matches are diagnostic only; they are not added to exact coverage.',
                   'Explicit alias matches use a separate GTDB GenBank/RefSeq accession column, where present; no GCA/GCF equivalence is inferred.',
                   'BioSample/BioProject coverage describes shared metadata keys, not proven assembly-level links.',
                   'Any-key coverage is a union of distinct genomes, not a sum.',
                   'GTDB denominator excludes missing/invalid assembly IDs; see baseline notes.',
                   'Lists in ID columns are split; mixed valid/invalid tokens are not exhaustively audited.',
                   'Non-ID distinct counts are skipped unless --all-distinct is used.',
                   f'Duplicate examples per ID column/pG4 table are limited to {args.duplicate_limit}.',
                   '', 'BASELINE', *notes, '', 'TABLES',
                   *[f'{t}: {counts[t]:,} rows' for t in tables], '', 'SOURCE COVERAGE (any-key)',
                   *[f'{r[0]} ({r[2]}): {r[3]:,}/{r[4]:,} ({r[5]}%)' for r in coverage if r[1]=='any_key'],
                   '', f'WARNINGS ({len(warnings)})', *(warnings or ['None'])]
        (args.out/'raw_audit_report.txt').write_text('\n'.join(summary)+'\n', encoding='utf-8')
        log(f'Reports written to {args.out}; warnings: {len(warnings)}')
        return int(bool(warnings) and args.fail_on_warning)
    finally:
        try:
            if con is not None:
                con.close()
        finally:
            spill.cleanup()


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (RuntimeError, OSError) as exc:
        print(f'[ERROR] {exc}', file=sys.stderr)
        sys.exit(2)

