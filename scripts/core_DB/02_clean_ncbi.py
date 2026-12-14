#!/usr/bin/env python3
"""Clean raw.biosample and raw.sra; build a BioSample-level NCBI summary."""

import argparse
from pathlib import Path


# Keep the raw tables intact. Names in the core tables are snake_case.
BIOSAMPLE = {
    'BioSample': 'biosample', 'bioproject': 'bioproject',
    'organism': 'organism', 'taxid': 'taxid',
    'sample_name': 'sample_name', 'strain': 'strain', 'isolate': 'isolate',
    'sample_type': 'sample_type', 'isolation_source': 'isolation_source',
    'host': 'host', 'host_disease': 'host_disease',
    'tissue': 'tissue', 'body_site': 'body_site',
    'host_tissue_sampled': 'host_tissue_sampled',
    'environment': 'environment', 'env_broad_scale': 'env_broad_scale',
    'env_local_scale': 'env_local_scale', 'env_medium': 'env_medium',
    'geo_loc_name': 'geo_loc_name', 'lat_lon': 'lat_lon',
    'collection_date': 'collection_date', 'title': 'title',
    'description': 'description', 'package': 'package',
    'submission_date': 'submission_date', 'publication_date': 'publication_date',
    'last_update': 'last_update', 'metadata_source': 'metadata_source',
}
SRA = {
    'Run': 'run', 'BioSample': 'biosample', 'BioProject': 'bioproject',
    'Experiment': 'experiment', 'SRAStudy': 'sra_study', 'Sample': 'sra_sample',
    'Submission': 'submission', 'AssemblyName': 'assembly_name',
    'ScientificName': 'organism', 'TaxID': 'taxid', 'SampleName': 'sample_name',
    'SampleType': 'sample_type', 'source': 'source', 'Disease': 'disease',
    'Body_Site': 'body_site', 'Sex': 'sex', 'Analyte_Type': 'analyte_type',
    'LibraryName': 'library_name', 'LibraryStrategy': 'library_strategy',
    'LibrarySelection': 'library_selection', 'LibrarySource': 'library_source',
    'LibraryLayout': 'library_layout', 'Platform': 'platform', 'Model': 'model',
    'spots': 'spots', 'bases': 'bases', 'spots_with_mates': 'spots_with_mates',
    'avgLength': 'avg_length', 'size_MB': 'size_mb',
    'InsertSize': 'insert_size', 'InsertDev': 'insert_dev',
    'CenterName': 'center_name', 'Study_Pubmed_id': 'study_pubmed_id',
    'ReleaseDate': 'release_date', 'LoadDate': 'load_date',
}

INT_FIELDS = {'taxid', 'spots', 'bases', 'spots_with_mates'}
FLOAT_FIELDS = {'avg_length', 'size_mb', 'insert_size', 'insert_dev'}
MISSING = ('', 'na', 'n/a', 'null', 'nan', 'missing', 'not collected',
           'not provided', 'not available', 'not applicable', 'not determined',
           'unspecified', 'unknown', 'not reported', 'not specified')
# Do not treat biological values such as 'none', 'no', or '0' as missing.


def ident(name):
    return '"' + name.replace('"', '""') + '"'


def literal(value):
    return "'" + value.replace("'", "''") + "'"


def clean_text(column):
    expr = f'TRIM(CAST({ident(column)} AS VARCHAR))'
    missing = ', '.join(map(literal, MISSING))
    return f'CASE WHEN LOWER({expr}) IN ({missing}) THEN NULL ELSE {expr} END'


def data_type(field):
    if field in INT_FIELDS:
        return 'BIGINT'
    if field in FLOAT_FIELDS:
        return 'DOUBLE'
    return None


def scalar(con, sql):
    return con.execute(sql).fetchone()[0]


def clean_table(con, source, target, mapping, key):
    available = {r[0].lower() for r in con.execute(f'DESCRIBE {source}').fetchall()}
    absent = [name for name in mapping if name.lower() not in available]
    if absent:
        raise ValueError(f'{source}: missing expected columns: {absent}')

    raw_count = scalar(con, f'SELECT COUNT(*) FROM {source}')
    con.execute('DROP TABLE IF EXISTS _ncbi_normalized')
    expressions = []
    for original, name in mapping.items():
        expression = clean_text(original)
        if name in {'biosample', 'run'}:
            expression = f'UPPER({expression})'
        expressions.append(f'{expression} AS {ident(name)}')
    con.execute(f'''CREATE TEMP TABLE _ncbi_normalized AS
        SELECT {', '.join(expressions)} FROM {source}''')

    # Do not silently lose non-null values that cannot be converted to numbers.
    numeric = [(name, data_type(name)) for name in mapping.values() if data_type(name)]
    if numeric:
        checks = [f'COUNT(*) FILTER (WHERE {ident(n)} IS NOT NULL AND '
                  f'TRY_CAST({ident(n)} AS {t}) IS NULL)' for n, t in numeric]
        counts = con.execute('SELECT ' + ', '.join(checks) + ' FROM _ncbi_normalized').fetchone()
        for (name, _), count in zip(numeric, counts):
            if count:
                print(f'[WARN] {source}.{name}: {count:,} unparseable values -> NULL (raw preserved)')

    missing_keys = scalar(con, f'SELECT COUNT(*) FROM _ncbi_normalized WHERE {ident(key)} IS NULL')
    # Deduplicate identical cleaned text records before conversion, so different
    # invalid numeric strings cannot silently collapse to the same NULL record.
    con.execute('DROP TABLE IF EXISTS _ncbi_distinct')
    con.execute(f'''CREATE TEMP TABLE _ncbi_distinct AS
        SELECT DISTINCT * FROM _ncbi_normalized WHERE {ident(key)} IS NOT NULL''')
    distinct_count = scalar(con, 'SELECT COUNT(*) FROM _ncbi_distinct')

    cols = []
    for name in mapping.values():
        q = ident(name)
        dtype = data_type(name)
        cols.append(f'TRY_CAST({q} AS {dtype}) AS {q}' if dtype else q)
    con.execute(f'CREATE OR REPLACE TABLE {target} AS SELECT DISTINCT {", ".join(cols)} FROM _ncbi_distinct')

    # Conflicting records with the same accession must not be resolved arbitrarily.
    # Fail even if the only differences were unparseable numeric strings.
    conflicts = con.execute(f'''SELECT {ident(key)}, COUNT(*) AS n
        FROM _ncbi_distinct GROUP BY {ident(key)} HAVING COUNT(*) > 1
        ORDER BY n DESC, {ident(key)} LIMIT 10''').fetchall()
    if conflicts:
        # Numeric formatting alone (e.g. 1 vs 1.0) is harmless if the typed rows
        # are identical and there were no failed casts in any numeric field.
        typed_conflicts = con.execute(f'''SELECT {ident(key)}, COUNT(*) AS n
            FROM {target} GROUP BY {ident(key)} HAVING COUNT(*) > 1
            ORDER BY n DESC, {ident(key)} LIMIT 10''').fetchall()
        if typed_conflicts or (numeric and any(counts)):
            raise ValueError(f'{source}: conflicting duplicate accessions (examples): '
                             f'{typed_conflicts or conflicts}. No core changes committed.')

    final_count = scalar(con, f'SELECT COUNT(*) FROM {target}')
    print(f'[{target}] raw={raw_count:,}; missing {key}={missing_keys:,}; '
          f'duplicates removed={raw_count - missing_keys - final_count:,}; clean={final_count:,}')
    con.execute('DROP TABLE _ncbi_distinct')
    con.execute('DROP TABLE _ncbi_normalized')


# Only merge fields with sufficiently similar meaning. SRA source is NOT
# automatically equivalent to isolation_source; disease is NOT necessarily host_disease.
SHARED = ('organism', 'taxid', 'sample_name', 'sample_type', 'body_site')
SRA_LISTS = {
    'run': 'sra_runs', 'experiment': 'sra_experiments',
    'sra_study': 'sra_studies', 'sra_sample': 'sra_samples',
    'bioproject': 'sra_bioprojects', 'assembly_name': 'sra_assembly_names',
    'library_strategy': 'sra_library_strategies',
    'library_selection': 'sra_library_selections', 'library_source': 'sra_library_sources',
    'library_layout': 'sra_library_layouts', 'platform': 'sra_platforms',
    'model': 'sra_models', 'source': 'sra_sources', 'disease': 'sra_diseases',
    'sex': 'sra_sexes', 'center_name': 'sra_centers',
}


def list_agg(field, alias):
    q = ident(field)
    return f'LIST(DISTINCT {q} ORDER BY {q}) FILTER (WHERE {q} IS NOT NULL) AS {ident(alias)}'


def make_summary(con):
    aggregate = ['biosample', 'COUNT(*) AS sra_run_count']
    aggregate += [list_agg(field, alias) for field, alias in SRA_LISTS.items()]
    aggregate += [list_agg(field, field + '_values') for field in SHARED]
    for field in ('spots', 'bases', 'size_mb'):
        # Only report a total when all runs have a known value.
        aggregate.append(f'CASE WHEN COUNT({field}) = COUNT(*) THEN SUM({field}) END AS sra_total_{field}')

    selected = ['COALESCE(b.biosample, s.biosample) AS biosample']
    conflict_flags = []
    for field in BIOSAMPLE.values():
        if field == 'biosample':
            continue
        if field in SHARED:
            values = f's.{field}_values'
            selected.append(f'''COALESCE(b.{field}, CASE WHEN LEN({values}) = 1
                THEN LIST_EXTRACT({values}, 1) END) AS {field}''')
            conflict_flags.append(f'''CASE WHEN COALESCE(LEN({values}), 0) > 1
                OR (b.{field} IS NOT NULL AND COALESCE(LEN({values}), 0) > 0
                    AND NOT LIST_CONTAINS({values}, b.{field})) THEN '{field}' END''')
        elif field == 'bioproject':
            selected.append('COALESCE(b.bioproject, CASE WHEN LEN(s.sra_bioprojects) = 1 THEN LIST_EXTRACT(s.sra_bioprojects, 1) END) AS bioproject')
        else:
            selected.append(f'b.{field}')
    selected.extend(['b.biosample IS NOT NULL AS has_biosample',
                     'COALESCE(s.sra_run_count, 0) AS sra_run_count',
                     'COALESCE(s.sra_run_count, 0) > 0 AS has_sra'])
    selected += [f's.{alias}' for alias in SRA_LISTS.values()]
    selected += [f's.sra_total_{field}' for field in ('spots', 'bases', 'size_mb')]
    selected.append("NULLIF(CONCAT_WS(', ', " + ', '.join(conflict_flags) + "), '') AS metadata_conflict_fields")

    con.execute(f'''CREATE OR REPLACE TABLE core.ncbi_metadata AS
        WITH s AS (
            SELECT {', '.join(aggregate)} FROM core.ncbi_sra
            WHERE biosample IS NOT NULL GROUP BY biosample
        )
        SELECT {', '.join(selected)}
        FROM core.ncbi_biosample b FULL OUTER JOIN s ON b.biosample = s.biosample''')

    count, unique, both, b_only, s_only, conflicts = con.execute('''
        SELECT COUNT(*), COUNT(DISTINCT biosample),
            COUNT(*) FILTER (WHERE has_biosample AND has_sra),
            COUNT(*) FILTER (WHERE has_biosample AND NOT has_sra),
            COUNT(*) FILTER (WHERE NOT has_biosample AND has_sra),
            COUNT(*) FILTER (WHERE metadata_conflict_fields IS NOT NULL)
        FROM core.ncbi_metadata''').fetchone()
    expected = scalar(con, '''SELECT COUNT(*) FROM (
        SELECT biosample FROM core.ncbi_biosample UNION
        SELECT biosample FROM core.ncbi_sra WHERE biosample IS NOT NULL)''')
    if count != unique or count != expected:
        raise RuntimeError(f'Summary integrity failure: rows={count}, unique={unique}, expected={expected}')
    no_sample = scalar(con, 'SELECT COUNT(*) FROM core.ncbi_sra WHERE biosample IS NULL')
    print(f'[core.ncbi_metadata] rows={count:,}; both={both:,}; BioSample only={b_only:,}; SRA only={s_only:,}')
    print(f'[QC] Samples with conflicting metadata: {conflicts:,}')
    print(f'[QC] SRA runs without BioSample (retained in core.ncbi_sra): {no_sample:,}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--db', type=Path, required=True, help='Existing DuckDB database file')
    args = parser.parse_args()
    if not args.db.is_file():
        parser.error(f'Database not found: {args.db}')
    import duckdb
    con = duckdb.connect(str(args.db))
    try:
        con.execute('BEGIN TRANSACTION')
        con.execute('CREATE SCHEMA IF NOT EXISTS core')
        clean_table(con, 'raw.biosample', 'core.ncbi_biosample', BIOSAMPLE, 'biosample')
        clean_table(con, 'raw.sra', 'core.ncbi_sra', SRA, 'run')
        make_summary(con)
        con.execute('COMMIT')
        print('[OK] NCBI core tables created.')
    except Exception:
        con.execute('ROLLBACK')
        raise
    finally:
        con.close()


if __name__ == '__main__':
    main()

