#!/usr/bin/env python3
"""Build core.gtdb from an existing raw GTDB table in DuckDB."""
import argparse
from pathlib import Path
import sys
import duckdb

RANKS = dict(d='domain', p='phylum', c='class', o='order',
             f='family', g='genus', s='species')

# Source fields default to VARCHAR. Only non-text conversions are listed here.
INT = """genome_size contig_count scaffold_count n50_contigs n50_scaffolds
    l50_contigs l50_scaffolds longest_contig longest_scaffold
    ambiguous_bases coding_bases gc_count total_gap_length protein_count
    ncbi_taxid""".split()
FLOAT = """gc_percentage coding_density checkm_completeness checkm_contamination
    checkm_strain_heterogeneity checkm2_completeness checkm2_contamination
    mean_contig_length mean_scaffold_length""".split()
BOOL = """gtdb_representative gtdb_type_species_of_genus
    mimag_high_quality mimag_medium_quality mimag_low_quality""".split()
TYPES = {
    **dict.fromkeys(INT, 'BIGINT'),
    **dict.fromkeys(FLOAT, 'DOUBLE'),
    **dict.fromkeys(BOOL, 'BOOLEAN'),
}

# Source names in priority order. Keep the original assembly accession separate
# from the one derived from gtdb_accession.
ALIASES = {
    'gtdb_accession': ['accession', 'gtdb_accession'],
    'biosample': ['ncbi_biosample', 'biosample', 'bio_sample'],
    'bioproject': ['ncbi_bioproject', 'bioproject', 'bio_project'],
    'source_assembly_accession': ['assembly_accession'],
}
REQUIRED = {'gtdb_accession', 'gtdb_taxonomy', 'ncbi_taxonomy',
            'biosample', 'bioproject'}

# Default output columns and order, independent of raw order or data type.
OUTPUT_GROUPS = (
    # Genome and assembly identifiers, then sample/project identifiers.
    "gtdb_accession assembly_accession source_assembly_accession "
    "ncbi_genbank_assembly_accession gtdb_genome_representative ncbi_wgs_master "
    "biosample bioproject ncbi_taxid",
    # Taxonomy and organism identity.
    "gtdb_taxonomy gtdb_domain gtdb_phylum gtdb_class gtdb_order "
    "gtdb_family gtdb_genus gtdb_species ncbi_taxonomy ncbi_domain "
    "ncbi_phylum ncbi_class ncbi_order ncbi_family ncbi_genus "
    "ncbi_organism_name species_match ncbi_strain_identifiers ncbi_isolate",
    # Representatives and type material.
    "gtdb_representative gtdb_type_species_of_genus "
    "gtdb_type_designation_ncbi_taxa gtdb_type_designation_ncbi_taxa_sources "
    "ncbi_type_material_designation",
    # Assembly identity, category and provenance.
    "ncbi_assembly_name ncbi_assembly_level ncbi_assembly_type "
    "ncbi_genome_category ncbi_genome_representation ncbi_refseq_category",
    # Genome composition and assembly metrics.
    "genome_size gc_count gc_percentage ambiguous_bases coding_bases "
    "coding_density protein_count total_gap_length contig_count n50_contigs "
    "l50_contigs longest_contig mean_contig_length scaffold_count "
    "n50_scaffolds l50_scaffolds longest_scaffold mean_scaffold_length",
    # Genome quality.
    "checkm2_completeness checkm2_contamination checkm2_model "
    "checkm_completeness checkm_contamination checkm_strain_heterogeneity "
    "mimag_high_quality mimag_medium_quality mimag_low_quality",
    # Ecology, geography and submission metadata.
    "ncbi_isolation_source ncbi_country ncbi_lat_lon ncbi_date "
    "ncbi_seq_rel_date ncbi_submitter",
)
OUTPUT_ORDER = " ".join(OUTPUT_GROUPS).split()

# These columns must not reappear even with --keep-all.
EXCLUDED = {"ncbi_species_taxid", "ncbi_species", "species_match_status",
            "ncbi_taxonomy_unfiltered", "species_match_value"}


def excluded(name):
    return name in EXCLUDED or any(token in name for token in ("ssu", "lsu", "trna"))


def qi(s):
    return '"' + s.replace('"', '""') + '"'


def clean(col, free_text=False):
    val = f'trim(cast({qi(col)} as varchar))'
    placeholders = "'', 'null', 'n/a', 'not available', 'not provided', 'missing'"
    if not free_text:
        placeholders += ", 'none', 'na', 'not applicable', '-'"
    return f"CASE WHEN lower({val}) IN ({placeholders}) THEN NULL ELSE {val} END"


def rank(col, letter):
    return (f"NULLIF(trim(regexp_extract({qi(col)}, "
            f"'(^|;)[[:space:]]*{letter}__([^;]*)', 2)), '')")


def columns(con, table):
    return {r[0].lower(): (r[0], r[1]) for r in
            con.execute(f'DESCRIBE {table}').fetchall()}


def select_source(con, requested):
    if requested:
        name = requested.removeprefix('raw.')
        table = 'raw.' + qi(name)
        return table, columns(con, table)
    names = con.execute("""SELECT table_name FROM information_schema.tables
        WHERE table_schema = 'raw' AND table_type = 'BASE TABLE'""").fetchall()
    candidates = []
    for (name,) in names:
        table = 'raw.' + qi(name)
        cols = columns(con, table)
        if {'gtdb_taxonomy', 'ncbi_taxonomy'} <= cols.keys() and (
            'accession' in cols or 'gtdb_accession' in cols
        ):
            candidates.append((table, cols))
    if len(candidates) != 1:
        raise ValueError(f'Expected one raw GTDB table; found '
                         f'{[x[0] for x in candidates]}. Use --source TABLE.')
    return candidates[0]


def build(con, source, keep_all):
    table, cols = select_source(con, source)
    fields, used = {}, set()
    casts = []

    def add(out, aliases, dtype='VARCHAR', required=False):
        key = next((x for x in aliases if x in cols), None)
        if key is None:
            if required:
                raise ValueError(f'Missing required column: {aliases}')
            return
        actual = cols[key][0]
        expr = clean(actual, free_text=out in {
            'ncbi_isolation_source', 'ncbi_isolate', 'ncbi_country',
            'ncbi_lat_lon', 'ncbi_strain_identifiers',
            'gtdb_type_designation_ncbi_taxa', 'ncbi_type_material_designation',
            'ncbi_refseq_category', 'ncbi_genome_category'})
        if dtype == 'BOOLEAN':
            expr = (f"CASE WHEN lower({expr}) IN ('t','true','1','yes') THEN true "
                    f"WHEN lower({expr}) IN ('f','false','0','no') THEN false END")
            casts.append((actual, expr))
        elif dtype != 'VARCHAR':
            expr = f'TRY_CAST({expr} AS {dtype})'
            casts.append((actual, expr))
        fields[out] = expr
        used.add(key)

    derived = {'assembly_accession', 'species_match'} | {
        f'{prefix}_{name}' for prefix in ('gtdb', 'ncbi') for name in RANKS.values()
    }
    for name in OUTPUT_ORDER:
        if name in derived:
            continue
        add(
            name,
            aliases=ALIASES.get(name, [name]),
            dtype=TYPES.get(name, 'VARCHAR'),
            required=name in REQUIRED,
        )

    # Optional: retain other columns, but never override canonical/derived names.
    if keep_all:
        for key, (actual, dtype) in cols.items():
            if (key not in used and key not in fields and key not in derived
                    and not excluded(key)):
                fields[key] = clean(actual, free_text=True) if dtype == 'VARCHAR' else qi(actual)
                used.add(key)

    dropped = sorted(set(cols) - used)
    print(f'[INFO] Source: {table}')
    print(f'[INFO] Source columns not retained: {len(dropped)}')
    for name in dropped:
        print(f'  - {cols[name][0]}')

    # Fail rather than silently erase non-placeholder malformed typed values.
    if casts:
        checks = ', '.join(f'count(*) FILTER (WHERE {clean(c)} IS NOT NULL '
                           f'AND ({expr}) IS NULL)' for c, expr in casts)
        counts = con.execute(f'SELECT {checks} FROM {table}').fetchone()
        bad = [(c, n) for (c, _), n in zip(casts, counts) if n]
        if bad:
            for (col, expr), n in zip(casts, counts):
                if n:
                    samples = con.execute(f'SELECT DISTINCT {qi(col)} FROM {table} '
                        f'WHERE {clean(col)} IS NOT NULL AND ({expr}) IS NULL LIMIT 5').fetchall()
                    print(f'[ERROR] {col}: {n} invalid values; examples: {samples}', file=sys.stderr)
            raise ValueError(f'Invalid typed values (column, count): {bad}')

    base = ',\n'.join(f'{expr} AS {qi(out)}' for out, expr in fields.items())
    ranks = ',\n'.join(f'{rank(prefix + "_taxonomy", letter)} AS {prefix}_{name}'
                        for prefix in ('gtdb', 'ncbi')
                        for letter, name in RANKS.items())
    # ncbi_species is an intermediate expression only, never persisted.
    # Explicit projection also prevents intermediate fields leaking to core.
    available = set(fields) | (derived - EXCLUDED)
    ordered = [name for name in OUTPUT_ORDER if name in available]
    ordered += [name for name in fields if name not in ordered and not excluded(name)]
    if set(ordered) != available or len(ordered) != len(set(ordered)):
        raise ValueError('Output column order is incomplete or contains duplicates.')
    projection = ',\n'.join(qi(name) for name in ordered)
    # Do not remove GTDB suffixes or assembly version numbers.
    # Unnamed species ranks are not evidence of a true taxonomy mismatch.
    unknown = r'(^|[[:space:]])(sp\.?|spp\.?|bacterium|archaeon|uncultured|unclassified|unidentified)([[:space:]]|$)'
    count_raw = con.execute(f'SELECT count(*) FROM {table}').fetchone()[0]
    if count_raw == 0:
        raise ValueError('Raw GTDB table is empty.')
    con.execute('CREATE SCHEMA IF NOT EXISTS core')
    select_sql = f"""
        WITH cleaned AS (SELECT {base} FROM {table}),
        ranked AS (
            SELECT *,
                NULLIF(regexp_extract(gtdb_accession,
                    '^(RS_|GB_)?(GC[AF]_[0-9]+([.][0-9]+)?)$', 2), '')
                    AS assembly_accession,
                {ranks}
            FROM cleaned
        ), compared AS (
            SELECT *, CASE
                WHEN gtdb_species IS NULL OR ncbi_species IS NULL
                    OR lower(gtdb_species) IN ('na','n/a','none','unknown','null')
                    OR lower(ncbi_species) IN ('na','n/a','none','unknown','null')
                    OR regexp_matches(lower(gtdb_species), '{unknown}')
                    OR regexp_matches(lower(ncbi_species), '{unknown}')
                    THEN 0
                WHEN lower(regexp_replace(gtdb_species, '[[:space:]]+', ' ', 'g'))
                   = lower(regexp_replace(ncbi_species, '[[:space:]]+', ' ', 'g')) THEN 1
                ELSE 0
            END AS species_match_value
            FROM ranked
        )
        SELECT {projection}
        FROM (SELECT *, CAST(species_match_value AS UTINYINT) AS species_match
              FROM compared)
    """
    # Infer the final projection (including --keep-all) without copying rows
    # or maintaining a second list of column names and data types.
    schema = con.execute('DESCRIBE ' + select_sql).fetchall()
    definitions = ', '.join(f'{qi(name)} {dtype}' for name, dtype, *_ in schema)
    con.execute(f'CREATE OR REPLACE TABLE core.gtdb '
                f'({definitions}, PRIMARY KEY (gtdb_accession))')
    con.execute('INSERT INTO core.gtdb ' + select_sql)

    # The PK already checks uniqueness and NULLs. Reuse the report counts.
    species_counts = con.execute("""
        SELECT species_match, count(*) FROM core.gtdb GROUP BY 1 ORDER BY 1
    """).fetchall()
    count = sum(n for _, n in species_counts)
    if count != count_raw:
        raise ValueError(f'GTDB row count mismatch: raw={count_raw}, core={count}')
    return count, len(ordered), species_counts


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--db', required=True, type=Path)
    p.add_argument('--source', help='Raw table name; auto-detected if unique')
    p.add_argument('--keep-all', action='store_true', help='Keep extra raw columns except explicitly excluded fields')
    args = p.parse_args()
    if not args.db.is_file():
        p.error(f'Database does not exist: {args.db}')
    con = duckdb.connect(str(args.db))
    try:
        con.execute('BEGIN TRANSACTION')
        count, n_columns, species_counts = build(con, args.source, args.keep_all)
        con.execute('COMMIT')
    except Exception as exc:
        # Closing the connection below rolls back any open transaction.
        # COMMIT itself can fail and may already have rolled it back.
        print(f'[ERROR] {exc}', file=sys.stderr)
        return 1
    finally:
        con.close()
    print(f'[OK] core.gtdb: {count:,} rows; PRIMARY KEY (gtdb_accession).')
    print(f'[INFO] Output columns: {n_columns}')
    print('[INFO] Species comparison (0 includes missing species):')
    for flag, n in species_counts:
        print(f'  {flag}: {n:,} ({100*n/count:.2f}%)')
    return 0


if __name__ == '__main__':
    sys.exit(main())


