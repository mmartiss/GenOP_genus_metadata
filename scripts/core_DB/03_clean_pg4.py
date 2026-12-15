#!/usr/bin/env python3
"""Build GTDB-linked pG4 core tables from the existing DuckDB raw schema."""

import argparse
import csv
import sys
from pathlib import Path

import duckdb


def export_tsv(con, sql, path):
    cursor = con.execute(sql)
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow([col[0] for col in cursor.description])
        while rows := cursor.fetchmany(10000):
            writer.writerows(rows)


def require_unique(con, table, column):
    total, distinct = con.execute(f'''
        SELECT COUNT(*), COUNT(DISTINCT {column}) FROM {table}
    ''').fetchone()
    if total != distinct:
        raise ValueError(f'{table}.{column}: NULL or duplicate keys ({total} rows, {distinct} unique)')


def require_zero(con, sql, message):
    count = con.execute(sql).fetchone()[0]
    if count:
        raise ValueError(f'{message}: {count:,}')


def build(con, audit_dir, check_only, allow_partial_pg4=False):
    print('[INFO] Checking source keys', flush=True)
    for table, key in (
        ('core.gtdb', 'gtdb_accession'),
        ('raw.pg4_ani', 'ani_cluster_id'),
        ('raw.pg4_consensus_tax', 'ANI_pg4_cluster_id'),
        ('raw.pg4_excluded_genomes', 'assembly_accession'),
        ('raw.pg4_important_strains', 'assembly_accession'),
        ('raw.pg4_ncbi_tax', 'assembly_accession'),
        ('raw.pg4_representatives', 'ani_cluster_id'),
    ):
        require_unique(con, table, key)

    def check_completeness(sql, message):
        count = con.execute(sql).fetchone()[0]
        if count:
            if allow_partial_pg4:
                print(f'[WARNING] {message}: {count:,} (partial test data)', flush=True)
            else:
                raise ValueError(f'{message}: {count:,}')

    print('[INFO] Expanding ANI membership', flush=True)
    con.execute('''
        CREATE TEMP TABLE _pg4_members AS
        SELECT ani_cluster_id, TRIM(assembly_accession) AS assembly_accession
        FROM (
            SELECT ani_cluster_id,
                   UNNEST(string_split(assembly_accessions, ';')) AS assembly_accession
            FROM raw.pg4_ani
        )
        WHERE TRIM(assembly_accession) <> ''
    ''')
    require_unique(con, '_pg4_members', 'assembly_accession')
    require_zero(con, '''
        SELECT COUNT(*) FROM raw.pg4_ani a
        WHERE NOT EXISTS (SELECT 1 FROM _pg4_members m WHERE m.ani_cluster_id = a.ani_cluster_id)
    ''', 'ANI clusters without members')
    check_completeness('''
        SELECT COUNT(*) FROM raw.pg4_representatives r
        WHERE NOT EXISTS (
            SELECT 1 FROM _pg4_members m
            WHERE m.ani_cluster_id = r.ani_cluster_id
              AND m.assembly_accession = r.assembly_accession
        )
    ''', 'Representatives outside their own cluster')
    check_completeness('''
        SELECT COUNT(*) FROM raw.pg4_ani a
        WHERE NOT EXISTS (SELECT 1 FROM raw.pg4_representatives r WHERE r.ani_cluster_id = a.ani_cluster_id)
    ''', 'ANI clusters without a representative')
    check_completeness('''
        SELECT COUNT(*) FROM raw.pg4_consensus_tax c
        WHERE NOT EXISTS (SELECT 1 FROM raw.pg4_ani a WHERE a.ani_cluster_id = c.ANI_pg4_cluster_id)
    ''', 'Orphan consensus clusters')
    require_zero(con, '''
        SELECT COUNT(*) FROM raw.pg4_excluded_genomes e
        JOIN _pg4_members m USING (assembly_accession)
    ''', 'Excluded accessions also in ANI clusters')

    print('[INFO] Matching GTDB accessions (exact and explicit GenBank alias)', flush=True)
    # Membership in any pG4 source is sufficient for a pG4 record.
    con.execute('''
        CREATE TEMP TABLE _pg4_keys AS
        SELECT assembly_accession FROM _pg4_members
        UNION SELECT assembly_accession FROM raw.pg4_ncbi_tax
        UNION SELECT assembly_accession FROM raw.pg4_excluded_genomes
        UNION SELECT assembly_accession FROM raw.pg4_important_strains
        UNION SELECT assembly_accession FROM raw.pg4_representatives
    ''')
    con.execute('''
        CREATE TEMP TABLE _pg4_candidates AS
        SELECT g.gtdb_accession, k.assembly_accession AS pg4_assembly_accession,
               'exact' AS pg4_match_mode, g.ncbi_taxid AS gtdb_ncbi_taxid
        FROM core.gtdb g
        JOIN _pg4_keys k ON k.assembly_accession = g.assembly_accession
        UNION ALL
        SELECT g.gtdb_accession, k.assembly_accession,
               'explicit_alias', g.ncbi_taxid
        FROM core.gtdb g
        JOIN _pg4_keys k ON k.assembly_accession = g.ncbi_genbank_assembly_accession
        WHERE g.ncbi_genbank_assembly_accession IS DISTINCT FROM g.assembly_accession
    ''')
    con.execute('''
        CREATE TEMP TABLE _pg4_annotated AS
        SELECT c.*,
               m.ani_cluster_id AS pg4_ani_cluster_id,
               r.assembly_accession IS NOT NULL AS pg4_is_representative,
               i.assembly_accession IS NOT NULL AS pg4_is_important_strain,
               e.assembly_accession IS NOT NULL AS pg4_is_excluded,
               t.assembly_accession IS NOT NULL AS pg4_has_taxid_record,
               t.ncbi_taxid AS pg4_taxid_raw,
               TRY_CAST(t.ncbi_taxid AS BIGINT) AS pg4_ncbi_taxid
        FROM _pg4_candidates c
        LEFT JOIN _pg4_members m ON c.pg4_assembly_accession = m.assembly_accession
        LEFT JOIN raw.pg4_representatives r
          ON m.ani_cluster_id = r.ani_cluster_id
         AND c.pg4_assembly_accession = r.assembly_accession
        LEFT JOIN raw.pg4_important_strains i ON c.pg4_assembly_accession = i.assembly_accession
        LEFT JOIN raw.pg4_excluded_genomes e ON c.pg4_assembly_accession = e.assembly_accession
        LEFT JOIN raw.pg4_ncbi_tax t ON c.pg4_assembly_accession = t.assembly_accession
    ''')
    # Never infer GCA/GCF equivalence or ignore accession versions.
    # Prefer an actual ANI member to a nonmember, then exact over alias.
    # Retain both source annotations in an audit report.
    con.execute('''
        CREATE TEMP TABLE _pg4_dual_matches AS
        SELECT e.gtdb_accession,
               e.pg4_assembly_accession AS exact_accession,
               a.pg4_assembly_accession AS alias_accession,
               e.pg4_ani_cluster_id AS exact_cluster_id,
               a.pg4_ani_cluster_id AS alias_cluster_id,
               e.pg4_is_excluded AS exact_is_excluded,
               a.pg4_is_excluded AS alias_is_excluded,
               e.pg4_is_representative AS exact_is_representative,
               a.pg4_is_representative AS alias_is_representative,
               e.pg4_is_important_strain AS exact_is_important_strain,
               a.pg4_is_important_strain AS alias_is_important_strain,
               e.pg4_taxid_raw AS exact_taxid,
               a.pg4_taxid_raw AS alias_taxid,
               (e.pg4_ani_cluster_id IS DISTINCT FROM a.pg4_ani_cluster_id
                OR e.pg4_is_excluded IS DISTINCT FROM a.pg4_is_excluded
                OR e.pg4_is_representative IS DISTINCT FROM a.pg4_is_representative
                OR e.pg4_is_important_strain IS DISTINCT FROM a.pg4_is_important_strain
                OR e.pg4_ncbi_taxid IS DISTINCT FROM a.pg4_ncbi_taxid
                OR e.pg4_has_taxid_record IS DISTINCT FROM a.pg4_has_taxid_record
               ) AS annotation_conflict
        FROM _pg4_annotated e
        JOIN _pg4_annotated a USING (gtdb_accession)
        WHERE e.pg4_match_mode = 'exact' AND a.pg4_match_mode = 'explicit_alias'
    ''')
    con.execute('''
        CREATE TEMP TABLE _pg4_selected AS
        SELECT * FROM _pg4_annotated
        QUALIFY ROW_NUMBER() OVER (
            PARTITION BY gtdb_accession
            ORDER BY CASE WHEN pg4_ani_cluster_id IS NOT NULL THEN 0 ELSE 1 END,
                     CASE pg4_match_mode WHEN 'exact' THEN 0 ELSE 1 END,
                     pg4_assembly_accession
        ) = 1
    ''')
    require_unique(con, '_pg4_selected', 'gtdb_accession')
    con.execute('''
        CREATE TEMP TABLE _pg4_tax_audit AS
        SELECT gtdb_accession, pg4_assembly_accession, pg4_match_mode,
               gtdb_ncbi_taxid, pg4_taxid_raw, pg4_ncbi_taxid,
               CASE
                   WHEN NOT pg4_has_taxid_record THEN 'not_in_pg4_tax'
                   WHEN NULLIF(TRIM(pg4_taxid_raw), '') IS NULL THEN 'missing_pg4_taxid'
                   WHEN pg4_ncbi_taxid IS NULL THEN 'invalid_pg4_taxid'
                   WHEN gtdb_ncbi_taxid IS NULL THEN 'missing_gtdb_taxid'
                   WHEN gtdb_ncbi_taxid = pg4_ncbi_taxid THEN 'match'
                   ELSE 'mismatch'
               END AS taxid_status
        FROM _pg4_selected
    ''')
    print('[INFO] Preparing core cluster counts and audit reports', flush=True)
    con.execute('''
        CREATE TEMP TABLE _pg4_clusters AS
        WITH all_sizes AS (
            SELECT ani_cluster_id, COUNT(*) AS n FROM _pg4_members GROUP BY ani_cluster_id
        ), gtdb_sizes AS (
            SELECT pg4_ani_cluster_id, COUNT(*) AS n
            FROM _pg4_selected WHERE pg4_ani_cluster_id IS NOT NULL
            GROUP BY pg4_ani_cluster_id
        )
        SELECT a.ani_cluster_id AS pg4_ani_cluster_id,
               r.assembly_accession AS pg4_representative_accession,
               c.short_assignment AS pg4_short_assignment,
               c.long_assignment AS pg4_long_assignment,
               s.n AS pg4_total_genome_count,
               COALESCE(g.n, 0) AS pg4_gtdb_genome_count
        FROM raw.pg4_ani a
        JOIN all_sizes s ON s.ani_cluster_id = a.ani_cluster_id
        LEFT JOIN raw.pg4_representatives r ON r.ani_cluster_id = a.ani_cluster_id
        LEFT JOIN raw.pg4_consensus_tax c ON c.ANI_pg4_cluster_id = a.ani_cluster_id
        LEFT JOIN gtdb_sizes g ON g.pg4_ani_cluster_id = a.ani_cluster_id
    ''')
    require_unique(con, '_pg4_clusters', 'pg4_ani_cluster_id')
    require_zero(con, '''
        SELECT ABS((SELECT COUNT(*) FROM _pg4_selected WHERE pg4_ani_cluster_id IS NOT NULL)
                   - (SELECT COALESCE(SUM(pg4_gtdb_genome_count), 0) FROM _pg4_clusters))
    ''', 'GTDB cluster counts do not reconcile')

    audit_dir.mkdir(parents=True, exist_ok=True)
    export_tsv(con, '''
        SELECT d.*, s.pg4_assembly_accession AS selected_accession,
               s.pg4_match_mode AS selected_match_mode,
               CASE
                   WHEN d.exact_cluster_id IS NOT NULL AND d.alias_cluster_id IS NOT NULL
                        AND d.exact_cluster_id <> d.alias_cluster_id THEN 'different_ani_clusters'
                   WHEN d.exact_cluster_id IS NULL AND d.alias_cluster_id IS NOT NULL THEN 'alias_ani_preferred'
                   WHEN d.exact_cluster_id IS NOT NULL AND d.alias_cluster_id IS NULL THEN 'exact_ani_preferred'
                   ELSE 'exact_tiebreak'
               END AS selection_reason
        FROM _pg4_dual_matches d JOIN _pg4_selected s USING (gtdb_accession)
        ORDER BY d.gtdb_accession
    ''', audit_dir / 'pg4_dual_matches.tsv')
    export_tsv(con, "SELECT * FROM _pg4_tax_audit WHERE taxid_status NOT IN ('match', 'not_in_pg4_tax') ORDER BY gtdb_accession",
               audit_dir / 'pg4_taxid_discrepancies.tsv')
    export_tsv(con, '''
        SELECT pg4_assembly_accession, COUNT(*) AS gtdb_genome_count,
               STRING_AGG(gtdb_accession, ';' ORDER BY gtdb_accession) AS gtdb_accessions
        FROM _pg4_selected GROUP BY pg4_assembly_accession HAVING COUNT(*) > 1
        ORDER BY pg4_assembly_accession
    ''', audit_dir / 'pg4_shared_accessions.tsv')
    summary_sql = '''
        SELECT 'gtdb_total' AS metric, COUNT(*) AS value FROM core.gtdb
        UNION ALL SELECT 'gtdb_matched', COUNT(*) FROM _pg4_selected
        UNION ALL SELECT 'gtdb_unmatched', (SELECT COUNT(*) FROM core.gtdb) - COUNT(*) FROM _pg4_selected
        UNION ALL SELECT 'exact', COUNT(*) FROM _pg4_selected WHERE pg4_match_mode = 'exact'
        UNION ALL SELECT 'explicit_alias', COUNT(*) FROM _pg4_selected WHERE pg4_match_mode = 'explicit_alias'
        UNION ALL SELECT 'dual_matches', COUNT(*) FROM _pg4_dual_matches
        UNION ALL SELECT 'dual_annotation_conflicts', COUNT(*) FROM _pg4_dual_matches WHERE annotation_conflict
        UNION ALL SELECT 'dual_different_ani_clusters', COUNT(*) FROM _pg4_dual_matches
            WHERE exact_cluster_id IS NOT NULL AND alias_cluster_id IS NOT NULL
              AND exact_cluster_id <> alias_cluster_id
        UNION ALL SELECT 'alias_ani_preferred', COUNT(*) FROM _pg4_dual_matches
            WHERE exact_cluster_id IS NULL AND alias_cluster_id IS NOT NULL
        UNION ALL SELECT 'alias_ani_rescued_from_excluded', COUNT(*) FROM _pg4_dual_matches
            WHERE exact_is_excluded AND exact_cluster_id IS NULL AND alias_cluster_id IS NOT NULL
        UNION ALL SELECT 'matched_unique_pg4_accessions', COUNT(DISTINCT pg4_assembly_accession) FROM _pg4_selected
        UNION ALL SELECT 'gtdb_in_ani', COUNT(*) FROM _pg4_selected WHERE pg4_ani_cluster_id IS NOT NULL
        UNION ALL SELECT 'gtdb_excluded', COUNT(*) FROM _pg4_selected WHERE pg4_is_excluded
        UNION ALL SELECT 'gtdb_important', COUNT(*) FROM _pg4_selected WHERE pg4_is_important_strain
        UNION ALL SELECT 'gtdb_representatives', COUNT(*) FROM _pg4_selected WHERE pg4_is_representative
        UNION ALL SELECT 'pg4_ani_members', COUNT(*) FROM _pg4_members
        UNION ALL SELECT 'pg4_clusters', COUNT(*) FROM _pg4_clusters
        UNION ALL SELECT 'pg4_clusters_with_gtdb', COUNT(*) FROM _pg4_clusters WHERE pg4_gtdb_genome_count > 0
        UNION ALL SELECT 'pg4_clusters_without_consensus', COUNT(*) FROM _pg4_clusters c
            WHERE NOT EXISTS (SELECT 1 FROM raw.pg4_consensus_tax t WHERE t.ANI_pg4_cluster_id = c.pg4_ani_cluster_id)
        UNION ALL SELECT 'taxid_' || taxid_status, COUNT(*) FROM _pg4_tax_audit GROUP BY taxid_status
    '''
    export_tsv(con, summary_sql, audit_dir / 'pg4_summary.tsv')
    for metric, value in con.execute(summary_sql).fetchall():
        print(f'{metric:38s} {value:>12,}', flush=True)
    require_zero(con, '''
        SELECT COUNT(*) FROM _pg4_dual_matches
        WHERE exact_cluster_id IS NOT NULL AND alias_cluster_id IS NOT NULL
          AND exact_cluster_id <> alias_cluster_id
    ''', 'Exact and alias belong to different ANI clusters; inspect pg4_dual_matches.tsv (no tables changed)')
    if check_only:
        print('[OK] Check-only: no persistent database tables changed.', flush=True)
        return

    print('[INFO] Publishing two core tables in one transaction', flush=True)
    con.execute('BEGIN TRANSACTION')
    try:
        con.execute('DROP TABLE IF EXISTS core.pg4_genomes')
        con.execute('DROP TABLE IF EXISTS core.pg4_ani_clusters')
        con.execute('''
            CREATE TABLE core.pg4_ani_clusters (
                pg4_ani_cluster_id VARCHAR PRIMARY KEY,
                pg4_representative_accession VARCHAR NOT NULL,
                pg4_short_assignment VARCHAR,
                pg4_long_assignment VARCHAR,
                pg4_total_genome_count BIGINT NOT NULL,
                pg4_gtdb_genome_count BIGINT NOT NULL
            )
        ''')
        con.execute('INSERT INTO core.pg4_ani_clusters SELECT * FROM _pg4_clusters')
        con.execute('''
            CREATE TABLE core.pg4_genomes (
                gtdb_accession VARCHAR PRIMARY KEY,
                pg4_assembly_accession VARCHAR NOT NULL,
                pg4_match_mode VARCHAR NOT NULL,
                pg4_ani_cluster_id VARCHAR,
                pg4_is_representative BOOLEAN NOT NULL,
                pg4_is_important_strain BOOLEAN NOT NULL,
                pg4_is_excluded BOOLEAN NOT NULL
            )
        ''')
        con.execute('''
            INSERT INTO core.pg4_genomes
            SELECT gtdb_accession, pg4_assembly_accession, pg4_match_mode,
                   pg4_ani_cluster_id, pg4_is_representative,
                   pg4_is_important_strain, pg4_is_excluded
            FROM _pg4_selected
        ''')
        con.execute('COMMIT')
    except Exception:
        con.execute('ROLLBACK')
        raise
    print('[OK] core.pg4_genomes and core.pg4_ani_clusters created.', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--db', type=Path, required=True, help='Existing DuckDB database file')
    parser.add_argument('--threads', type=int, default=2)
    parser.add_argument('--memory-limit', default='8GB')
    parser.add_argument('--audit-dir', type=Path, default=Path('logs/audit/pg4_core'))
    parser.add_argument('--allow-partial-pg4', action='store_true', help='Allow incomplete pG4 inputs only in check-only mode')
    parser.add_argument('--check-only', action='store_true', help='Build temporary staging and audit only')
    args = parser.parse_args()
    if args.allow_partial_pg4 and not args.check_only:
        parser.error('--allow-partial-pg4 requires --check-only; incomplete data will not be published')
    if not args.db.is_file():
        parser.error(f'Database does not exist: {args.db}')
    if args.threads < 1:
        parser.error('--threads must be at least 1')
    con = duckdb.connect(str(args.db), read_only=args.check_only, config={
        'threads': str(args.threads),
        'memory_limit': args.memory_limit,
        'preserve_insertion_order': 'false',
    })
    try:
        build(con, args.audit_dir, args.check_only, args.allow_partial_pg4)
    finally:
        con.close()


if __name__ == '__main__':
    try:
        main()
    except (ValueError, duckdb.Error, OSError) as exc:
        print(f'[ERROR] {exc}', file=sys.stderr)
        sys.exit(1)

