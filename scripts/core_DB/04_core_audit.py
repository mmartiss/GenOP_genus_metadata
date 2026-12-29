#!/usr/bin/env python3
"""Read-only GTDB-centred validation of a DuckDB GenOP database.

core.gtdb is the reference population. Every check is a SQL query against a
fixed schema (see SCHEMA). Results go to TSV files and a standalone HTML report.

Conventions
  * Every row in checks.tsv has status PASS / INFO / WARN / FAIL / SKIP.
  * `count` is always the number of problem rows (0 for PASS), never a "good" count.
  * Keys are compared as VARCHAR so that BIGINT vs VARCHAR IDs cannot cause
    spurious mismatches.
"""
import argparse
import csv
import html
import logging
import sys
import tempfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import duckdb

log = logging.getLogger('genop')

MISSING = ('', 'na', 'n/a', 'null', 'none', 'not available', 'not applicable',
           'missing', 'not provided', 'unknown')
STATUS_ORDER = {'FAIL': 0, 'WARN': 1, 'SKIP': 2, 'INFO': 3, 'PASS': 4}
WHITESPACE = "' ' || chr(9) || chr(10) || chr(13)"   # characters trimmed from raw ANI members

# --------------------------------------------------------------------------- #
# Schema contract: the columns this script relies on. If one is missing the   #
# script stops immediately with a list of what is wrong.                      #
# --------------------------------------------------------------------------- #
SCHEMA = {
    'core.gtdb': ('gtdb_accession assembly_accession ncbi_genbank_assembly_accession biosample bioproject '
                  'gtdb_taxonomy ncbi_taxonomy gtdb_genus gtdb_species species_match ncbi_assembly_level '
                  'ncbi_genome_category genome_size gc_percentage contig_count checkm2_completeness '
                  'checkm2_contamination checkm_completeness checkm_contamination'),
    'core.ncbi_biosample': 'biosample',
    'core.ncbi_metadata': ('biosample metadata_source has_biosample has_sra sra_run_count '
                           'sra_total_spots sra_total_bases sra_total_size_mb'),
    'core.ncbi_sra': 'run biosample spots bases size_mb platform library_strategy',
    'core.pg4_ani_clusters': ('pg4_ani_cluster_id pg4_representative_accession pg4_short_assignment '
                              'pg4_long_assignment pg4_total_genome_count pg4_gtdb_genome_count'),
    'core.pg4_genomes': ('gtdb_accession pg4_assembly_accession pg4_match_mode pg4_ani_cluster_id '
                         'pg4_is_representative pg4_is_important_strain pg4_is_excluded'),
    'raw.gtdb': ('accession gtdb_taxonomy ncbi_taxonomy genome_size gc_percentage '
                 'ncbi_biosample ncbi_bioproject'),
    'raw.biosample': 'biosample',
    'raw.bioproject': 'bioproject',
    'raw.sra': 'run biosample',
    'raw.pg4_ani': 'ani_cluster_id assembly_accessions',
    'raw.pg4_representatives': 'ani_cluster_id assembly_accession',
    'raw.pg4_excluded_genomes': 'assembly_accession',
    'raw.pg4_important_strains': 'assembly_accession',
    'raw.pg4_consensus_tax': 'ani_pg4_cluster_id short_assignment long_assignment',
}

# (table, column) pairs that must be non-missing and unique.
PRIMARY_KEYS = [
    ('core.gtdb', 'gtdb_accession'), ('raw.gtdb', 'accession'),
    ('core.pg4_genomes', 'gtdb_accession'), ('core.pg4_genomes', 'pg4_assembly_accession'),
    ('core.pg4_ani_clusters', 'pg4_ani_cluster_id'),
    ('core.ncbi_biosample', 'biosample'), ('core.ncbi_metadata', 'biosample'),
    ('core.ncbi_sra', 'run'), ('raw.biosample', 'biosample'), ('raw.sra', 'run'),
]

# GTDB (left) -> other source coverage:  (label, GTDB column, right table, right column)
GTDB_COVERAGE = [
    ('NCBI BioSample', 'biosample', 'core.ncbi_biosample', 'biosample'),
    ('NCBI aggregated metadata', 'biosample', 'core.ncbi_metadata', 'biosample'),
    ('NCBI SRA (via BioSample)', 'biosample', 'core.ncbi_sra', 'biosample'),
    ('NCBI BioProject (raw)', 'bioproject', 'raw.bioproject', 'bioproject'),
    ('Raw BioSample', 'biosample', 'raw.biosample', 'biosample'),
    ('Raw SRA (via BioSample)', 'biosample', 'raw.sra', 'biosample'),
]

# Key consistency between other tables:
# (label, left table, left column, right table, right column, left must match, right must match)
KEY_CONSISTENCY = [
    ('BioSample raw/core keys', 'core.ncbi_biosample', 'biosample', 'raw.biosample', 'biosample', True, True),
    ('SRA raw/core keys', 'core.ncbi_sra', 'run', 'raw.sra', 'run', True, True),
    ('NCBI metadata/BioSample keys', 'core.ncbi_metadata', 'biosample', 'core.ncbi_biosample', 'biosample', True, True),
    ('SRA rows with core BioSample', 'core.ncbi_sra', 'biosample', 'core.ncbi_biosample', 'biosample', False, False),
]

# core.gtdb column vs raw.gtdb column that should carry the same source value.
GTDB_RAW_FIELDS = [
    ('gtdb_taxonomy', 'gtdb_taxonomy', 'text'), ('ncbi_taxonomy', 'ncbi_taxonomy', 'text'),
    ('genome_size', 'genome_size', 'number'), ('gc_percentage', 'gc_percentage', 'number'),
    ('biosample', 'ncbi_biosample', 'text'), ('bioproject', 'ncbi_bioproject', 'text'),
]

# Descriptive value counts: (metric name, table, column)
VALUE_COUNTS = [
    ('genomes.species_match', 'core.gtdb', 'species_match'),
    ('genomes.assembly_level', 'core.gtdb', 'ncbi_assembly_level'),
    ('genomes.genome_category', 'core.gtdb', 'ncbi_genome_category'),
    ('metadata.metadata_source', 'core.ncbi_metadata', 'metadata_source'),
    ('sra.platform', 'core.ncbi_sra', 'platform'),
    ('sra.library_strategy', 'core.ncbi_sra', 'library_strategy'),
    ('pg4.excluded', 'core.pg4_genomes', 'pg4_is_excluded'),
    ('pg4.important_strain', 'core.pg4_genomes', 'pg4_is_important_strain'),
    ('pg4.representative', 'core.pg4_genomes', 'pg4_is_representative'),
    ('pg4.match_mode', 'core.pg4_genomes', 'pg4_match_mode'),
]

# Genome-quality columns: (column, SQL condition on `v` that counts as out of range).
# Contamination may legitimately exceed 100, so it is only flagged below 0.
QUALITY = [
    ('checkm2_completeness', 'v < 0 OR v > 100'), ('checkm_completeness', 'v < 0 OR v > 100'),
    ('checkm2_contamination', 'v < 0'), ('checkm_contamination', 'v < 0'),
    ('gc_percentage', 'v < 0 OR v > 100'),
    ('genome_size', 'v <= 0'), ('contig_count', 'v <= 0'),
]

# Declarative pG4 consistency checks: (severity if any row violates, label, SQL returning a count).
PG4_CHECKS = [
    ('FAIL', 'pG4: invalid pg4_is_excluded flag',
     "SELECT count(*) FROM core.pg4_genomes WHERE to_bool(pg4_is_excluded) IS NULL"),
    ('FAIL', 'pG4: invalid pg4_is_representative flag',
     "SELECT count(*) FROM core.pg4_genomes WHERE to_bool(pg4_is_representative) IS NULL"),
    ('FAIL', 'pG4: invalid pg4_is_important_strain flag',
     "SELECT count(*) FROM core.pg4_genomes WHERE to_bool(pg4_is_important_strain) IS NULL"),
    ('FAIL', 'pG4: excluded flag contradicts ANI membership',
     """SELECT count(*) FROM core.pg4_genomes
        WHERE to_bool(pg4_is_excluded) IS DISTINCT FROM (NOT is_valid(pg4_ani_cluster_id))"""),
    ('FAIL', 'pG4: representatives without ANI membership',
     """SELECT count(*) FROM core.pg4_genomes
        WHERE to_bool(pg4_is_representative) AND NOT is_valid(pg4_ani_cluster_id)"""),
    ('FAIL', 'pG4: stored GTDB cluster member counts',
     """WITH actual AS (SELECT pg4_ani_cluster_id AS id, count(*) AS n FROM core.pg4_genomes
                        WHERE is_valid(pg4_ani_cluster_id) GROUP BY 1)
        SELECT count(*) FROM core.pg4_ani_clusters c LEFT JOIN actual a ON a.id = c.pg4_ani_cluster_id
        WHERE try_cast(c.pg4_gtdb_genome_count AS BIGINT) IS DISTINCT FROM coalesce(a.n, 0)"""),
    ('FAIL', 'pG4: invalid global/core cluster sizes',
     """SELECT count(*) FROM core.pg4_ani_clusters
        WHERE try_cast(pg4_total_genome_count AS BIGINT) IS NULL
           OR try_cast(pg4_gtdb_genome_count AS BIGINT) IS NULL
           OR try_cast(pg4_gtdb_genome_count AS BIGINT) < 0
           OR try_cast(pg4_total_genome_count AS BIGINT) <= 0
           OR try_cast(pg4_total_genome_count AS BIGINT) < try_cast(pg4_gtdb_genome_count AS BIGINT)"""),
    ('FAIL', 'pG4: representative flag vs cluster representative accession',
     """SELECT count(*) FROM core.pg4_genomes p
        JOIN core.pg4_ani_clusters c ON c.pg4_ani_cluster_id = p.pg4_ani_cluster_id
        WHERE is_valid(c.pg4_representative_accession)
          AND to_bool(p.pg4_is_representative) IS DISTINCT FROM (p.pg4_assembly_accession = c.pg4_representative_accession)"""),
    ('FAIL', 'pG4: selected accession is neither the GTDB assembly nor its GenBank alias',
     """SELECT count(*) FROM core.pg4_genomes p JOIN core.gtdb g USING (gtdb_accession)
        WHERE NOT (coalesce(p.pg4_assembly_accession = g.assembly_accession, FALSE)
                OR coalesce(p.pg4_assembly_accession = g.ncbi_genbank_assembly_accession, FALSE))"""),
    ('FAIL', 'pG4: excluded flag vs raw excluded list',
     """SELECT count(*) FROM core.pg4_genomes p
        LEFT JOIN (SELECT DISTINCT assembly_accession FROM raw.pg4_excluded_genomes
                   WHERE assembly_accession IS NOT NULL) r ON r.assembly_accession = p.pg4_assembly_accession
        WHERE to_bool(p.pg4_is_excluded)
              IS DISTINCT FROM (r.assembly_accession IS NOT NULL AND NOT is_valid(p.pg4_ani_cluster_id))"""),
    ('FAIL', 'pG4: important-strain flag vs raw important list',
     """SELECT count(*) FROM core.pg4_genomes p
        LEFT JOIN (SELECT DISTINCT assembly_accession FROM raw.pg4_important_strains
                   WHERE assembly_accession IS NOT NULL) r ON r.assembly_accession = p.pg4_assembly_accession
        WHERE to_bool(p.pg4_is_important_strain) IS DISTINCT FROM (r.assembly_accession IS NOT NULL)"""),
    ('FAIL', 'pG4: representative flag vs raw representatives',
     """SELECT count(*) FROM core.pg4_genomes p
        LEFT JOIN (SELECT DISTINCT ani_cluster_id, assembly_accession FROM raw.pg4_representatives) r
               ON r.ani_cluster_id = p.pg4_ani_cluster_id AND r.assembly_accession = p.pg4_assembly_accession
        WHERE to_bool(p.pg4_is_representative) IS DISTINCT FROM (r.assembly_accession IS NOT NULL)"""),
    ('WARN', 'pG4: consensus assignment differs from raw',
     """SELECT count(*) FROM core.pg4_ani_clusters c
        WHERE EXISTS (SELECT 1 FROM raw.pg4_consensus_tax r WHERE r.ani_pg4_cluster_id = c.pg4_ani_cluster_id)
          AND NOT EXISTS (SELECT 1 FROM raw.pg4_consensus_tax r
                          WHERE r.ani_pg4_cluster_id = c.pg4_ani_cluster_id
                            AND nullif(trim(CAST(r.short_assignment AS VARCHAR)), '')
                                IS NOT DISTINCT FROM nullif(trim(CAST(c.pg4_short_assignment AS VARCHAR)), '')
                            AND nullif(trim(CAST(r.long_assignment AS VARCHAR)), '')
                                IS NOT DISTINCT FROM nullif(trim(CAST(c.pg4_long_assignment AS VARCHAR)), ''))"""),
]


class SchemaError(Exception):
    pass


# --------------------------------------------------------------------------- #
# Database helpers                                                            #
# --------------------------------------------------------------------------- #
class Db:
    """Thin wrapper that logs every query and keeps the last/failed SQL on disk."""

    def __init__(self, con, out):
        self.con, self.out, self.n, self.phase = con, out, 0, ''

    def execute(self, sql):
        self.n += 1
        log.info('Q%03d | %s | %s', self.n, self.phase, ' '.join(sql.split())[:180])
        (self.out / 'last_query.sql').write_text(sql + '\n', encoding='utf-8')
        try:
            return self.con.execute(sql)
        except Exception as e:
            log.error('ERROR Q%03d: %s: %s', self.n, type(e).__name__, e)
            (self.out / 'failed_query.sql').write_text(sql + '\n', encoding='utf-8')
            raise

    def scalar(self, sql):
        return self.execute(sql).fetchone()[0]

    def rows(self, sql):
        return self.execute(sql).fetchall()


def setup_macros(db):
    """Define the SQL helpers used throughout (temp macros work on a read-only database)."""
    missing = ', '.join(f"'{m}'" for m in MISSING)
    db.execute(f"""CREATE OR REPLACE TEMP MACRO is_valid(x) AS
        (x IS NOT NULL AND lower(trim(CAST(x AS VARCHAR))) NOT IN ({missing}))""")
    db.execute("""CREATE OR REPLACE TEMP MACRO to_bool(x) AS
        CASE WHEN lower(trim(CAST(x AS VARCHAR))) IN ('true', 't', '1', 'yes', 'y') THEN TRUE
             WHEN lower(trim(CAST(x AS VARCHAR))) IN ('false', 'f', '0', 'no', 'n') THEN FALSE END""")
    db.execute(f"""CREATE OR REPLACE TEMP MACRO canon(x) AS
        CASE WHEN x IS NOT NULL AND lower(trim(CAST(x AS VARCHAR))) NOT IN ({missing})
             THEN trim(CAST(x AS VARCHAR)) END""")


def load_catalog(db):
    """{'schema.table': {column: type}} for the raw and core schemas."""
    catalog = {}
    for s, t, c, typ in db.rows("""SELECT table_schema, table_name, column_name, data_type
            FROM information_schema.columns WHERE table_schema IN ('raw', 'core')
            ORDER BY table_schema, table_name, ordinal_position"""):
        catalog.setdefault(f'{s}.{t}', {})[c] = typ
    return catalog


def verify_schema(catalog):
    problems = []
    for table, wanted in SCHEMA.items():
        if table not in catalog:
            problems.append(f'{table}: table not found')
            continue
        have = {c.lower() for c in catalog[table]}
        absent = [c for c in wanted.split() if c not in have]
        if absent:
            problems.append(f'{table}: missing columns {", ".join(absent)}')
    if problems:
        raise SchemaError('Schema contract not satisfied:\n  ' + '\n  '.join(problems))


def pct(n, d):
    return round(100 * n / d, 4) if d else None


# --------------------------------------------------------------------------- #
# Validation phases                                                           #
# --------------------------------------------------------------------------- #
class Validator:
    def __init__(self, db, partial_path, strip_prefix, column_batch, ani_chunks):
        self.db, self.partial = db, partial_path
        self.strip_prefix, self.column_batch, self.ani_chunks = strip_prefix, column_batch, ani_chunks
        self.catalog = {}
        self.checks, self.inventory, self.coverage = [], [], []
        self.completeness, self.distributions, self.quality = [], [], []

    # -- recording ---------------------------------------------------------- #
    def check(self, status, name, n=None, detail=''):
        row = (status, name, n, detail)
        self.checks.append(row)
        with self.partial.open('a', encoding='utf-8', newline='') as f:
            csv.writer(f, delimiter='\t').writerow(row)

    def run_sql_checks(self, checks):
        for severity, label, sql in checks:
            n = self.db.scalar(sql)
            self.check(severity if n else 'PASS', label, n)

    def acc(self, column):
        """GTDB accession key; optionally without the RS_/GB_ prefix (versions are kept)."""
        x = f'CAST({column} AS VARCHAR)'
        return f"regexp_replace({x}, '^(RS_|GB_)', '')" if self.strip_prefix else x

    # -- reusable checks ---------------------------------------------------- #
    def check_unique_key(self, table, column):
        n, filled, distinct = self.db.execute(f"""SELECT count(*),
                count(*) FILTER (WHERE is_valid({column})),
                count(DISTINCT {column}) FILTER (WHERE is_valid({column})) FROM {table}""").fetchone()
        detail = f'Rows: {n:,}; distinct nonmissing: {distinct:,}'
        self.check('FAIL' if n == 0 else 'PASS', f'{table}: nonempty', 1 if n == 0 else 0)
        for name, bad in (('missing key', n - filled), ('duplicate key rows', filled - distinct)):
            self.check('FAIL' if bad else 'PASS', f'{table}.{column}: {name}', bad, detail)

    def overlap(self, label, left, lkey, right, rkey, left_must_match=False, right_must_match=False,
                coverage=True):
        """Compare nonmissing key sets of two tables in a single query.

        lkey / rkey are SQL expressions. Both sides are reduced to distinct keys
        first, so the join is small even when one side has many rows per key.
        """
        db = self.db
        eligible, matched, left_only, right_only, right_keys = db.execute(f"""
            WITH l AS (SELECT CAST({lkey} AS VARCHAR) AS k, count(*) AS n FROM {left}
                       WHERE is_valid({lkey}) GROUP BY 1),
                 r AS (SELECT DISTINCT CAST({rkey} AS VARCHAR) AS k FROM {right}
                       WHERE is_valid({rkey}))
            SELECT coalesce(sum(l.n), 0)::BIGINT,
                   coalesce(sum(l.n) FILTER (WHERE r.k IS NOT NULL), 0)::BIGINT,
                   count(*) FILTER (WHERE r.k IS NULL),
                   count(*) FILTER (WHERE l.k IS NULL),
                   count(r.k)
            FROM l FULL JOIN r ON l.k = r.k""").fetchone()
        total = db.scalar(f'SELECT count(*) FROM {left}')
        if coverage:
            self.coverage.append((label, left, lkey, right, rkey, total, eligible, matched,
                                  total - matched, pct(matched, total), pct(matched, eligible), right_only))
        unmatched = total - matched if left_must_match else eligible - matched
        status = 'FAIL' if left_must_match and unmatched else 'INFO' if unmatched else 'PASS'
        self.check(status, f'{label}: left rows without match', unmatched,
                   f'Eligible {eligible:,}/{total:,}; distinct unmatched nonmissing keys: {left_only:,}')
        status = 'FAIL' if right_must_match and right_only else 'INFO' if right_only else 'PASS'
        self.check(status, f'{label}: right-only distinct keys', right_only,
                   f'Right distinct nonmissing keys: {right_keys:,}')

    # -- phases ------------------------------------------------------------- #
    def phase_inventory(self):
        """Row counts for every table; per-column completeness for core tables."""
        for table, cols in self.catalog.items():
            n = self.db.scalar(f'SELECT count(*) FROM {table}')
            self.inventory.append((table, n, len(cols)))
            if not table.startswith('core.'):
                continue
            items = list(cols.items())
            # A few columns per scan: wide string scans must not share one plan.
            for i in range(0, len(items), self.column_batch):
                batch = items[i:i + self.column_batch]
                exprs = []
                for c, typ in batch:
                    is_text = typ.upper().startswith(('VARCHAR', 'CHAR', 'STRING'))
                    cond = f'is_valid("{c}")' if is_text else f'"{c}" IS NOT NULL'
                    exprs.append(f'count(*) FILTER (WHERE {cond})')
                counts = self.db.execute(f'SELECT {", ".join(exprs)} FROM {table}').fetchone()
                for (c, typ), filled in zip(batch, counts):
                    self.completeness.append((table, c, typ, n, filled, n - filled, pct(filled, n)))

    def phase_gtdb_keys(self):
        """Primary keys, GTDB raw/core agreement, pG4 genome coverage."""
        for table, column in PRIMARY_KEYS:
            self.check_unique_key(table, column)
        self.overlap('GTDB raw/core', 'core.gtdb', self.acc('gtdb_accession'), 'raw.gtdb', self.acc('accession'),
                     left_must_match=True, right_must_match=True)
        self.overlap('pG4 genome coverage', 'core.gtdb', 'gtdb_accession', 'core.pg4_genomes', 'gtdb_accession',
                     right_must_match=True)
        if self.strip_prefix:
            for table, column in (('core.gtdb', 'gtdb_accession'), ('raw.gtdb', 'accession')):
                n = self.db.scalar(f"""SELECT count(DISTINCT {column}) - count(DISTINCT {self.acc(column)})
                                       FROM {table} WHERE is_valid({column})""")
                self.check('FAIL' if n else 'PASS', f'{table}: accession prefix-stripping collisions', n)

    def phase_gtdb_raw_fields(self):
        """Fields copied from raw.gtdb to core.gtdb should be unchanged (cleaning is reported as WARN)."""
        join = f"core.gtdb g JOIN raw.gtdb r ON {self.acc('g.gtdb_accession')} = {self.acc('r.accession')}"
        for core_col, raw_col, kind in GTDB_RAW_FIELDS:
            g, r = f'g.{core_col}', f'r.{raw_col}'
            if kind == 'number':
                a, b = f'try_cast({g} AS DOUBLE)', f'try_cast({r} AS DOUBLE)'
                differs = f'(({a} IS NULL) <> ({b} IS NULL) OR abs({a} - {b}) > 1e-6 * greatest(1, abs({b})))'
            else:
                differs = f'canon({g}) IS DISTINCT FROM canon({r})'
            n = self.db.scalar(f'SELECT count(*) FROM {join} WHERE {differs}')
            self.check('WARN' if n else 'PASS', f'GTDB raw/core: changed {core_col}', n,
                       'Differences can reflect intentional cleaning; inspect before treating as loss.')

    def phase_pg4_clusters(self):
        """ANI cluster membership as seen from core tables."""
        db = self.db
        n, eligible, linked = db.execute("""
            WITH c AS (SELECT DISTINCT pg4_ani_cluster_id AS id FROM core.pg4_ani_clusters)
            SELECT count(*), count(*) FILTER (WHERE is_valid(p.pg4_ani_cluster_id)),
                   count(*) FILTER (WHERE is_valid(p.pg4_ani_cluster_id) AND c.id IS NOT NULL)
            FROM core.pg4_genomes p LEFT JOIN c ON c.id = p.pg4_ani_cluster_id""").fetchone()
        unused = db.scalar("""SELECT count(*) FROM core.pg4_ani_clusters c
            WHERE is_valid(c.pg4_ani_cluster_id)
              AND NOT EXISTS (SELECT 1 FROM core.pg4_genomes p WHERE p.pg4_ani_cluster_id = c.pg4_ani_cluster_id)""")
        self.check('FAIL' if eligible - linked else 'PASS', 'pG4 ANI: populated cluster IDs without parent cluster',
                   eligible - linked)
        # Excluded genomes may legitimately have no cluster, so only "none at all" is a warning.
        self.check('WARN' if not linked else 'INFO' if n - linked else 'PASS',
                   'pG4 ANI: genomes without a valid cluster', n - linked,
                   f'{linked:,}/{n:,} pG4 genomes have a valid cluster')
        self.check('INFO' if unused else 'PASS', 'pG4 ANI: clusters without a core genome', unused)
        self.coverage.append(('pG4 ANI membership', 'core.pg4_genomes', 'pg4_ani_cluster_id',
                              'core.pg4_ani_clusters', 'pg4_ani_cluster_id', n, eligible, linked,
                              n - linked, pct(linked, n), pct(linked, eligible), unused))
        for bucket, clusters in db.rows("""
            WITH sizes AS (SELECT pg4_ani_cluster_id AS id, count(*) AS n FROM core.pg4_genomes
                           WHERE is_valid(pg4_ani_cluster_id) GROUP BY 1)
            SELECT CASE WHEN n = 1 THEN '1' WHEN n <= 10 THEN '2–10' WHEN n <= 100 THEN '11–100'
                        WHEN n <= 1000 THEN '101–1000' ELSE '>1000' END, count(*)
            FROM sizes GROUP BY 1 ORDER BY min(n)"""):
            self.distributions.append(('pG4 ANI core members per cluster', bucket, clusters))

    def phase_pg4_consistency(self):
        self.run_sql_checks(PG4_CHECKS)

    def phase_raw_ani(self):
        """Core ANI membership vs raw.pg4_ani (semicolon-separated member lists).

        The raw lists are exploded one hash bucket of cluster IDs at a time, so the
        temporary member table never holds more than 1/ani_chunks of all members.
        """
        db, buckets = self.db, self.ani_chunks
        duplicates, missing_ids = db.execute("""SELECT
            count(*) FILTER (WHERE is_valid(ani_cluster_id))
              - count(DISTINCT ani_cluster_id) FILTER (WHERE is_valid(ani_cluster_id)),
            count(*) FILTER (WHERE NOT is_valid(ani_cluster_id)) FROM raw.pg4_ani""").fetchone()
        self.check('FAIL' if duplicates else 'PASS', 'pG4 raw ANI: duplicate cluster ID rows', duplicates)
        self.check('FAIL' if missing_ids else 'PASS', 'pG4 raw ANI: missing cluster ID rows', missing_ids)
        if duplicates:
            reason = 'Raw cluster IDs are duplicated; membership cannot be validated per cluster.'
            self.check('SKIP', 'pG4: core ANI members absent from raw cluster', None, reason)
            self.check('SKIP', 'pG4: stored global cluster counts vs raw membership', None, reason)
            return
        missing_members = wrong_sizes = 0
        for i in range(buckets):
            db.execute(f"""CREATE OR REPLACE TEMP TABLE ani_members AS
                SELECT DISTINCT cluster_id, accession FROM (
                    SELECT cluster_id, trim(member, {WHITESPACE}) AS accession FROM (
                        SELECT CAST(ani_cluster_id AS VARCHAR) AS cluster_id,
                               unnest(string_split(assembly_accessions, ';')) AS member
                        FROM raw.pg4_ani
                        WHERE is_valid(ani_cluster_id)
                          AND hash(CAST(ani_cluster_id AS VARCHAR)) % {buckets} = {i}))
                WHERE is_valid(accession)""")
            missing_members += db.scalar(f"""SELECT count(*) FROM core.pg4_genomes p
                WHERE is_valid(p.pg4_ani_cluster_id)
                  AND hash(CAST(p.pg4_ani_cluster_id AS VARCHAR)) % {buckets} = {i}
                  AND NOT EXISTS (SELECT 1 FROM ani_members m
                                  WHERE m.cluster_id = CAST(p.pg4_ani_cluster_id AS VARCHAR)
                                    AND m.accession = p.pg4_assembly_accession)""")
            wrong_sizes += db.scalar(f"""
                WITH actual AS (SELECT cluster_id, count(*) AS n FROM ani_members GROUP BY 1)
                SELECT count(*) FROM core.pg4_ani_clusters c
                LEFT JOIN actual a ON a.cluster_id = CAST(c.pg4_ani_cluster_id AS VARCHAR)
                WHERE hash(CAST(c.pg4_ani_cluster_id AS VARCHAR)) % {buckets} = {i}
                  AND try_cast(c.pg4_total_genome_count AS BIGINT) IS DISTINCT FROM coalesce(a.n, 0)""")
        db.execute('DROP TABLE ani_members')
        self.check('FAIL' if missing_members else 'PASS', 'pG4: core ANI members absent from raw cluster',
                   missing_members)
        self.check('FAIL' if wrong_sizes else 'PASS', 'pG4: stored global cluster counts vs raw membership',
                   wrong_sizes)

    def phase_gtdb_overlap(self):
        """One pass: which sources does each GTDB genome appear in?"""
        rows = self.db.rows("""
            SELECT coalesce(is_valid(biosample) AND biosample IN (SELECT biosample FROM core.ncbi_biosample), FALSE),
                   coalesce(is_valid(biosample) AND biosample IN (SELECT biosample FROM core.ncbi_sra), FALSE),
                   coalesce(gtdb_accession IN (SELECT gtdb_accession FROM core.pg4_genomes), FALSE),
                   coalesce(gtdb_accession IN (SELECT gtdb_accession FROM core.pg4_genomes
                                               WHERE is_valid(pg4_ani_cluster_id)), FALSE),
                   count(*)
            FROM core.gtdb GROUP BY ALL ORDER BY count(*) DESC""")
        total = sum(r[4] for r in rows)
        with_ani = sum(r[4] for r in rows if r[3])
        with_pg4 = sum(r[4] for r in rows if r[2])
        self.coverage.append(('GTDB genomes with pG4 ANI', 'core.gtdb', 'gtdb_accession', 'core.pg4_genomes',
                              'gtdb_accession', total, total, with_ani, total - with_ani,
                              pct(with_ani, total), pct(with_ani, total), None))
        for biosample, sra, in_pg4, in_ani, n in rows:
            self.distributions.append(('GTDB source overlap',
                                       f'BioSample={int(biosample)}; SRA={int(sra)}; pG4={int(in_pg4)}; ANI={int(in_ani)}', n))
        for status, n in (('ANI member', with_ani), ('matched, no ANI', with_pg4 - with_ani),
                          ('unmatched', total - with_pg4)):
            self.distributions.append(('GTDB pG4 status', status, n))

    def phase_ncbi_keys(self):
        """GTDB -> NCBI/raw coverage and key consistency between NCBI tables."""
        for label, gtdb_col, table, column in GTDB_COVERAGE:
            self.overlap(label, 'core.gtdb', gtdb_col, table, column)
        for label, left, lcol, right, rcol, left_strict, right_strict in KEY_CONSISTENCY:
            self.overlap(label, left, lcol, right, rcol, left_strict, right_strict, coverage=False)

    def phase_sra_aggregates(self):
        """core.ncbi_metadata SRA summary columns vs core.ncbi_sra, in one scan."""
        db = self.db
        db.execute("""CREATE OR REPLACE TEMP TABLE sra_agg AS
            SELECT biosample, count(*) AS n, sum(try_cast(spots AS HUGEINT)) AS spots,
                   sum(try_cast(bases AS HUGEINT)) AS bases, sum(try_cast(size_mb AS DOUBLE)) AS mb
            FROM core.ncbi_sra WHERE is_valid(biosample) GROUP BY biosample""")
        runs = 'coalesce(a.n, 0)'
        rules = [
            ('sra_run_count', 'FAIL', f'try_cast(m.sra_run_count AS BIGINT) IS DISTINCT FROM {runs} '
                                      f'AND NOT (m.sra_run_count IS NULL AND {runs} = 0)'),
            ('has_sra', 'FAIL', f'to_bool(m.has_sra) IS DISTINCT FROM ({runs} > 0)'),
            ('has_biosample', 'FAIL', 'to_bool(m.has_biosample) IS DISTINCT FROM TRUE'),
            ('sra_total_spots', 'WARN', 'coalesce(try_cast(m.sra_total_spots AS HUGEINT), 0) <> coalesce(a.spots, 0)'),
            ('sra_total_bases', 'WARN', 'coalesce(try_cast(m.sra_total_bases AS HUGEINT), 0) <> coalesce(a.bases, 0)'),
            ('sra_total_size_mb', 'WARN',
             'abs(coalesce(try_cast(m.sra_total_size_mb AS DOUBLE), 0) - coalesce(a.mb, 0)) '
             '> greatest(0.01, abs(coalesce(a.mb, 0)) * 0.000001)'),
        ]
        counts = db.execute(f"""SELECT {', '.join(f'count(*) FILTER (WHERE {p})' for _, _, p in rules)}
            FROM core.ncbi_metadata m LEFT JOIN sra_agg a ON a.biosample = m.biosample""").fetchone()
        for (name, severity, _), n in zip(rules, counts):
            self.check(severity if n else 'PASS', f'NCBI metadata: inconsistent {name}', n)
        for bucket, n in db.rows(f"""
            SELECT CASE WHEN r = 0 THEN '0' WHEN r = 1 THEN '1' WHEN r <= 5 THEN '2–5'
                        WHEN r <= 20 THEN '6–20' ELSE '>20' END, count(*)
            FROM (SELECT {runs} AS r FROM core.ncbi_metadata m LEFT JOIN sra_agg a ON a.biosample = m.biosample)
            GROUP BY 1 ORDER BY min(r)"""):
            self.distributions.append(('NCBI runs per metadata BioSample', bucket, n))
        db.execute('DROP TABLE sra_agg')

    def phase_descriptive(self):
        db = self.db
        for metric, table, column in VALUE_COUNTS:
            for value, n in db.rows(f"""SELECT CASE WHEN is_valid({column}) THEN CAST({column} AS VARCHAR)
                                               ELSE '[missing]' END AS v, count(*) AS n
                                        FROM {table} GROUP BY 1 ORDER BY n DESC, v"""):
                self.distributions.append((metric, value, n))
        # Named taxa per rank. Works whether or not the column carries the "g__" / "s__" prefix.
        for rank, column in (('g', 'gtdb_genus'), ('s', 'gtdb_species')):
            rows = db.rows(f"""SELECT coalesce(CASE WHEN is_valid({column})
                        THEN nullif(regexp_replace(trim(CAST({column} AS VARCHAR)), '^[a-z]__', ''), '') END,
                        '[missing]') AS v, count(*) AS n FROM core.gtdb GROUP BY 1 ORDER BY n DESC, v""")
            self.distributions.append((f'GTDB {rank} richness', 'distinct named taxa',
                                       sum(v != '[missing]' for v, _ in rows)))
            self.distributions.extend((f'GTDB {rank} genome counts', v, n) for v, n in rows)
        for column, out_of_range in QUALITY:
            n, low, quartiles, mean, high, nonfinite, nonnumeric, outside = db.execute(f"""
                WITH vals AS (SELECT try_cast({column} AS DOUBLE) AS v, {column} AS raw FROM core.gtdb)
                SELECT count(v) FILTER (WHERE isfinite(v)), min(v) FILTER (WHERE isfinite(v)),
                       quantile_cont(v, [0.25, 0.5, 0.75]) FILTER (WHERE isfinite(v)),
                       avg(v) FILTER (WHERE isfinite(v)), max(v) FILTER (WHERE isfinite(v)),
                       count(*) FILTER (WHERE v IS NOT NULL AND NOT isfinite(v)),
                       count(*) FILTER (WHERE is_valid(raw) AND (v IS NULL OR NOT isfinite(v))),
                       count(*) FILTER (WHERE {out_of_range})
                FROM vals""").fetchone()
            q25, median, q75 = quartiles or (None, None, None)
            self.quality.append((column, n, low, q25, median, mean, q75, high, nonfinite))
            self.check('WARN' if nonnumeric else 'PASS', f'Genome quality: nonnumeric or nonfinite {column}', nonnumeric)
            self.check('WARN' if outside else 'PASS', f'Genome quality: {column} out of range ({out_of_range.replace("v", column)})', outside)

    PHASES = (
        ('inventory and completeness', phase_inventory),
        ('GTDB and pG4 keys', phase_gtdb_keys),
        ('GTDB raw/core field comparisons', phase_gtdb_raw_fields),
        ('pG4 cluster membership', phase_pg4_clusters),
        ('pG4 flags and cluster counts', phase_pg4_consistency),
        ('pG4 raw ANI membership', phase_raw_ani),
        ('GTDB source overlap', phase_gtdb_overlap),
        ('NCBI keys and source coverage', phase_ncbi_keys),
        ('NCBI SRA aggregates', phase_sra_aggregates),
        ('descriptive statistics', phase_descriptive),
    )

    def run(self):
        self.catalog = load_catalog(self.db)
        verify_schema(self.catalog)
        for name, phase in self.PHASES:
            self.db.phase = name
            log.info('=== %s ===', name)
            phase(self)
        self.db.phase = 'writing reports'


# --------------------------------------------------------------------------- #
# Reports                                                                     #
# --------------------------------------------------------------------------- #
CSS = """body{font:15px system-ui,sans-serif;max-width:1250px;margin:32px auto;padding:0 20px;color:#193047;background:#f7f9fb}
h1{font-size:30px}h2{margin-top:32px}table{border-collapse:collapse;width:100%;background:white}
th,td{text-align:left;padding:9px 12px;border-bottom:1px solid #e4e9ee;white-space:nowrap}th{background:#e8eef4}
.scroll{overflow:auto;max-height:620px}.cards{display:flex;gap:12px;flex-wrap:wrap}
.card{padding:16px 24px;background:white;border:1px solid #dce5eb;border-radius:8px}
.pass{color:#17643e}.warn{color:#946000}.fail{color:#a62323}small{color:#536779}a{color:#145487}
.bar{height:12px;background:#dce5eb;border-radius:4px;overflow:hidden}.bar div{height:12px;background:#267d78}"""

REPORT_HEADERS = {
    'checks': ('status', 'check', 'count', 'detail'),
    'table_inventory': ('table', 'rows', 'columns'),
    'source_coverage': ('metric', 'left_table', 'left_key', 'right_table', 'right_key', 'total_left_rows',
                        'eligible_left_rows', 'matched_left_rows', 'unmatched_left_rows',
                        'coverage_pct_all', 'coverage_pct_eligible', 'right_only_distinct_keys'),
    'metadata_completeness': ('table', 'column', 'type', 'total', 'filled', 'missing', 'filled_pct'),
    'distributions': ('metric', 'value', 'count'),
    'genome_quality': ('column', 'finite_numeric_n', 'min', 'q25', 'median', 'mean', 'q75', 'max', 'nonfinite_n'),
}
HTML_ORDER = ('source_coverage', 'checks', 'table_inventory', 'genome_quality',
              'metadata_completeness', 'distributions')
CONSOLE_METRICS = ('genomes.species_match', 'pg4.excluded', 'pg4.representative', 'pg4.important_strain',
                   'pg4.match_mode', 'GTDB g richness', 'GTDB s richness',
                   'NCBI runs per metadata BioSample', 'GTDB pG4 status')


def write_reports(v, out, db_path):
    data = {
        'checks': v.checks, 'table_inventory': v.inventory, 'source_coverage': v.coverage,
        'metadata_completeness': v.completeness, 'distributions': v.distributions, 'genome_quality': v.quality,
    }
    for name, rows in data.items():
        with (out / f'{name}.tsv').open('w', encoding='utf-8', newline='') as f:
            w = csv.writer(f, delimiter='\t')
            w.writerow(REPORT_HEADERS[name])
            w.writerows(rows)
    totals = Counter(r[0] for r in v.checks)
    print_summary(v, db_path, totals)
    (out / 'report.html').write_text(build_html(v, data, db_path, totals), encoding='utf-8')
    return totals


def print_summary(v, db_path, totals):
    print('\n' + '=' * 78 + '\nGENOP | CORE VALIDATION\n' + '=' * 78)
    print(f'Database: {db_path}')
    print('   '.join(f'{s}: {totals[s]}' for s in ('PASS', 'WARN', 'FAIL', 'INFO', 'SKIP')))
    print('\nCORE TABLES')
    for table, n, cols in v.inventory:
        if table.startswith('core.'):
            print(f'  {table:38} {n:>14,} rows  {cols:>4} columns')
    print('\nSOURCE COVERAGE (left rows; eligible = nonmissing key)')
    for label, _, _, _, _, total, _, matched, _, all_pct, eligible_pct, _ in v.coverage:
        a = f'{all_pct:.2f}%' if all_pct is not None else 'n/a'
        e = f'{eligible_pct:.2f}%' if eligible_pct is not None else 'n/a'
        print(f'  {label:34} {matched:>10,}/{total:<10,}  {a:>8}   eligible: {e}')
    print('\nSELECTED DISTRIBUTIONS')
    for metric, value, n in v.distributions:
        if metric in CONSOLE_METRICS:
            print(f'  {metric:37} {str(value):24} {n:>12,}')
    print('\nWARNINGS AND FAILURES')
    for status, name, n, detail in v.checks:
        if status in ('WARN', 'FAIL', 'SKIP'):
            print(f'  [{status}] {name}: {n if n is not None else "—"} | {detail}')


def cell(x):
    if x is None:
        return '—'
    if isinstance(x, float):
        return f'{x:,.4f}'
    if isinstance(x, int):
        return f'{x:,}'
    return str(x)


def html_table(header, rows):
    head = ''.join(f'<th>{html.escape(h)}</th>' for h in header)
    body = ''.join('<tr>' + ''.join(f'<td>{html.escape(cell(x))}</td>' for x in r) + '</tr>' for r in rows)
    return f'<div class="scroll"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def build_html(v, data, db_path, totals):
    parts = [f'<!doctype html><html lang="en"><meta charset="utf-8"><title>GenOP | Core validation</title>'
             f'<style>{CSS}</style><body><h1>GenOP | Core validation</h1>',
             f'<p>{html.escape(str(db_path))} · {datetime.now(timezone.utc).isoformat(timespec="seconds")}</p>',
             '<div class="cards">' + ''.join(
                 f'<div class="card {s.lower()}"><b>{s}</b><h1>{totals[s]}</h1></div>'
                 for s in ('PASS', 'WARN', 'FAIL', 'INFO', 'SKIP')) + '</div>',
             '<p>GTDB is the reference population. Coverage uses left rows, not joined rows. Missing links may be '
             'expected; warnings require interpretation.</p>',
             '<h2>GTDB source coverage</h2>']
    for label, left, _, _, _, total, _, matched, _, all_pct, _, _ in v.coverage:
        if left == 'core.gtdb' and all_pct is not None:
            parts.append(f'<p><b>{html.escape(label)}</b> — {matched:,}/{total:,} ({all_pct:.2f}%)</p>'
                         f'<div class="bar"><div style="width:{all_pct:.4f}%"></div></div>')
    for name in HTML_ORDER:
        rows = data[name]
        if name == 'distributions':   # high-cardinality metrics stay in the TSV
            seen = Counter()
            subset = []
            for r in rows:
                seen[r[0]] += 1
                if seen[r[0]] <= 20:
                    subset.append(r)
            rows = subset
        elif name == 'checks':
            rows = sorted(rows, key=lambda r: STATUS_ORDER[r[0]])
        parts.append(f'<h2>{name.replace("_", " ").title()}</h2><p><a href="{name}.tsv">Full TSV</a></p>'
                     + html_table(REPORT_HEADERS[name], rows))
    parts.append('</body></html>')
    return '\n'.join(parts)


# --------------------------------------------------------------------------- #
# Command line                                                                #
# --------------------------------------------------------------------------- #
def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--db', default=Path('database/genop.duckdb'), type=Path)
    p.add_argument('--out', type=Path, default=Path('logs/core_validation'))
    p.add_argument('--strip-gtdb-prefix', action='store_true',
                   help='Compare GTDB accessions after removing leading RS_/GB_ on both sides; versions are kept.')
    p.add_argument('--memory', default='2GB', help='DuckDB buffer memory limit (default: 2GB; not a hard RSS limit)')
    p.add_argument('--threads', type=int, default=2, help='DuckDB worker threads (default: 2)')
    p.add_argument('--temp-dir', type=Path, help='Parent directory for DuckDB spill files (default: OUT/.tmp)')
    p.add_argument('--column-batch', type=int, default=4, help='Columns per completeness scan (default: 4)')
    p.add_argument('--ani-chunks', type=int, default=8,
                   help='Hash buckets for the raw ANI membership check; more = less memory (default: 8)')
    p.add_argument('--quiet', action='store_true', help='Suppress per-query progress on the console')
    args = p.parse_args()
    if min(args.threads, args.column_batch, args.ani_chunks) < 1:
        p.error('--threads, --column-batch and --ani-chunks must be positive')
    if not args.db.is_file():
        p.error(f'Database not found: {args.db}')
    return args


def main():
    args = parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    scratch = args.temp_dir or out / '.tmp'
    scratch.mkdir(parents=True, exist_ok=True)

    handlers = [logging.FileHandler(out / 'progress.log', 'w', encoding='utf-8')]
    if not args.quiet:
        handlers.append(logging.StreamHandler(sys.stdout))
    logging.basicConfig(level=logging.INFO, handlers=handlers, force=True,
                        format='[%(asctime)s] %(message)s', datefmt='%H:%M:%S')

    status_file = out / 'run_status.txt'
    status_file.write_text('RUNNING — previous full reports, if present, are not from this run.\n', encoding='utf-8')
    for stale in ('failed_query.sql', 'last_query.sql'):
        (out / stale).unlink(missing_ok=True)
    partial = out / 'checks.partial.tsv'   # full reports from an earlier run stay until this one completes
    partial.write_text('status\tcheck\tcount\tdetail\n', encoding='utf-8')

    with tempfile.TemporaryDirectory(prefix='genop-validation-', dir=scratch.resolve()) as spill:
        log.info('DuckDB memory=%s; threads=%d; spill=%s (read-only database; needs free disk space)',
                 args.memory, args.threads, spill)
        con = duckdb.connect(str(args.db), read_only=True, config={
            'memory_limit': args.memory, 'threads': str(args.threads),
            'temp_directory': spill, 'preserve_insertion_order': 'false'})
        try:
            db = Db(con, out)
            setup_macros(db)
            validator = Validator(db, partial, args.strip_gtdb_prefix, args.column_batch, args.ani_chunks)
            validator.run()
        except BaseException:
            status_file.write_text('ABORTED — see progress.log and failed_query.sql.\n', encoding='utf-8')
            raise
        finally:
            con.close()

    totals = write_reports(validator, out, args.db)
    partial.unlink(missing_ok=True)
    status_file.write_text(f'COMPLETE — {totals["FAIL"]} FAIL, {totals["WARN"]} WARN.\n', encoding='utf-8')
    log.info('Validation completed; full reports written')
    print(f'\nReports: {out.resolve()}\nHTML: {out / "report.html"}')
    return 1 if totals['FAIL'] else 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except SchemaError as e:
        print(f'[ERROR] {e}', file=sys.stderr, flush=True)
        sys.exit(2)
    except duckdb.Error as e:
        print(f'[ERROR] DuckDB validation aborted: {e}', file=sys.stderr, flush=True)
        print('[ERROR] See progress.log, last_query.sql and failed_query.sql in the output directory.',
              file=sys.stderr, flush=True)
        sys.exit(2)
    except MemoryError:
        print('[ERROR] Python memory exhausted; see progress.log for the last query.', file=sys.stderr, flush=True)
        sys.exit(2)
