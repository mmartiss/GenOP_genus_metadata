#!/usr/bin/env python3
"""Read-only GTDB-centred validation of a DuckDB GenOP database."""
import argparse
import csv
import html
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path
from datetime import datetime, timezone

import duckdb


def ident(x):
    return '"' + x.replace('"', '""') + '"'


def table(x):
    return '.'.join(ident(part) for part in x.split('.'))


def key(x, alias=None):
    return (alias + '.' if alias else '') + ident(x)


MISSING = frozenset(('', 'na', 'n/a', 'null', 'none', 'not available', 'not applicable', 'missing', 'not provided', 'unknown'))


def valid(x):
    return f"({x} IS NOT NULL AND lower(trim(CAST({x} AS VARCHAR))) NOT IN ('', 'na', 'n/a', 'null', 'none', 'not available', 'not applicable', 'missing', 'not provided', 'unknown'))"


def pct(n, d):
    return round(100*n/d, 4) if d else None


def overrides(items):
    result = {}
    for item in items:
        k, sep, v = item.partition('=')
        if not sep or not k or not v:
            raise ValueError(f'Expected NAME=VALUE: {item}')
        result[k] = v
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--db', default=Path('database/genop.duckdb'), type=Path)
    p.add_argument('--out', type=Path, default=Path('logs/core_validation'))
    p.add_argument('--strip-gtdb-prefix', action='store_true', help='Compare GTDB accession sets after removing only leading RS_/GB_ prefixes on both sides; keep versions.')
    p.add_argument('--memory', default='2GB', help='DuckDB buffer memory limit (default: 2GB; not a hard process RSS limit)')
    p.add_argument('--threads', type=int, default=2, help='DuckDB worker threads (default: 2)')
    p.add_argument('--temp-dir', type=Path, help='Parent directory for temporary DuckDB spill files (default: OUT/.tmp)')
    p.add_argument('--column-batch', type=int, default=4, help='Columns per completeness scan (default: 4)')
    p.add_argument('--quiet', action='store_true', help='Suppress per-query progress')
    args = p.parse_args()
    if args.threads < 1 or args.column_batch < 1:
        p.error('--threads and --column-batch must be positive')
    if not args.db.is_file():
        p.error(f'Database not found: {args.db}')
    to, co = {}, {}  # Fixed table and column contract for this schema.
    args.out.mkdir(parents=True, exist_ok=True)
    scratch = args.temp_dir or args.out / '.tmp'
    scratch.mkdir(parents=True, exist_ok=True)
    spill = tempfile.TemporaryDirectory(prefix='genop-validation-', dir=scratch.resolve())
    connection = duckdb.connect(str(args.db), read_only=True, config={
        'memory_limit': args.memory, 'threads': str(args.threads),
        'temp_directory': spill.name, 'preserve_insertion_order': 'false',
    })
    print(f'[INFO] DuckDB memory={args.memory}; threads={args.threads}; spill={spill.name}', flush=True)
    print('[INFO] Database is read-only. Spill directory needs sufficient free disk space.', flush=True)
    progress_file = args.out / 'progress.log'
    progress_file.write_text('', encoding='utf-8')
    status_file = args.out / 'run_status.txt'
    status_file.write_text('RUNNING — previous full reports, if present, are not from this run.\n', encoding='utf-8')
    (args.out / 'failed_query.sql').unlink(missing_ok=True)
    phase = 'schema'
    query_number = 0

    def progress(msg):
        line = f'[{time.strftime("%H:%M:%S")}] {msg}'
        with progress_file.open('a', encoding='utf-8') as f:
            f.write(line + '\n')
        if not args.quiet:
            print(line, flush=True)

    class LoggedConnection:
        def execute(self, sql):
            nonlocal query_number
            query_number += 1
            short = ' '.join(sql.split())[:180]
            (args.out / 'last_query.sql').write_text(sql + '\n', encoding='utf-8')
            progress(f'Q{query_number:03d} | {phase} | {short}')
            try:
                return connection.execute(sql)
            except Exception as e:
                progress(f'ERROR Q{query_number:03d}: {type(e).__name__}: {e}')
                status_file.write_text('ABORTED — see progress.log and failed_query.sql.\n', encoding='utf-8')
                with (args.out / 'failed_query.sql').open('w', encoding='utf-8') as f:
                    f.write(sql + '\n')
                raise
        def close(self):
            connection.close()
            spill.cleanup()

    con = LoggedConnection()
    # Preserve previous full reports until this run has completed.
    partial = args.out / 'checks.partial.tsv'
    with partial.open('w', encoding='utf-8', newline='') as f:
        csv.writer(f, delimiter='\t').writerow(('status','check','count','detail'))
    catalog = {}
    for s, t, c, typ in con.execute("""SELECT table_schema, table_name, column_name, data_type
        FROM information_schema.columns WHERE table_schema IN ('raw','core')
        ORDER BY table_schema, table_name, ordinal_position""").fetchall():
        catalog.setdefault(f'{s}.{t}', {})[c] = typ
    checks, inventory, coverage, completeness, distributions, quality, mapping = [], [], [], [], [], [], []

    def check(status, name, n=None, detail=''):
        row = (status, name, n, detail)
        checks.append(row)
        with partial.open('a', encoding='utf-8', newline='') as f:
            csv.writer(f, delimiter='\t').writerow(row)

    def scalar(sql):
        return con.execute(sql).fetchone()[0]

    def count(t):
        return scalar(f'SELECT count(*) FROM {table(t)}')

    # Explicit GenOP schema contract; no guessing among alternative tables.
    roles = {
        'genomes': ('core.gtdb',),
        'gtdb': ('raw.gtdb',),
        'pg4': ('core.pg4_genomes',),
        'clusters': ('core.pg4_ani_clusters',),
        'biosample': ('core.ncbi_biosample',),
        'metadata': ('core.ncbi_metadata',),
        'sra': ('core.ncbi_sra',),
        'raw_biosample': ('raw.biosample',),
        'raw_bioproject': ('raw.bioproject',),
        'raw_sra': ('raw.sra',),
        'raw_ani': ('raw.pg4_ani',),
        'raw_representatives': ('raw.pg4_representatives',),
        'raw_excluded': ('raw.pg4_excluded_genomes',),
        'raw_important': ('raw.pg4_important_strains',),
        'raw_consensus': ('raw.pg4_consensus_tax',),
    }
    if set(to) - set(roles):
        p.error(f'Unknown table roles: {set(to)-set(roles)}')
    resolved = {}
    for role, options in roles.items():
        matches = [to[role]] if role in to else [t for t in options if t in catalog]
        if len(matches) == 1 and matches[0] in catalog:
            resolved[role] = matches[0]
            mapping.append((role, matches[0], '', '', 'schema contract'))
        else:
            check('FAIL',
                  f'Table mapping: {role}', None, f'Not resolved; candidates: {matches or options}. Check the GenOP schema.')

    resolved_cols = {}

    def col(role, field, candidates, required=False):
        t = resolved.get(role)
        if not t:
            return None
        name = f'{role}.{field}'
        if name in resolved_cols:
            return resolved_cols[name]
        actual = {c.lower(): c for c in catalog[t]}
        c = co.get(name)
        if c is not None:
            c = actual.get(c.lower())
        else:
            c = next((actual[x.lower()] for x in candidates if x.lower() in actual), None)
        if c is None:
            check('FAIL' if required or name in co else 'SKIP', f'Column mapping: {name}', None,
                  f'{t}; expected {candidates}. Check the GenOP schema.')
        else:
            mapping.append((role, t, field, c, 'schema contract'))
        resolved_cols[name] = c
        return c

    def grain(role, c):
        if not c:
            return
        t = resolved[role]; x = key(c)
        n, filled, distinct = con.execute(f'SELECT count(*), count(*) FILTER (WHERE {valid(x)}), count(DISTINCT {x}) FILTER (WHERE {valid(x)}) FROM {table(t)}').fetchone()
        for name, bad in [('missing key', n-filled), ('duplicate key rows', filled-distinct)]:
            check('FAIL' if bad else 'PASS', f'{t}.{c}: {name}', bad, f'Rows: {n:,}; distinct nonmissing: {distinct:,}')
        check('FAIL' if n == 0 else 'PASS', f'{t}: nonempty', n)

    def compare(left, lc, right, rc, label, strict_left=False, strict_right=False, normalize=False, add_coverage=True):
        if not lc or not rc or left not in resolved or right not in resolved:
            return
        lt, rt = resolved[left], resolved[right]
        a, b = key(lc), key(rc)
        def norm(x):
            x = f'CAST({x} AS VARCHAR)'
            return f"regexp_replace({x}, '^(RS_|GB_)', '')" if normalize else x
        # Execute independent narrow joins: avoid multiple hash tables in a single plan.
        l = f'(SELECT {norm(a)} AS k FROM {table(lt)} WHERE {valid(a)})'
        r = f'(SELECT {norm(b)} AS k FROM {table(rt)} WHERE {valid(b)})'
        total = count(lt)
        eligible = scalar(f'SELECT count(*) FROM {l} l')
        matched = scalar(f'SELECT count(*) FROM {l} l SEMI JOIN {r} r USING(k)')
        extra = scalar(f'SELECT count(DISTINCT r.k) FROM {r} r ANTI JOIN {l} l USING(k)')
        missing_keys = scalar(f'SELECT count(DISTINCT l.k) FROM {l} l ANTI JOIN {r} r USING(k)')
        right_keys = scalar(f'SELECT count(DISTINCT k) FROM {r} r')
        if add_coverage:
            coverage.append((label, lt, lc, rt, rc, total, eligible, matched, total-matched, pct(matched,total), pct(matched,eligible), extra))
        missing = total-matched if strict_left else eligible-matched
        check('FAIL' if strict_left and missing else 'INFO' if missing else 'PASS', f'{label}: left rows without match', missing, f'Eligible {eligible:,}/{total:,}; distinct unmatched nonmissing keys: {missing_keys:,}')
        check('FAIL' if strict_right and extra else 'INFO' if extra else 'PASS', f'{label}: right-only distinct keys', extra, f'Right distinct nonmissing keys: {right_keys:,}' + ('; allowed outside core subset' if strict_left and not strict_right else ''))
        if normalize:
            for t, c in ((lt, lc),(rt,rc)):
                x = key(c)
                collisions = scalar(f'SELECT count(DISTINCT {x}) - count(DISTINCT {norm(x)}) FROM {table(t)} WHERE {valid(x)}')
                check('FAIL' if collisions else 'PASS', f'{t}: accession normalization collisions', collisions)

    phase = 'inventory and completeness'
    for t, cols in sorted(catalog.items()):
        n = count(t)
        inventory.append((t, n, len(cols)))
        if not t.startswith('core.'):
            continue
        # Scan a few fields at a time; large string columns must not share a wide scan.
        items = list(cols.items())
        for start in range(0, len(items), args.column_batch):
            batch = items[start:start+args.column_batch]
            expr = []
            for c, typ in batch:
                x = key(c)
                pred = valid(x) if typ.upper().startswith(('VARCHAR','CHAR','STRING')) else f'{x} IS NOT NULL'
                expr.append(f'count(*) FILTER (WHERE {pred})')
            values = con.execute(f'SELECT {", ".join(expr)} FROM {table(t)}').fetchone()
            for (c, typ), filled in zip(batch, values):
                completeness.append((t, c, typ, n, filled, n-filled, pct(filled,n)))

    phase = 'GTDB and pG4 core keys'
    acc = col('genomes','accession',('gtdb_accession',),True)
    rawacc = col('gtdb','accession',('accession',),True)
    pgacc = col('pg4','gtdb_accession',('gtdb_accession','accession','genome_accession'),True)
    cid = col('clusters','ani_cluster_id',('pg4_ani_cluster_id',),True)
    pgcid = col('pg4','ani_cluster_id',('pg4_ani_cluster_id',),True)
    for role,c in [('genomes',acc),('gtdb',rawacc),('pg4',pgacc),('clusters',cid)]:
        grain(role,c)
    compare('genomes',acc,'gtdb',rawacc,'GTDB raw/core',True,True,args.strip_gtdb_prefix)
    compare('genomes',acc,'pg4',pgacc,'pG4 genome coverage',False,True)
    # Excluded pG4 genomes may legitimately have no ANI cluster ID; only check populated links.
    if pgcid and cid and 'pg4' in resolved and 'clusters' in resolved:
        pt, ct = resolved['pg4'], resolved['clusters']; a, b = key(pgcid), key(cid)
        eligible = scalar(f'SELECT count(*) FROM {table(pt)} p WHERE {valid("p."+a)}')
        linked = scalar(f'SELECT count(*) FROM {table(pt)} p SEMI JOIN {table(ct)} c ON p.{a}=c.{b} WHERE {valid("p."+a)}')
        distinct = scalar(f'SELECT count(DISTINCT p.{a}) FROM {table(pt)} p WHERE {valid("p."+a)}')
        n = count(pt)
        check('FAIL' if eligible-linked else 'PASS','pG4 ANI: populated cluster IDs without parent',eligible-linked)
        check('PASS' if linked else 'WARN','pG4 ANI: genomes with valid cluster',linked,f'{linked:,}/{n:,} pG4 genomes; {distinct:,} distinct populated cluster IDs')
        unused = scalar(f'''SELECT count(*) FROM {table(ct)} c ANTI JOIN (SELECT {a} FROM {table(pt)} WHERE {valid(a)}) p ON p.{a}=c.{b} WHERE {valid('c.'+b)}''')
        check('INFO' if unused else 'PASS','pG4 ANI: clusters without core genome',unused)
        coverage.append(('pG4 ANI membership',pt,pgcid,ct,cid,n,eligible,linked,n-linked,pct(linked,n),pct(linked,eligible),unused))
        if acc and pgacc:
            gt = resolved['genomes']; ga, pa = key(acc,'g'), key(pgacc,'p')
            gt_n = count(gt)
            gt_linked = scalar(f"""SELECT count(*) FROM {table(gt)} g SEMI JOIN (
                SELECT p.{key(pgacc)} FROM {table(pt)} p SEMI JOIN {table(ct)} c ON p.{a}=c.{b} WHERE {valid('p.'+a)}
                ) p ON {pa}={ga} WHERE {valid(ga)}""")
            gt_eligible = scalar(f'SELECT count(*) FROM {table(gt)} g WHERE {valid(ga)}')
            coverage.append(('GTDB genomes with pG4 ANI',gt,acc,pt,pgacc,gt_n,gt_eligible,gt_linked,gt_n-gt_linked,pct(gt_linked,gt_n),pct(gt_linked,gt_eligible),None))
        # Count core members per cluster, not global pG4 cluster sizes.
        for label, value in con.execute(f'''WITH sizes AS (SELECT {a} AS id, count(*) AS n FROM {table(pt)} WHERE {valid(a)} GROUP BY 1)
             SELECT CASE WHEN n=1 THEN '1' WHEN n<=10 THEN '2–10' WHEN n<=100 THEN '11–100' WHEN n<=1000 THEN '101–1000' ELSE '>1000' END AS bucket, count(*) FROM sizes GROUP BY 1 ORDER BY min(n)''').fetchall():
            distributions.append(('pG4 ANI core members per cluster',str(label),value))

    phase = 'NCBI keys and source coverage'
    # BioProject is intentionally RAW-only. SRA runs are one-to-many per BioSample.
    gb = col('genomes','biosample',('biosample',),True)
    gp = col('genomes','bioproject',('bioproject',),True)
    bs = col('biosample','biosample',('biosample',),True)
    mb = col('metadata','biosample',('biosample',),True)
    sb = col('sra','biosample',('biosample',),True)
    rb = col('raw_biosample','biosample',('BioSample',),True)
    rp = col('raw_bioproject','bioproject',('BioProject',),True)
    rs = col('raw_sra','biosample',('BioSample',),True)
    run = col('sra','run',('run',),True)
    rawrun = col('raw_sra','run',('Run',),True)
    for role,c in [('biosample',bs),('metadata',mb),('sra',run),('raw_biosample',rb),('raw_sra',rawrun)]:
        grain(role,c)
    for role,g,c,label in [
        ('biosample',gb,bs,'NCBI BioSample'),('metadata',gb,mb,'NCBI aggregated metadata'),
        ('sra',gb,sb,'NCBI SRA (via BioSample)'),('raw_bioproject',gp,rp,'NCBI BioProject (raw)'),
        ('raw_biosample',gb,rb,'Raw BioSample'),('raw_sra',gb,rs,'Raw SRA (via BioSample)')]:
        compare('genomes',g,role,c,label)
    compare('biosample',bs,'raw_biosample',rb,'BioSample raw/core keys',True,True,add_coverage=False)
    compare('sra',run,'raw_sra',rawrun,'SRA raw/core keys',True,True,add_coverage=False)
    compare('metadata',mb,'biosample',bs,'NCBI metadata/BioSample keys',True,True,add_coverage=False)
    compare('sra',sb,'biosample',bs,'SRA rows with core BioSample',add_coverage=False)

    def flag(expr):
        return f"CASE WHEN lower(trim(CAST({expr} AS VARCHAR))) IN ('true','t','1','yes','y') THEN TRUE WHEN lower(trim(CAST({expr} AS VARCHAR))) IN ('false','f','0','no','n') THEN FALSE ELSE NULL END"

    def violations(label, sql, severity='FAIL', detail=''):
        n = scalar(sql)
        check(severity if n else 'PASS',label,n,detail)

    def require_columns(role, names):
        return role in resolved and all([col(role,n,(n,),True) is not None for n in names])

    if require_columns('genomes',('gtdb_accession','gtdb_taxonomy','ncbi_taxonomy','genome_size','gc_percentage','biosample','bioproject')) and require_columns('gtdb',('accession','gtdb_taxonomy','ncbi_taxonomy','genome_size','gc_percentage','ncbi_biosample','ncbi_bioproject')):
        gt,rt=table(resolved['genomes']),table(resolved['gtdb'])
        def norm_acc(x):
            return f"regexp_replace(CAST({x} AS VARCHAR), '^(RS_|GB_)', '')" if args.strip_gtdb_prefix else x
        # Compare stable source values; missing-value normalization and numeric casting are allowed.
        def canonical(x):
            return f"CASE WHEN {valid(x)} THEN trim(CAST({x} AS VARCHAR)) ELSE NULL END"
        fields=[('gtdb_taxonomy','gtdb_taxonomy',False),('ncbi_taxonomy','ncbi_taxonomy',False),('genome_size','genome_size',True),('gc_percentage','gc_percentage',True),('biosample','ncbi_biosample',False),('bioproject','ncbi_bioproject',False)]
        phase = 'GTDB raw/core field comparisons'
        # One field per join limits materialized strings. Both keys retain accession versions.
        for c,r,num in fields:
            a,b='g.'+key(c),'r.'+key(r)
            if num:
                a,b=f'try_cast({a} AS DOUBLE)',f'try_cast({b} AS DOUBLE)'
            else:
                a,b=canonical(a),canonical(b)
            n=scalar(f"SELECT count(*) FROM {gt} g JOIN {rt} r ON {norm_acc('g.gtdb_accession')}={norm_acc('r.accession')} WHERE {a} IS DISTINCT FROM {b}")
            check('WARN' if n else 'PASS',f'GTDB raw/core: changed {c}',n,'Differences can reflect intentional cleaning; inspect before treating as loss.')

    phase = 'NCBI SRA aggregates'
    if require_columns('metadata', ('biosample','has_biosample','has_sra','sra_run_count','sra_total_spots','sra_total_bases','sra_total_size_mb')) and require_columns('sra',('biosample','run','spots','bases','size_mb')):
        mt,st = table(resolved['metadata']),table(resolved['sra'])
        con.execute(f"""CREATE TEMP TABLE val_sra_counts AS
            SELECT biosample,count(*) AS n,sum(try_cast(spots AS HUGEINT)) AS spots,
                   sum(try_cast(bases AS HUGEINT)) AS bases,sum(try_cast(size_mb AS DOUBLE)) AS mb
            FROM {st} WHERE {valid('biosample')} GROUP BY biosample""")
        base = f"""WITH joined AS (SELECT m.has_biosample,m.has_sra,m.sra_run_count,
                      m.sra_total_spots,m.sra_total_bases,m.sra_total_size_mb,
                      coalesce(a.n,0) AS actual_n,a.spots AS actual_spots,
                      a.bases AS actual_bases,a.mb AS actual_mb FROM {mt} m LEFT JOIN val_sra_counts a USING(biosample)) """
        for label,pred,severity in [
            ('sra_run_count', 'try_cast(sra_run_count AS BIGINT) IS DISTINCT FROM actual_n AND NOT (sra_run_count IS NULL AND actual_n=0)','FAIL'),
            ('has_sra', f"({flag('has_sra')}) IS DISTINCT FROM (actual_n > 0)",'FAIL'),
            ('has_biosample', f"({flag('has_biosample')}) IS DISTINCT FROM TRUE",'FAIL'),
            ('sra_total_spots', 'coalesce(try_cast(sra_total_spots AS HUGEINT),0) <> coalesce(actual_spots,0)','WARN'),
            ('sra_total_bases', 'coalesce(try_cast(sra_total_bases AS HUGEINT),0) <> coalesce(actual_bases,0)','WARN'),
            ('sra_total_size_mb', 'abs(coalesce(try_cast(sra_total_size_mb AS DOUBLE),0)-coalesce(actual_mb,0)) > greatest(0.01,abs(coalesce(actual_mb,0))*0.000001)','WARN'),
        ]:
            violations(f'NCBI metadata: inconsistent {label}',base+f'SELECT count(*) FROM joined WHERE {pred}',severity)
        for label,n in con.execute(f"""SELECT CASE WHEN actual_n=0 THEN '0' WHEN actual_n=1 THEN '1' WHEN actual_n<=5 THEN '2–5' WHEN actual_n<=20 THEN '6–20' ELSE '>20' END AS bucket,count(*) FROM ({base} SELECT actual_n FROM joined) q GROUP BY 1 ORDER BY min(actual_n)""").fetchall():
            distributions.append(('NCBI runs per metadata BioSample',label,n))

        con.execute('DROP TABLE val_sra_counts')

    phase = 'pG4 flags and cluster counts'
    if require_columns('pg4',('gtdb_accession','pg4_assembly_accession','pg4_ani_cluster_id','pg4_is_excluded','pg4_is_representative','pg4_is_important_strain','pg4_match_mode')) and require_columns('clusters',('pg4_ani_cluster_id','pg4_gtdb_genome_count','pg4_total_genome_count','pg4_representative_accession')):
        pt,ct = table(resolved['pg4']),table(resolved['clusters'])
        grain('pg4','pg4_assembly_accession')
        for f in ('pg4_is_excluded','pg4_is_representative','pg4_is_important_strain'):
            violations(f'pG4: invalid {f}',f'SELECT count(*) FROM {pt} WHERE ({flag(f)}) IS NULL')
        violations('pG4: excluded flag contradicts ANI membership',f"SELECT count(*) FROM {pt} WHERE ({flag('pg4_is_excluded')}) IS DISTINCT FROM (NOT {valid('pg4_ani_cluster_id')})")
        violations('pG4: representatives without ANI membership',f"SELECT count(*) FROM {pt} WHERE ({flag('pg4_is_representative')}) AND NOT {valid('pg4_ani_cluster_id')}")
        violations('pG4: stored GTDB cluster member counts',f"""WITH actual AS (SELECT pg4_ani_cluster_id,count(*) AS n FROM {pt} WHERE {valid('pg4_ani_cluster_id')} GROUP BY 1)
            SELECT count(*) FROM {ct} c LEFT JOIN actual a USING(pg4_ani_cluster_id)
            WHERE try_cast(c.pg4_gtdb_genome_count AS BIGINT) IS DISTINCT FROM coalesce(a.n,0)""")
        violations('pG4: invalid global/core cluster sizes',f"""SELECT count(*) FROM {ct} WHERE try_cast(pg4_total_genome_count AS BIGINT) IS NULL OR try_cast(pg4_gtdb_genome_count AS BIGINT) IS NULL OR try_cast(pg4_total_genome_count AS BIGINT)<try_cast(pg4_gtdb_genome_count AS BIGINT) OR try_cast(pg4_total_genome_count AS BIGINT)<=0 OR try_cast(pg4_gtdb_genome_count AS BIGINT)<0""")
        violations('pG4: core representative flag vs cluster representative accession',f"""SELECT count(*) FROM {pt} p JOIN {ct} c USING(pg4_ani_cluster_id) WHERE {valid('c.pg4_representative_accession')} AND ({flag('p.pg4_is_representative')}) IS DISTINCT FROM (p.pg4_assembly_accession=c.pg4_representative_accession)""")
        if require_columns('genomes',('gtdb_accession','assembly_accession','ncbi_genbank_assembly_accession')):
            gt=table(resolved['genomes'])
            violations('pG4: selected accession not an explicit GTDB assembly or alias',f"""SELECT count(*) FROM {pt} p JOIN {gt} g USING(gtdb_accession) WHERE NOT (coalesce(p.pg4_assembly_accession=g.assembly_accession,FALSE) OR coalesce(p.pg4_assembly_accession=g.ncbi_genbank_assembly_accession,FALSE))""")
        if require_columns('raw_ani',('ani_cluster_id','assembly_accessions')):
            ra=table(resolved['raw_ani'])
            phase = 'pG4 raw ANI membership (streaming)'
            # Never UNNEST the complete raw membership table. Keep only the
            # selected core accessions and one raw cluster's members in Python.
            expected = defaultdict(list)
            cursor = con.execute(f"SELECT pg4_ani_cluster_id,pg4_assembly_accession FROM {pt} WHERE {valid('pg4_ani_cluster_id')}")
            while True:
                batch = cursor.fetchmany(4096)
                if not batch:
                    break
                for cluster, assembly in batch:
                    expected[cluster].append(assembly)
            stored = dict(con.execute(f'SELECT pg4_ani_cluster_id,try_cast(pg4_total_genome_count AS BIGINT) FROM {ct}').fetchall())
            seen = set()
            missing_members = wrong_sizes = duplicate_clusters = raw_rows = 0
            missing_cluster_ids = 0
            cursor = con.execute(f'SELECT ani_cluster_id,assembly_accessions FROM {ra}')
            while True:
                batch = cursor.fetchmany(1)
                if not batch:
                    break
                cluster, assemblies = batch[0]
                raw_rows += 1
                if cluster is None or str(cluster).strip().lower() in MISSING:
                    missing_cluster_ids += 1
                    continue
                if cluster in seen:
                    duplicate_clusters += 1
                    continue
                seen.add(cluster)
                # Same missing-token rules as SQL, preserving versioned accessions.
                members = {v for item in (assemblies or '').split(';') if (v := item.strip()) and v.lower() not in MISSING}
                missing_members += sum(a not in members for a in expected.pop(cluster, ()))
                if cluster in stored:
                    wrong_sizes += stored.pop(cluster) != len(members)
                if raw_rows % 5000 == 0:
                    progress(f'ANI: {raw_rows:,} raw clusters scanned')
            missing_members += sum(len(v) for v in expected.values())
            wrong_sizes += len(stored)
            check('FAIL' if duplicate_clusters else 'PASS','pG4 raw ANI: duplicate cluster ID rows',duplicate_clusters)
            check('FAIL' if missing_cluster_ids else 'PASS','pG4 raw ANI: missing cluster ID rows',missing_cluster_ids)
            if duplicate_clusters:
                check('SKIP','pG4: core ANI members absent from raw cluster',None,'Raw cluster IDs are duplicated; membership cannot be validated per row.')
                check('SKIP','pG4: stored global cluster counts vs raw membership',None,'Raw cluster IDs are duplicated.')
            else:
                check('FAIL' if missing_members else 'PASS','pG4: core ANI members absent from raw cluster',missing_members)
                check('FAIL' if wrong_sizes else 'PASS','pG4: stored global cluster counts vs raw membership',wrong_sizes)
            progress(f'ANI: finished {raw_rows:,} raw cluster rows')
            del expected, stored, seen
            members = None
        for role,field in [('raw_excluded','pg4_is_excluded'),('raw_important','pg4_is_important_strain')]:
            if require_columns(role,('assembly_accession',)):
                rt=table(resolved[role])
                # Deduplicated raw list gives at most one row per selected accession.
                expected='r.assembly_accession IS NOT NULL'
                if role=='raw_excluded':
                    expected+=f" AND NOT {valid('p.pg4_ani_cluster_id')}"
                violations(f'pG4: {field} vs raw accession list',f"SELECT count(*) FROM {pt} p LEFT JOIN (SELECT DISTINCT assembly_accession FROM {rt} WHERE assembly_accession IS NOT NULL) r ON r.assembly_accession=p.pg4_assembly_accession WHERE ({flag('p.'+field)}) IS DISTINCT FROM ({expected})")
        if require_columns('raw_representatives',('ani_cluster_id','assembly_accession')):
            rr=table(resolved['raw_representatives'])
            violations('pG4: representative flag vs raw representatives',f"""SELECT count(*) FROM {pt} p LEFT JOIN (SELECT DISTINCT ani_cluster_id,assembly_accession FROM {rr}) r ON r.ani_cluster_id=p.pg4_ani_cluster_id AND r.assembly_accession=p.pg4_assembly_accession WHERE ({flag('p.pg4_is_representative')}) IS DISTINCT FROM (r.assembly_accession IS NOT NULL)""")
        if require_columns('raw_consensus',('ANI_pg4_cluster_id','short_assignment','long_assignment')) and require_columns('clusters',('pg4_short_assignment','pg4_long_assignment')):
            rt=table(resolved['raw_consensus'])
            violations('pG4: consensus assignment differences',f"""SELECT count(*) FROM {ct} c WHERE EXISTS (SELECT 1 FROM {rt} r WHERE r.ANI_pg4_cluster_id=c.pg4_ani_cluster_id) AND NOT EXISTS (SELECT 1 FROM {rt} r WHERE r.ANI_pg4_cluster_id=c.pg4_ani_cluster_id AND nullif(trim(CAST(r.short_assignment AS VARCHAR)),'') IS NOT DISTINCT FROM nullif(trim(CAST(c.pg4_short_assignment AS VARCHAR)),'') AND nullif(trim(CAST(r.long_assignment AS VARCHAR)),'') IS NOT DISTINCT FROM nullif(trim(CAST(c.pg4_long_assignment AS VARCHAR)),''))""",'WARN')

    phase = 'GTDB source overlap'
    if all((acc,gb,bs,sb,pgacc,pgcid)):
        gt,bt,st,pt=(table(resolved[r]) for r in ('genomes','biosample','sra','pg4'))
        # Materialize only a key and boolean flags, rather than a multi-way
        # correlated EXISTS plan. Each join produces exactly one row per GTDB row.
        con.execute(f"""CREATE TEMP TABLE val_overlap AS SELECT g.gtdb_accession, g.biosample,
            b.biosample IS NOT NULL AS has_biosample FROM {gt} g
            LEFT JOIN (SELECT DISTINCT biosample FROM {bt}) b ON b.biosample=g.biosample""")
        con.execute(f"""CREATE TEMP TABLE val_overlap_sra AS SELECT g.gtdb_accession,g.has_biosample,
            s.biosample IS NOT NULL AS has_sra FROM val_overlap g
            LEFT JOIN (SELECT DISTINCT biosample FROM {st}) s ON s.biosample=g.biosample""")
        con.execute('DROP TABLE val_overlap')
        for b,s,p,a,n in con.execute(f"""SELECT g.has_biosample,g.has_sra,p.gtdb_accession IS NOT NULL AS has_pg4,
            coalesce(p.has_ani,FALSE) AS has_ani,count(*) FROM val_overlap_sra g
            LEFT JOIN (SELECT gtdb_accession,bool_or({valid('pg4_ani_cluster_id')}) AS has_ani FROM {pt} GROUP BY gtdb_accession) p
            ON p.gtdb_accession=g.gtdb_accession GROUP BY ALL ORDER BY count(*) DESC""").fetchall():
            distributions.append(('GTDB source overlap',f'BioSample={int(b)}; SRA={int(s)}; pG4={int(p)}; ANI={int(a)}',n))
        con.execute('DROP TABLE val_overlap_sra')

    phase = 'descriptive statistics'
    def distribution(role, field, candidates):
        if role not in resolved:
            return
        # Optional descriptive columns: absence is reported in mapping rather than treated as corruption.
        t = resolved[role]
        c = col(role,field,candidates)
        if not c:
            return
        x = key(c)
        q = f"CASE WHEN {valid(x)} THEN CAST({x} AS VARCHAR) ELSE '[missing]' END"
        for v,n in con.execute(f'SELECT {q} AS value, count(*) AS n FROM {table(t)} GROUP BY 1 ORDER BY n DESC, value').fetchall():
            distributions.append((f'{role}.{field}',v,n))

    distribution('genomes','species_match',('species_match',))
    distribution('metadata','metadata_source',('metadata_source',))
    distribution('genomes','assembly_level',('ncbi_assembly_level',))
    distribution('genomes','genome_category',('ncbi_genome_category',))
    distribution('sra','platform',('platform',))
    distribution('sra','library_strategy',('library_strategy',))
    if all((acc,pgacc,pgcid)):
        gt,pt=table(resolved['genomes']),table(resolved['pg4'])
        for value,n in con.execute(f"""SELECT CASE WHEN p.has_ani THEN 'ANI member' WHEN p.gtdb_accession IS NOT NULL THEN 'matched, no ANI' ELSE 'unmatched' END AS status,count(*) FROM {gt} g LEFT JOIN (SELECT gtdb_accession,bool_or({valid('pg4_ani_cluster_id')}) AS has_ani FROM {pt} GROUP BY gtdb_accession) p ON p.gtdb_accession=g.gtdb_accession GROUP BY 1 ORDER BY count(*) DESC""").fetchall():
            distributions.append(('GTDB pG4 status',value,n))
    distribution('pg4','excluded',('pg4_is_excluded',))
    distribution('pg4','important_strain',('pg4_is_important_strain',))
    distribution('pg4','representative',('pg4_is_representative',))
    distribution('pg4','match_mode',('match_mode','pg4_match_mode','match_type','match_method'))
    if 'genomes' in resolved:
        t = resolved['genomes']
        tax = col('genomes','taxonomy',('gtdb_taxonomy','taxonomy'))
        if tax:
            for rank in ('g','s'):
                x = f"NULLIF(regexp_extract(CAST({key(tax)} AS VARCHAR), '(?:^|;){rank}__([^;]+)', 1), '')"
                values = con.execute(f"SELECT coalesce({x}, '[missing]') AS value, count(*) AS n FROM {table(t)} GROUP BY 1 ORDER BY n DESC, value").fetchall()
                distributions.append((f'GTDB {rank} richness','distinct named taxa',sum(v!='[missing]' for v,n in values)))
                distributions.extend((f'GTDB {rank} genome counts',v,n) for v,n in values)
        for field, names in [('completeness',('checkm2_completeness','gtdb_checkm2_completeness','checkm_completeness','gtdb_checkm_completeness','completeness')),
                             ('contamination',('checkm2_contamination','gtdb_checkm2_contamination','checkm_contamination','gtdb_checkm_contamination','contamination')),
                             ('genome_size',('genome_size','gtdb_genome_size','genome_size_bp')),
                             ('gc_percentage',('gc_percentage','gtdb_gc_percentage','gc_content')),
                             ('contig_count',('contig_count','gtdb_contig_count'))]:
            c = col('genomes',field,names)
            if not c:
                continue
            x = key(c)
            cast = f'TRY_CAST({x} AS DOUBLE)'
            v = con.execute(f'''WITH vals AS (SELECT {cast} AS v FROM {table(t)})
                SELECT count(v) FILTER (WHERE isfinite(v)), min(v) FILTER (WHERE isfinite(v)),
                quantile_cont(v,[0.25,0.5,0.75]) FILTER (WHERE isfinite(v)), avg(v) FILTER (WHERE isfinite(v)),
                max(v) FILTER (WHERE isfinite(v)), count(*) FILTER (WHERE v IS NOT NULL AND NOT isfinite(v)) FROM vals''').fetchone()
            n, low, qs, mean, high, nonfinite = v
            q25, med, q75 = qs if qs is not None else (None,None,None)
            quality.append((c,n,low,q25,med,mean,q75,high,nonfinite))
            bad = scalar(f'SELECT count(*) FROM {table(t)} WHERE {valid(x)} AND ({cast} IS NULL OR NOT isfinite({cast}))')
            check('WARN' if bad else 'PASS',f'Genome quality: nonnumeric or nonfinite {c}',bad)
            if field in ('completeness','gc_percentage','contamination'):
                # Contamination estimates can exceed 100; flag but do not invalidate.
                bad = scalar(f'SELECT count(*) FROM {table(t)} WHERE {cast}<0 OR {cast}>100')
                check('WARN' if bad else 'PASS', f'Genome quality: {c} outside 0–100',bad)
            if field in ('genome_size','contig_count'):
                bad = scalar(f'SELECT count(*) FROM {table(t)} WHERE {cast}<=0')
                check('WARN' if bad else 'PASS', f'Genome quality: nonpositive {c}',bad)

    used = {f'{r}.{f}' for r,t,f,c,m in mapping if f}
    for name in set(co)-used:
        check('FAIL',f'Unused/invalid column override: {name}',None)
    phase = 'writing reports'
    con.close()
    reports = {
        'checks': (('status','check','count','detail'),checks),
        'table_inventory': (('table','rows','columns'),inventory),
        'source_coverage': (('metric','left_table','left_key','right_table','right_key','total_left_rows','eligible_left_rows','matched_left_rows','unmatched_left_rows','coverage_pct_all','coverage_pct_eligible','right_only_distinct_keys'),coverage),
        'metadata_completeness': (('table','column','type','total','filled','missing','filled_pct'),completeness),
        'distributions': (('metric','value','count'),distributions),
        'genome_quality': (('column','finite_numeric_n','min','q25','median','mean','q75','max','nonfinite_n'),quality),
        'schema_mapping': (('role','table','field','column','selection'),mapping),
    }
    for filename,(header,rows) in reports.items():
        with (args.out/(filename+'.tsv')).open('w',encoding='utf-8',newline='') as f:
            w=csv.writer(f,delimiter='\t'); w.writerow(header); w.writerows(rows)
    totals = {s:sum(r[0]==s for r in checks) for s in ('PASS','WARN','FAIL','INFO','SKIP')}
    print('\n'+'='*78+'\nGENOP | CORE VALIDATION\n'+'='*78)
    print(f'Database: {args.db}\nPASS: {totals["PASS"]}   WARN: {totals["WARN"]}   FAIL: {totals["FAIL"]}   INFO: {totals["INFO"]}   SKIP: {totals["SKIP"]}')
    print('\nCORE TABLES')
    for t,n,c in inventory:
        if t.startswith('core.'):
            print(f'  {t:38} {n:>14,} rows  {c:>4} columns')
    print('\nSOURCE COVERAGE (left rows; eligible = nonmissing key)')
    for label,lt,lc,rt,rc,total,eligible,matched,unmatched,allpct,epct,extra in coverage:
        all_label = f'{allpct:.2f}%' if allpct is not None else 'n/a'
        eligible_label = f'{epct:.2f}%' if epct is not None else 'n/a'
        print(f'  {label:34} {matched:>10,}/{total:<10,}  {all_label:>8}   eligible: {eligible_label}')
    print('\nSELECTED DISTRIBUTIONS')
    for metric,value,n in distributions:
        if metric in ('genomes.species_match','pg4.excluded','pg4.representative','pg4.important_strain','pg4.match_mode','GTDB g richness','GTDB s richness','NCBI runs per metadata BioSample','GTDB pG4 status'):
            print(f'  {metric:37} {str(value):24} {n:>12,}')
    print('\nWARNINGS AND FAILURES')
    for s,name,n,d in checks:
        if s in ('WARN','FAIL','SKIP'):
            print(f'  [{s}] {name}: {n if n is not None else "—"} | {d}')
    # Standalone HTML report; full high-cardinality distributions remain in TSV.
    def cell(x):
        if x is None: return '—'
        if isinstance(x,float): return f'{x:,.4f}'
        if isinstance(x,int): return f'{x:,}'
        return str(x)
    def render(header,rows):
        return '<div class="scroll"><table><thead><tr>'+''.join('<th>'+html.escape(h)+'</th>' for h in header)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+html.escape(cell(x))+'</td>' for x in r)+'</tr>' for r in rows)+'</tbody></table></div>'
    parts=['<!doctype html><html lang="en"><meta charset="utf-8"><title>GenOP | Core validation</title><style>body{font:15px system-ui,sans-serif;max-width:1250px;margin:32px auto;padding:0 20px;color:#193047;background:#f7f9fb}h1{font-size:30px}h2{margin-top:32px}table{border-collapse:collapse;width:100%;background:white}th,td{text-align:left;padding:9px 12px;border-bottom:1px solid #e4e9ee;white-space:nowrap}th{background:#e8eef4} .scroll{overflow:auto;max-height:620px}.cards{display:flex;gap:12px;flex-wrap:wrap}.card{padding:16px 24px;background:white;border:1px solid #dce5eb;border-radius:8px}.pass{color:#17643e}.warn{color:#946000}.fail{color:#a62323}small{color:#536779}a{color:#145487}</style><body><h1>GenOP | Core validation</h1>',
           '<p>'+html.escape(str(args.db))+' · '+datetime.now(timezone.utc).isoformat(timespec='seconds')+'</p>',
           '<div class="cards">'+''.join(f'<div class="card {s.lower()}"><b>{s}</b><h1>{n}</h1></div>' for s,n in totals.items())+'</div>',
           '<p>GTDB is the reference population. Coverage uses left rows, not joined rows. Missing links may be expected; warnings require interpretation. Mapping choices are listed below.</p>']
    parts.append('<h2>GTDB source coverage</h2>')
    for label,lt,lc,rt,rc,total,eligible,matched,unmatched,allpct,epct,extra in coverage:
        if lt != resolved.get('genomes') or allpct is None: continue
        parts.append(f'<p><b>{html.escape(label)}</b> — {matched:,}/{total:,} ({allpct:.2f}%)</p><div style="height:12px;background:#dce5eb;border-radius:4px;overflow:hidden"><div style="height:12px;background:#267d78;width:{allpct:.4f}%"></div></div>')
    order=['source_coverage' ,'checks','table_inventory','genome_quality','metadata_completeness','distributions','schema_mapping']
    for name in order:
        header,rows=reports[name]
        if name=='distributions':
            seen={}; subset=[]
            for r in rows:
                seen[r[0]]=seen.get(r[0],0)+1
                if seen[r[0]]<=20: subset.append(r)
            rows=subset
        if name=='checks':
            rows=sorted(rows,key=lambda r: {'FAIL':0,'WARN':1,'SKIP':2,'INFO':3,'PASS':4}[r[0]])
        parts.append(f'<h2>{name.replace("_"," ").title()}</h2><p><a href="{name}.tsv">Full TSV</a></p>'+render(header,rows))
    parts.append('</body></html>')
    (args.out/'report.html').write_text('\n'.join(parts),encoding='utf-8')
    partial.unlink(missing_ok=True)
    status_file.write_text(f'COMPLETE — {totals["FAIL"]} FAIL, {totals["WARN"]} WARN.\n', encoding='utf-8')
    progress('Validation completed; full reports written')
    print(f'\nReports: {args.out.resolve()}\nHTML: {args.out / "report.html"}')
    return 1 if totals['FAIL'] else 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except duckdb.Error as e:
        print(f'[ERROR] DuckDB validation aborted: {e}', file=sys.stderr, flush=True)
        print('[ERROR] Check progress.log, last_query.sql, failed_query.sql and checks.partial.tsv in the output directory.', file=sys.stderr, flush=True)
        sys.exit(2)
    except MemoryError:
        print('[ERROR] Python memory exhausted; see progress.log for last query.', file=sys.stderr, flush=True)
        sys.exit(2)

