#!/usr/bin/env python3
"""Read-only GTDB-centred validation of a DuckDB GenOP database."""
import argparse
import csv
import html
import sys
from pathlib import Path
from datetime import datetime, timezone

import duckdb


def ident(x):
    return '"' + x.replace('"', '""') + '"'


def table(x):
    return '.'.join(ident(part) for part in x.split('.'))


def key(x, alias=None):
    return (alias + '.' if alias else '') + ident(x)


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
    p.add_argument('--db', required=True, type=Path)
    p.add_argument('--out', type=Path, default=Path('logs/core_validation'))
    p.add_argument('--table', action='append', default=[], metavar='ROLE=SCHEMA.TABLE')
    p.add_argument('--column', action='append', default=[], metavar='ROLE.FIELD=COLUMN')
    p.add_argument('--strip-gtdb-prefix', action='store_true', help='Compare GTDB accession sets after removing only leading RS_/GB_ prefixes on both sides; keep versions.')
    args = p.parse_args()
    if not args.db.is_file():
        p.error(f'Database not found: {args.db}')
    try:
        to = overrides(args.table)
        co = overrides(args.column)
    except ValueError as e:
        p.error(str(e))
    con = duckdb.connect(str(args.db), read_only=True)
    args.out.mkdir(parents=True, exist_ok=True)
    catalog = {}
    for s, t, c, typ in con.execute("""SELECT table_schema, table_name, column_name, data_type
        FROM information_schema.columns WHERE table_schema IN ('raw','core')
        ORDER BY table_schema, table_name, ordinal_position""").fetchall():
        catalog.setdefault(f'{s}.{t}', {})[c] = typ
    checks, inventory, coverage, completeness, distributions, quality, mapping = [], [], [], [], [], [], []

    def check(status, name, n=None, detail=''):
        checks.append((status, name, n, detail))

    def scalar(sql):
        return con.execute(sql).fetchone()[0]

    def count(t):
        return scalar(f'SELECT count(*) FROM {table(t)}')

    roles = {
        'genomes': ('core.genomes', 'core.gtdb_genomes'),
        'gtdb': ('raw.gtdb', 'raw.gtdb_metadata', 'raw.gtdb_genomes', 'raw.bac120_metadata', 'raw.gtdb_bacteria'),
        'pg4': ('core.pg4_genomes',),
        'clusters': ('core.pg4_ani_clusters',),
        'biosample': ('core.biosample', 'core.biosamples', 'core.ncbi_biosample', 'core.ncbi_biosamples'),
        'bioproject': ('core.bioproject', 'core.bioprojects', 'core.ncbi_bioproject', 'core.ncbi_bioprojects'),
        'sra': ('core.sra', 'core.sra_runs', 'core.ncbi_sra', 'core.ncbi_sra_runs'),
        'raw_biosample': ('raw.biosample', 'raw.biosamples'),
        'raw_bioproject': ('raw.bioproject', 'raw.bioprojects'),
        'raw_sra': ('raw.sra', 'raw.sra_runs'),
    }
    if set(to) - set(roles):
        p.error(f'Unknown table roles: {set(to)-set(roles)}')
    resolved = {}
    for role, options in roles.items():
        matches = [to[role]] if role in to else [t for t in options if t in catalog]
        if len(matches) == 1 and matches[0] in catalog:
            resolved[role] = matches[0]
            mapping.append((role, matches[0], '', '', 'explicit' if role in to else 'auto'))
        else:
            check('FAIL' if role in ('genomes','gtdb','pg4','clusters') or role in to else 'WARN',
                  f'Table mapping: {role}', None, f'Not resolved; candidates: {matches or options}. Use --table {role}=schema.table')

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
            check('FAIL' if required or name in co else 'WARN', f'Column mapping: {name}', None,
                  f'{t}; expected {candidates}. Use --column {name}=column')
        else:
            mapping.append((role, t, field, c, 'explicit' if name in co else 'auto'))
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
        # LEFT rows are counted without multiplying by many-to-many matches.
        sql = f'''WITH l AS (SELECT {norm(a)} AS k FROM {table(lt)} WHERE {valid(a)}),
        r AS (SELECT DISTINCT {norm(b)} AS k FROM {table(rt)} WHERE {valid(b)}),
        lk AS (SELECT DISTINCT k FROM l)
        SELECT (SELECT count(*) FROM {table(lt)}), (SELECT count(*) FROM l),
               (SELECT count(*) FROM l SEMI JOIN r USING(k)),
               (SELECT count(*) FROM r ANTI JOIN lk USING(k)),
               (SELECT count(*) FROM lk ANTI JOIN r USING(k)),
               (SELECT count(*) FROM r)'''
        total, eligible, matched, extra, missing_keys, right_keys = con.execute(sql).fetchone()
        if add_coverage:
            coverage.append((label, lt, lc, rt, rc, total, eligible, matched, total-matched, pct(matched,total), pct(matched,eligible), extra))
        missing = total-matched if strict_left else eligible-matched
        check('FAIL' if strict_left and missing else 'WARN' if missing else 'PASS', f'{label}: left rows without match', missing, f'Eligible {eligible:,}/{total:,}; distinct unmatched nonmissing keys: {missing_keys:,}')
        check('FAIL' if strict_right and extra else 'PASS' if strict_left else 'WARN' if extra else 'PASS', f'{label}: right-only distinct keys', extra, f'Right distinct nonmissing keys: {right_keys:,}' + ('; allowed outside core subset' if strict_left and not strict_right else ''))
        if normalize:
            for t, c in ((lt, lc),(rt,rc)):
                x = key(c)
                collisions = scalar(f'SELECT count(DISTINCT {x}) - count(DISTINCT {norm(x)}) FROM {table(t)} WHERE {valid(x)}')
                check('FAIL' if collisions else 'PASS', f'{t}: accession normalization collisions', collisions)

    for t, cols in sorted(catalog.items()):
        n = count(t)
        inventory.append((t, n, len(cols)))
        if not t.startswith('core.'):
            continue
        # A single aggregate scan per table, rather than one query per field.
        expr = []
        for c, typ in cols.items():
            x = key(c)
            pred = valid(x) if typ.upper().startswith(('VARCHAR','CHAR','STRING')) else f'{x} IS NOT NULL'
            expr.append(f'count(*) FILTER (WHERE {pred})')
        if expr:
            values = con.execute(f'SELECT {", ".join(expr)} FROM {table(t)}').fetchone()
            for (c, typ), filled in zip(cols.items(), values):
                completeness.append((t, c, typ, n, filled, n-filled, pct(filled,n)))

    acc = col('genomes','accession',('accession','gtdb_accession','assembly_accession'),True)
    rawacc = col('gtdb','accession',('accession','gtdb_accession','assembly_accession'),True)
    pgacc = col('pg4','gtdb_accession',('gtdb_accession','accession','genome_accession'),True)
    cid = col('clusters','ani_cluster_id',('ani_cluster_id','cluster_id'),True)
    pgcid = col('pg4','ani_cluster_id',('ani_cluster_id','pg4_ani_cluster_id','cluster_id'),True)
    for role,c in [('genomes',acc),('gtdb',rawacc),('pg4',pgacc),('clusters',cid)]:
        grain(role,c)
    compare('genomes',acc,'gtdb',rawacc,'GTDB raw/core',True,True,args.strip_gtdb_prefix)
    compare('genomes',acc,'pg4',pgacc,'pG4 genome coverage',False,True)
    # Excluded pG4 genomes may legitimately have no ANI cluster ID; only check populated links.
    if pgcid and cid and 'pg4' in resolved and 'clusters' in resolved:
        pt, ct = resolved['pg4'], resolved['clusters']; a, b = key(pgcid), key(cid)
        eligible, linked, distinct = con.execute(f'''SELECT count(*) FILTER (WHERE {valid('p.'+a)}),
            count(*) FILTER (WHERE {valid('p.'+a)} AND EXISTS (SELECT 1 FROM {table(ct)} c WHERE CAST(c.{b} AS VARCHAR)=CAST(p.{a} AS VARCHAR))),
            count(DISTINCT p.{a}) FILTER (WHERE {valid('p.'+a)}) FROM {table(pt)} p''').fetchone()
        n = count(pt)
        check('FAIL' if eligible-linked else 'PASS','pG4 ANI: populated cluster IDs without parent',eligible-linked)
        check('PASS' if linked else 'WARN','pG4 ANI: genomes with valid cluster',linked,f'{linked:,}/{n:,} pG4 genomes; {distinct:,} distinct populated cluster IDs')
        unused = scalar(f'''SELECT count(*) FROM {table(ct)} c WHERE {valid('c.'+b)} AND NOT EXISTS (SELECT 1 FROM {table(pt)} p WHERE {valid('p.'+a)} AND CAST(p.{a} AS VARCHAR)=CAST(c.{b} AS VARCHAR))''')
        check('WARN' if unused else 'PASS','pG4 ANI: clusters without core genome',unused)
        coverage.append(('pG4 ANI membership',pt,pgcid,ct,cid,n,eligible,linked,n-linked,pct(linked,n),pct(linked,eligible),unused))
        if acc and pgacc:
            gt = resolved['genomes']; ga, pa = key(acc,'g'), key(pgacc,'p')
            gt_n = count(gt)
            gt_linked = scalar(f'''SELECT count(*) FROM {table(gt)} g WHERE {valid(ga)} AND EXISTS (
                SELECT 1 FROM {table(pt)} p WHERE CAST({pa} AS VARCHAR)=CAST({ga} AS VARCHAR)
                AND {valid('p.'+a)} AND EXISTS (SELECT 1 FROM {table(ct)} c WHERE CAST(c.{b} AS VARCHAR)=CAST(p.{a} AS VARCHAR)))''')
            gt_eligible = scalar(f'SELECT count(*) FROM {table(gt)} g WHERE {valid(ga)}')
            coverage.append(('GTDB genomes with pG4 ANI',gt,acc,pt,pgacc,gt_n,gt_eligible,gt_linked,gt_n-gt_linked,pct(gt_linked,gt_n),pct(gt_linked,gt_eligible),None))
        # Count core members per cluster, not global pG4 cluster sizes.
        for label, value in con.execute(f'''WITH sizes AS (SELECT {a} AS id, count(*) AS n FROM {table(pt)} WHERE {valid(a)} GROUP BY 1)
             SELECT CASE WHEN n=1 THEN '1' WHEN n<=10 THEN '2–10' WHEN n<=100 THEN '11–100' WHEN n<=1000 THEN '101–1000' ELSE '>1000' END AS bucket, count(*) FROM sizes GROUP BY 1 ORDER BY min(n)''').fetchall():
            distributions.append(('pG4 ANI core members per cluster',str(label),value))

    for role, field, candidates in [('biosample','biosample',('biosample','biosample_accession','ncbi_biosample','ncbi_biosample_accession')),
                                      ('bioproject','bioproject',('bioproject','bioproject_accession','ncbi_bioproject','ncbi_bioproject_accession')),
                                      ('sra','biosample',('biosample','biosample_accession','ncbi_biosample','ncbi_biosample_accession'))]:
        g = col('genomes',field,candidates)
        for source in (role, 'raw_'+role):
            r = col(source,field,candidates)
            if source == role and role != 'sra':
                grain(role,r)
            compare('genomes',g,source,r,f'{source} genome coverage')
        if role == 'sra':
            run_names = ('run','run_accession','sra_run','sra_run_accession')
            run = col('sra','run',run_names,True)
            rawrun = col('raw_sra','run',run_names)
            grain('sra',run)
            compare('sra',run,'raw_sra',rawrun,'NCBI SRA core-to-raw keys',True,False,add_coverage=False)
        else:
            corekey = col(role,field,candidates)
            rawkey = col('raw_'+role,field,candidates)
            compare(role,corekey,'raw_'+role,rawkey,f'NCBI {role} core-to-raw keys',True,False,add_coverage=False)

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
    distribution('pg4','status',('status','pg4_status','ani_status','pg4_ani_status','ani_membership_status'))
    distribution('pg4','representative',('is_representative','pg4_representative','representative','is_ani_representative'))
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
                quantile_cont(v,0.25) FILTER (WHERE isfinite(v)), median(v) FILTER (WHERE isfinite(v)),
                avg(v) FILTER (WHERE isfinite(v)), quantile_cont(v,0.75) FILTER (WHERE isfinite(v)),
                max(v) FILTER (WHERE isfinite(v)), count(*) FILTER (WHERE v IS NOT NULL AND NOT isfinite(v)) FROM vals''').fetchone()
            quality.append((c,*v))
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
    totals = {s:sum(r[0]==s for r in checks) for s in ('PASS','WARN','FAIL')}
    print('\n'+'='*78+'\nGENOP | CORE VALIDATION\n'+'='*78)
    print(f'Database: {args.db}\nPASS: {totals["PASS"]}   WARN: {totals["WARN"]}   FAIL: {totals["FAIL"]}')
    print('\nCORE TABLES')
    for t,n,c in inventory:
        if t.startswith('core.'):
            print(f'  {t:38} {n:>14,} rows  {c:>4} columns')
    print('\nSOURCE COVERAGE (left rows; eligible = nonmissing key)')
    for label,lt,lc,rt,rc,total,eligible,matched,unmatched,allpct,epct,extra in coverage:
        print(f'  {label:30} {matched:>10,}/{total:<10,}  {str(allpct):>8}%')
    print('\nWARNINGS AND FAILURES')
    for s,name,n,d in checks:
        if s!='PASS':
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
    order=['source_coverage','checks','table_inventory','genome_quality','metadata_completeness','distributions','schema_mapping']
    for name in order:
        header,rows=reports[name]
        if name=='distributions':
            seen={}; subset=[]
            for r in rows:
                seen[r[0]]=seen.get(r[0],0)+1
                if seen[r[0]]<=20: subset.append(r)
            rows=subset
        if name=='checks':
            rows=sorted(rows,key=lambda r: {'FAIL':0,'WARN':1,'PASS':2}[r[0]])
        parts.append(f'<h2>{name.replace("_"," ").title()}</h2><p><a href="{name}.tsv">Full TSV</a></p>'+render(header,rows))
    parts.append('</body></html>')
    (args.out/'report.html').write_text('\n'.join(parts),encoding='utf-8')
    print(f'\nReports: {args.out.resolve()}\nHTML: {args.out / "report.html"}')
    return 1 if totals['FAIL'] else 0


if __name__ == '__main__':
    sys.exit(main())

