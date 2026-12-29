# Workflow for building metadata DB (GTDB, NCBI, pG4)

> [!WARNING]
> This is not finished. Snakemake does not work yet. Only the scripts.

## Structure

```text
scripts/
├── download/                      # 1. Data downloading
│   ├── 00_download_gtdb.sh
│   ├── 01_download_progenomes.sh
│   └── 02_download_ncbi.py
├── raw_DB/                        # 2. Raw database initialization & import
│   ├── 00_init_db.py
│   ├── 01_import_gtdb.py
│   ├── 02_import_ncbi.py
│   └── 03_import_pg4.py
└── core_DB/                       # 3. Data auditing & cleaning
    ├── 00_raw_audit.py
    ├── 01_clean_gtdb.py
    ├── 02_clean_ncbi.py
    └── 03_clean_pg4.py
```

### Building `core` schema pG4 tables:

```bash
python scripts/core_DB/03_clean_pg4.py --db database/genop.duckdb
```

```text
[INFO] Checking source keys
[INFO] Expanding ANI membership
[INFO] Matching GTDB accessions (exact and explicit GenBank alias)
[INFO] Preparing core cluster counts and audit reports
gtdb_total                                  878,998
dual_matches                                414,386
gtdb_matched                                826,865
gtdb_unmatched                               52,133
exact                                       457,743
dual_different_ani_clusters                       0
dual_annotation_conflicts                   367,405
explicit_alias                              369,122
alias_ani_preferred                         367,388
alias_ani_rescued_from_excluded             367,388
matched_unique_pg4_accessions               826,865
gtdb_in_ani                                 394,243
gtdb_excluded                               432,622
gtdb_important                                  721
gtdb_representatives                         31,633
pg4_ani_members                           1,891,267
pg4_clusters                                 32,887
pg4_clusters_with_gtdb                       31,725
pg4_clusters_without_consensus                3,285
taxid_match                                 393,882
taxid_mismatch                                  362
taxid_not_in_pg4_tax                        432,621
[INFO] Publishing two core tables in one transaction
[OK] core.pg4_genomes and core.pg4_ani_clusters created.
```

### DB core schema validation
See an example html report from core schema validation.
Location: logs/core_validation/example_report.html

