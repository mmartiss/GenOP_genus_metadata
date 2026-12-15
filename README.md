# Building `core` schema pG4 tables:

'''
python scripts/core_DB/03_clean_pg4.py --db database/genop.duckdb
'''

[INFO] Checking source keys
[INFO] Expanding ANI membership
[INFO] Matching GTDB accessions (exact and explicit GenBank alias)
[INFO] Preparing core cluster counts and audit reports
gtdb_total                                  878,998
dual_matches                                414,386
gtdb_matched                                826,865
gtdb_unmatched                               52,133
exact                                       825,131
dual_annotation_conflicts                   367,405
matched_unique_pg4_accessions               826,865
explicit_alias                                1,734
gtdb_in_ani                                  26,855
gtdb_excluded                               800,010
gtdb_important                                   38
gtdb_representatives                          2,593
pg4_ani_members                           1,891,267
pg4_clusters                                 32,887
pg4_clusters_with_gtdb                        4,735
pg4_clusters_without_consensus                3,285
taxid_not_in_pg4_tax                        800,009
taxid_mismatch                                   77
taxid_match                                  26,779
[INFO] Publishing two core tables in one transaction
[OK] core.pg4_genomes and core.pg4_ani_clusters created.
