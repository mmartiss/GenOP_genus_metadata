#!/usr/bin/env python3

# Importing ProGenomes4 data into raw schema

# USAGE
# python scripts/database/03_import_pg4.py --db database/genop_test.duckdb --limit 1000

import argparse
from pathlib import Path
import duckdb

def main():
    
    parser = argparse.ArgumentParser(
        description = "Import ProGenomes4 metadata into DB"
    )
    
    parser.add_argument("--db", default = "database/genop.duckdb")

    parser.add_argument("--ani", default = "data/progenomes4/pg4_ANI_clustering.tsv.gz")
    parser.add_argument("--consensus", default = "data/progenomes4/pg4_consensus_gtdb_taxonomy_per_ani_cluster.tsv.gz")
    parser.add_argument("--excluded", default = "data/progenomes4/pg4_excluded_genomes.txt.gz")
    parser.add_argument("--important", default = "data/progenomes4/pg4_highly_important_strains.tsv.gz")
    parser.add_argument("--ncbi", default = "data/progenomes4/pg4_ncbi_taxonomy.tsv.gz")
    parser.add_argument("--represent", default = "data/progenomes4/pg4_representatives_for_each_ANI_cluster.tsv.gz")


    parser.add_argument("--limit", type = int, default = None)

    args = parser.parse_args()

    #--------------------------------------------------
    # Checks

    db_path = Path(args.db)
    ani_path = Path(args.ani)
    consens_path = Path(args.consensus)
    excluded_path = Path(args.excluded)
    important_path = Path(args.important)
    ncbi_path = Path(args.ncbi)
    represent_path = Path(args.represent)

    path_list = [db_path, ani_path, consens_path, excluded_path, important_path, ncbi_path, represent_path]
    
    for path in path_list:
        if not path.is_file():
            raise FileNotFoundError(path)

    if args.limit is not None and args.limit <= 0:
        parser.error("--limit must be greater than zero")
    
    print(f"[INFO] Database: {db_path}")
    
    print(f"[INFO] ANI: {ani_path}")
    print(f"[INFO] Consensus: {consens_path}")
    print(f"[INFO] Excluded: {excluded_path}")
    print(f"[INFO] Important: {important_path}")
    print(f"[INFO] NCBI tax: {ncbi_path}")
    print(f"[INFO] Representatives: {represent_path}")

    print(f"[INFO] Limit: {args.limit}")

    
    #--------------------------------------------------
    # Query

    tables = [
        (
            "pg4_ani",
            ani_path,
            False,
            ["ani_cluster_id", "assembly_accessions"]
        ),
        (
            "pg4_consensus_tax",
            consens_path,
            True,
            ["ANI_pg4_cluster_id", "short_assignment", "long_assignment"]
        ),
        (
            "pg4_excluded_genomes",
            excluded_path,
            False,
            ["assembly_accession"]
        ),
        (
            "pg4_important_strains",
            important_path,
            False,
            ["assembly_accession"]
        ),
        (
            "pg4_ncbi_tax",
            ncbi_path,
            False,
            ["assembly_accession", "ncbi_taxid"]
        ),
        (
            "pg4_representatives",
            represent_path,
            False,
            ["ani_cluster_id", "assembly_accession"]
        )
    ]

    con = duckdb.connect(str(db_path))

    try:

        con.execute("BEGIN TRANSACTION")

        for table, path, header, columns in tables:

            column_definitions = ", ".join(
                f"'{column}': 'VARCHAR'"
                for column in columns
            )

            header_value = str(header).lower()

            extra_options = ""

            if table == "pg4_ani":
                extra_options = """
                    , max_line_size = 10000000
                    , buffer_size = 33554432
                """

            query = f"""
                create table raw.{table} as
                select *
                from read_csv(
                    ?,
                    delim = '\t',
                    header = {header_value},
                    auto_detect = false,
                    columns = {{{column_definitions}}}
                    {extra_options}
                )
            """

            params = [str(path)]

            if args.limit is not None:
                query += " LIMIT ?"
                params.append(args.limit)

            print(f"[INFO] Importing {path}")
            print(f"[INFO] Target table: raw.{table}")

            con.execute(query, params)

            # Check rows

            row_count = con.execute(f"""
                select count(*)
                from raw.{table}
            """).fetchone()[0]

            # Check columns

            column_count = con.execute("""
                select count(*)
                from information_schema.columns
                where table_schema = 'raw'
                and table_name = ?
            """, [table]).fetchone()[0]

            print(f"[INFO] Rows: {row_count:,}")
            print(f"[INFO] Columns: {column_count}")
            print()

        con.execute("COMMIT")

    except Exception:

        con.execute("ROLLBACK")

        print("[ERROR] ProGenomes4 import failed.")
        print("[ERROR] Changes rolled back.")

        raise

    finally:

        con.close()

    print("[DONE] ProGenomes4 imported successfully")


if __name__ == "__main__":
    main()

