#!/usr/bin/env python3

# Importing ProGenomes4 data into raw schema

import argparse
from pathlib import Path
import duckdb

def main():
    
    parser = argparse.ArgumentParser(
        description = "Import GTDB metadata into DB"
    )
    
    parser.add_argument("--db", default = "database/genop.duckdb")

    parser.add_argument("--ani", default = "data/progenomes4/pg4_ANI_clustering.tsv.gz")
    parser.add_argument("--consensus", default = "data/progenomes4/pg4_consensus_gtdb_taxonomy_per_ani_cluster.tsv.gz")
    parser.add_argument("--excluded", default = "data/progenomes4/pg4_excluded_genomes.tsv.gz")
    parser.add_argument("--important", default = "data/progenomes4/pg4_important_strains.tsv.gz")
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
    print(f"[INFO] Concensus: {consens_path}")
    print(f"[INFO] Excluded: {excluded_path}")
    print(f"[INFO] Important: {important_path}")
    print(f"[INFO] NCBI tax: {ncbi_path}")
    print(f"[INFO] Representatives: {represent_path}")

    print(f"[INFO] Limit: {args.limit}")

    #--------------------------------------------------
    # Query

    con = duckdb.connect(str(db_path))

    table_names = ["pg4_consensus_tax", "pg4_excluded_genomes", "pg4_important_strains", "pg4_ncbi_tax", "pg4_representatives"]i
    path_count = 1 # Skip DB path

    for table in table_names:
        try:
            
            query = f"""
                create table raw.{table} as
                select *
                from read_csv(
                    ?,
                    delim = '\t',
                    header = true,
                    all_varchar = true
                ) 
            """
            params = [str(path_list[path_count])]

            if args.limit is not None:
                query += " Limit ?"
                params.append(args.limit)

    try:
         
    # Maybe come back to this, idk if its okay to use a placeholder
        query = """
            create table raw.gtdb as
            select *
            from read_csv(
                ?,
                delim = '\t',
                header = true,
                all_varchar = true
            ) 
        """

        params = [str(input_path)]

        if args.limit is not None:
            query += " Limit ?"
            params.append(args.limit)


        print("[INFO] Importing GTDB metadata")

        con.execute(query, params)
        
        # Check
        row_count = con.execute("""
            select count(*)
            from raw.gtdb
        """).fetchone()[0]

        column_count = con.execute("""
            select count(*)
            from information_schema.columns
            where table_schema = 'raw'
            and table_name = 'gtdb'
        """).fetchone()[0]

        print(f"[INFO] Rows: {row_count:,}")
        print(f"[INFO] Columns: {column_count}")

    finally:
        con.close()

    print("[DONE] GDTB imported successfuly")


if __name__ == "__main__":
    main()



                                   
    
