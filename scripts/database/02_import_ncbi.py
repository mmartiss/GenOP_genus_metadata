#!/usr/bin/env python3

# Importing GTDB data into raw schema

import argparse
from pathlib import Path
import duckdb

def main():
    
    parser = argparse.ArgumentParser(
        description = "Import NCBI metadata into DB. BioSample, BioSample attributes, BioProject, SRA"
    )
    
    parser.add_argument("--db", default = "database/genop.duckdb")

    parser.add_argument("--biosample", default = "data/ncbi/biosample.tsv")
    parser.add_argument("--biosample_att", default = "data/ncbi/biosample_attributes.tsv")
    parser.add_argument("--bioproject", default = "data/ncbi/bioproject.tsv")
    parser.add_argument("--sra", default = "data/ncbi/sra.tsv")

    parser.add_argument("--limit", type = int, default = None)

    args = parser.parse_args()

    #--------------------------------------------------
    # Checks

    db_path = Path(args.db)
    biosample_path = Path(args.biosample)
    biosample_att_path = Path(args.biosample_att)
    bioproject_path = Path(args.bioproject)
    sra_path = Path(args.sra)

    if not db_path.is_file():
        raise FileNotFoundError(db_path)

    if not biosample_path.is_file():
        raise FileNotFoundError(biosample_path)

    if not biosample_att_path.is_file():
        raise FileNotFoundError(biosample_att_path)

    if not bioproject_path.is_file():
        raise FileNotFoundError(bioproject_path)

    if not sra_path.is_file():
        raise FileNotFoundError(sra_path)

    if args.limit is not None and args.limit <= 0:
        parser.error("--limit must be greater than zero")
    
    print(f"[INFO] Database: {db_path}")
    print(f"[INFO] BioSample: {biosample_path}")
    print(f"[INFO] BioSample attributes: {biosample_att_path}")
    print(f"[INFO] BioProject: {bioproject_path}")
    print(f"[INFO] SRA: {sra_path}")
    print(f"[INFO] Limit: {args.limit}")

    #--------------------------------------------------
    # Query

    con = duckdb.connect(str(db_path))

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



                                   
    
