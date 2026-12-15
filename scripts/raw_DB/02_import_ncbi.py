#!/usr/bin/env python3

# Importing NCBI data into raw schema

# Example:
# python scripts/database/02_import_ncbi.py --db database/genop_test.duckdb --biosample data/ncbi/biosample.tsv --biosample_att data/ncbi/biosample_attributes.tsv --bioproject data/ncbi/bioproject.tsv --sra data/ncbi/sra.tsv --limit 100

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
        # BioSample -----------------------------------
        biosample_query = """
            create or replace table raw.biosample as
            select *
            from read_csv(
                ?,
                delim = '\t',
                header = true,
                all_varchar = true
            ) 
        """

        biosample = [str(biosample_path)]

        if args.limit is not None:
            biosample_query += " Limit ?"
            biosample.append(args.limit)

        print("[INFO] Importing BioSample metadata")

        con.execute(biosample_query, biosample)
        
        # Check
        row_count = con.execute("""
            select count(*)
            from raw.biosample
        """).fetchone()[0]

        column_count = con.execute("""
            select count(*)
            from information_schema.columns
            where table_schema = 'raw'
            and table_name = 'biosample'
        """).fetchone()[0]

        print(f"[INFO] BioSample Rows: {row_count:,}")
        print(f"[INFO] BioSample Columns: {column_count}")


        # BioSample Atributes -----------------------
        biosample_att_query = """
            create or replace table raw.biosample_attributes as
            select *
            from read_csv(
                ?,
                delim = '\t',
                header = true,
                all_varchar = true
            ) 
        """

        biosample_att = [str(biosample_att_path)]

        if args.limit is not None:
            biosample_att_query += " Limit ?"
            biosample_att.append(args.limit)

        print("[INFO] Importing BioSample Attributes metadata")

        con.execute(biosample_att_query, biosample_att)
        
        # Check
        row_count = con.execute("""
            select count(*)
            from raw.biosample_attributes
        """).fetchone()[0]

        column_count = con.execute("""
            select count(*)
            from information_schema.columns
            where table_schema = 'raw'
            and table_name = 'biosample_attributes'
        """).fetchone()[0]

        print(f"[INFO] BioSample Attributes Rows: {row_count:,}")
        print(f"[INFO] BioSample Attributes Columns: {column_count}")


        # BioProject -----------------------------------
        bioproject_query = """
            create or replace table raw.bioproject as
            select *
            from read_csv(
                ?,
                delim = '\t',
                header = true,
                all_varchar = true
            ) 
        """

        bioproject = [str(bioproject_path)]

        if args.limit is not None:
            bioproject_query += " Limit ?"
            bioproject.append(args.limit)

        print("[INFO] Importing BioProject metadata")

        con.execute(bioproject_query, bioproject)
        
        # Check
        row_count = con.execute("""
            select count(*)
            from raw.bioproject
        """).fetchone()[0]

        column_count = con.execute("""
            select count(*)
            from information_schema.columns
            where table_schema = 'raw'
            and table_name = 'bioproject'
        """).fetchone()[0]

        print(f"[INFO] BioProject Rows: {row_count:,}")
        print(f"[INFO] BioProject Columns: {column_count}")


        # SRA -----------------------------------
        sra_query = """
            create or replace table raw.sra as
            select *
            from read_csv(
                ?,
                delim = '\t',
                header = true,
                all_varchar = true
            ) 
        """

        sra = [str(sra_path)]

        if args.limit is not None:
            sra_query += " Limit ?"
            sra.append(args.limit)

        print("[INFO] Importing SRA metadata")

        con.execute(sra_query, sra)
        
        # Check
        row_count = con.execute("""
            select count(*)
            from raw.sra
        """).fetchone()[0]

        column_count = con.execute("""
            select count(*)
            from information_schema.columns
            where table_schema = 'raw'
            and table_name = 'sra'
        """).fetchone()[0]

        print(f"[INFO] SRA Rows: {row_count:,}")
        print(f"[INFO] SRA Columns: {column_count}")



    finally:
        con.close()

    print("[DONE] NCBI imported successfully")


if __name__ == "__main__":
    main()



                                   
    
