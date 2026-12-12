#!/usr/bin/env python3

# Importing GTDB data into raw schema

import argparse
from pathlib import Path
import duckdb

def main():
    
    parser = argparse.Argumentparser(
        description = "Import GTDB metadata into DB"
    )
    
    parser.add_argument("--db", required = True, default = "database/genop.duckdb")

    parser.add_argument("--input", required = True, default = "data/gtdb/bac120_metadata.tsv.gz")

    parser.add_argument("--limit", type = int, default = None)

    args = parser.parse_args()

    #--------------------------------------------------

    db_path = Path(args.db)
    input_path = Path(args.input)


    if not db_path.is_file():
        raise FileNotFoundError(db_path)

    if not input_path.is_file():
        raise FileNotFoundError(input_path)


    

