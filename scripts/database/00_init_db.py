#!/usr/bin/env python3

# This is a script to initialize DB

import duckdb
import argparse
from pathlib import Path

def main():
    parser = argparse.ArgumentParser(
        description = "Initialiaze GenOP DB"
    )

    parser.add_argument(
        "--db",
        default = "database/genop.duckdb",
        help = "Path to DuckDB database"
    )

    args = parser.parse_args()

    #-------------------------------------------

    db_path = Path(args.db)
    
    # Make sure that path exists
    db_path.parent.mkdir(
        parents = True,
        exist_ok = True
    )
    
    print(f"[INFO] Database: {db_path}")

    #-------------------------------------------
    # Connection obj
    con = duckdb.connect(str(db_path))
    # It creates DB if not there, opens it of exists
    # With con obj, run SQL
    
    #con.execute("CREATE SCHEMA IF NOT EXISTS raw")
    #con.execute("CREATE SCHEMA IF NOT EXISTS core")
    #con.execute("CREATE SCHEMA IF NOT EXISTS analysis")
    #con.execute("CREATE SCHEMA IF NOT EXISTS meta")
    try:

        schemas = ["raw", "core", "analysis", "meta"]

        for schema in schemas:
            con.execute(f"CREATE SCHEMA IF NOT EXISTS {schema}")
            print(f"[INFO] Schema ready: {schema}")

    finally:
        con.close()

    print("[DONE] Database initialized")


if __name__ == "__main__":
    main()
