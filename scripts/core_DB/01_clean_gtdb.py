#!/usr/bin/env python3

import argparse
from pathlib import Path
import sys
import duckdb

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--db', required=True, type=Path)
    p.add_argument('--source', help='Raw table name; auto-detected if unique')
    p.add_argument('--keep-all', action='store_true', help='Keep extra raw columns')
    args = p.parse_args()
    if not args.db.is_file():
        p.error(f'Database does not exist: {args.db}')
    con = duckdb.connect(str(args.db))
    try:
        con.execute('BEGIN TRANSACTION')
        build(con, args.source, args.keep_all)
        con.execute('COMMIT')
    except Exception as exc:
        con.execute('ROLLBACK')
        print(f'[ERROR] {exc}', file=sys.stderr)
        return 1
    finally:
        con.close()
    return 0


if __name__ == '__main__':
    sys.exit(main())
