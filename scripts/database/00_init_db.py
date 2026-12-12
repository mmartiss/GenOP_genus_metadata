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
	
	#-------------------------------------------
	# Connection obj
	con = duckdb.connect(str(db_path))
    # It creates DB if not there, opens it of exists
    # With con obj, run SQL
    


