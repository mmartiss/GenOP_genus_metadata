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






