# Trying to write snakefile by myself (no AI, it will come here later)



rule download_gtdb:
	input:
	output:
	log:
		"logs/download_gtdb/"
	shell:
		"./scripts/download/00_download_gtdb.sh"
