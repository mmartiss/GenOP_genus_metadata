# Trying to write snakefile by myself (no AI, it will come here later)



rule download_gtdb:
	input:
	output:
		bacteria="data/gtdb/bac120_metadata.tsv.gz",
		archaea="data/gtdb/ar53_metadata.tsv.gz"
	log:
		"logs/gtdb/download_gtdb.log"
	shell:
		"./scripts/download/00_download_gtdb.sh"
