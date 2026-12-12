# Trying to write snakefile by myself (no AI, it will come here later)

configfile: "config/config.yaml"

rule download_gtdb:
	input:
	output:
		bacteria="data/gtdb/bac120_metadata.tsv.gz"
	log:
		"logs/gtdb/download_gtdb.log"
	shell:
		"./scripts/download/00_download_gtdb.sh > {log} 2>&1"

rule download_pg4:
	input:
	output:
		ani_cl="data/progenomes4/pg4_ANI_clustering.tsv.gz",
		excluded="data/progenomes4/pg4_excluded_genomes.txt.gz",
		ncbi_tax="data/progenomes4/pg4_ncbi_taxonomy.tsv.gz",
		gtdb_cons="data/progenomes4/pg4_consensus_gtdb_taxonomy_per_ani_cluster.tsv.gz",
		important="data/progenomes4/pg4_highly_important_strains.tsv.gz",
		repre="data/progenomes4/pg4_representatives_for_each_ANI_cluster.tsv.gz"
	log:
		"logs/pg4/download_pg4.log"
	shell:
		"./scripts/download/01_download_progenomes.sh > {log} 2>&1"

# Need to fix logging
rule download_ncbi:
	input:
	output:
		sra="data/ncbi/sra.tsv",
		bioproject="data/ncbi/bioproject.tsv"
	log:
		"logs/ncbi/download_ncbi.log"
	params:
		email=config["email"]
	#script:
	#	"scripts/download/02_download_ncbi.py"
	shell:
		"python scripts/download_02_download_ncbi.py --email {params.email:q} > {log} 2>&1"
