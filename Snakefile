# Trying to write snakefile by myself (no AI, it will come here later)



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
		ani_cl="pg4_ANI_clustering.tsv.gz",
		excluded="pg4_excluded_genomes.txt.gz",
		ncbi_tax="pg4_ncbi_taxonomy.tsv.gz",
		gtdb_cons="pg4_consensus_gtdb_taxonomy_per_ani_cluster.tsv.gz",
		important="pg4_highly_important_strains.tsv.gz",
		repre="pg4_representatives_for_each_ANI_cluster.tsv.gz"
	log:
		"logs/pg4/download_pg4.log"
	shell:
		"./scripts/download/01_download_progenomes.sh > {log} 2>&1"
