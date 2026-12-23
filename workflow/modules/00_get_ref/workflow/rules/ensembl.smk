## ensembl.smk
## download relevant reference files from ensembl ftp server

# reference genome fasta
rule get_dna_zipped:
	output:
		genome_file_path(),
	params:
		species=config["ref"]["species"],
		datatype="dna",
		build=config["ref"]["build"],
		release=config["ref"]["ensembl_release"],
	log:
		"logs/get_genome.log",
	cache: "omit-software"
	wrapper:
		"v5.10.0/bio/reference/ensembl-sequence"

# (No transcriptome FASTA is downloaded. Module 02 extracts every transcript
# sequence for the kallisto index from the genome FASTA and the augmented GTF
# with gffread; see docs/reference_transcriptome.md. Before Dec 2026 the
# Ensembl CDS FASTA was downloaded here and used for the index.)

# reference gtf
rule get_gtf_zipped:
	output:
		gtf_file_path(),
	params:
		species=config["ref"]["species"],
		build=config["ref"]["build"],
		release=config["ref"]["ensembl_release"],
		flavor=config["ref"]["flavor"],
	log:
		"logs/get_gtf_gzipped.log",
	cache: "omit-software"
	wrapper:
		"v5.10.0/bio/reference/ensembl-annotation"

# reference gff3. Kept, not temp(): make_annotation_db reads it, and when that
# rule reruns (for example because a fresh checkout gives its script a newer
# timestamp) a deleted GFF3 would be downloaded again. 38 MB for mouse, 84 MB
# for human (Ensembl 115).
rule get_gff3_zipped:
	output:
		gff3_file_path(),
	params:
		species=config["ref"]["species"],
		build=config["ref"]["build"],
		release=config["ref"]["ensembl_release"],
	log:
		"logs/get_gff3_gzipped.log",
	cache: "omit-software"
	wrapper:
		"v5.10.0/bio/reference/ensembl-annotation"

# indexing gff
rule make_annotation_db:
	input:
		gff3_file_path(),
	output:
		annotation_db_path(),
	log:
		"logs/annotation_db.log",
	conda:
		"../../../../envs/genomic_utils.yaml"
	script:
		"../scripts/make_annotation_db.py"

# filtering downloaded gff
rule make_filtered_gff:
	input:
		annotation_db_path(),
	params:
		biotype=config['experiment']['biotype'],
		transcript_biotype_filter = config['experiment'].get('transcript_biotype_filter', True),
		transcript_filter = config['experiment'].get('transcript_filter', 'gencode_basic'),
		# only used when transcript_filter is "tsl"
		max_support_level = config['experiment'].get('max_transcript_support_level'),
		# named in the error message if no transcript passes the filter
		ensembl_release = config['ref']['ensembl_release'],
	output:
		gff3_file_path(filtered=True,gz=False)
	conda:
		"../../../../envs/genomic_utils.yaml"
	log:
		"logs/filter_gff.log"
	script:
		"../scripts/filter_annotation_to_gff.py"

# filtered gff -> filtered gff
rule make_filtered_gtf:
	input:
		gff3_file_path(filtered=True,gz=False),
	output:
		gtf_file_path(filtered=True),
	conda:
		"../../../../envs/genomic_utils.yaml",
	log:
		"logs/filter_gtf.log"
	shell:
		"gffread {input} -T | bgzip > {output} 2>{log}"
