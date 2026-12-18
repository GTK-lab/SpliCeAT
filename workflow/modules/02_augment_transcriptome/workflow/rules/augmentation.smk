#transcriptome augmentation
import os

def get_consensus_input(wildcards):
    if config["experiment"].get("event_overlap", True):
        return rules.granges_consensus.output.consensus_events_LSVs #event level consensus
    else:
        return rules.gene_consensus.output.consensus_events #gene level consensus


rule generate_masterlists:
	input:
		majiq_in = os.path.join(MJ_DIR,f"majiq_expanded_{'-'.join(GROUPS)}.deltapsi.tsv"),
		whippet_in = os.path.join(WP_DIR, "whippet_delta_psi.diff"),
		leafcutter_in = os.path.join(LC_DIR, "leafcutter_lsvs.tsv"),
		irfinder_in = os.path.join(IR_DIR, "irfinder_lsvs.tsv")
	output:
		whippet_out = os.path.join(ML_DIR, "whippet_lsvs_final.tsv"),
		majiq_out = os.path.join(ML_DIR, "majiq_lsvs_final.tsv"),
		leafcutter_out = os.path.join(ML_DIR, "leafcutter_lsvs_final.tsv"),
		irfinder_out = os.path.join(ML_DIR, "irfinder_lsvs_final.tsv")
	params:
		masterlist_dir = ML_DIR,
		species = config["ref"]["species"],
		ensembl = config["ref"]["ensembl_release"]
	log:
		"logs/generate_masterlists.log"
	conda:
		"../../../../envs/for_R.yaml"
	script:
		"../scripts/generate_masterlists.R"

rule gene_consensus:
	input:
		whippet_ms = os.path.join(ML_DIR, "whippet_lsvs_final.tsv"),
		majiq_ms = os.path.join(ML_DIR, "majiq_lsvs_final.tsv"),
		leafcutter_ms = os.path.join(ML_DIR, "leafcutter_lsvs_final.tsv"),
		irfinder_ms = os.path.join(ML_DIR, "irfinder_lsvs_final.tsv")
	output:
		gene_consensus = os.path.join(ML_DIR, "consensus_genes_count.tsv"),
		consensus_events = os.path.join(ML_DIR, "consensus_genes_LSV.tsv")
	log:
		"logs/gene_consensus.log"
	conda:
		"../../../../envs/for_R.yaml"
	script:
		"../scripts/gene_consensus.R"

rule granges_consensus:
	input:
		consensus_events = os.path.join(ML_DIR, "consensus_genes_LSV.tsv")
	output:
		consensus_events_counts = os.path.join(ML_DIR, "consensus_granges_count.tsv"),
		consensus_events_LSVs = os.path.join(ML_DIR, "consensus_granges_LSV.tsv")
	log:
		"logs/granges_consensus.log"
	conda:
		"../../../../envs/for_R.yaml"
	script:
		"../scripts/granges_consensus.R"

rule gtf_consensus:
	input:
		consensus_events_LSVs = get_consensus_input,
		stringtie_gtf=os.path.join(ST_DIR,"stringtie_assembly.gtf"),
		reference_gtf=gtf_file_path(filtered=False,gz=False) #.gtf
	output:
		novel_gtf=os.path.join(AT_DIR,"consensus_novel_transcripts.gtf"),
		augmented_gtf=os.path.join(AT_DIR,"augmented_transcriptome.gtf"),
		validated_lsv_tsv= os.path.join(ML_DIR, "consensus_gtf_LSV.tsv"),
		novel_tx_events=os.path.join(AT_DIR,"novel_transcript_events.tsv"),
		reference_matches=os.path.join(AT_DIR,"novel_transcripts_matching_reference.tsv")
	params:
		overlap_type = config["experiment"].get("event_overlap", True),
		species = config["ref"]["species"],
		# how transcripts with an unsupported retained intron are filtered:
		# legacy | strict | annotation_aware | annotation_aware_per_intron |
		# annotation_aware_per_region. See docs/intron_retention_filter.md
		ir_filter_mode = config["experiment"].get("ir_filter_mode", "annotation_aware_per_region")
	log:
		"logs/gtf_consensus.log"
	conda:
		"../../../../envs/for_R.yaml"
	threads:
		4
	script:
		"../scripts/gtf_consensus.R"

rule collapse_transcripts:
	input:
		gtf_stringtie=os.path.join(ST_DIR,"stringtie_assembly.gtf"),
		gtf_novel_only=os.path.join(AT_DIR,"consensus_novel_transcripts.gtf"),
		novel_tx_events=os.path.join(AT_DIR,"novel_transcript_events.tsv")
	output:
		uncollapsed=os.path.join(TM_DIR,"t2g_augment_uncollapsed.csv"),
		collapsed=os.path.join(TM_DIR,"t2g_augment_collapsed.csv"),
		gene_assignment=os.path.join(TM_DIR,"novel_transcript_gene_assignment.tsv")
	log:
		"logs/collapse_transcripts.log"
	conda:
	   "../../../../envs/for_R.yaml"
	params:
		organism = config["ref"]["species"],
		ensembl=config["ref"]["ensembl_release"]
	threads:
		4
	script:
		"../scripts/collapse_transcripts.R"

# Transcript sequences for the kallisto index.
# The index is built from the augmented GTF written by gtf_consensus (the full,
# unfiltered Ensembl reference plus the kept novel transcripts), so the index
# contains exactly the transcripts of the augmented transcriptome, full length
# (UTRs included) and of every biotype. All sequences are extracted by gffread
# from the same genome FASTA. See docs/reference_transcriptome.md.
# (Before Dec 2026 the reference part was the Ensembl CDS FASTA: coding
# sequence only, so no UTRs and no non-coding transcripts.)
rule get_novel_sequence:
	input:
		augmented_gtf=os.path.join(AT_DIR,"augmented_transcriptome.gtf"),
		novel_gtf=os.path.join(AT_DIR,"consensus_novel_transcripts.gtf"),
		genome=genome_file_path(gz=False,dna=True),
	output:
		novel=os.path.join(TM_DIR,"consensus_novel_transcripts.fa"),
		merged=os.path.join(TM_DIR,"augmented_transcripts.fa")
	log:
		"logs/get_novel_sequence.log"
	conda:
		"../../../../envs/genomic_utils.yaml"
	threads:
		1
	params:
		script=os.path.join(workflow.basedir, "scripts", "transcript_sequences.sh"),
	shell:
		"bash {params.script} {input.genome} {input.novel_gtf} {input.augmented_gtf} "
		"{output.novel} {output.merged} > {log} 2>&1"
