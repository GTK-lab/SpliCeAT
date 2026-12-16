# False-novel transcript report (reporting only; changes no existing output).
# Spec: Claude/tasks/01_novelty_report.md (decision brief section 9).
#
# Classifies every MSTRG transcript at two checkpoints (after stringtie_merge and
# after gtf_consensus) against the UNFILTERED reference GTF of the pinned Ensembl
# release, so numbers stay comparable whatever annotation the pipeline uses.
#
# Not part of `rule all`: module 02's .done (and so DE) never waits for the report.
# Run it on request, e.g. from the module dir, without recomputing upstream steps:
#   snakemake -n novelty_report_all --allowed-rules novelty_compare novelty_report
import os

NR_DIR = os.path.join(AT_DIR, "novelty_report")
NR_WORK = os.path.join(NR_DIR, "work")

NOVELTY_REPORT_OUTPUTS = [
	os.path.join(NR_DIR, "novelty_transcripts.tsv"),
	os.path.join(NR_DIR, "novelty_events.tsv"),
	os.path.join(NR_DIR, "identical_sequences.tsv"),
	os.path.join(NR_DIR, "novelty_summary.tsv"),
	os.path.join(NR_DIR, "run_info.txt"),
]

# gffcompare per checkpoint and sequence hashes (shell tools only).
# Query GTFs are copied into the work dir first: gffcompare writes .tmap/.refmap
# next to the query file, and the original results must stay untouched.
rule novelty_compare:
	input:
		merged=os.path.join(ST_DIR, "stringtie_assembly.gtf"),
		final=os.path.join(AT_DIR, "consensus_novel_transcripts.gtf"),
		reference_gtf=gtf_file_path(filtered=False, gz=False),
		genome=genome_file_path(gz=False, dna=True)
	output:
		merged_tmap=os.path.join(NR_WORK, "merged.tmap"),
		final_tmap=os.path.join(NR_WORK, "final.tmap"),
		final_md5=os.path.join(NR_WORK, "final_md5.tsv"),
		ref_md5=os.path.join(NR_WORK, "reference_md5.tsv"),
		versions=os.path.join(NR_WORK, "tool_versions.txt")
	params:
		work=NR_WORK,
		md5_script=os.path.join(workflow.basedir, "scripts", "fasta_md5.py")
	log:
		"logs/novelty_report/novelty_compare.log"
	conda:
		"../../../../envs/novelty_tools.yaml"
	shell:
		"""
		set -euo pipefail
		exec > {log} 2>&1
		mkdir -p {params.work}
		# no `cd`: every path stays relative to the Snakemake working directory.
		# gffcompare writes .tmap/.refmap next to the QUERY file, so the query is copied into
		# the work dir first (the original results are never written to).
		for cp in merged final; do
			if [ "$cp" = merged ]; then src={input.merged}; else src={input.final}; fi
			q={params.work}/$cp.query.gtf
			cp "$src" "$q"
			# -K: keep redundant reference transcripts, so an '=' match can name the guide copy
			gffcompare -K -r {input.reference_gtf} -o {params.work}/gffcmp_$cp "$q"
			mv {params.work}/gffcmp_$cp.$cp.query.gtf.tmap {params.work}/$cp.tmap
			rm -f {params.work}/gffcmp_$cp.$cp.query.gtf.refmap "$q"
		done
		gffread -w {params.work}/final.fa -g {input.genome} {input.final}
		python3 {params.md5_script} {params.work}/final.fa {output.final_md5}
		gffread -w {params.work}/reference.fa -g {input.genome} {input.reference_gtf}
		python3 {params.md5_script} {params.work}/reference.fa {output.ref_md5}
		rm -f {params.work}/final.fa {params.work}/reference.fa
		{{
			printf "gffcompare_version\\t%s\\n" "$(gffcompare --version 2>&1 | head -1)"
			printf "gffcompare_options\\t-K\\n"
			printf "gffread_version\\t%s\\n" "$(gffread --version 2>&1 | head -1)"
		}} > {output.versions}
		"""

rule novelty_report:
	input:
		merged=os.path.join(ST_DIR, "stringtie_assembly.gtf"),
		final=os.path.join(AT_DIR, "consensus_novel_transcripts.gtf"),
		reference_gtf=gtf_file_path(filtered=False, gz=False),
		guide_gtf=gtf_file_path(filtered=True, gz=False),
		consensus_events=get_consensus_input,
		merged_tmap=rules.novelty_compare.output.merged_tmap,
		final_tmap=rules.novelty_compare.output.final_tmap,
		final_md5=rules.novelty_compare.output.final_md5,
		ref_md5=rules.novelty_compare.output.ref_md5,
		versions=rules.novelty_compare.output.versions
	output:
		transcripts=NOVELTY_REPORT_OUTPUTS[0],
		events=NOVELTY_REPORT_OUTPUTS[1],
		identical=NOVELTY_REPORT_OUTPUTS[2],
		summary=NOVELTY_REPORT_OUTPUTS[3],
		run_info=NOVELTY_REPORT_OUTPUTS[4]
	params:
		overlap_type=config["experiment"].get("event_overlap", True),
		species=config["ref"]["species"],
		build=config["ref"]["build"],
		ensembl_release=config["ref"]["ensembl_release"],
		biotype=config["experiment"].get("biotype", "NA"),
		transcript_biotype_filter=config["experiment"].get("transcript_biotype_filter", True),
		transcript_filter=config["experiment"].get("transcript_filter", "gencode_basic"),
		max_tsl=(config["experiment"].get("max_transcript_support_level", "NA")
			if config["experiment"].get("transcript_filter", "gencode_basic") == "tsl" else "not used"),
		reference_name=os.path.basename(gtf_file_path(filtered=False, gz=False)),
	log:
		"logs/novelty_report/novelty_report.log"
	conda:
		"../../../../envs/for_R.yaml"
	script:
		"../scripts/novelty_report.R"

# Target rule for the report (kept out of `rule all`, see top of file)
rule novelty_report_all:
	input:
		NOVELTY_REPORT_OUTPUTS
