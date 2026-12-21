import os

# samtools quickcheck on every BAM the later modules read: the STAR output when
# STAR is on, the design table's bam_file paths when it is off. It reads the
# header and the end-of-file marker, so a truncated BAM, which samtools index
# can still accept with only a warning, stops the run in module 00 instead of
# passing silently into modules 01 and 02. For BAMs from the design table it
# also requires the .bai those modules expect next to each BAM. The BAMs are
# only read; the flags are written under results_dir. check_bams: False
# turns the check off.
CHECK_BAMS = config.get("check_bams", True)
BAM_CHECK_DIR = os.path.join(R0_REF, "bam_check")

def bam_check_flag(wildcards):
	if not CHECK_BAMS:
		return []
	return os.path.join(BAM_CHECK_DIR, f"{wildcards.sample}.ok")

def bam_check_output():
	if not CHECK_BAMS:
		return []
	return expand(os.path.join(BAM_CHECK_DIR, "{sample}.ok"), sample=SAMPLES)

if star_active:
	_bam_fix = "Delete it and rerun to align {wildcards.sample} again."
	_bai_check = ""
else:
	_bam_fix = ("It is the bam_file of {wildcards.sample} in the design table: "
		"regenerate it, or point bam_file at a good copy.")
	_bai_check = (
		" && {{ [ -s {input.bam}.bai ] || "
		"{{ echo 'Missing index: {input.bam}.bai (the bam_file of {wildcards.sample} in the design table). "
		"Index the BAM with samtools index, or point bam_file at an indexed copy.' | tee -a {log} >&2; exit 1; }}; }}"
	)

rule check_bam:
	input:
		bam=lambda wildcards: annot.loc[wildcards.sample, "bam_file"],
	output:
		touch(os.path.join(BAM_CHECK_DIR, "{sample}.ok")),
	wildcard_constraints:
		sample="|".join(SAMPLES),
	log:
		"logs/bam_check/{sample}.log",
	conda:
		"../../../../envs/genomic_utils.yaml"
	shell:
		"{{ samtools quickcheck -v {input.bam} > {log} 2>&1 || "
		"{{ echo 'samtools quickcheck failed: {input.bam} is truncated or not a valid BAM. "
		+ _bam_fix + "' | tee -a {log} >&2; exit 1; }}; }}"
		+ _bai_check
