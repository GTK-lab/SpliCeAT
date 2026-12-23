from snakemake.utils import validate
import pandas as pd
import os
import yaml
import shutil
import sys
from io import StringIO
from pathlib import Path

PROJECT_ROOT = config["pipeline_dir"]
results_base = config.get("results_dir") or PROJECT_ROOT
RESULTS_DIR = os.path.join(results_base, "results")

# Scratch space for jobs that write large temporary files (STAR sorting).
# Passed to those rules as the tmpdir resource, so Snakemake creates it and
# sets TMPDIR for the job. Default: <results_dir>/tmp, on the same disk as the
# results rather than the node's own /tmp, which may be small or shared.
TMP_DIR = config.get("tmp_dir") or os.path.join(results_base, "tmp")

# in augment_transcriptome Snakefile
OVERLAP_MODE = "_event_mode" if config["experiment"]["event_overlap"] else "_gene_mode"

# result directories
R0_REF = os.path.join(RESULTS_DIR, "r0_get_ref")
R1_DS = os.path.join(RESULTS_DIR, "r1_ds_detection")
R2_AT = os.path.join(RESULTS_DIR, f"r2_augment_transcriptome_{OVERLAP_MODE}")
R3_DE = os.path.join(RESULTS_DIR, f"r3_de_analysis_{OVERLAP_MODE}")

# for reference files
RF_DIR = os.path.join(R0_REF, config['ref']['species'])
STR_DIR = os.path.join(R0_REF, "STAR")

# for ds_detection
LC_DIR = os.path.join(R1_DS, "leafcutter")
RT_DIR = os.path.join(R1_DS, "regtools")
MJ_DIR = os.path.join(R1_DS, "majiq")
WP_DIR = os.path.join(R1_DS, "whippet")
IR_DIR = os.path.join(R1_DS, "irfinder")

# for de_analysis
KQ_DIR = os.path.join(R3_DE, "kallisto_quant_out")
SL_DIR = os.path.join(R3_DE, "sleuth")

# config resolve pathnames
original_design_path = os.path.join(PROJECT_ROOT,'config',config["samples"])
original_df=pd.read_csv(original_design_path, sep="\t", dtype=str, comment="#")

star_active = config.get('STAR', {}).get('activate', False)
samples_full_path = os.path.join(RESULTS_DIR, "samples.tsv")

def read_table(path):
	return pd.read_csv(path, sep="\t", dtype=str, comment="#")

# The design table, plus the bam_file column for STAR's own alignments.
def samples_from_design():
	if star_active and 'bam_file' in original_df.columns:
		raise ValueError(
			"\n[Metadata Error]: Inconsistent input files- STAR is enabled ('activate: true'), but the 'bam_file' column already exists in design.tsv. To use your own BAMs please disable STAR in the config. To use STAR, remove the 'bam_file' column."
		)
	if not star_active and 'bam_file' not in original_df.columns:
		raise ValueError(
			"\n[Metadata Error]: Inconsistent input files- STAR is disabled ('activate: false') in config.yaml, but design.tsv is missing the required 'bam_file' column. Please provide paths or enable STAR."
		)
	df = original_df.copy()
	if star_active:
		df['bam_file'] = [
			os.path.join(STR_DIR, "aligned_BAM", f"{s}_Aligned.sortedByCoord.out.bam")
			for s in df['sample_name']
		]
	return df

# results/samples.tsv follows the design table. It is rewritten only when its
# content changes: rules use it as input, so a new timestamp reruns them.
# Snakemake parses this file again for every job; those parses read the table
# as it was when the run started, so an edit during a run waits for the next.
if getattr(workflow, "is_main_process", True) or not os.path.exists(samples_full_path):
	new_text = samples_from_design().to_csv(sep="\t", index=False)
	is_new = not os.path.exists(samples_full_path)
	if is_new or not read_table(samples_full_path).equals(read_table(StringIO(new_text))):
		os.makedirs(RESULTS_DIR, exist_ok=True)
		with open(samples_full_path + ".tmp", "w") as f:
			f.write(new_text)
		os.replace(samples_full_path + ".tmp", samples_full_path)
		if not is_new:
			print(f"The design table changed: updated {samples_full_path}", file=sys.stderr)

sample_file_df = read_table(samples_full_path)

annot = sample_file_df.set_index("sample_name", drop=False)

annot['bam_dirs']= [str(f.parent) for f in [ Path(f) for f in annot['bam_file'] ]]
annot['bam_stem'] = [str(f.stem) for f in [ Path(f) for f in annot['bam_file'] ]]  # .stem removes the extension

SAMPLES = annot["sample_name"].tolist() # list of all sample names
GROUPS = config["experiment"]["groups"]
# list of comparison groups

# convert annot into dictionary for parametrization of rules, by deduplicating by sample_name (should only differ by bam_file)
samples = annot.to_dict(orient="index")

bam_files = list(annot['bam_file'])

def get_sample_name(wildcards):
	return annot.loc[wildcards.sample, "sample_name"]

# fasta file name lists
def get_fq1(wildcards):
	return annot.loc[wildcards.sample, "fq1"]

def get_fq2(wildcards):
	return annot.loc[wildcards.sample, "fq2"]

def get_fastq_files(wildcards):
	return {
		"read1": annot.loc[wildcards.sample, "fq1"],
		"read2": annot.loc[wildcards.sample, "fq2"]
	}

def get_bam(wildcards):
	return annot.loc[wildcards.sample, "bam_file"]

def get_bam_stem(wildcards):
	return annot.loc[wildcards.sample, "bam_stem"]

def get_group(wildcards):
	return annot.loc[wildcards.sample, "group"]

def sample_for_group(group):
	return list(annot[annot['group'] == group].index)

def bamfiles_for_group(group):
	return list(annot[annot['group'] == group]['bam_file'])

def bamfiles_for_groups(groups):
	return [bamfiles_for_group(group) for group in groups]

def bamstems_for_group(group):
	return list(annot[annot['group'] == group]['bam_stem'])

def bamstems_for_groups(groups):
	return [bamstems_for_group(group) for group in groups]

ds_det_output = [
	os.path.join(MJ_DIR,f"majiq_expanded_{'-'.join(GROUPS)}.deltapsi.tsv"),
	os.path.join(WP_DIR, "whippet_delta_psi.diff"),
	os.path.join(LC_DIR, "leafcutter_lsvs.tsv"),
	os.path.join(IR_DIR, "irfinder_lsvs.tsv")
]

# for augment_transcriptome
AT_DIR = os.path.join(R2_AT, "augmented_transcriptome")
TM_DIR = os.path.join(R2_AT, "transcript_mapping")
ST_DIR = os.path.join(R2_AT, "stringtie_assemblies")
ML_DIR = os.path.join(R2_AT, "masterlists")


