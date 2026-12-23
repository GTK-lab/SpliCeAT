<p align="center">
  <img src="images/Logo.png">
</p>

# SpliCeAT: Integrated pipeline for detection and quantification of aberrant transcripts with novel splicing events

This repository contains the following Snakemake pipelines and scripts, to be run in this order:
1. Preparatory Step (`00_get_ref`) [^1]
2. Differential splicing detection (`01_ds_detection`)
3. Generation of augmented transcriptome (`02_augment_transcriptome`)
4. Differential expression analysis (`03_de_analysis`)

<p align="center">
  <img src="images/Workflow.png" width="550">
</p>

### Pipeline Structure
```
SpliCeAT/
├── config/
├── workflow/
│   ├── common_rules/
│   ├── envs/
│   └── modules/
│       ├── Snakefile
│       ├── 00_get_ref/
│       │   ├── workflow
│       │   │   ├── Snakefile
│       │   │   ├── rules/
│       │   │   └── scripts/
│       │   └── logs
│       ├── 01_ds_detection/
│       │   ├── workflow/
│       │   │   ├── Snakefile
│       │   │   ├── rules/
│       │   │   └── scripts/
│       │   └── logs/
│       ├── 02_augment_transcriptome/
│       │   ├── workflow/
│       │   │   ├── Snakefile
│       │   │   ├── rules/
│       │   │   └── scripts/
│       │   └── logs/
│       └── 03_de_analysis/
│           ├── workflow/
│           │   ├── Snakefile
│           │   ├── rules/
│           │   └── scripts/
│           └── logs/
└── results/
    ├── samples.tsv
    ├── r0_get_ref/
    ├── r1_ds_detection/
    ├── r2_augment_transcriptome/
    └── r3_de_analysis/
```

Each module can be run seperately from its specific folder or from the master Snakefile (improvements pending) within the `modules` folder. Module specific snakefiles are designed to run from outside the corresponding workflow directories to avoid path conflicts.

### Documentation
Details of specific pipeline behaviour, including what changed in December 2026 and why:
- [docs/reference_transcriptome.md](docs/reference_transcriptome.md): which transcripts the kallisto index contains, and how it is built
- [docs/reference_match.md](docs/reference_match.md): why novel transcripts identical to a reference transcript are removed
- [docs/gene_assignment.md](docs/gene_assignment.md): how each novel transcript is assigned to a gene in the t2g tables
- [docs/intron_retention_filter.md](docs/intron_retention_filter.md): the `experiment.ir_filter_mode` setting for removing novel transcripts with unsupported intron retention
- [docs/de_analysis.md](docs/de_analysis.md): how kallisto output and the design reach sleuth
- [docs/ir_junction_match.md](docs/ir_junction_match.md): how a MAJIQ or LeafCutter junction supports an intron-retention call, and a known limitation
- [docs/sensitivity.md](docs/sensitivity.md): how many events and transcripts are found at small splicing changes (dPSI 0.25), and where transcripts are lost
- [tests/README.md](tests/README.md): unit tests (`bash tests/run_tests.sh`) and the regression check on a real dataset
- [CHANGELOG.md](CHANGELOG.md): changes that affect results, with their effect on the cortex test data

### What you need *before* starting:
- FASTQ sample files of 2 conditions (control & treatment), preprocessed [^2]
- BAM files aligned to Ensembl references using STAR, indexed using samtools [^3]

## Start here:
### Download repo
```
git clone https://github.com/GTK-lab/SpliCeAT.git
```

###  Experiment Design File
- Place your `design.tsv` in the `config` directory
- Each sample must specify the paired fastq files
- If alignment has been done prior to running the pipeline (`STAR activate: False`), then an additional column (`bam_file`) must be present containing paths of the resultant alignment files [^4]
- The pipeline supports pairwise comparison, so the `group` column should specify two groups (e.g., control and treatment).
- The two group names can be anything, as long as `experiment.groups` in the config lists the same names. The first is the baseline: effects are second group minus first.
- The pipeline copies the design to `results/samples.tsv` and updates that copy when the design changes, so the next run redoes the steps the change affects. Edits made while a run is in progress take effect in the next run.

An example experiment design file is in `config/design.tsv`

| sample_name | group   | fq1                         | fq2                         | bam_file                               |
| ----------- | ------- | --------------------------- | --------------------------- | -------------------------------------- |
| CTX_104     | treated | /path_to_fq/CTX_104_1.fq.gz | /path_to_fq/CTX_104_2.fq.gz | /path_to_bam/CTX_104.sortedByCoord.bam |
| CTX_108     | treated | /path_to_fq/CTX_108_1.fq.gz | /path_to_fq/CTX_108_2.fq.gz | /path_to_bam/CTX_108.sortedByCoord.bam |
| CTX_120     | control | /path_to_fq/CTX_120_1.fq.gz | /path_to_fq/CTX_120_2.fq.gz | /path_to_bam/CTX_120.sortedByCoord.bam |
| CTX_125     | control | /path_to_fq/CTX_125_1.fq.gz | /path_to_fq/CTX_125_2.fq.gz | /path_to_bam/CTX_125.sortedByCoord.bam |
| CTX_128     | treated | /path_to_fq/CTX_128_1.fq.gz | /path_to_fq/CTX_128_2.fq.gz | /path_to_bam/CTX_128.sortedByCoord.bam |
| CTX_147     | control | /path_to_fq/CTX_147_1.fq.gz | /path_to_fq/CTX_147_2.fq.gz | /path_to_bam/CTX_147.sortedByCoord.bam |
| CTX_148     | control | /path_to_fq/CTX_148_1.fq.gz | /path_to_fq/CTX_148_2.fq.gz | /path_to_bam/CTX_148.sortedByCoord.bam |
| CTX_154     | treated | /path_to_fq/CTX_154_1.fq.gz | /path_to_fq/CTX_154_2.fq.gz | /path_to_bam/CTX_154.sortedByCoord.bam |


### Configuration File
- An example configuration file is provided in the `config/config.yaml`.
- Each of the underlying tools can be skipped by specifying `activate: False`.
- The absolute path of the pipeline must be specified by the user
- In order to run majiq you must provide the location of a **valid majiq license file**
- `ir_filter_mode` (`legacy`, `strict`, `annotation_aware`, `annotation_aware_per_intron` or `annotation_aware_per_region`; default `annotation_aware_per_region`) sets how novel transcripts with an unsupported retained intron are removed. See [docs/intron_retention_filter.md](docs/intron_retention_filter.md).
- The default mode of tool consensus is set to check for event level overlapping. Set `event_overlap: False` to obtain gene level overlap between splicing event detection tools.
- The absolute path of the results directory can be specified by the user, if no input is provided, results will be stored in the pipeline directory.
- `tmp_dir` sets where STAR writes its temporary files (`TMPDIR` for the STAR index and alignment jobs). If empty, it is `tmp/` under the results directory. Choose a disk with room for the sorting of one sample's alignments, not a small or shared `/tmp`: STAR can run out of space there and leave a truncated BAM.
- `check_bams` (default `True`): module 00 checks every BAM with `samtools quickcheck` before module 01 runs: STAR's BAMs after alignment and before indexing, or, with STAR off, the `bam_file` paths of the design table, which must also have their `.bai` next to them. A truncated or invalid BAM, or a missing index, stops the run with a message naming the file. The BAMs are only read. Set `check_bams: False` to skip the check.

### Run Snakemake Pipeline

The workflow is configured to use conda, which should download and configure all of the needed environments. If you are using Snakemake > 4.8.0, then you can run the workflow in a combination of conda and conainers as described in [Ad-hoc combination of Conda package management with containers](https://snakemake.readthedocs.io/en/stable/snakefiles/deployment.html#ad-hoc-combination-of-conda-package-management-with-containers)

Execute a Snakemake dry run with

```bash
snakemake -np
```

to check the parameters of the run. Once ready to run, execute

```bash
snakemake --use-conda --cores 24
```

[^1]: This step isn't required if user is providing their own reference files. This would require modifications to be made (at the user's discretion) to the Snakemake rules that require the corresponding references.

[^2]: Majiq does not tolerate ambiguous bases(N) in the BAM or Fasta files. Appropriate trimming and filtering might need to be performed using [Trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic) or [Fastp](https://github.com/OpenGene/fastp) to remove reads containing these bases prior to running this pipeline.

[^3]: The required BAM files can be generated by the preparatory module by setting `STAR activate:` to `True` and running the preparatory step.

[^4]: The pipelines expect RNA-seq alignments/BAM files to be labelled as `sample_Aligned.sortedByCoord.out.bam` (STAR output format). Nevertheless, modifications can be made (at the user's discretion) in the Snakemake rules to account for alignments generated by other tools (e.g. HISAT2). Also note that the corresponding indexed file (`sample_Aligned.sortedByCoord.out.bam.bai`) must be present in the same folder as the bam files.
