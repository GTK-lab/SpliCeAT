# Tests

SpliCeAT has two kinds of tests. Both protect the rules fixed in December 2026
(see [CHANGELOG.md](../CHANGELOG.md)), so that a later change cannot quietly
undo one of them.

| Kind | What it checks | Data | Runs |
|---|---|---|---|
| Unit tests (`tests/run_tests.sh`) | each rule's logic on small, hand-made cases | synthetic, in this repository | on every pull request (GitHub Actions) and locally |
| Regression check (`tests/regression/`) | module 02 on a real dataset gives the recorded results | a complete earlier run, outside the repository | by hand, before merging changes to module 02 |

## Unit tests

```bash
bash tests/run_tests.sh
```

The first run builds three conda environments under `tests/.envs/`, taking
several minutes. Each comes from the pipeline's own environment file plus
`r-testthat`, so the tests use the same packages as the pipeline. The
environments are rebuilt automatically when those files change. The script
needs `mamba`, `micromamba` or `conda` on `PATH`.

| Test file | Environment | Covers |
|---|---|---|
| `testthat/test-reference-match.R` | `for_R` | removal of novel transcripts identical to a reference transcript ([docs/reference_match.md](../docs/reference_match.md)) |
| `testthat/test-gene-assignment.R` | `for_R` | gene assignment of novel transcripts ([docs/gene_assignment.md](../docs/gene_assignment.md)) |
| `testthat/test-ir-filter.R` | `for_R` | the five intron-retention filter modes ([docs/intron_retention_filter.md](../docs/intron_retention_filter.md)) |
| `testthat/test-consensus-sign.R` | `for_R` | the same-dPSI-sign rule for direct junction-junction and IR-IR matches, with `granges_consensus.R` run end to end |
| `testthat/test-ir-junction-match.R` | `for_R` | IR calls supported by a LeafCutter or MAJIQ junction with the opposite sign, and credit back to LeafCutter only ([docs/ir_junction_match.md](../docs/ir_junction_match.md)) |
| `testthat/test-intronic-terminus.R` | `for_R` | the novelty report's intronic-terminus label ([docs/intronic_terminus.md](../docs/intronic_terminus.md)) |
| `testthat/test-sleuth-inputs.R` | `sleuth` | cleaned h5 copies, design pairing and group names, plus `sleuth.R` run end to end ([docs/de_analysis.md](../docs/de_analysis.md)) |
| `test_samples_table.py` | `base` | `results/samples.tsv` follows the design table and is left untouched when nothing changed |
| `test_stringtie_failures.py` | `base` | a StringTie failure or a cut-off GTF stops its rule; a run without warnings does not |
| `test_*.py` | `base` | the pipeline's Python scripts, with pytest; any file matching this name is picked up, except those run in `genomic_utils` |
| `test_filter_annotation.py` | `genomic_utils` | the guide filter of module 00 (needs gffutils) |
| `test_transcript_sequences.sh` | `genomic_utils` | transcript sequences for the kallisto index ([docs/reference_transcriptome.md](../docs/reference_transcriptome.md)) |

The logic under test lives in small helper files that the pipeline scripts
also use, so the tests and the pipeline run the same code:

- `workflow/modules/02_augment_transcriptome/workflow/scripts/lib/` (gene assignment, intron-retention filter)
- `workflow/modules/03_de_analysis/workflow/scripts/lib/`
- `workflow/modules/02_augment_transcriptome/workflow/scripts/transcript_sequences.sh`

`testthat/helper-snakemake.R` provides a stand-in for Snakemake's
`snakemake` object, so a whole pipeline script can be run in a test.

### Fixtures

`fixtures/sleuth/` holds six simulated samples quantified by kallisto, with
mixed-case sample names, Ensembl-style IDs that carry header text and
versions, and one MSTRG transcript. Rebuild it with
`bash tests/fixtures/sleuth/make_fixture.sh`, with `kallisto` and `python3`
on `PATH`. It is generated with a fixed random seed.

## Regression check on a real dataset

`tests/regression/module02_regression.sh` reruns module 02 from the
per-tool event tables onwards: `gene_consensus`, `granges_consensus`,
`gtf_consensus`, `collapse_transcripts` and `get_novel_sequence`. It works in
a new folder, on the inputs of a complete earlier run, which is never
written to. From that run it takes the per-tool tables
(`masterlists/*_lsvs_final.tsv`), the StringTie assemblies and the reference.
The consensus tables are rebuilt, so a change to the consensus rules (for
example how Whippet exons support MAJIQ or LeafCutter junctions) is caught.
It then compares summary metrics with a recorded file. The metrics are
counts, plus checksums of the sorted consensus events, transcripts, events
per transcript and gene assignments, so a change in which transcripts are
kept is caught even when the counts stay the same.

It does not cover modules 00 and 01 (reference, guide filter, alignment and
the splicing tools) or `generate_masterlists`; checking those needs a full
rerun.

```bash
tests/regression/module02_regression.sh \
    --source-results <results folder of a complete run> \
    --config <config used for that run> \
    --workdir <new empty folder> \
    --expected tests/regression/expected/<dataset>.tsv
```

`--record` writes the metrics instead of comparing them. Use it to create
the expectation for a new dataset, or to update one after an intended
change, and explain the change in the commit. Extra snakemake arguments, for
example `--conda-prefix`, go in the `SNAKEMAKE_EXTRA` environment variable.
A run takes about 30 minutes with four extra IR modes and needs network
access for biomaRt.

Recorded expectations:

| File | Dataset |
|---|---|
| `expected/cortex_irfinder_event.tsv` | mouse cortex, 8 samples, IRFinder on, event-level consensus, Ensembl 115, GENCODE Basic guide. The source run is a full run of modules 00–03 on commit `d506b20`. Recorded with `--extra-ir-modes "legacy strict annotation_aware annotation_aware_per_intron"`, so pass that option when checking against it |

The dataset itself is not in the repository; ask the lab for its location.
