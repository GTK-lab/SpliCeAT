# Differential expression analysis (module 03): how samples reach sleuth

This page describes how `03_de_analysis/workflow/scripts/sleuth.R` prepares
kallisto output for sleuth. It covers two fixes made in December 2026: one to
the cleaned h5 copies and one to sample pairing. If you are reading sleuth
results from an earlier version, see "Results produced before this fix" below.

## What the script does before sleuth runs

1. **Finds each sample's kallisto output.** The list of samples comes from the
   rule's own inputs: one `abundance.tsv` per sample named in the design. The
   matching `abundance.h5` sits next to it. The script does not list the
   kallisto output folder, so leftover sample folders from earlier runs are
   never picked up. If any sample's `abundance.h5` is missing, the run stops
   and names the sample.
2. **Makes a cleaned copy of each h5 file.** It copies the file to
   `<kallisto_quant>_cleaned/<sample>/abundance.h5` and removes two kinds of
   trailing text from the transcript IDs in the copy:
   - everything after the first `|` (FASTA header text);
   - the Ensembl version suffix (`ENSMUST00000012345.3` becomes
     `ENSMUST00000012345`). StringTie IDs (`MSTRG.*`) are left alone, because
     their dot is part of the ID.

   This lets the IDs match the `target_id` column of the t2g tables. **Only the
   copy is changed.** kallisto's own `abundance.h5` stays exactly as kallisto
   wrote it.
3. **Pairs each design row with its sample's file by name.** The cleaned h5
   path for each row is built from that row's `sample_name`. Before pairing,
   the script checks that the design has no duplicate `sample_name` values and
   that the design and the kallisto inputs list exactly the same samples. If
   either check fails, the run stops with a message listing the samples
   involved.
4. **Takes the comparison from `experiment.groups`.** The first group is the
   baseline and the second is compared with it, so a positive `b_wald` means
   higher in the second group. If either name is missing from the design's
   `group` column, the run stops and lists the groups it found. (Before
   December 2026 the names `control` and `treated` were fixed in the script.)

## Why the fixes were needed

| Before (up to commit `5f705ed`) | Effect | Now |
|---|---|---|
| Cleaned IDs were written into kallisto's **original** `abundance.h5`, while sleuth read the copy made just before. | On the first run, sleuth read uncleaned IDs. In a test with kallisto 0.44.0 the first run crashed in `sleuth_prep`; the second run worked only because the first had rewritten kallisto's files. kallisto's output was rewritten on every run. | IDs are cleaned in the copy only. Repeated runs give byte-identical results, and kallisto's files are never changed. |
| Samples were paired with design rows **by position**: a directory listing of the cleaned folder against the design sorted by name. | A leftover sample folder made the two lists different lengths, which crashed the run. If the listing and the sort ordered names differently, for example through letter case under a different collation, samples would silently get the wrong condition. | Pairing is by name, and any mismatch stops the run with an explicit message. |

## Results produced before this fix

- **kallisto output folders** processed by an earlier version have had their
  `abundance.h5` transcript IDs rewritten. Counts and bootstraps are unchanged,
  but the files no longer match what kallisto wrote. Rerun `kallisto_quant` if
  you need the originals.
- **sleuth results** from a run that completed are expected to be correct,
  because a completed run had cleaned IDs by the time sleuth read them. On the
  test data, the new code's results are identical to the old code's second
  run.

## For developers

- Keep the "inputs, not directory listing" rule. Any new per-sample file the
  script reads should be derived from `snakemake@input`.
- `h5write` on the copy is followed by `h5closeAll()`, so the file is closed
  before sleuth opens it.
- How the fixes were tested: six simulated samples with mixed-case names, real
  kallisto 0.44.0 quantification, and the pinned sleuth env (`sleuth.yaml`).
  The tests compared the old and new scripts on: identical output across
  reruns, kallisto's files left untouched, leftover folders in both the
  kallisto and cleaned folders, a design that disagrees with the inputs, a
  duplicated sample, and a missing h5 file.
