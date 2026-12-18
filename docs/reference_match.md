# Novel transcripts identical to a reference transcript

Module 02 (`gtf_consensus.R`, section 3.4) removes a "novel" transcript when
its intron chain is identical to that of a transcript in the full reference
annotation. This page explains why, what exactly is compared, and what it
changed on the cortex test data.

## Why

StringTie assembles transcripts with a **guide**: a filtered subset of the
reference (protein-coding genes and transcripts, TSL ≤ 3 or GENCODE Basic).
Every assembled transcript that StringTie cannot match to the guide gets an
`MSTRG.*` name, and `gtf_consensus.R` treated every `MSTRG` transcript as
novel.

Annotated transcripts that the guide leaves out are therefore assembled as
`MSTRG` transcripts and reported as novel whenever a splicing event supports
them. Typical examples are NMD and retained-intron isoforms, lncRNAs, and
protein-coding transcripts with a poor support level. They are not novel.
The novelty report in module 02 already flags them as `false_novel`.

Since the kallisto index is built from the full augmented GTF (see
[reference_transcriptome.md](reference_transcriptome.md)), such a
transcript would be in the index twice: once under its Ensembl ID and once
as `MSTRG`. kallisto would split its reads between the two copies, and both
estimates would be wrong.

## The rule

A novel transcript is removed when it has at least one intron, and its
introns match those of some transcript in the **full** reference
(`reference_gtf`, not the guide):

- same chromosome and strand;
- the same number of introns;
- every intron with exactly the same start and end, with no tolerance.

The transcript's first and last exon may end at different places. This is
the definition of gffcompare's `=` class code, which is what the novelty
report uses for `false_novel`.

The check runs last, on the transcripts that passed every other filter, so
it can only remove transcripts. It does not change which events are
detected or how other transcripts are filtered.

**Single-exon transcripts are never removed by this check.** They have no
introns to compare, and gffcompare matches them by overlap, which is a
judgement call. The novelty report lists them under `single_exon_review`.

## Output

`augmented_transcriptome/novel_transcripts_matching_reference.tsv` has one
row per removed transcript:

| column | meaning |
|---|---|
| `transcript_id` | the removed `MSTRG` transcript |
| `n_introns` | number of introns compared |
| `reference_transcript_ids` | every reference transcript with the same intron chain, sorted, comma-separated |

The annotation sometimes holds two transcripts with the same intron chain,
so `reference_transcript_ids` can list more than one. The
`gtf_consensus.log` line `FILTER: Removed N transcripts whose intron chain
is identical to a reference transcript` gives the count.

The removed transcripts are absent from `consensus_novel_transcripts.gtf`,
the augmented GTF, the t2g tables and the kallisto index. Their reference
copies stay, so their reads are counted under the Ensembl ID.

## Effect on cortex

Cortex test data, event-level consensus, IRFinder enabled, TSL ≤ 3 guide:

| | before | after |
|---|---|---|
| novel transcripts | 304 | 276 |
| transcript-event pairs | 386 | 347 |
| transcripts in the augmented GTF and kallisto index | 278,630 | 278,602 |

The 28 removed transcripts are exactly the 28 that the novelty report
classed as `false_novel` among the final 304, matched to the same Ensembl
transcripts. One of them (`MSTRG.9760.5`, *Celf2*) matches two identical
Ensembl transcripts. The other 276 are unchanged, and so are their gene
assignments.

Of the 28, 23 matched a protein-coding transcript, 3 an NMD transcript and
2 a retained-intron transcript. All are annotated transcripts the guide had
filtered out.

## Rolling back

There is no configuration switch. The check removes only transcripts that
are already in the reference, so there is no case where keeping them is
correct. To reproduce earlier results, revert the commit that added
section 3.4.

## Code and tests

- Logic: `workflow/modules/02_augment_transcriptome/workflow/scripts/lib/reference_match.R`
- Called from: section 3.4 of `gtf_consensus.R`
- Tests: `tests/testthat/test-reference-match.R`. They cover:
  - matches;
  - one-base differences;
  - subset and superset chains;
  - strand and chromosome;
  - minus-strand intron order;
  - single-exon transcripts;
  - redundant reference copies;
  - the TxDb path that `gtf_consensus.R` uses.
