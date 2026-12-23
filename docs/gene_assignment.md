# Assigning novel transcripts to genes (module 02)

Every novel StringTie transcript (`MSTRG.*`) kept in the augmented
transcriptome is assigned to exactly one reference gene. The assignment
appears in `transcript_mapping/t2g_augment_uncollapsed.csv` and
`t2g_augment_collapsed.csv`. The collapsed table groups all novel transcripts
of a gene into `<gene>.NovelGroup`, which sleuth uses for gene-level results,
so the assignment decides which gene a novel transcript's expression is
credited to.

Since December 2026 the gene is taken from **the consensus splicing events
that caused the transcript to be kept**.

## The rule

`gtf_consensus.R` writes `augmented_transcriptome/novel_transcript_events.tsv`:
one row per (kept novel transcript, consensus event supporting it). The
matching is the same as the filter that kept the transcript:

- splice junction: equal to one of the transcript's introns, allowing 1 bp;
- intron retention: lies within one of the transcript's exons;
- exon node (gene-level mode only): equal to one of the transcript's exons.

`collapse_transcripts.R` then applies these steps to each novel transcript:

1. **Count support per gene.** An event in overlapping genes can name several
   genes; its `gene_id` is then a comma-separated list. Each listed gene is
   credited with that event. Each distinct event counts once per gene.
2. **The gene named by the most supporting events wins.** In nearly all cases
   only one gene is named.
3. **Tie: use the StringTie locus.** A locus's reference genes are the
   `ref_gene_id` values of the reference-matching transcripts StringTie
   assembled in the same `MSTRG.N` locus. If exactly one tied gene is among
   them, it wins.
4. **Still tied: smallest Ensembl gene ID.** The choice is arbitrary but
   deterministic. The run log has a `GENE ASSIGNMENT ... tied` warning naming
   the transcript and the tied genes.

Fallback: a kept transcript with no event row should not occur. If it does,
the first reference gene of its locus is used, or the `MSTRG` gene ID if the
locus has none, and a warning is logged.

## Audit table

`transcript_mapping/novel_transcript_gene_assignment.tsv` has one row per
novel transcript:

| Column | Meaning |
|---|---|
| `target_id` | novel transcript ID |
| `stringtie_locus` | its StringTie locus (`MSTRG.N`) |
| `ens_gene`, `ext_gene` | assigned gene ID and name |
| `rule` | which step decided: `single_event_gene`, `most_supporting_events`, `tie_broken_by_locus`, `tie_smallest_gene_id`, `no_events_locus_fallback`, `no_events_no_locus_gene` |
| `candidate_genes_n_events` | every gene named by a supporting event, with its event count, e.g. `ENSMUSG00000037206(3),ENSMUSG00000051243(4)` |

Rows with `rule` = `tie_smallest_gene_id` are worth a look in a genome
browser: the data could not separate the genes.

## Why this changed

Up to commit `5f705ed` the gene came from the StringTie locus only.
If the locus had no reference-matching transcript, the transcript got no
reference gene and kept its `MSTRG` locus ID. StringTie
gives novel transcripts no `ref_gene_id` of their own, so the code took the
`ref_gene_id` of the locus's reference-matching transcripts. When a locus
overlapped several reference genes, the first one found was used, regardless
of where the novel event was.

## Effect on the cortex run (IRFinder, event mode, Ensembl 115)

All 304 novel transcripts are kept as before. The novel GTF and validated
event table are unchanged. Three t2g rows change:

| Transcript | Before | Now | Rule |
|---|---|---|---|
| `MSTRG.145.1` | Ankrd23 | Ankrd39 | single_event_gene: its only event is an Ankrd39 junction |
| `MSTRG.145.2` | Ankrd23 | Ankrd39 | single_event_gene |
| `MSTRG.19383.4` | Islr | Islr2 | most_supporting_events: 4 events name Islr2, 3 name Islr |

300 transcripts are assigned by `single_event_gene` and one by
`most_supporting_events`. Three are ties assigned by smallest gene ID, the
same gene as before:

- `MSTRG.19383.5` and `MSTRG.19383.6`: Islr or Islr2, events shared by both genes;
- `MSTRG.4207.13`: S2bpcox16 or ENSMUSG00000090935.

Islr and Islr2 overlap on chromosome 9 and share junctions, so the consensus
events there name both genes.

## Effect on the cortex run in gene-level mode

The same data was run with `event_overlap: False` (at the time the setting in
`config/config.yaml`). Both versions keep the same 431 novel transcripts, with
an identical novel GTF. The assignment changes for 32 of them:

- the same 3 corrections as in event mode (`MSTRG.145.1`/`.2` to Ankrd39,
  `MSTRG.19383.4` to Islr2);
- **29 transcripts in 8 StringTie loci that previously had no reference gene
  at all.** Their locus contained no reference-matching transcript, so the
  old code had no `ref_gene_id` to use and kept the `MSTRG` locus ID as the
  "gene". In the collapsed t2g they formed their own `MSTRG.N.NovelGroup`
  instead of joining the gene's novel group. They now get the gene of their
  supporting event, for example the `MSTRG.94` transcripts become Fam135a.

After the change, no novel transcript in either mode is left with an `MSTRG`
gene ID. The same 3 ties are logged as in event mode.

## For developers

- The transcript-event matching in `gtf_consensus.R` (section 4.1.1) must
  stay identical to the filter in section 3.2. If the filter's matching
  changes, change both.
- `gene_id` in consensus tables can be a comma-separated list, built by
  `clean_paste()` in `granges_consensus.R`. `gene_name` is the union of the
  names that the tools themselves report, so it is not a reliable tie-breaker.
- New rule outputs: `gtf_consensus` → `novel_tx_events`;
  `collapse_transcripts` → `gene_assignment`.
