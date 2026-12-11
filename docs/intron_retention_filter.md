# Intron-retention filter for novel transcripts (module 02)

`gtf_consensus.R` decides which StringTie transcripts enter the augmented
transcriptome. One of its filters removes transcripts that **retain a
reference intron without support** from the splicing tools. This page
describes the three ways the filter can work, set by
`experiment.ir_filter_mode` in the config, and why the setting exists.

**Status (December 2026):** the default is `legacy`, which reproduces earlier
results exactly. `annotation_aware` is the preferred mode, but it is not the
default yet: its effect on real data still needs to be checked in a genome
browser (see "Checking a mode" below). To change mode, set:

```yaml
experiment:
  ir_filter_mode: "annotation_aware"   # legacy | strict | annotation_aware
```

Changing it reruns `gtf_consensus` and everything after it in modules 02 and
03. To roll back, set it to `legacy`; nothing else needs to be reverted.

## Where the filter sits

A StringTie transcript is kept only if all three of these hold:

1. it is novel (`MSTRG.*`);
2. it has no unsupported splice junction and **no unsupported retained
   intron** (this page);
3. it carries at least one novel event confirmed by the tool consensus: a
   consensus splice junction, a consensus intron-retention event, or, in
   gene-level mode, a consensus exon node.

"Supported" retention means that a consensus intron-retention event lies
within the same exon of that transcript. A transcript with consensus IR
support is never removed by this filter, in any mode.

## The three modes

Here a transcript "retains" a reference intron when one of its exons runs
through the whole intron.

| Mode | A transcript is flagged when… | Cortex result (novel transcripts kept) |
|---|---|---|
| `legacy` (default) | **all** of its exons lie inside one reference intron (the whole transcript is intronic) | 304 |
| `strict` | a reference intron, from any annotated transcript, lies entirely **within** one of its exons | 218 (86 fewer) |
| `annotation_aware` (preferred) | as `strict`, but only for reference introns that are **not** exonic in any other annotated transcript of the same strand | 246 (58 fewer) |

### `legacy`

This was the only behaviour up to commit `5f705ed`. The overlap test runs in
the opposite direction to retention. Because the StringTie transcripts are
compared as whole transcripts (a `GRangesList`), `type = "within"` asks
whether **all** of a transcript's exons lie inside one reference intron. It
therefore flags wholly intronic transcripts, such as a transcript inside an
intron of another gene. It does not flag a transcript with one extra exon
inside an intron, and it never detects retention.

On the cortex IRFinder run it flags 913 transcripts. All of them are also
removed by the other filters, so the mode changes nothing in that run's
output. It is kept as the default only so that earlier results can be
reproduced exactly.

`strict` and `annotation_aware` do not flag intronic transcripts. Such a
transcript is still kept only if it carries a novel event that the tools
confirm (point 3 above), and is removed if it has an unsupported splice
junction (point 2).

### `strict`

This is the literal retention test. Its weakness is alternative isoforms.
When one annotated isoform splices out a stretch that another annotated
isoform keeps as exon, for example at an alternative 5′ or 3′ splice site, a
StringTie transcript that keeps the stretch is flagged even though the
annotation already contains it. On cortex, 28 of the 86 transcripts that
`strict` removes are of this kind.

### `annotation_aware`

This is `strict` with one exclusion. Reference introns whose whole span is
covered by annotated exons, after merging all annotated exons on the same
strand, are not treated as retention. Only retention of sequence that is
intronic in **every** annotated transcript counts. A consequence is that an
annotated "retained intron" isoform makes that stretch count as known, which
is intended.

## Effect on the cortex run

The cortex run used IRFinder, event-level consensus and Ensembl 115 GRCm39,
with the same inputs and code apart from the mode.

- `legacy` keeps 304 novel transcripts, identical to earlier runs.
- `strict` keeps 218: 86 are removed, 58 of which `annotation_aware` also removes.
- `annotation_aware` keeps 246: 58 are removed.
- No transcript with consensus IR support is removed in any mode.

Counts from the `gtf_consensus` log for the same run:

| Mode | StringTie transcripts flagged | Flagged and without IR support | Novel transcripts kept |
|---|---|---|---|
| `legacy` | 913 | 913 | 304 |
| `strict` | 9,943 | 9,902 | 218 |
| `annotation_aware` | 4,830 | 4,801 | 246 |

In `annotation_aware` mode, 30,301 of the 412,659 distinct reference introns
are excluded because they are exonic in another annotated transcript. The
flagged counts include reference-matching and already-filtered transcripts;
only the last column is the output. The kept sets were checked against an
independent calculation made during the review, and `legacy` output is
identical to the original run apart from the export date line.

For the review, the removed cortex transcripts were listed in a table, one
row per (removed transcript, retained reference intron), with genome-browser
locus strings and the columns described below. The table is kept with the
lab's copy of the cortex results, not in this repository.

## Checking a mode

Before making `annotation_aware` the default, look at a sample of removed
transcripts in a genome browser, with the BAMs, the reference annotation and
the StringTie assembly loaded:

- `transcript_removed_in = a_only` (removed by `strict`, kept by
  `annotation_aware`): the annotated isoform listed in
  `annotated_exon_covering_intron` should explain the reads. If so,
  `annotation_aware` is right to keep them.
- `transcript_removed_in = a_and_b` (removed by both): the retained intron
  should have weak or no intronic coverage. If coverage is strong and even,
  the splicing tools may have missed real retention, which would argue
  against both new modes for that dataset.

## For developers

- The filter logic is in `scripts/lib/ir_filter.R`, called from section 3.1.2
  of `gtf_consensus.R`, and tested by `tests/testthat/test-ir-filter.R`, with
  one hand-made transcript per case. The rule passes the mode
  as `params.ir_filter_mode`, defaulting to `legacy` when the key is absent
  from the config. Any other value stops the run with an error.
- The run log records the mode, the number of transcripts flagged, and, for
  `annotation_aware`, how many reference introns were excluded as exonic
  elsewhere.
- The `gtf_consensus` rule used to have two `params:` blocks. They are now
  one, so that `overlap_type`, `species` and `ir_filter_mode` all reach the
  script.
- The test for IR support (case 2 in the script) is unchanged and does not
  depend on the mode.
