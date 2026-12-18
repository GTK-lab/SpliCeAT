# Intron-retention filter for novel transcripts (module 02)

`gtf_consensus.R` decides which StringTie transcripts enter the augmented
transcriptome. One of its filters removes transcripts that **retain a
reference intron without support** from the splicing tools. This page
describes the five ways the filter can work, set by
`experiment.ir_filter_mode` in the config, and why the setting exists.

**Status (December 2026):** the default is `annotation_aware_per_region`.
In the simulation benchmark (180 planted novel transcripts, three read draws),
`annotation_aware` and `annotation_aware_per_region` lost no planted
transcript, and `annotation_aware_per_region` also requires each retained
region to be supported, not just one per transcript. Until December 2026 the
default was `legacy`, which reproduces earlier results exactly. To choose a
mode, set:

```yaml
experiment:
  ir_filter_mode: "annotation_aware_per_region"
  # legacy | strict | annotation_aware | annotation_aware_per_intron | annotation_aware_per_region
```

Changing it reruns `gtf_consensus` and everything after it in modules 02 and
03. To reproduce results from before the change, set it to `legacy`;
nothing else needs to be reverted.

## Where the filter sits

A StringTie transcript is kept only if all three of these hold:

1. it is novel (`MSTRG.*`);
2. it has no unsupported splice junction and **no unsupported retained
   intron** (this page);
3. it carries at least one novel event confirmed by the tool consensus: a
   consensus splice junction, a consensus intron-retention event, or, in
   gene-level mode, a consensus exon node.

"Supported" retention is decided in one of two ways, depending on the mode:

- **Per transcript** (`legacy`, `strict`, `annotation_aware`): a transcript is
  exempt if any consensus intron-retention event lies within any of its
  exons. One supported retention excuses every other retained intron of the
  same transcript. This is the original behaviour.
- **Per intron or per region** (`annotation_aware_per_intron`,
  `annotation_aware_per_region`): each retained intron, or each stretch of
  overlapping retained introns, needs its own consensus IR event, equal to
  the intron within 1 bp. A transcript with one supported and one
  unsupported retention is removed.

## The modes

Here a transcript "retains" a reference intron when one of its exons runs
through the whole intron.

| Mode | A transcript is flagged when… | Cortex novel transcripts kept | … with the exact-match check |
|---|---|---|---|
| `legacy` | **all** of its exons lie inside one reference intron (the whole transcript is intronic) | 304 | 276 |
| `strict` | a reference intron, from any annotated transcript, lies entirely **within** one of its exons | 218 (86 fewer) | 199 |
| `annotation_aware` | as `strict`, but only for reference introns that are **not** exonic in any other annotated transcript of the same strand | 246 (58 fewer) | 219 |
| `annotation_aware_per_intron` | flagged as `annotation_aware`; support checked for each retained intron | 235 (69 fewer) | 208 |
| `annotation_aware_per_region` (default) | flagged as `annotation_aware`; support checked for each retained region (overlapping retained introns merged) | 237 (67 fewer) | 210 |

The last column is the current pipeline. It includes the removal of novel
transcripts identical to a reference transcript
([reference_match.md](reference_match.md)), which runs after this filter
and only removes transcripts: 28 in `legacy`, 27 in each `annotation_aware`
mode, 19 in `strict`. The counts in the rest of this page were measured
before that check was added.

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

### `annotation_aware_per_intron`

This flags the same transcripts as `annotation_aware`, but checks support
separately for each (transcript, retained intron) pair. A pair is supported
when a consensus intron-retention event **equals** that reference intron,
with both ends within 1 bp, as for splice junctions. A transcript is removed
if any of its retained introns is unsupported.

The transcript-level check lets one supported retention excuse others. On
cortex, that let through transcripts with one confirmed retained intron and
several unconfirmed ones.

### `annotation_aware_per_region`

This is `annotation_aware_per_intron`, except that a transcript's overlapping
retained introns are merged into one region first. Alternative 5′ or 3′
splice sites give several overlapping reference introns for what is one
retained stretch of the transcript. The splicing tools report one IR event
for it, matching one of those introns. A region is supported when a
consensus IR event equals **any** intron in it, and a transcript is removed
if any region is unsupported. Separate, non-overlapping retentions still each
need their own support.

## Effect on the cortex run

The cortex run used IRFinder, event-level consensus and Ensembl 115 GRCm39,
with the same inputs and code apart from the mode.

- `legacy` keeps 304 novel transcripts, identical to earlier runs.
- `strict` keeps 218: 86 are removed, 58 of which `annotation_aware` also removes.
- `annotation_aware` keeps 246: 58 are removed.
- `annotation_aware_per_region` keeps 237: the 246 of `annotation_aware`
  minus 9. Each of the 9 carries a consensus IR event, which exempted it
  under the transcript-level check, but has at least one retained region
  with no equal IR event.
- `annotation_aware_per_intron` keeps 235: the 237 minus 2. In each of the 2,
  a retained region is supported at one of its overlapping introns but not
  at another.
- The kept sets are nested: per-intron ⊂ per-region ⊂ `annotation_aware`.
- In the transcript-level modes, no transcript with consensus IR support is
  removed. In the per-intron and per-region modes, a transcript can carry an
  IR event and still be removed for a different, unsupported retention.

Counts from the `gtf_consensus` log for the same run:

| Mode | StringTie transcripts flagged | Flagged and without IR support | Novel transcripts kept |
|---|---|---|---|
| `legacy` | 913 | 913 | 304 |
| `strict` | 9,943 | 9,902 | 218 |
| `annotation_aware` | 4,830 | 4,801 | 246 |
| `annotation_aware_per_intron` | 4,830 | 4,816 | 235 |
| `annotation_aware_per_region` | 4,830 | 4,812 | 237 |

In the per-intron and per-region modes the flagged transcripts form
12,094 (retained intron, transcript) pairs, 12,066 of them without an equal
consensus IR event. In per-region mode these merge into 6,655 retained
regions, 6,627 of them unsupported.

In the `annotation_aware` modes, 30,301 of the 412,659 distinct reference introns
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

Before choosing a different mode, look at a sample of removed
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
- For the per-intron and per-region modes, look at the transcripts they
  remove beyond `annotation_aware` (9 on cortex for per-region; compare the
  two runs' `consensus_novel_transcripts.gtf`). The retention without an IR
  event should have weak intronic coverage. If it is well covered, the
  splicing tools may have reported the IR with coordinates that do not
  match the intron within 1 bp.

## For developers

- The filter logic is in `scripts/lib/ir_filter.R`, called from section 3.1.2
  of `gtf_consensus.R`, and tested by `tests/testthat/test-ir-filter.R`, with
  one hand-made transcript per case. The rule passes the mode
  as `params.ir_filter_mode`, defaulting to `annotation_aware_per_region` when the key is absent
  from the config. Any other value stops the run with an error.
- `unsupported_retained_intron_tx()` in the same file returns the removed
  transcripts for every mode. The per-intron and per-region support checks
  are written by Xiaoqing Zheng.
- The run log records the mode, the number of transcripts flagged, and, for
  the `annotation_aware` modes, how many reference introns were excluded as
  exonic elsewhere. The per-intron and per-region modes also log the number
  of (retained intron, transcript) pairs and regions, and how many lack
  support.
- The `gtf_consensus` rule used to have two `params:` blocks. They are now
  one, so that `overlap_type`, `species` and `ir_filter_mode` all reach the
  script.
- The test for IR support (case 2 in the script) is unchanged and does not
  depend on the mode.
