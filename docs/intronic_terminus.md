# Intronic terminus: first or last exon ending inside an intron

The novelty report in module 02 (target `novelty_report_all`) labels every
final novel transcript whose first or last exon ends inside an annotated
intron. The label is for review only: it removes nothing and changes no
pipeline output. Code: `scripts/lib/intronic_terminus.R`.

## Why

StringTie can extend the outer end of a terminal exon into the next intron,
from reads of unspliced RNA or from imprecise transcript starts and ends:

```
reference:  [exon1]----[exon2]------intron------[exon3]
novel:      [exon1]----[exon2]=====tail|              (transcript ends here)
```

Such a tail creates no new junction and covers only part of the intron. No
event tool tests it as an event (MAJIQ, LeafCutter and IRFinder look at
junctions and whole introns; Whippet's tandem start/end nodes sit at
annotated ends), and the consensus filters in `gtf_consensus.R` never look at
it. A transcript with a tail gets into the augmented transcriptome on the
evidence of its other junctions or retained introns.

Every other kind of partial intron inclusion brings a new junction with it
(an internal cryptic exon, an alternative 5' or 3' splice site, an
alternative first or last exon lying wholly in an intron), and the junction
filter already requires that junction to be in the consensus.

## The rule

For each final novel transcript with two or more exons, the 5' end of the
first exon and the 3' end of the last exon (in transcription order) are
compared with the **full** reference annotation (`reference_gtf`, not the
guide), on the same strand. Each end gets one class:

| class | meaning | tail? |
|---|---|---|
| `exon` | the end lies in a reference exon | no |
| `past_splice_site` | the end lies in a reference intron, and the terminal exon reads through an annotated splice site into it: the nearest reference exon boundary inside the exon is a donor (3' end) or acceptor (5' end) in every reference transcript that has it | yes |
| `past_annotated_end` | the end lies in a reference intron, beyond a boundary that is an annotated transcript start or end in at least one reference transcript: the end sits in the intron of a longer isoform | yes |
| `intronic_exon` | the whole terminal exon lies in a reference intron (an alternative first or last exon with its own junction) | no |
| `beyond_annotation` | the end lies outside every reference transcript of that strand (UTR or gene-end extension) | no |

The tail length is the number of bases from the end to that reference exon
boundary.

## Output

`novelty_transcripts.tsv`, final checkpoint rows (empty for the merged
checkpoint):

- `intronic_terminus`: `past_splice_site` if either end is, else
  `past_annotated_end` if either end is, else `no`;
- `terminus_5p`, `terminus_3p`: the class of each end;
- `tail_5p`, `tail_3p`: tail length in bases, for the two tail classes.

`novelty_summary.tsv` gains the rows `intronic_terminus` (transcripts per
label) and `terminus_5p` / `terminus_3p` (ends per class). The terminal
summary prints one line with the counts.

## Cortex test data

Full cortex rerun on main at `d506b20` (259 novel transcripts, all
multi-exon): 50 transcripts in 21 genes have an intronic terminus. 7 read
through an annotated splice site (6 at the 5' end, 1 at the 3' end) and 43
end past an annotated transcript start or end. Tails: median 214 bases, 46
of at least 20 bases, 10 of at least 500, longest 2,101. Separately, three
last exons lie wholly in an intron (`intronic_exon`) and are not counted as tails. An
independent script written for the same check found the same 50 tails, with
the same lengths and classes.
