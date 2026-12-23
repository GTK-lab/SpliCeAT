# Sensitivity to small splicing changes

SpliCeAT finds modest splicing changes as **events** far more often than it
builds the **transcripts** that carry them. This page gives the numbers from the
simulation benchmark and where the transcripts are lost.

## Benchmark

polyT-AS-Ter simulation: 180 novel transcripts planted in 180 human genes, 30
each of exon skipping, alternative 5′ and 3′ sites (early and late) and intron
retention; 4 control and 4 treated samples; 2 of the 180 are already in the
annotation, so 178 can be recovered as novel. The novel isoform's share moves
by dPSI = 0.25 between the groups. Three independent read draws, aligned with
STAR (index built with the annotation), SpliCeAT at the December 2026 release
defaults, StringTie `-j 20`.

| draw | events in the consensus (of 180) | transcripts assembled and merged (of 178) | transcripts in the final GTF (of 178) |
|---|---|---|---|
| 1 | 98 | 18 | 8 |
| 2 | 99 | 16 | 4 |
| 3 | 97 | 17 | 6 |

So about 98 of 180 events (54%) are detected by at least two tools, but only 4
to 8 novel transcripts (2–4%) reach the augmented transcriptome. At dPSI 1
(240 planted events), 230 of 237 do.

## Where the transcripts are lost

**1. StringTie assembly (about 160 of 178 per draw).** Each sample is
assembled on its own, and `stringtie.min_juncs` (StringTie's `-j`, default 20
in SpliCeAT; StringTie's own default is 1) drops a junction with fewer spanning
reads in that sample. At dPSI 0.25 the novel junction of a planted transcript
has a median of 13.5 uniquely mapped reads per treated sample (pooled over the
three draws). Of the 417 lost transcripts with a novel junction, 340 have no
treated sample with 20 reads on it; every one of the 16 assembled transcripts
with a novel junction has at least one. The pattern is the same for every event
type. Intron retention has no novel junction, so the cut-off does not apply to
it, and 28 of its 90 transcripts (three draws) are assembled.

**2. The consensus for intron retention (about 11 per draw).** Of the 33
assembled transcripts that do not reach the final GTF (three draws), 27 retain
an intron, 5 skip an exon and 1 has an alternative 5′ site. IRFinder detects 29 of 30 planted IR events in
each draw, but at dPSI 0.25 MAJIQ reports almost nothing (7 to 12 of 180
events) and LeafCutter does not report IR, so an IR event rarely finds a second
tool (1 in the three draws, through a MAJIQ junction; see
[ir_junction_match.md](ir_junction_match.md)), and a transcript that retains an
intron without a consensus IR event is not kept.

The `-j 20` cut-off is kept for the December 2026 release. A lower value would
assemble more of these transcripts and also more noise; it is to be tested
against recall on these draws and the number of novel transcripts added on
cortex.

## What this means for results

A splicing change of this size is usually reported in the consensus event
tables, but the novel transcript carrying it is usually not added to the
kallisto index, so it cannot be quantified or tested in module 03. A missing
novel transcript in the differential results is not evidence that the event is
absent: check the consensus event tables.
