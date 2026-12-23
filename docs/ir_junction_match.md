# Intron retention supported by a MAJIQ junction (module 02)

`granges_consensus.R` keeps a splicing event when at least two tools support
it. A retained intron (IR) can get its second tool in two ways:

1. another tool reports the same retained intron with the same dPSI sign
   (MAJIQ, IRFinder or Whippet IR calls, step 2.1), or
2. a junction that splices the whole intron out moves the other way (step 2.3):
   same coordinates (±1 bp) and the opposite dPSI sign, since retention up
   means splicing of that intron down.

Until December 2026, step 2.3 used LeafCutter junctions only. It now also uses
MAJIQ junctions, with one difference in how credit is shared.

| Junction from | the IR call is supported | the junction gets credit back from the IR call |
|---|---|---|
| LeafCutter | yes | yes (unchanged) |
| MAJIQ | yes (new) | no |

A junction never supports an IR call from the same tool (a MAJIQ junction and a
MAJIQ IR call are one tool), and the pair must have opposite dPSI signs. In the
consensus table, an IR row supported this way shows `(IR_sign_match)` in
`majiq_feature_type`, as LeafCutter's does in `leafcutter_feature_type`.

## Why

MAJIQ often reports a retained intron only in pieces. When another transcript
in the annotation has an exon inside the intron, MAJIQ's IR call stops at that
exon, so it does not equal IRFinder's call of the whole intron and step 2.1
finds no match. MAJIQ still reports the junction across the whole intron, with
the opposite sign. LeafCutter does not report IR at all, and at the junction
level it often misses these introns. So IRFinder's call had no second tool, even
though both IRFinder and MAJIQ saw the change.

In the simulation benchmark (polyT-AS-Ter, dPSI 1, 240 planted events, 30 of
them IR), this was why 3 planted IR transcripts were lost at the consensus
(ENST00000328459, ENST00000421836, ENST00000574425): each has another
annotated transcript with an exon inside the retained intron. StringTie
assembled all three exactly.

## Why the MAJIQ junction gets no credit back

A fall in a junction across a whole intron is not specific to retention: an
exon included inside the intron, annotated or cryptic, lowers the same
junction. Crediting the MAJIQ junction from the IR call would turn every such
fall into a consensus junction event, and that event can support StringTie
transcripts that have nothing to do with retention. Tested on cortex, giving
the credit back (two-way, as LeafCutter has) added 5 novel transcripts, 3 of
them through junction events only (Col11a1 MSTRG.13365.4, Adgrb2
MSTRG.14559.3 and .5), none of which retains an intron or is significant in
sleuth. The one-way version adds only the 2 that retain the intron.

LeafCutter keeps its two-way credit, as before.

## Effect

| | before | after |
|---|---|---|
| Simulation dPSI 1 (240 events): IR events in consensus | 23 of 30 | 26 of 30 |
| Simulation dPSI 1: planted transcripts recovered (of 237 not already annotated) | 227 | 230 |
| Simulation dPSI 1: novel transcripts not planted | 0 | 0 |
| Simulation dPSI 0.25 (180 events, 3 draws): transcripts in the final GTF (of 178) | 7, 4, 6 | 8, 4, 6 |
| Cortex: consensus events | 433 | 440 |
| Cortex: novel transcripts | 259 | 261 |
| Cortex: sleuth-significant novel transcripts (q_lrt < 0.05) | 84 of 232 | 90 of 234 |

The 2 cortex transcripts added are Adgrb2 MSTRG.14559.2 and Rph3a
MSTRG.15904.1. Each retains one intron that IRFinder calls (dPSI +0.32 and
+0.39) and MAJIQ reports as a falling junction. Both are significant in sleuth
and higher in the treated group (q = 3e-4 and 0.004). Of the other 4 newly
significant transcripts, all were already in the results at q = 0.053–0.061 and
keep the same fold change; their q values move across 0.05 between kallisto
runs. No transcript significant before is lost.

## Known limitation: exon inclusion inside the intron

Because the rule reads a falling junction as support for retention, it can
also accept an IR call where the junction falls for another reason, such as an
exon included inside the intron. A rule that excluded introns with a
significant exon-inclusion call inside them would not catch this case, because
the inclusion is often not called.

On cortex, 7 IR calls gained a second tool from a MAJIQ junction. None has an
annotated exon inside the intron or a significant event from any tool inside
it. The unfiltered junction reads (STAR alignments, all 8 samples) show:

- **Laptm4a** (intron 12:8,981,749–8,984,695; reads in the intron 9,654 →
  38,856, control → treated, summed over 4 samples each): junctions from the
  flanking exons into the intron rise too, 120 → 538 and 166 → 1,581, and
  junctions with both ends inside it 4 → 283. Cryptic exons inside the intron
  gain inclusion along with the retention, so part of the junction's fall is
  inclusion, not retention. The IR call is doubtful.
- **Ank3** (intron 10:69,710,719–69,713,659): a new acceptor inside the
  intron (69,711,156) gains use, 4 → 119 reads, and junctions with both ends
  inside the intron go 0 → 171. Mostly retention, partly doubtful.
- The other 5 (Adgrb2, Svop, Rph3a, Ifnar1, Itsn1) show retention with few or
  no reads into the intron.

Neither doubtful call adds a novel transcript on cortex: no assembled
transcript retains the Laptm4a intron, and the transcripts matching the Ank3
call were already kept through other events. It could add one on other data. The IR filter
(`experiment.ir_filter_mode`) still requires a novel transcript's retained
regions to match consensus IR events, so a doubtful IR call matters only when
StringTie also assembled a transcript retaining that intron.
