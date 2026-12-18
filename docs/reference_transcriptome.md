# The transcriptome used for quantification (modules 00 and 02)

kallisto quantifies reads against an index built from
`transcript_mapping/augmented_transcripts.fa`. Since December 2026 that FASTA
holds **exactly the transcripts of `augmented_transcriptome.gtf`**: every
transcript in the full Ensembl reference annotation, plus the novel
transcripts kept by `gtf_consensus`. Every sequence is full length (exons
joined, UTRs included) and extracted by gffread from the same genome FASTA.

## How it is built

1. Module 00 downloads the genome FASTA and the full Ensembl GTF. No
   transcriptome or CDS FASTA is downloaded.
2. Module 02, rule `gtf_consensus`, writes `augmented_transcriptome.gtf`:
   the full, unfiltered reference annotation plus the kept novel transcripts.
3. Rule `get_novel_sequence` runs gffread twice on the genome FASTA:
   - `gffread -w consensus_novel_transcripts.fa` on the novel transcripts only,
     kept for inspection;
   - `gffread -w augmented_transcripts.fa` on `augmented_transcriptome.gtf`.
     This is the file the kallisto index is built from.

   The rule then checks that the FASTA has one sequence for every transcript
   that has exons in the GTF, and fails if the counts differ. The counts are
   written to `logs/get_novel_sequence.log`.
4. Rule `kallisto_index` indexes `augmented_transcripts.fa`.

The genome FASTA and both GTFs are declared rule inputs, so Snakemake
rebuilds the FASTA and the index when any of them changes.

## Which annotation, and why not the filtered one

Module 00 also writes a **filtered** annotation (`*_filtered.gtf`), keeping
only transcripts of `experiment.biotype` (default `protein_coding`) with
transcript support level ≤ `experiment.max_transcript_support_level`
(default 3). That file guides StringTie, LeafCutter, Whippet and MAJIQ. It is
deliberately **not** used for the kallisto index.

kallisto can only assign a read to a transcript that is in the index. Reads
from a missing transcript, such as a lncRNA or a TSL 4–5 isoform, are pushed
onto whichever indexed transcripts are most similar. Those include the novel
transcripts, which StringTie may have assembled precisely because the
filtered guide lacked the real isoform. A complete index avoids crediting
those reads to novel transcripts.

Transcripts in the cortex index (Ensembl 115, GRCm39):

| Index source | Transcripts | Content |
|---|---|---|
| Ensembl CDS FASTA (before Dec 2026) | 66,668 + 304 novel | coding sequence only: no UTRs, no non-coding transcripts |
| Filtered GTF (considered, rejected) | 38,194 + 304 novel | protein-coding, TSL ≤ 3 only |
| **Full augmented GTF (now)** | **278,326 + 304 novel = 278,630** | every annotated transcript, full length, every biotype |

## Consequences

- **IDs.** FASTA IDs are the GTF `transcript_id` values. For reference
  transcripts, `gtf_consensus` removes the Ensembl version suffix, giving
  e.g. `ENSMUST00000193812`. Every ID in the cortex FASTA appears in
  `t2g_augment_uncollapsed.csv`. The ID cleaning in `sleuth.R` is now a
  no-op for these IDs and is kept for older indexes.
- **Size.** The cortex index is 3.4 GB, against 0.8 GB for the CDS
  index, and kallisto needs correspondingly more memory per sample.
- **Results change.** Quantification, and therefore sleuth results, differ
  from runs made with the CDS index. See the comparison below.

## Comparison on the cortex samples

All 8 cortex samples were quantified twice with kallisto 0.44.0
(`--rf-stranded`, no bootstraps), with the same reads. One run used the old
CDS-based index and one the new index. The novel transcripts were the same
304 in both.

| Sample | Group | Reads | Pseudoaligned, CDS index | Pseudoaligned, new index | Reads credited to novel transcripts, CDS index | … new index | Change |
|---|---|---|---|---|---|---|---|
| CTX_104 | treated | 35.0 M | 53.9% | 81.2% | 449,147 | 156,618 | −65% |
| CTX_108 | treated | 37.8 M | 52.8% | 82.8% | 518,418 | 181,128 | −65% |
| CTX_128 | treated | 45.9 M | 50.3% | 78.6% | 815,177 | 305,060 | −63% |
| CTX_154 | treated | 35.8 M | 53.0% | 83.0% | 529,747 | 202,315 | −62% |
| CTX_120 | control | 34.8 M | 50.0% | 79.8% | 475,833 | 116,760 | −75% |
| CTX_125 | control | 33.7 M | 50.4% | 80.3% | 471,618 | 117,208 | −75% |
| CTX_147 | control | 35.0 M | 53.1% | 83.7% | 443,018 | 100,646 | −77% |
| CTX_148 | control | 40.2 M | 52.4% | 82.1% | 527,048 | 125,959 | −76% |

The table shows three things:

- **The CDS index lost about 30% of the reads.** Reads from UTRs and
  non-coding transcripts had nowhere to go, so only 50–54% pseudoaligned,
  against 79–84% with the full index.
- **Novel transcripts were inflated about threefold.** Most reads credited
  to them under the CDS index evidently belong to sequence the CDS FASTA
  lacked. The likely source is UTRs of annotated genes, for which the
  full-length novel transcripts were the only indexed match, but this was
  not checked read by read.
- **The inflation was larger in controls.** Novel transcripts lose about 75%
  of their reads in control samples but about 63% in treated samples. Under
  the CDS index the excess was larger in controls, so treated-versus-control
  differences for novel transcripts were biased. In the new index the novel
  transcripts look relatively more treated-specific. Differential expression
  results for novel transcripts from CDS-index runs should not be reused.

Per transcript: of the 261 novel transcripts with mean TPM ≥ 1 under either
index, 85 fall at least twofold, 45 rise at least twofold, and the median
change is log2 −0.11. TPM is relative to the whole sample, so it moves less
than read counts do.

## For developers

- Do not reintroduce a separately downloaded transcriptome FASTA. Separate
  downloads can disagree with the GTF on IDs, versions and content. Building
  everything from one GTF and one genome keeps the index, the augmented GTF
  and the t2g tables consistent.
- The rule keeps its old name, `get_novel_sequence`, so existing
  `--allowed-rules` invocations still work, even though it now writes the
  whole transcriptome.
