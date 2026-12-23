# Changelog

Changes that can alter pipeline results, newest first. Each entry gives the
measured effect on the cortex test data: 8 samples, IRFinder enabled,
event-level consensus, Ensembl 115 GRCm39, results of commit `5f705ed`.

## December 2026: fixes from the codebase review

### Changes results

- **A MAJIQ junction can support an intron-retention call** (module 02,
  `granges_consensus.R`, step 2.3). An IR call (IRFinder, Whippet or MAJIQ)
  was supported by a junction across the same intron with the opposite dPSI
  sign only if the junction came from LeafCutter. MAJIQ junctions now count
  too, but only one way: the IR call is supported, the MAJIQ junction gets no
  credit back, since a falling junction can also mean an exon included inside
  the intron. LeafCutter keeps its two-way credit, and a junction never
  supports an IR call from the same tool. MAJIQ often cuts its own IR call at
  exons that other transcripts have inside the intron, so IRFinder's call of
  the whole intron found no second tool. In the simulation (dPSI 1, 240
  events) 3 planted IR transcripts are now recovered (227 → 230 of 237) and
  no unplanted transcript is added; at dPSI 0.25, 1 more IR transcript in one
  of three draws. On cortex, consensus events 433 → 440 and
  novel transcripts 259 → 261: Adgrb2 MSTRG.14559.2 and Rph3a MSTRG.15904.1,
  which each retain one intron and are significant in sleuth. Significant
  novel transcripts go from 84 to 90; the other 4 were already in the results
  at q = 0.053–0.061 and cross 0.05 between kallisto runs. See
  [docs/ir_junction_match.md](docs/ir_junction_match.md), which also describes
  a known limitation (Laptm4a on cortex).

- **`config.yaml` now uses event-level consensus** (`event_overlap: True`), as
  the README already said and as the other configs and all benchmarks did. It
  was `False` (gene-level). Event-level results go to their own folders
  (`..._event_mode`), so earlier gene-level results stay where they are. Set
  the key to `False` to keep gene-level consensus.

- **Direct matches between tools need the same dPSI sign** (module 02,
  `granges_consensus.R`). Two tools reporting the same junction (MAJIQ and
  LeafCutter) or the same retained intron (MAJIQ, IRFinder, Whippet) used to
  support each other on coordinates alone. They now support each other only
  if they agree on the direction of the change; a pair with opposite signs is
  a contradiction, so its mutual support is dropped. The log gives the number
  of pairs dropped for each kind. On cortex no pair disagrees (232
  junction pairs, 13 IR pairs), and neither does any in the six simulation
  draws, so these results are unchanged.

- **The default `experiment.ir_filter_mode` is now
  `annotation_aware_per_region`** (module 02), set in every config. A novel
  transcript that retains a reference intron is removed unless each retained
  region has an equal consensus IR event; introns that are exonic in another
  annotated transcript are not counted as retained. On cortex, with the
  exact-match check, 210 novel transcripts are kept instead of 276. In the
  simulation benchmark it lost no planted transcript. Set the key to `legacy`
  to reproduce earlier results. See
  [docs/intron_retention_filter.md](docs/intron_retention_filter.md).

- **StringTie guide defaults to GENCODE Basic** (module 00; results from
  module 01 on). The filtered annotation (StringTie's guide, also read by
  LeafCutter, MAJIQ and Whippet) used to keep transcripts with TSL ≤ 3. It
  now keeps protein_coding transcripts of protein_coding genes tagged
  GENCODE Basic (`gencode_basic`, or `basic` before Ensembl 113): 45,065
  transcripts on cortex against 38,194 (human: 186k against 53k). Cortex
  final false novels (novel transcripts identical to an annotated one),
  measured before #9 removed them: 28 → 6 with only StringTie on the new
  guide (LeafCutter, MAJIQ and Whippet outputs from the TSL ≤ 3 guide held
  fixed); 28 → 8 when module 01 onward was rerun on the new guide, but
  together with #7 (per-region IR mode) and #8, so not this change alone.
  24 of the 28 had TSL > 3 or no TSL. Since #9, a run reports none of these
  either way; the guide now decides how many StringTie assembles and what
  the DS tools see. New config keys `transcript_filter`
  (`gencode_basic`, `gencode_primary` or `tsl`) and
  `transcript_biotype_filter`; `transcript_filter: tsl` restores the old
  guide. The filter now stops with an error if no transcript passes.

- **Novel transcripts identical to a reference transcript are removed**
  (module 02). StringTie names every transcript missing from its filtered
  guide `MSTRG`, so annotated transcripts the guide left out were reported
  as novel, and would sit in the kallisto index twice. A novel transcript
  whose intron chain equals that of any transcript in the full reference
  is now dropped. On cortex this removes 28 of 304, exactly the
  `false_novel` transcripts of the novelty report; the other 276 and their
  gene assignments are unchanged. New output:
  `novel_transcripts_matching_reference.tsv`. See
  [docs/reference_match.md](docs/reference_match.md).
- **kallisto index built from the full augmented GTF** (modules 00, 02).
  The index used to contain Ensembl CDS sequences, which have no UTRs and no
  non-coding transcripts. It now holds every transcript in
  `augmented_transcriptome.gtf`, full length: 278,630 on cortex, against
  66,972 before. The Ensembl CDS FASTA is no longer downloaded.
  On cortex the pseudoaligned fraction rises from 50–54% to
  79–84%, and reads credited to novel transcripts fall by 62–77%. They fall
  more in controls than in treated samples, so earlier differential results
  for novel transcripts are biased. See
  [docs/reference_transcriptome.md](docs/reference_transcriptome.md).
- **Novel transcripts assigned to the gene of their supporting events**
  (module 02). The gene used to be the first reference gene of the StringTie
  locus, or the `MSTRG` locus ID when the locus had no reference gene.
  On cortex, 3 of 304 assignments change in event mode, and 32 of 431 in
  gene-level mode: the same 3, plus 29 transcripts that previously had
  no reference gene. New outputs:
  `novel_transcript_events.tsv` and `novel_transcript_gene_assignment.tsv`.
  See [docs/gene_assignment.md](docs/gene_assignment.md).

### Does not change results of a completed run

- **Failures and changed inputs are no longer missed** (modules 01 to 03).
  A StringTie failure now stops the run; it was hidden by the filter on its
  log. So does a GTF whose last line is cut off, which StringTie leaves,
  without reporting an error, when the disk fills up. `results/samples.tsv` is updated when the design table changes; it used
  to be written once, and later edits were ignored. A changed design also
  reruns LeafCutter's comparison and sleuth, and a rebuilt kallisto index
  reruns the quantification. A design that does not fit the `STAR` setting now
  stops every run, not only the first.
  Because these rules changed, Snakemake will want to rerun StringTie,
  LeafCutter's comparison, kallisto, sleuth and what follows them once on a
  finished run. To avoid that, use `--rerun-triggers mtime`.
- **sleuth takes its groups from `experiment.groups`** (module 03): the first
  is the baseline, the second is compared with it. The names `control` and
  `treated` were fixed in the script, so other names failed at this last
  step. Results for `control`/`treated` are unchanged. See
  [docs/de_analysis.md](docs/de_analysis.md).

- **The downloaded Ensembl GFF3 is kept** (module 00). It was a temporary
  file, deleted once the annotation database was built. When
  `make_annotation_db` reran, for example because a fresh checkout gave its
  script a newer timestamp, Snakemake had to download the GFF3 again. It
  now stays in the reference folder: 38 MB for mouse, 84 MB for human
  (Ensembl 115). A finished run that already lost it downloads it once
  more the next time that rule reruns.

- **New settings `tmp_dir` and `check_bams`** (module 00). The STAR
  index and alignment jobs now get `tmp_dir` as Snakemake's `tmpdir`
  resource, so `TMPDIR` points there instead of the node's `/tmp`. If the
  key is empty or missing, it is `tmp/` under `results_dir`. On a shared
  node `/tmp` filled up and STAR left a BAM that looked complete but was
  truncated. Module 00 now checks every BAM with `samtools quickcheck`
  before module 01 runs: STAR's BAMs after alignment and before indexing,
  or, with STAR off, the design table's `bam_file` paths, which must also
  have a `.bai`. A truncated BAM, which `samtools index` can accept with
  only a warning, or a missing index now stops the run. `check_bams: False`
  turns the check off.

- **Novelty report labels intronic termini** (module 02, target
  `novelty_report_all`). For each final novel transcript, the report now
  says whether its first or last exon ends inside an annotated intron, how
  far (tail length), and whether it reads through an annotated splice site
  or ends past an annotated transcript start/end. Nothing in the pipeline
  checks such tails, since they create no junction. On cortex (main at
  `d506b20`, 259 novel transcripts), 50 have one: 7 past a splice site, 43
  past an annotated end. Reporting only. See
  [docs/intronic_terminus.md](docs/intronic_terminus.md).
- **New setting `experiment.ir_filter_mode`** (module 02). It chooses how
  novel transcripts with an unsupported retained intron are removed. The
  default was `legacy`, which keeps earlier behaviour and output. Of the 304 cortex
  novel transcripts, `strict` keeps 218, `annotation_aware` 246,
  `annotation_aware_per_region` 237 and `annotation_aware_per_intron` 235.
  With the exact-match check also applied, the counts are 276 (`legacy`),
  199, 219, 210 and 208.
  The last two check intron-retention support for each retained intron or
  region, not once per transcript. `annotation_aware_per_region` is the
  default (see the entry above). See
  [docs/intron_retention_filter.md](docs/intron_retention_filter.md).

- **sleuth no longer modifies kallisto's `abundance.h5`** (module 03). The
  cleaned IDs were written into kallisto's own file, so the first sleuth run
  read uncleaned IDs. kallisto output from earlier runs has been rewritten
  in place. See [docs/de_analysis.md](docs/de_analysis.md).
- **Samples paired with the design by name** (module 03). Pairing used to be
  by position. Any disagreement between the design and the kallisto inputs
  now stops the run with a message.
