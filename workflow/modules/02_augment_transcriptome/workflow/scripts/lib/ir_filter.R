# The intron-retention filter for novel transcripts (review finding 4).
#
# Used by gtf_consensus.R (section 3.1.2) and by the unit tests in
# tests/testthat/test-ir-filter.R. The modes, their rationale and their effect
# on real data are described in docs/intron_retention_filter.md; keep that page
# in step with any change here. Needs GenomicRanges.

IR_FILTER_MODES <- c("legacy", "strict", "annotation_aware")

# Validate experiment.ir_filter_mode (NULL means the default, "legacy").
check_ir_filter_mode <- function(mode) {
  if (is.null(mode)) mode <- "legacy"
  if (length(mode) != 1 || !mode %in% IR_FILTER_MODES) {
    stop(sprintf("experiment.ir_filter_mode must be legacy, strict or annotation_aware; got '%s'",
                 paste(mode, collapse = ",")))
  }
  mode
}

# StringTie transcripts flagged by the retention test.
#
# st_exons_grl: GRangesList of StringTie exons, named by transcript
# ref_introns:  GRanges of distinct reference introns
# ref_exons:    GRanges of reference exons (all transcripts)
# Returns list(flagged = transcript names, n_excluded = number of reference
# introns ignored because they are exonic elsewhere; 0 unless annotation_aware).
#   legacy:           ALL exons of a StringTie transcript lie inside one
#                     reference intron (an intronic transcript; this is
#                     how findOverlaps treats a GRangesList query with
#                     type = "within"). Not a retention test.
#   strict:           a reference intron lies entirely within ONE StringTie
#                     exon (each exon of a GRangesList subject is tested)
#   annotation_aware: as strict, ignoring reference introns whose whole span is
#                     covered by annotated exons (same strand, all transcripts)
flag_retained_intron_tx <- function(mode, st_exons_grl, ref_introns, ref_exons) {
  mode <- check_ir_filter_mode(mode)
  if (mode == "legacy") {
    hits <- GenomicRanges::findOverlaps(st_exons_grl, ref_introns, type = "within")
    return(list(flagged = unique(names(st_exons_grl[S4Vectors::queryHits(hits)])), n_excluded = 0L))
  }
  introns_to_check <- ref_introns
  n_excluded <- 0L
  if (mode == "annotation_aware") {
    exonic_blocks <- GenomicRanges::reduce(ref_exons)
    covered <- IRanges::overlapsAny(ref_introns, exonic_blocks, type = "within")
    introns_to_check <- ref_introns[!covered]
    n_excluded <- sum(covered)
  }
  hits <- GenomicRanges::findOverlaps(introns_to_check, st_exons_grl, type = "within")
  list(flagged = unique(names(st_exons_grl)[S4Vectors::subjectHits(hits)]), n_excluded = n_excluded)
}

# StringTie transcripts with consensus intron-retention support: a consensus
# IR event lies within one of their exons. Does not depend on the mode.
ir_supported_tx <- function(ir_consensus, st_exons_grl) {
  hits <- GenomicRanges::findOverlaps(ir_consensus, st_exons_grl, type = "within")
  unique(names(st_exons_grl)[S4Vectors::subjectHits(hits)])
}
