# The intron-retention filter for novel transcripts (review finding 4).
#
# Used by gtf_consensus.R (section 3.1.2) and by the unit tests in
# tests/testthat/test-ir-filter.R. The modes, their rationale and their effect
# on real data are described in docs/intron_retention_filter.md; keep that page
# in step with any change here. Needs GenomicRanges.

IR_FILTER_MODES <- c("legacy", "strict", "annotation_aware", "annotation_aware_per_intron",
                     "annotation_aware_per_region")

# Validate experiment.ir_filter_mode (NULL means the default,
# "annotation_aware_per_region").
check_ir_filter_mode <- function(mode) {
  if (is.null(mode)) mode <- "annotation_aware_per_region"
  if (length(mode) != 1 || !mode %in% IR_FILTER_MODES) {
    stop(sprintf("experiment.ir_filter_mode must be legacy, strict, annotation_aware, annotation_aware_per_intron or annotation_aware_per_region; got '%s'",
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
#   annotation_aware_per_intron, annotation_aware_per_region: flag as
#                     annotation_aware; support is then checked per intron or
#                     per region by unsupported_retained_intron_tx()
flag_retained_intron_tx <- function(mode, st_exons_grl, ref_introns, ref_exons) {
  mode <- check_ir_filter_mode(mode)
  if (mode == "legacy") {
    hits <- GenomicRanges::findOverlaps(st_exons_grl, ref_introns, type = "within")
    return(list(flagged = unique(names(st_exons_grl[S4Vectors::queryHits(hits)])), n_excluded = 0L))
  }
  introns_to_check <- ref_introns
  n_excluded <- 0L
  if (mode %in% c("annotation_aware", "annotation_aware_per_intron", "annotation_aware_per_region")) {
    exonic_blocks <- GenomicRanges::reduce(ref_exons)
    covered <- IRanges::overlapsAny(ref_introns, exonic_blocks, type = "within")
    introns_to_check <- ref_introns[!covered]
    n_excluded <- sum(covered)
  }
  hits <- GenomicRanges::findOverlaps(introns_to_check, st_exons_grl, type = "within")
  list(flagged = unique(names(st_exons_grl)[S4Vectors::subjectHits(hits)]), n_excluded = n_excluded,
       introns_checked = introns_to_check, hits = hits)
}

# StringTie transcripts with consensus intron-retention support: a consensus
# IR event lies within one of their exons. Does not depend on the mode.
ir_supported_tx <- function(ir_consensus, st_exons_grl) {
  hits <- GenomicRanges::findOverlaps(ir_consensus, st_exons_grl, type = "within")
  unique(names(st_exons_grl)[S4Vectors::subjectHits(hits)])
}

# StringTie transcripts removed for unsupported intron retention.
#   legacy, strict, annotation_aware: flagged transcripts minus those with ANY
#     consensus IR inside ANY exon (one supported IR excuses the transcript).
#   annotation_aware_per_intron: each (retained intron, transcript) pair is
#     checked on its own. A pair is supported when a consensus IR event equals
#     the retained intron (both ends within 1 bp, as for splice junctions). A
#     transcript with any unsupported pair is removed.
#   annotation_aware_per_region: as per_intron, but a transcript's overlapping
#     retained introns (alternative splice sites give several overlapping
#     reference introns for one retained stretch) are merged into one region.
#     A region is supported when a consensus IR equals any intron in it. A
#     transcript with any unsupported region is removed.
# Returns list(unsupported, flagged, n_excluded, n_pairs, n_unsupported_pairs).
unsupported_retained_intron_tx <- function(mode, st_exons_grl, ref_introns, ref_exons, ir_consensus) {
  mode <- check_ir_filter_mode(mode)
  fl <- flag_retained_intron_tx(mode, st_exons_grl, ref_introns, ref_exons)
  if (!mode %in% c("annotation_aware_per_intron", "annotation_aware_per_region")) {
    return(list(unsupported = setdiff(fl$flagged, ir_supported_tx(ir_consensus, st_exons_grl)),
                flagged = fl$flagged, n_excluded = fl$n_excluded, n_pairs = NA_integer_,
                n_unsupported_pairs = NA_integer_))
  }
  hits <- fl$hits
  intron_supported <- IRanges::overlapsAny(fl$introns_checked, ir_consensus, type = "equal", maxgap = 1L)
  pair_ok <- intron_supported[S4Vectors::queryHits(hits)]
  pair_tx <- names(st_exons_grl)[S4Vectors::subjectHits(hits)]
  if (mode == "annotation_aware_per_intron") {
    return(list(unsupported = unique(pair_tx[!pair_ok]), flagged = fl$flagged, n_excluded = fl$n_excluded,
                n_pairs = length(hits), n_unsupported_pairs = sum(!pair_ok)))
  }
  pair_introns <- fl$introns_checked[S4Vectors::queryHits(hits)]
  regions <- unlist(GenomicRanges::reduce(split(pair_introns, pair_tx)))
  ov <- GenomicRanges::findOverlaps(pair_introns, regions)
  ov <- ov[pair_tx[S4Vectors::queryHits(ov)] == names(regions)[S4Vectors::subjectHits(ov)]]
  region_ok <- logical(length(regions))
  region_ok[unique(S4Vectors::subjectHits(ov)[pair_ok[S4Vectors::queryHits(ov)]])] <- TRUE
  list(unsupported = unique(names(regions)[!region_ok]), flagged = fl$flagged, n_excluded = fl$n_excluded,
       n_pairs = length(hits), n_unsupported_pairs = sum(!pair_ok),
       n_regions = length(regions), n_unsupported_regions = sum(!region_ok))
}
