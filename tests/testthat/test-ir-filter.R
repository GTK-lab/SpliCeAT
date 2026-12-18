# Unit tests for the intron-retention filter modes (review finding 4).
# Modes and rationale: docs/intron_retention_filter.md.
# Code: 02_augment_transcriptome/.../lib/ir_filter.R.
# Run with tests/run_tests.sh (environment: workflow/envs/for_R.yaml + r-testthat).

suppressMessages(library(GenomicRanges))
source(file.path(module_scripts("02_augment_transcriptome"), "lib", "ir_filter.R"))

gr <- function(starts, ends, strand = "+", chr = "1") {
  GRanges(chr, IRanges(starts, ends), strand = strand)
}
# Reference annotation, chromosome 1:
#   gene A (+): RA1 exons 100-200, 300-400 (intron 201-299)
#               RA2 one exon 100-400: an annotated isoform that keeps 201-299
#   gene B (+): RB1 exons 1000-1100, 1200-1300 (intron 1101-1199), never exonic
#   gene C (+): RC1 exons 2000-2100, 2500-2600 (intron 2101-2499)
#   gene D (-): RD1 exons 3000-3100, 3200-3300 (intron 3101-3199), minus strand
ref_exons <- c(gr(c(100, 300), c(200, 400)), gr(100, 400),
               gr(c(1000, 1200), c(1100, 1300)), gr(c(2000, 2500), c(2100, 2600)),
               gr(c(3000, 3200), c(3100, 3300), strand = "-"))
ref_introns <- c(gr(201, 299), gr(1101, 1199), gr(2101, 2499), gr(3101, 3199, strand = "-"))

# StringTie transcripts, each built to hit one case
st_exons_grl <- GRangesList(
  S_keeps_annotated = gr(100, 400),                          # keeps A's intron, which RA2 has as exon
  S_retains_novel   = gr(1000, 1300),                        # keeps B's intron, exonic nowhere
  S_spliced         = gr(c(1000, 1200), c(1100, 1300)),      # matches RB1: nothing retained
  S_novel_exon      = gr(c(2000, 2300, 2500), c(2100, 2350, 2600)),  # extra exon inside C's intron
  S_intronic        = gr(c(2200, 2400), c(2250, 2450)),      # whole transcript inside C's intron
  S_other_strand    = gr(3000, 3300, strand = "+")           # spans D's intron but on the + strand
)
flagged <- function(mode) sort(flag_retained_intron_tx(mode, st_exons_grl, ref_introns, ref_exons)$flagged)

test_that("legacy flags transcripts lying wholly inside one reference intron, not retention", {
  # GRangesList query + type = "within": ALL of a transcript's exons must lie in
  # the same intron. A single extra exon inside an intron is not enough.
  expect_equal(flagged("legacy"), "S_intronic")
})

test_that("strict flags every transcript that keeps a whole reference intron", {
  expect_equal(flagged("strict"), c("S_keeps_annotated", "S_retains_novel"))
})

test_that("annotation_aware ignores introns that another annotated transcript keeps as exon", {
  expect_equal(flagged("annotation_aware"), "S_retains_novel")
  res <- flag_retained_intron_tx("annotation_aware", st_exons_grl, ref_introns, ref_exons)
  expect_equal(res$n_excluded, 1L)  # A's intron 201-299 (exonic in RA2)
  expect_equal(flag_retained_intron_tx("strict", st_exons_grl, ref_introns, ref_exons)$n_excluded, 0L)
})

test_that("strict and annotation_aware do not flag a novel exon or an intronic transcript", {
  for (mode in c("strict", "annotation_aware")) {
    expect_false(any(c("S_novel_exon", "S_intronic") %in% flagged(mode)), info = mode)
  }
})

test_that("no mode flags a correctly spliced transcript or one on the other strand", {
  for (mode in IR_FILTER_MODES) {
    f <- flagged(mode)
    expect_false("S_spliced" %in% f, info = mode)
    expect_false("S_other_strand" %in% f, info = mode)
  }
})

test_that("a partly covered intron still counts as never-exonic", {
  # an isoform covering only half of B's intron does not exempt it
  partial <- c(ref_exons, gr(1000, 1150))
  expect_true("S_retains_novel" %in%
                flag_retained_intron_tx("annotation_aware", st_exons_grl, ref_introns, partial)$flagged)
})

test_that("consensus IR support is found within an exon, independent of mode", {
  ir_consensus <- gr(1101, 1199)
  expect_equal(ir_supported_tx(ir_consensus, st_exons_grl), "S_retains_novel")
  # so in every mode the supported transcript is not left unsupported
  for (mode in IR_FILTER_MODES) {
    unsupported <- setdiff(flagged(mode), ir_supported_tx(ir_consensus, st_exons_grl))
    expect_false("S_retains_novel" %in% unsupported, info = mode)
  }
})

test_that("the mode defaults to annotation_aware_per_region and rejects unknown values", {
  expect_equal(check_ir_filter_mode(NULL), "annotation_aware_per_region")
  expect_equal(check_ir_filter_mode("annotation_aware"), "annotation_aware")
  expect_error(check_ir_filter_mode("Strict"), "must be legacy, strict, annotation_aware, annotation_aware_per_intron or annotation_aware_per_region; got 'Strict'")
  expect_error(check_ir_filter_mode(c("strict", "legacy")), "must be legacy")
  expect_error(flag_retained_intron_tx("loose", st_exons_grl, ref_introns, ref_exons), "got 'loose'")
})

# annotation_aware_per_intron: each retained intron needs its own IR support.
#   gene E (+): RE1 exons 4000-4100, 4200-4300, 4400-4500
#               (introns 4101-4199 and 4301-4399), neither exonic elsewhere
#   S_two_retained keeps both of E's introns in one exon;
#   S_one_retained keeps only 4101-4199
pi_ref_exons   <- c(ref_exons, gr(c(4000, 4200, 4400), c(4100, 4300, 4500)))
pi_ref_introns <- c(ref_introns, gr(c(4101, 4301), c(4199, 4399)))
pi_st <- c(st_exons_grl, GRangesList(
  S_two_retained = gr(4000, 4500),
  S_one_retained = gr(c(4000, 4400), c(4300, 4500))
))
pi_unsupported <- function(mode, ir) {
  sort(unsupported_retained_intron_tx(mode, pi_st, pi_ref_introns, pi_ref_exons, ir)$unsupported)
}

test_that("per-intron mode removes a transcript with one supported and one unsupported retained intron", {
  ir <- gr(4101, 4199)  # supports only the first of E's introns
  expect_false("S_two_retained" %in% pi_unsupported("annotation_aware", ir))  # whole-transcript excuse
  expect_true("S_two_retained" %in% pi_unsupported("annotation_aware_per_intron", ir))
  expect_false("S_one_retained" %in% pi_unsupported("annotation_aware_per_intron", ir))
})

test_that("per-intron mode keeps a transcript when every retained intron is supported, within 1 bp", {
  ir <- gr(c(4102, 4301), c(4199, 4398))
  expect_false(any(c("S_two_retained", "S_one_retained") %in% pi_unsupported("annotation_aware_per_intron", ir)))
  off <- gr(c(4103, 4301), c(4199, 4399))  # 2 bp off: not the same intron
  expect_true("S_two_retained" %in% pi_unsupported("annotation_aware_per_intron", off))
})

test_that("per-intron mode ignores introns that are exonic elsewhere, like annotation_aware", {
  res <- unsupported_retained_intron_tx("annotation_aware_per_intron", pi_st, pi_ref_introns, pi_ref_exons, GRanges())
  expect_false("S_keeps_annotated" %in% res$unsupported)
  expect_true("S_retains_novel" %in% res$unsupported)
  expect_equal(res$n_excluded, 1L)
  expect_equal(res$n_pairs, 4L)        # B in S_retains_novel, E1+E2 in S_two_retained, E1 in S_one_retained
  expect_equal(res$n_unsupported_pairs, 4L)
  expect_equal(sort(res$flagged), sort(flag_retained_intron_tx("annotation_aware", pi_st, pi_ref_introns, pi_ref_exons)$flagged))
})

test_that("unsupported_retained_intron_tx matches flagged minus supported for the transcript-level modes", {
  ir <- gr(1101, 1199)
  for (mode in c("legacy", "strict", "annotation_aware")) {
    expected <- setdiff(flag_retained_intron_tx(mode, pi_st, pi_ref_introns, pi_ref_exons)$flagged,
                        ir_supported_tx(ir, pi_st))
    expect_equal(sort(pi_unsupported(mode, ir)), sort(expected), info = mode)
  }
})

# annotation_aware_per_region: overlapping introns from alternative splice sites.
#   gene F (+): RF1 exons 5000-5100, 5300-5400 (intron 5101-5299)
#               RF2 exons 5000-5100, 5350-5400 (intron 5101-5349, alt. acceptor)
#   neither intron is exonic elsewhere (RF2's 5300-5349 is intronic... in RF2 only,
#   but exonic in RF1, so 5101-5349 is NOT wholly exonic and still counts).
pr_ref_exons   <- c(pi_ref_exons, gr(c(5000, 5300), c(5100, 5400)), gr(c(5000, 5350), c(5100, 5400)))
pr_ref_introns <- c(pi_ref_introns, gr(c(5101, 5101), c(5299, 5349)))
pr_st <- c(pi_st, GRangesList(S_alt_site_retained = gr(5000, 5400)))
pr_unsupported <- function(mode, ir) {
  sort(unsupported_retained_intron_tx(mode, pr_st, pr_ref_introns, pr_ref_exons, ir)$unsupported)
}

test_that("per-region mode lets one IR support overlapping introns of one retained stretch", {
  ir <- gr(5101, 5299)  # equals RF1's intron only
  expect_true("S_alt_site_retained" %in% pr_unsupported("annotation_aware_per_intron", ir))
  expect_false("S_alt_site_retained" %in% pr_unsupported("annotation_aware_per_region", ir))
})

test_that("per-region mode still needs support for each separate retained region", {
  ir <- gr(4101, 4199)  # S_two_retained keeps two non-overlapping introns; only one supported
  expect_true("S_two_retained" %in% pr_unsupported("annotation_aware_per_region", ir))
  expect_false("S_one_retained" %in% pr_unsupported("annotation_aware_per_region", ir))
  res <- unsupported_retained_intron_tx("annotation_aware_per_region", pr_st, pr_ref_introns, pr_ref_exons, ir)
  expect_equal(res$n_regions, 5L)            # B; E1, E2; E1; F (two introns, one region)
  expect_equal(res$n_unsupported_regions, 3L) # B, E2 in S_two_retained, F
})
