# Unit tests for removing "novel" transcripts identical to a reference transcript.
# Rule: docs/reference_match.md. Code: 02_augment_transcriptome/.../lib/reference_match.R
# Run with tests/run_tests.sh (environment: workflow/envs/for_R.yaml + r-testthat).

suppressMessages({
  library(GenomicRanges)
  library(GenomicFeatures)
})
source(file.path(module_scripts("02_augment_transcriptome"), "lib", "reference_match.R"))

# introns of one transcript, as start/end vectors
introns <- function(starts, ends, chr = "1", strand = "+") {
  GRanges(chr, IRanges(starts, ends), strand = strand)
}
grl <- function(...) GRangesList(list(...))
matched <- function(cand, ref) exact_reference_matches(cand, ref)$transcript_id

ref <- grl(
  ENST_A  = introns(c(200, 500), c(299, 599)),
  ENST_A2 = introns(c(200, 500), c(299, 599)),                # redundant copy of A
  ENST_B  = introns(c(1200, 1500, 1800), c(1299, 1599, 1899)),
  ENST_C  = introns(c(3200, 3500), c(3299, 3599), strand = "-"),
  ENST_D  = GRanges()                                          # single-exon
)

test_that("an identical intron chain is matched and every identical reference is listed", {
  m <- exact_reference_matches(grl(MSTRG.1.1 = introns(c(200, 500), c(299, 599))), ref)
  expect_equal(m$transcript_id, "MSTRG.1.1")
  expect_equal(m$n_introns, 2L)
  expect_equal(m$reference_transcript_ids, "ENST_A,ENST_A2")
})

test_that("a chain differing by one base at one splice site is not matched", {
  expect_length(matched(grl(MSTRG.1.2 = introns(c(200, 500), c(299, 600))), ref), 0)
  expect_length(matched(grl(MSTRG.1.3 = introns(c(201, 500), c(299, 599))), ref), 0)
})

test_that("a subset or superset of a reference chain is not matched", {
  expect_length(matched(grl(sub = introns(c(1500, 1800), c(1599, 1899))), ref), 0)
  expect_length(matched(grl(sup = introns(c(200, 500, 800), c(299, 599, 899))), ref), 0)
})

test_that("strand and chromosome must agree", {
  expect_length(matched(grl(s = introns(c(200, 500), c(299, 599), strand = "-")), ref), 0)
  expect_length(matched(grl(c = introns(c(200, 500), c(299, 599), chr = "2")), ref), 0)
})

test_that("intron order does not matter (minus-strand transcripts list introns 3' to 5')", {
  m <- exact_reference_matches(grl(MSTRG.3.1 = introns(c(3500, 3200), c(3599, 3299), strand = "-")), ref)
  expect_equal(m$reference_transcript_ids, "ENST_C")
})

test_that("single-exon transcripts are never matched", {
  expect_length(matched(grl(MSTRG.4.1 = GRanges()), ref), 0)
})

test_that("only matching candidates are returned, sorted, with the expected columns", {
  m <- exact_reference_matches(grl(
    MSTRG.9.1 = introns(c(1200, 1500, 1800), c(1299, 1599, 1899)),
    MSTRG.2.1 = introns(c(5000), c(5099)),
    MSTRG.1.1 = introns(c(200, 500), c(299, 599))
  ), ref)
  expect_equal(m$transcript_id, c("MSTRG.1.1", "MSTRG.9.1"))
  expect_equal(names(m), c("transcript_id", "n_introns", "reference_transcript_ids"))
})

test_that("no candidates or no matches give an empty table with the same columns", {
  for (cand in list(GRangesList(), grl(x = introns(5000, 5099)))) {
    m <- exact_reference_matches(cand, ref)
    expect_equal(nrow(m), 0)
    expect_equal(names(m), c("transcript_id", "n_introns", "reference_transcript_ids"))
  }
})

test_that("works on introns derived from GTF exons the way gtf_consensus.R derives them", {
  exon <- function(tx, gene, starts, ends, strand) {
    GRanges("1", IRanges(starts, ends), strand = strand, type = "exon",
            transcript_id = tx, gene_id = gene)
  }
  tx_ranges <- function(g) {
    tx <- unlist(range(split(g, g$transcript_id)))
    mcols(tx) <- data.frame(type = "transcript", transcript_id = names(tx),
                            gene_id = g$gene_id[match(names(tx), g$transcript_id)])
    c(unname(tx), g)
  }
  ref_gtf <- tx_ranges(c(
    exon("ENSMUST01", "ENSMUSG01", c(100, 300, 600), c(199, 499, 900), "-"),
    exon("ENSMUST02", "ENSMUSG01", c(100, 600), c(199, 900), "-")
  ))
  # same chain as ENSMUST01, different ends; exons listed out of order
  st_gtf <- tx_ranges(c(
    exon("MSTRG.7.1", "MSTRG.7", c(600, 120, 300), c(950, 199, 499), "-"),
    exon("MSTRG.7.2", "MSTRG.7", c(120, 300, 600), c(199, 520, 950), "-")
  ))
  txi <- function(g) {
    txdb <- suppressWarnings(txdbmaker::makeTxDbFromGRanges(g))
    GenomicFeatures::intronsByTranscript(txdb, use.names = TRUE)
  }
  m <- exact_reference_matches(txi(st_gtf), txi(ref_gtf))
  expect_equal(m$transcript_id, "MSTRG.7.1")
  expect_equal(m$reference_transcript_ids, "ENSMUST01")
})
