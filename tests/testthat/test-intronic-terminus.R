# Unit tests for the novelty report's intronic-terminus label.
# Rule: docs/intronic_terminus.md. Code: 02_augment_transcriptome/.../lib/intronic_terminus.R
# Run with tests/run_tests.sh (environment: workflow/envs/for_R.yaml + r-testthat).

suppressMessages({
  library(GenomicRanges)
  library(data.table)
})
source(file.path(module_scripts("02_augment_transcriptome"), "lib", "intronic_terminus.R"))

# exons of one transcript as a data.table
tx <- function(id, starts, ends, chr = "1", strand = "+") {
  data.table(transcript_id = id, seqid = chr, strand = strand, start = as.integer(starts), end = as.integer(ends))
}

ref <- rbind(
  # chr1 +: T1 [100-200] [300-400] [500-600] [700-800]; T2 starts earlier, at 20
  tx("T1", c(100, 300, 500, 700), c(200, 400, 600, 800)),
  tx("T2", c(20, 300, 500), c(40, 400, 600)),
  # chr2 -: T3
  tx("T3", c(100, 300, 500), c(200, 400, 600), chr = "2", strand = "-"),
  # chr3 +: 300 is an acceptor in T4 but the TSS of T5
  tx("T4", c(100, 300), c(200, 400), chr = "3"),
  tx("T5", c(300, 500), c(400, 600), chr = "3")
)
run <- function(...) {
  out <- intronic_termini(rbind(...), ref)
  setkey(out, transcript_id)
  out
}

test_that("ends inside reference exons are 'exon' and not flagged", {
  o <- run(tx("N1", c(150, 300), c(200, 400)))
  expect_equal(o["N1", c(terminus_5p, terminus_3p, intronic_terminus)], c("exon", "exon", "no"))
  expect_true(is.na(o["N1", tail_5p]) && is.na(o["N1", tail_3p]))
})

test_that("a last exon reading through a donor is past_splice_site, with its tail length", {
  o <- run(tx("N2", c(100, 300), c(200, 450)))
  expect_equal(o["N2", terminus_3p], "past_splice_site")
  expect_equal(o["N2", tail_3p], 50L)
  expect_equal(o["N2", intronic_terminus], "past_splice_site")
})

test_that("a first exon starting before an acceptor is past_splice_site at the 5' end", {
  o <- run(tx("N3", c(250, 500), c(400, 600)))
  expect_equal(o["N3", c(terminus_5p, terminus_3p)], c("past_splice_site", "exon"))
  expect_equal(o["N3", tail_5p], 50L)
})

test_that("a start inside a longer isoform's intron, before an annotated TSS, is past_annotated_end", {
  o <- run(tx("N4", c(80, 300), c(200, 400)))
  expect_equal(o["N4", terminus_5p], "past_annotated_end")
  expect_equal(o["N4", tail_5p], 20L)
  expect_equal(o["N4", intronic_terminus], "past_annotated_end")
})

test_that("a boundary that is a splice site in one transcript and a TSS in another is past_annotated_end", {
  o <- run(tx("N5", c(250, 500), c(400, 600), chr = "3"))
  expect_equal(o["N5", terminus_5p], "past_annotated_end")
  expect_equal(o["N5", tail_5p], 50L)
})

test_that("a terminal exon wholly inside an intron is intronic_exon, not a tail", {
  o <- run(tx("N6", c(220, 300), c(260, 400)))
  expect_equal(o["N6", terminus_5p], "intronic_exon")
  expect_true(is.na(o["N6", tail_5p]))
  expect_equal(o["N6", intronic_terminus], "no")
})

test_that("an end beyond every reference transcript is beyond_annotation", {
  o <- run(tx("N7", c(5, 300), c(40, 400)), tx("N8", c(500, 700), c(600, 850)))
  expect_equal(o["N7", terminus_5p], "beyond_annotation")
  expect_equal(o["N8", terminus_3p], "beyond_annotation")
  expect_equal(o[c("N7", "N8"), intronic_terminus], c("no", "no"))
})

test_that("on the minus strand the right genomic end is the 5' end", {
  o <- run(tx("N9", c(150, 300), c(200, 450), chr = "2", strand = "-"))
  expect_equal(o["N9", c(terminus_5p, terminus_3p)], c("past_splice_site", "exon"))
  expect_equal(o["N9", tail_5p], 50L)
})

test_that("reference exons on the other strand do not count", {
  o <- run(tx("N10", c(150, 300), c(200, 450), chr = "2", strand = "+"))
  expect_equal(o["N10", c(terminus_5p, terminus_3p)], c("beyond_annotation", "beyond_annotation"))
})

test_that("single-exon transcripts are left out; exon order in the input does not matter", {
  o <- run(tx("S1", 100, 450), tx("N2r", c(300, 100), c(450, 200)))
  expect_false("S1" %in% o$transcript_id)
  expect_equal(o["N2r", terminus_3p], "past_splice_site")
  expect_equal(o["N2r", tail_3p], 50L)
})
