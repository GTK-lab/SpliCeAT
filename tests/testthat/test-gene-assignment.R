# Unit tests for novel-transcript gene assignment (review finding 5).
# Rule: docs/gene_assignment.md. Code: 02_augment_transcriptome/.../lib/gene_assignment.R
# Run with tests/run_tests.sh (environment: workflow/envs/for_R.yaml + r-testthat).

source(file.path(module_scripts("02_augment_transcriptome"), "lib", "gene_assignment.R"))

# one event row; gene may be a comma-separated list
ev <- function(tx, gene, start, type = "splice_junction", chr = "1", strand = "-", end = start + 100) {
  data.frame(transcript_id = tx, event_type = type, chr = chr, strand = strand,
             start = start, end = end, gene_id = gene, stringsAsFactors = FALSE)
}
locus <- function(...) {
  x <- list(...)
  data.frame(gene_id = rep(names(x), lengths(x)), ref_gene_id = unlist(x, use.names = FALSE),
             stringsAsFactors = FALSE)
}
assign1 <- function(events, tx = "MSTRG.1.1", loc = "MSTRG.1", locus_genes = locus(), clean = identity) {
  warnings <- character()
  a <- assign_novel_gene(tx, loc, count_gene_support(events, clean), locus_genes,
                         warn = function(m) warnings <<- c(warnings, m))
  a$warnings <- warnings
  a
}

test_that("a transcript whose events name one gene gets that gene", {
  a <- assign1(rbind(ev("MSTRG.1.1", "GENE_A", 100), ev("MSTRG.1.1", "GENE_A", 300)))
  expect_equal(a$gene, "GENE_A")
  expect_equal(a$rule, "single_event_gene")
  expect_equal(a$candidates, "GENE_A(2)")
  expect_length(a$warnings, 0)
})

test_that("the event's gene wins over the locus's first gene (the Ankrd23/Ankrd39 bug)", {
  # The locus is annotated with GENE_FIRST first, but the only event is in GENE_EVENT.
  # Before the fix, the first locus gene was used.
  a <- assign1(ev("MSTRG.1.1", "GENE_EVENT", 100),
               locus_genes = locus("MSTRG.1" = c("GENE_FIRST", "GENE_EVENT")))
  expect_equal(a$gene, "GENE_EVENT")
  expect_equal(a$rule, "single_event_gene")
})

test_that("events in overlapping genes credit every listed gene; most events wins (Islr/Islr2 pattern)", {
  events <- rbind(ev("MSTRG.1.1", "GENE_A,GENE_B", 100),
                  ev("MSTRG.1.1", "GENE_A,GENE_B", 300),
                  ev("MSTRG.1.1", "GENE_B", 500))
  a <- assign1(events)
  expect_equal(a$gene, "GENE_B")
  expect_equal(a$rule, "most_supporting_events")
  expect_equal(a$candidates, "GENE_A(2),GENE_B(3)")
})

test_that("a tie is broken by the gene on the StringTie locus", {
  a <- assign1(ev("MSTRG.1.1", "GENE_A,GENE_B", 100),
               locus_genes = locus("MSTRG.1" = "GENE_B", "MSTRG.2" = "GENE_A"))
  expect_equal(a$gene, "GENE_B")
  expect_equal(a$rule, "tie_broken_by_locus")
  expect_length(a$warnings, 0)
})

test_that("a tie the locus cannot break takes the smallest gene ID and warns", {
  both_on_locus <- assign1(ev("MSTRG.1.1", "GENE_B,GENE_A", 100),
                           locus_genes = locus("MSTRG.1" = c("GENE_B", "GENE_A")))
  expect_equal(both_on_locus$gene, "GENE_A")
  expect_equal(both_on_locus$rule, "tie_smallest_gene_id")
  expect_match(both_on_locus$warnings, "MSTRG.1.1 tied between GENE_A,GENE_B; picked GENE_A")

  none_on_locus <- assign1(ev("MSTRG.1.1", "GENE_B,GENE_A", 100))
  expect_equal(none_on_locus$gene, "GENE_A")
  expect_equal(none_on_locus$rule, "tie_smallest_gene_id")
  expect_length(none_on_locus$warnings, 1)
})

test_that("with several tied genes on the locus, only those are considered", {
  # GENE_A is tied but not on the locus; GENE_B and GENE_C are tied and on it.
  a <- assign1(ev("MSTRG.1.1", "GENE_A,GENE_B,GENE_C", 100),
               locus_genes = locus("MSTRG.1" = c("GENE_C", "GENE_B")))
  expect_equal(a$gene, "GENE_B")
  expect_equal(a$rule, "tie_smallest_gene_id")
})

test_that("the same event listed twice counts once", {
  events <- rbind(ev("MSTRG.1.1", "GENE_A", 100), ev("MSTRG.1.1", "GENE_A", 100),
                  ev("MSTRG.1.1", "GENE_B", 300), ev("MSTRG.1.1", "GENE_B", 500))
  a <- assign1(events)
  expect_equal(a$gene, "GENE_B")
  expect_equal(a$candidates, "GENE_A(1),GENE_B(2)")
})

test_that("event types are distinct events even at the same coordinates", {
  events <- rbind(ev("MSTRG.1.1", "GENE_A", 100, type = "splice_junction"),
                  ev("MSTRG.1.1", "GENE_A", 100, type = "intron_retention"),
                  ev("MSTRG.1.1", "GENE_B", 300))
  expect_equal(assign1(events)$gene, "GENE_A")
})

test_that("gene IDs are cleaned before counting, so versions do not split a gene", {
  strip_version <- function(x) sub("\\..*$", "", x)
  events <- rbind(ev("MSTRG.1.1", "ENSG01.2", 100), ev("MSTRG.1.1", "ENSG01.3", 300),
                  ev("MSTRG.1.1", "ENSG02.1", 500))
  a <- assign1(events, clean = strip_version)
  expect_equal(a$gene, "ENSG01")
  expect_equal(a$candidates, "ENSG01(2),ENSG02(1)")
})

test_that("blank and missing gene IDs are ignored", {
  events <- rbind(ev("MSTRG.1.1", "GENE_A", 100), ev("MSTRG.1.1", "", 300),
                  ev("MSTRG.1.1", NA, 500), ev("MSTRG.1.1", "GENE_A, ", 700))
  a <- assign1(events)
  expect_equal(a$gene, "GENE_A")
  expect_equal(a$candidates, "GENE_A(2)")
})

test_that("a transcript with no events falls back to the locus, with a warning", {
  other <- ev("MSTRG.9.1", "GENE_X", 100)
  with_locus <- assign1(other, locus_genes = locus("MSTRG.1" = c("GENE_L1", "GENE_L2")))
  expect_equal(with_locus$gene, "GENE_L1")
  expect_equal(with_locus$rule, "no_events_locus_fallback")
  expect_length(with_locus$warnings, 1)

  without_locus <- assign1(other)
  expect_equal(without_locus$gene, "MSTRG.1")
  expect_equal(without_locus$rule, "no_events_no_locus_gene")
  expect_length(without_locus$warnings, 1)
})

test_that("assign_novel_genes handles several transcripts and empty input", {
  events <- rbind(ev("MSTRG.1.1", "GENE_A", 100), ev("MSTRG.2.1", "GENE_B", 900))
  novel <- data.frame(target_id = c("MSTRG.1.1", "MSTRG.2.1"), gene_id = c("MSTRG.1", "MSTRG.2"),
                      stringsAsFactors = FALSE)
  out <- assign_novel_genes(novel, count_gene_support(events), locus())
  expect_equal(out$ens_gene, c("GENE_A", "GENE_B"))
  expect_equal(out$stringtie_locus, c("MSTRG.1", "MSTRG.2"))
  expect_equal(names(out), c("target_id", "stringtie_locus", "ens_gene", "rule", "candidate_genes_n_events"))

  empty <- assign_novel_genes(novel[0, ], count_gene_support(events[0, ]), locus())
  expect_equal(nrow(empty), 0)
  expect_equal(nrow(count_gene_support(events[0, ])), 0)
})
