# Unit test for the IR-vs-junction match of granges_consensus.R (step 2.3).
# A retained intron is supported by a LeafCutter or MAJIQ junction with the same
# coordinates (+-1) and the opposite dPSI sign. A LeafCutter junction gets credit
# back from the IR call; a MAJIQ junction does not.
# The script is run end to end, as Snakemake would run it.
# Run with tests/run_tests.sh (environment: workflow/envs/for_R.yaml + r-testthat).

script <- file.path(module_scripts("02_augment_transcriptome"), "granges_consensus.R")

# Input rows, in the columns of consensus_genes_LSV.tsv. Each case is on its own
# chromosome. The junction starts 1 bp after the intron, so the IR row and the
# junction row stay apart in the output.
#   chr4 G6: IRFinder IR > 0, MAJIQ junction < 0      -> IR kept, junction not
#   chr5 G7: IRFinder IR > 0, LeafCutter junction < 0 -> both kept
#   chr6 G8: IRFinder IR > 0, MAJIQ junction > 0      -> neither (same sign)
#   chr7 G9: MAJIQ IR > 0, MAJIQ junction < 0         -> neither (same tool)
events <- data.frame(
  chr          = c("4", "4", "5", "5", "6", "6", "7", "7"),
  strand       = "+",
  start        = c(1000, 1001, 1000, 1001, 1000, 1001, 1000, 1001),
  end          = 1500,
  gene_id      = rep(c("G6", "G7", "G8", "G9"), each = 2),
  gene_name    = rep(c("g6", "g7", "g8", "g9"), each = 2),
  tool         = c("IRFinder", "Majiq", "IRFinder", "Leafcutter",
                   "IRFinder", "Majiq", "Majiq", "Majiq"),
  feature_type = rep(c("intron_retention", "splice_junction"), 4),
  lsv_id       = paste0("lsv", 1:8),
  dpsi         = c(0.3, -0.35, 0.3, -0.35, 0.3, 0.35, 0.3, -0.35),
  prob         = c(NA, 1, NA, NA, NA, 1, 1, 1),
  p_adj        = c(0.01, NA, 0.01, 0.01, 0.01, NA, NA, NA)
)

run_consensus <- function(events) {
  out <- tempfile("consensus_")
  dir.create(out)
  input <- file.path(out, "consensus_genes_LSV.tsv")
  write.table(events, input, sep = "\t", row.names = FALSE, quote = FALSE)
  status <- run_pipeline_script(script, list(
    input  = list(consensus_events = input),
    output = list(consensus_events_LSVs   = file.path(out, "consensus_granges_LSV.tsv"),
                  consensus_events_counts = file.path(out, "consensus_granges_count.tsv")),
    log    = list(file.path(out, "granges_consensus.log"))), out)
  list(status = status, out = out,
       lsv    = read.delim(file.path(out, "consensus_granges_LSV.tsv"), colClasses = "character"),
       counts = read.delim(file.path(out, "consensus_granges_count.tsv"), colClasses = "character"),
       log    = readLines(file.path(out, "granges_consensus.log")))
}

res <- run_consensus(events)

test_that("granges_consensus.R runs", {
  expect_equal(res$status, 0)
})

test_that("a MAJIQ junction with the opposite sign supports the IR call, but gets no credit back", {
  g <- res$lsv[res$lsv$chr == "4", ]
  expect_equal(nrow(g), 1)
  expect_equal(g$start, "1000")
  expect_equal(g$n_tools, "2")
  expect_equal(g$irfinder_feature_type, "intron_retention")
  expect_equal(g$majiq_feature_type, "(IR_sign_match)")
})

test_that("a LeafCutter junction and the IR call support each other, as before", {
  g <- res$lsv[res$lsv$chr == "5", ]
  expect_setequal(g$start, c("1000", "1001"))
  ir <- g[g$start == "1000", ]
  j  <- g[g$start == "1001", ]
  expect_equal(ir$leafcutter_feature_type, "(IR_sign_match)")
  expect_equal(j$leafcutter_feature_type, "splice_junction")
  expect_equal(j$irfinder_feature_type, "(IR_match)")
})

test_that("a junction with the same sign, or from the same tool as the IR call, is no support", {
  expect_false(any(res$lsv$chr %in% c("6", "7")))
})

# The gene counts table counts the tools that reported validated rows, so G6,
# where only the IRFinder row is validated, is not in it (as for any one-sided
# match); the table is a summary and is not read downstream.
test_that("the counts and the log follow the matches", {
  expect_setequal(res$counts$gene_id, "G7")
  expect_true(any(grepl("IR-junction pairs with opposite dPSI sign: 1 with LeafCutter, 1 with MAJIQ.", res$log, fixed = TRUE)))
})
