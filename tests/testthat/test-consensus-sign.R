# Unit test for the same-sign rule of granges_consensus.R (direct matches).
# Two tools that report the same junction (MAJIQ vs LeafCutter) or the same
# retained intron (MAJIQ IR vs IRFinder) support each other only if their dPSI
# has the same sign; a pair with opposite signs is dropped.
# The script is run end to end, as Snakemake would run it.
# Run with tests/run_tests.sh (environment: workflow/envs/for_R.yaml + r-testthat).

script <- file.path(module_scripts("02_augment_transcriptome"), "granges_consensus.R")

# Input rows, in the columns of consensus_genes_LSV.tsv.
#   chr1: junctions. G1 1000-2000: MAJIQ and LeafCutter agree (both > 0).
#                    G2 5000-6000: MAJIQ > 0, LeafCutter < 0 (conflict).
#   chr2: retained introns. G3 1000-1500: MAJIQ IR and IRFinder agree (both > 0).
#                           G4 3000-3500: MAJIQ IR > 0, IRFinder < 0 (conflict).
#   chr3: one Whippet exon, away from everything else.
# Junctions and introns sit on different chromosomes, so no IR-vs-LeafCutter
# match is made.
events <- data.frame(
  chr          = c("1", "1", "1", "1", "2", "2", "2", "2", "3"),
  strand       = "+",
  start        = c(1000, 1000, 5000, 5000, 1000, 1000, 3000, 3000, 9000),
  end          = c(2000, 2000, 6000, 6000, 1500, 1500, 3500, 3500, 9100),
  gene_id      = c("G1", "G1", "G2", "G2", "G3", "G3", "G4", "G4", "G5"),
  gene_name    = c("g1", "g1", "g2", "g2", "g3", "g3", "g4", "g4", "g5"),
  tool         = c("Majiq", "Leafcutter", "Majiq", "Leafcutter",
                   "Majiq", "IRFinder", "Majiq", "IRFinder", "Whippet"),
  feature_type = c(rep("splice_junction", 4), rep("intron_retention", 4), "exon_node"),
  lsv_id       = paste0("lsv", 1:9),
  dpsi         = c(0.4, 0.3, 0.4, -0.3, 0.3, 0.25, 0.3, -0.25, 0.2),
  prob         = c(1, NA, 1, NA, 1, NA, 1, NA, 1),
  p_adj        = c(NA, 0.01, NA, 0.01, NA, 0.01, NA, 0.01, NA)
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

test_that("a junction pair with the same dPSI sign is kept, one with opposite signs is dropped", {
  j <- res$lsv[res$lsv$chr == "1", ]
  expect_equal(j$gene_id, "G1")
  expect_equal(j$n_tools, "2")
  expect_equal(j$majiq_dpsi, "0.4")
  expect_equal(j$leafcutter_dpsi, "0.3")
})

test_that("an IR pair with the same dPSI sign is kept, one with opposite signs is dropped", {
  ir <- res$lsv[res$lsv$chr == "2", ]
  expect_equal(ir$gene_id, "G3")
  expect_equal(ir$majiq_dpsi, "0.3")
  expect_equal(ir$irfinder_dpsi, "0.25")
})

test_that("genes supported only by a conflicting pair are left out of the counts", {
  expect_setequal(res$counts$gene_id, c("G1", "G3"))
})

test_that("the log gives the number of pairs dropped for each kind of match", {
  expect_true(any(grepl("Junction-junction matches: 2 cross-tool pairs, 1 dropped for opposite dPSI sign", res$log, fixed = TRUE)))
  expect_true(any(grepl("IR-IR matches: 2 cross-tool pairs, 1 dropped for opposite dPSI sign", res$log, fixed = TRUE)))
})
