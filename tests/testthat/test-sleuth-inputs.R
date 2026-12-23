# Unit and end-to-end tests for how kallisto output reaches sleuth
# (review findings 2 and 3). Behaviour: docs/de_analysis.md.
# Code: 03_de_analysis/.../lib/sleuth_inputs.R and sleuth.R.
# Run with tests/run_tests.sh (environment: workflow/envs/sleuth.yaml + r-testthat).

scripts <- module_scripts("03_de_analysis")
source(file.path(scripts, "lib", "sleuth_inputs.R"))
fixture <- file.path(repo_root, "tests", "fixtures", "sleuth")
samples <- c("CTL_a", "ctl_b", "CTL_c", "trt_D", "TRT_e", "trt_F")

# a fresh, writable copy of the fixture's kallisto output
copy_kallisto <- function() {
  dir <- tempfile("kq_")
  dir.create(dir)
  file.copy(file.path(fixture, "kallisto"), dir, recursive = TRUE)
  file.path(dir, "kallisto")
}
md5 <- function(paths) unname(tools::md5sum(paths))
design <- function() read.table(file.path(fixture, "design.tsv"), sep = "\t", header = TRUE,
                                colClasses = "character")

test_that("transcript IDs lose header text and versions, except MSTRG IDs", {
  expect_equal(clean_transcript_ids(c("ENSMUST00000000011.1|ENSMUSG00000001.1|Gene1|cds",
                                      "ENSMUST00000000012.2", "ENSMUST00000000013",
                                      "MSTRG.12.3", "MSTRG.12.3|extra")),
               c("ENSMUST00000000011", "ENSMUST00000000012", "ENSMUST00000000013",
                 "MSTRG.12.3", "MSTRG.12.3"))
})

test_that("h5 files come from the rule inputs and a missing one stops the run", {
  kq <- copy_kallisto()
  h5 <- h5_files_from_inputs(file.path(kq, samples, "abundance.tsv"))
  expect_equal(names(h5), samples)
  file.remove(file.path(kq, "trt_F", "abundance.h5"))
  expect_error(h5_files_from_inputs(file.path(kq, samples, "abundance.tsv")),
               "abundance.h5 missing for sample\\(s\\): trt_F")
})

test_that("cleaned IDs go into the copies only; kallisto's files are untouched (finding 2)", {
  kq <- copy_kallisto()
  h5 <- h5_files_from_inputs(file.path(kq, samples, "abundance.tsv"))
  before <- md5(h5)
  clean_dir <- paste0(kq, "_cleaned")
  copies <- make_clean_h5_copies(h5, clean_dir)
  expect_equal(md5(h5), before)
  for (s in samples) {
    ids <- rhdf5::h5read(copies[[s]], "/aux/ids")
    expect_false(any(grepl("\\|", ids)))
    expect_true("MSTRG.1.1" %in% ids)
    expect_true("ENSMUST000000011" %in% ids)
    expect_equal(as.vector(ids), as.vector(clean_transcript_ids(rhdf5::h5read(h5[[s]], "/aux/ids"))))
  }
  # a second run gives the same copies and still leaves kallisto's files alone.
  # (Compared by content: HDF5 records write times, so the bytes differ.)
  content <- function(f) list(ids = as.vector(rhdf5::h5read(f, "/aux/ids")),
                              counts = as.vector(rhdf5::h5read(f, "/est_counts")))
  first <- lapply(copies, content)
  make_clean_h5_copies(h5, clean_dir)
  expect_equal(lapply(copies, content), first)
  expect_equal(md5(h5), before)
})

test_that("design rows are paired with their own sample's file by name (finding 3)", {
  d <- design()[c(6, 3, 1, 5, 2, 4), ]          # rows in an arbitrary order
  paired <- pair_design_with_h5(d, rev(samples), "/clean")
  expect_equal(paired$path, file.path("/clean", paired$sample_name, "abundance.h5"))
  expect_equal(paired$group[paired$sample_name == "ctl_b"], "control")
  expect_equal(paired$group[paired$sample_name == "TRT_e"], "treated")
  expect_equal(paired$sample, paired$sample_name)
})

test_that("a design that disagrees with the quantified samples stops the run", {
  d <- design()
  expect_error(pair_design_with_h5(d[-6, ], samples, "/clean"),
               "In design but not quantified: \\[\\]. Quantified but not in design: \\[trt_F\\]")
  expect_error(pair_design_with_h5(d, samples[-1], "/clean"),
               "In design but not quantified: \\[CTL_a\\]")
  expect_error(pair_design_with_h5(rbind(d, d[1, ]), samples, "/clean"),
               "duplicated sample_name\\(s\\) in design: CTL_a")
})

test_that("the first configured group is the baseline, whatever the names", {
  d <- data.frame(group = c("KO", "WT", "KO", "WT"))
  expect_equal(levels(set_baseline_group(d, c("WT", "KO"))$group), c("WT", "KO"))
  expect_equal(levels(set_baseline_group(d, c("KO", "WT"))$group), c("KO", "WT"))
})

test_that("a configured group with no sample in the design stops the run", {
  d <- data.frame(group = c("KO", "WT"))
  expect_error(set_baseline_group(d, c("control", "KO")),
               "experiment.groups not in the design's group column: \\[control\\].*Groups in the design: \\[KO, WT\\]")
})

# End to end: sleuth.R itself, run as Snakemake would, on the fixture.
run_sleuth <- function(kq, out, design_file = file.path(fixture, "design.tsv"),
                       groups = c("control", "treated")) {
  dir.create(out, showWarnings = FALSE)
  run_pipeline_script(file.path(scripts, "sleuth.R"), list(
    input = list(kallisto_tsv = file.path(kq, samples, "abundance.tsv"),
                 t2g_aug_collapsed = file.path(fixture, "t2g_collapsed.csv"),
                 t2g_aug_uncollapsed = file.path(fixture, "t2g_uncollapsed.csv"),
                 design_matrix = design_file),
    output = list(result_collapsed_tpm = file.path(out, "c_tpm.csv"), result_collapsed = file.path(out, "c.csv"),
                  result_uncollapsed_tpm = file.path(out, "u_tpm.csv"), result_uncollapsed = file.path(out, "u.csv")),
    params = list(kallisto_quant_out = kq, groups = groups),
    log = list(file.path(out, "sleuth.log"))), out)
}

test_that("sleuth.R runs, gives identical results on rerun, and never modifies kallisto output", {
  kq <- copy_kallisto()
  h5 <- file.path(kq, samples, "abundance.h5")
  before <- md5(h5)
  out1 <- tempfile("sleuth1_"); out2 <- tempfile("sleuth2_")
  expect_equal(run_sleuth(kq, out1), 0)
  expect_equal(run_sleuth(kq, out2), 0)
  expect_equal(md5(h5), before)
  for (f in c("u.csv", "c.csv", "u_tpm.csv", "c_tpm.csv")) {
    expect_true(file.exists(file.path(out1, f)))
    expect_equal(md5(file.path(out1, f)), md5(file.path(out2, f)))
  }
  u <- read.csv(file.path(out1, "u.csv"))
  expect_false(any(grepl("\\|", u$target_id)))          # IDs were cleaned before sleuth read them
  expect_true("MSTRG.1.1" %in% u$target_id)
})

test_that("leftover sample folders are ignored by sleuth.R", {
  kq <- copy_kallisto()
  file.copy(file.path(kq, "CTL_a"), file.path(dirname(kq), "tmp_old"), recursive = TRUE)
  file.rename(file.path(dirname(kq), "tmp_old", "CTL_a"), file.path(kq, "ZZ_old_sample"))
  dir.create(file.path(paste0(kq, "_cleaned"), "AA_old_sample"), recursive = TRUE)
  ref <- tempfile("sleuth_ref_"); left <- tempfile("sleuth_left_")
  clean <- copy_kallisto()
  expect_equal(run_sleuth(clean, ref), 0)
  expect_equal(run_sleuth(kq, left), 0)
  expect_equal(md5(file.path(left, "u.csv")), md5(file.path(ref, "u.csv")))
  expect_equal(md5(file.path(left, "c.csv")), md5(file.path(ref, "c.csv")))
})

test_that("sleuth.R stops when the design names a sample that was not quantified", {
  kq <- copy_kallisto()
  bad <- tempfile(fileext = ".tsv")
  d <- design(); d$sample_name[1] <- "CTL_renamed"
  write.table(d, bad, sep = "\t", quote = FALSE, row.names = FALSE)
  out <- tempfile("sleuth_bad_")
  expect_false(run_sleuth(kq, out, bad) == 0)
  expect_match(paste(readLines(file.path(out, "sleuth.log")), collapse = "\n"),
               "design and kallisto inputs disagree")
})

test_that("sleuth.R gives the same results for other group names (WT as baseline, KO)", {
  other <- tempfile(fileext = ".tsv")
  d <- design(); d$group <- c(control = "WT", treated = "KO")[d$group]
  write.table(d, other, sep = "\t", quote = FALSE, row.names = FALSE)
  ref <- tempfile("sleuth_ct_"); out <- tempfile("sleuth_wtko_"); swapped <- tempfile("sleuth_swap_")
  expect_equal(run_sleuth(copy_kallisto(), ref), 0)
  expect_equal(run_sleuth(copy_kallisto(), out, other, c("WT", "KO")), 0)
  expect_equal(run_sleuth(copy_kallisto(), swapped, other, c("KO", "WT")), 0)
  for (f in c("u.csv", "c.csv")) {
    expect_equal(md5(file.path(out, f)), md5(file.path(ref, f)))
    # reversing the configured order reverses the effect, so the order is really used
    a <- read.csv(file.path(ref, f)); b <- read.csv(file.path(swapped, f))
    expect_equal(b$b_wald[match(a$target_id, b$target_id)], -a$b_wald)
  }
})
