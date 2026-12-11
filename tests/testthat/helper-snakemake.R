# A stand-in for the `snakemake` object that Snakemake gives R scripts, so a
# pipeline script can be run directly in a test. `source` mirrors
# snakemake@source(): paths are relative to the script's own folder.
setClass("SnakemakeMock", representation(input = "list", output = "list", params = "list",
                                         log = "list", scriptdir = "character", source = "function"))
snakemake_mock <- function(script, input = list(), output = list(), params = list(), log = list()) {
  scriptdir <- dirname(script)
  new("SnakemakeMock", input = input, output = output, params = params, log = log,
      scriptdir = scriptdir, source = function(f) source(file.path(scriptdir, f)))
}
# Run a pipeline script in a fresh R process with the mock; returns the exit status.
run_pipeline_script <- function(script, mock_args, workdir) {
  runner <- file.path(workdir, "run_script.R")
  saveRDS(mock_args, file.path(workdir, "mock_args.rds"))
  writeLines(c(
    sprintf('source("%s")', file.path(testthat::test_path(), "helper-snakemake.R")),
    sprintf('a <- readRDS("%s")', file.path(workdir, "mock_args.rds")),
    sprintf('snakemake <- do.call(snakemake_mock, c(list(script = "%s"), a))', script),
    sprintf('source("%s")', script)), runner)
  system2(file.path(R.home("bin"), "Rscript"), runner, stdout = FALSE, stderr = FALSE)
}
