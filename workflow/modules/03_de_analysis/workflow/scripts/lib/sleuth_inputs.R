# Preparing kallisto output and the experimental design for sleuth.
#
# Used by sleuth.R and by the unit tests in tests/testthat/test-sleuth-inputs.R.
# Behaviour and history: docs/de_analysis.md; keep that page in step with any
# change here. Needs rhdf5 for make_clean_h5_copies().

# One abundance.h5 per sample, derived from the rule's abundance.tsv inputs
# (never from listing the kallisto output folder). Named by sample. Stops if
# any h5 file is missing.
h5_files_from_inputs <- function(kallisto_tsv) {
  h5_files <- file.path(dirname(kallisto_tsv), "abundance.h5")
  names(h5_files) <- basename(dirname(kallisto_tsv))
  missing_h5 <- h5_files[!file.exists(h5_files)]
  if (length(missing_h5) > 0) {
    stop(sprintf("PREP: kallisto abundance.h5 missing for sample(s): %s",
                 paste(names(missing_h5), collapse = ", ")))
  }
  h5_files
}

# Transcript IDs as used in the t2g tables: drop everything from the first
# "|" (FASTA header text) and, except for StringTie IDs (MSTRG.*), the
# version suffix from the first ".".
clean_transcript_ids <- function(ids) {
  ids <- gsub("\\|.*", "", ids)
  ifelse(!grepl("^MSTRG", ids), gsub("\\..*", "", ids), ids)
}

# Copy each sample's abundance.h5 to <clean_dir>/<sample>/abundance.h5 and
# clean the transcript IDs IN THE COPY ONLY; kallisto's own file is never
# written to. Returns the copies' paths, named by sample.
make_clean_h5_copies <- function(h5_files, clean_dir, log = function(msg) invisible(NULL)) {
  if (!dir.exists(clean_dir)) dir.create(clean_dir, recursive = TRUE)
  copies <- character()
  for (sample_name in names(h5_files)) {
    sample_dir <- file.path(clean_dir, sample_name)
    if (!dir.exists(sample_dir)) dir.create(sample_dir, recursive = TRUE)
    new_h5_path <- file.path(sample_dir, "abundance.h5")
    if (!file.copy(h5_files[[sample_name]], new_h5_path, overwrite = TRUE)) {
      stop(sprintf("PREP: could not copy %s to %s", h5_files[[sample_name]], new_h5_path))
    }
    ids <- rhdf5::h5read(new_h5_path, "/aux/ids")
    rhdf5::h5write(clean_transcript_ids(ids), new_h5_path, "/aux/ids")
    rhdf5::h5closeAll()
    copies[sample_name] <- new_h5_path
    log(sprintf("PREP: Cleaned copy created for sample: %s", sample_name))
  }
  copies
}

# Pair each design row with its sample's cleaned h5 file BY NAME. Stops on
# duplicated sample names or if the design and the quantified samples
# differ. Returns the design sorted by sample, with columns sample and path.
pair_design_with_h5 <- function(metadf, quantified_samples, clean_dir) {
  metadf$sample <- metadf$sample_name
  if (anyDuplicated(metadf$sample)) {
    stop(sprintf("PREP: duplicated sample_name(s) in design: %s",
                 paste(unique(metadf$sample[duplicated(metadf$sample)]), collapse = ", ")))
  }
  not_quantified <- setdiff(metadf$sample, quantified_samples)
  not_in_design  <- setdiff(quantified_samples, metadf$sample)
  if (length(not_quantified) > 0 || length(not_in_design) > 0) {
    stop(sprintf(paste0("PREP: design and kallisto inputs disagree. ",
                        "In design but not quantified: [%s]. Quantified but not in design: [%s]."),
                 paste(not_quantified, collapse = ", "), paste(not_in_design, collapse = ", ")))
  }
  metadf <- metadf[order(metadf$sample, decreasing = FALSE), ]
  metadf$path <- file.path(clean_dir, metadf$sample, "abundance.h5")
  metadf
}

# Make the design's group column a factor whose baseline is the first of the
# two configured groups (experiment.groups). Stops if either is not in the
# design.
set_baseline_group <- function(metadf, groups) {
  missing_groups <- setdiff(groups, metadf$group)
  if (length(missing_groups) > 0) {
    stop(sprintf(paste0("PREP: experiment.groups not in the design's group column: [%s]. ",
                        "Groups in the design: [%s]."),
                 paste(missing_groups, collapse = ", "),
                 paste(sort(unique(metadf$group)), collapse = ", ")))
  }
  metadf$group <- relevel(as.factor(metadf$group), groups[1])
  metadf
}
