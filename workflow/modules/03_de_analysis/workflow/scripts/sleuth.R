# sleuth for differential transcript expression analysis

# SNAKEMAKE PARAMS
kallisto_input  <- snakemake@input[["kallisto_tsv"]]
t2g_collapsed   <- snakemake@input[["t2g_aug_collapsed"]]
t2g_uncollapsed <- snakemake@input[["t2g_aug_uncollapsed"]]

design_matrix   <- snakemake@input[["design_matrix"]]

kq_out <- snakemake@params[["kallisto_quant_out"]]
groups <- as.character(unlist(snakemake@params[["groups"]])) # experiment.groups, baseline first

result_collapsed_tpm   <- snakemake@output[["result_collapsed_tpm"]]
result_collapsed       <- snakemake@output[["result_collapsed"]]
result_uncollapsed_tpm <- snakemake@output[["result_uncollapsed_tpm"]]
result_uncollapsed     <- snakemake@output[["result_uncollapsed"]]

# LOGGER SETUP
library(lgr)
log_file <- snakemake@log[[1]]
log_con  <- file(log_file, open = "a")

sink(log_con, append = FALSE)
sink(log_con, append = FALSE, type = "message")

lgr$set_appenders(list())
lgr$set_propagate(FALSE)

lgr$add_appender(AppenderFile$new(log_file, threshold = "all"), name = "snakemake_file_log")

options(lgr.log_messages = TRUE)
options(lgr.log_warnings = TRUE)
options(warn = 1)

# LIBRARIES
lgr$info("PREP: Loading libraries...")
suppressMessages({
library(rhdf5)
library(yaml)
library(tidyverse)
library(sleuth)
})

# CLEANED H5 COPIES
# kallisto writes one abundance.h5 per sample. Its transcript IDs carry trailing
# information (FASTA header text after "|", and Ensembl version suffixes such as
# ".3") that must be removed so they match the t2g tables. sleuth reads the IDs
# from the h5 file, so we make a cleaned copy of each sample's h5 and point
# sleuth at the copies.
#
# Two rules keep this correct and repeatable:
#   1. The list of samples comes from this rule's own inputs (one kallisto
#      folder per sample in the design), never from listing the kallisto output
#      folder. Leftover folders from earlier runs are therefore never used.
#   2. Cleaned IDs are written ONLY into the copy. kallisto's own abundance.h5
#      is never modified, so its output stays exactly as kallisto wrote it and
#      a rerun of this rule gives the same result as the first run.
#      (Before Dec 2026 the cleaned IDs were written back into kallisto's
#      original file, so the first run read uncleaned IDs and kallisto's
#      output was changed in place.)
lgr$info("PREP: Making cleaned copies of the kallisto h5 files...")

# The logic lives in lib/sleuth_inputs.R (shared with the unit tests).
snakemake@source("lib/sleuth_inputs.R")

h5_files <- h5_files_from_inputs(kallisto_input)
clean_kq_out <- paste0(trimws(kq_out, which = "right", whitespace = "/"), "_cleaned")
clean_h5_files <- make_clean_h5_copies(h5_files, clean_kq_out, log = function(msg) lgr$info(msg))

lgr$info(sprintf("PREP: Abundance Files Updated."))

lgr$info("PREP: Loading t2g dataframes...")
t2g_augment_uncollapsed <- read.csv(paste(t2g_uncollapsed, sep=""))
t2g_augment_collapsed <- read.csv(paste(t2g_collapsed, sep=""))

# EXPERIMENTAL DESIGN
# Each design row is paired with its own sample's cleaned h5 file BY NAME;
# the run stops if the design and the kallisto inputs do not name exactly the
# same samples (see docs/de_analysis.md).
lgr$info("PREP: Loading in experimental design...")
metadf <- read.table(paste(design_matrix, sep=""), sep = '\t', header = TRUE, colClasses = c("character"))
metadf <- pair_design_with_h5(metadf, names(h5_files), clean_kq_out)
lgr$info("PREP: Loading pairing for each sample...")
metadf

# The first configured group is the baseline; effects (b_wald) are second minus first.
metadf <- set_baseline_group(metadf, groups)
group_beta <- paste0("group", groups[2])
lvls <- levels(metadf$group)
lgr$info("PREP: Detected groups- %s", paste(lvls, collapse = ", "))

n_samples    <- nrow(metadf)
lgr$info("Total samples: %d", n_samples)

############## ANALYSIS 1 - NO COLLAPSING ################
lgr$info("SLEUTH UNCOLLAPSED: Begin Analysis...")

so <- sleuth_prep(metadf,
				  ~group,
				  extra_bootstrap_summary = TRUE,
				  gene_mode               = FALSE,
				  transformation_function = function(x) log2(x + 0.5)
				) %>%
      sleuth_fit(~1, 'reduced') %>%
      sleuth_fit(~group, 'full') %>%
      sleuth_lrt('reduced', 'full') %>%
      sleuth_wt(which_beta = group_beta)

sleuth_tx_lrt <- sleuth_results(so, 'reduced:full', 'lrt', show_all = FALSE, pval_aggregate = FALSE)
sleuth_tx_wald <- sleuth_results(so, group_beta, 'Wald', show_all = FALSE, pval_aggregate = FALSE)

colnames(sleuth_tx_lrt) <- c("target_id",
                             "pval_lrt",
                             "qval_lrt",
                             "test_stat_lrt",
                             "rss_lrt",
                             "degrees_free_lrt",
                             "mean_obs_lrt",
                             "var_obs_lrt",
                             "tech_var_lrt",
                             "sigma_sq_lrt",
                             "smooth_sigma_sq_lrt",
                             "final_sigma_sq_lrt")

colnames(sleuth_tx_wald) <- c("target_id",
                              "pval_wald",
                              "qval_wald",
                              "b_wald",
                              "se_b_wald",
                              "mean_obs_wald",
                              "var_obs_wald",
                              "tech_var_wald",
                              "sigma_sq_wald",
                              "smooth_sigma_sq_wald",
                              "final_sigma_sq_wald")

sleuth_tx_lrt_sleuth_tx_wald_join <- full_join(sleuth_tx_lrt,sleuth_tx_wald,by=c("target_id"))

lgr$info("SLEUTH UNCOLLAPSED: Finished analysis.")
lgr$info("SLEUTH UNCOLLAPSED: Saving results...")

write.csv(sleuth_tx_lrt_sleuth_tx_wald_join,paste(result_uncollapsed))

sleuth_matrix <- sleuth_to_matrix(so, 'obs_norm', 'tpm')
sleuth_matrix <- as.data.frame(sleuth_matrix)
write.csv(sleuth_matrix, paste(result_uncollapsed_tpm))
lgr$info("SLEUTH UNCOLLAPSED: Complete.")
paste0("--------------------------------------------------------------------------------------------------------------------------------------------")

############## ANALYSIS 2 - WITH COLLAPSING ################
lgr$info("SLEUTH COLLAPSED: Begin Analysis...")
so <- sleuth_prep(metadf,
                  ~group,
				  target_mapping = t2g_augment_collapsed,
                  aggregation_column = 'collapsed_target_id',
				  extra_bootstrap_summary = TRUE,
                  gene_mode=TRUE,
				  transformation_function = function(x) log2(x + 0.5)
				) %>%
      sleuth_fit(~1, 'reduced') %>%
      sleuth_fit(~group, 'full') %>%
      sleuth_lrt('reduced', 'full') %>%
      sleuth_wt(which_beta = group_beta)

sleuth_gene_mode_lrt <- sleuth_results(so, 'reduced:full', 'lrt', show_all = FALSE, pval_aggregate = FALSE, gene_mode = TRUE)
sleuth_gene_mode_wald <- sleuth_results(so, group_beta, 'Wald', show_all = FALSE, pval_aggregate = FALSE, gene_mode = TRUE)

colnames(sleuth_gene_mode_lrt) <- c("ens_gene",
                                    "ext_gene",
                                    "target_id",
                                    "pval_lrt",
                                    "qval_lrt",
                                    "test_stat_lrt",
                                    "rss_lrt",
                                    "degrees_free_lrt",
                                    "mean_obs_lrt",
                                    "var_obs_lrt",
                                    "tech_var_lrt",
                                    "sigma_sq_lrt",
                                    "smooth_sigma_sq_lrt",
                                    "final_sigma_sq_lrt")

colnames(sleuth_gene_mode_wald) <- c("ens_gene",
                                     "ext_gene",
                                     "target_id",
                                     "pval_wald",
                                     "qval_wald",
                                     "b_wald",
                                     "se_b_wald",
                                     "mean_obs_wald",
                                     "var_obs_wald",
                                     "tech_var_wald",
                                     "sigma_sq_wald",
                                     "smooth_sigma_sq_wald",
                                     "final_sigma_sq_wald")

sleuth_gene_mode_lrt_sleuth_gene_mode_wald_join <- full_join(sleuth_gene_mode_lrt,sleuth_gene_mode_wald,
                                                             by=c("ens_gene", "ext_gene","target_id"))

lgr$info("SLEUTH COLLAPSED: Finished analysis.")
lgr$info("SLEUTH COLLAPSED: Saving results...")
write.csv(sleuth_gene_mode_lrt_sleuth_gene_mode_wald_join, paste(result_collapsed, sep=""))

sleuth_matrix <- sleuth_to_matrix(so, 'obs_norm', 'tpm')
sleuth_matrix <- as.data.frame(sleuth_matrix)

write.csv(sleuth_matrix, paste(result_collapsed_tpm, sep=""))
lgr$info("SLEUTH UNCOLLAPSED: Complete.")
lgr$remove_appender("snakemake_file_log")