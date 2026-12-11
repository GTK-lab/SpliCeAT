# sleuth for differential transcript expression analysis

# SNAKEMAKE PARAMS
kallisto_input  <- snakemake@input[["kallisto_tsv"]]
t2g_collapsed   <- snakemake@input[["t2g_aug_collapsed"]]
t2g_uncollapsed <- snakemake@input[["t2g_aug_uncollapsed"]]

kq_out        <- snakemake@params[["kallisto_quant_out"]]
design_matrix <- snakemake@params[["design_matrix"]]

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

h5_files <- file.path(dirname(kallisto_input), "abundance.h5")
names(h5_files) <- basename(dirname(kallisto_input))

missing_h5 <- h5_files[!file.exists(h5_files)]
if (length(missing_h5) > 0) {
	stop(sprintf("PREP: kallisto abundance.h5 missing for sample(s): %s",
				 paste(names(missing_h5), collapse = ", ")))
}

clean_kq_out <- paste0(trimws(kq_out, which = "right", whitespace = "/"), "_cleaned")

if (!dir.exists(clean_kq_out)) {
  dir.create(clean_kq_out, recursive = TRUE)
  lgr$info(sprintf("PREP: Creating new directory for cleaned H5 files: %s", clean_kq_out))
}

for (sample_name in names(h5_files)) {
	currentFile <- h5_files[[sample_name]]
	sample_dir <- file.path(clean_kq_out, sample_name)
	if (!dir.exists(sample_dir)) dir.create(sample_dir, recursive = TRUE)

	new_h5_path <- file.path(sample_dir, "abundance.h5")
	if (!file.copy(currentFile, new_h5_path, overwrite = TRUE)) {
		stop(sprintf("PREP: could not copy %s to %s", currentFile, new_h5_path))
	}

	oldids <- h5read(new_h5_path, "/aux/ids")
	newids <- gsub("\\|.*", "", oldids)
	newids <- ifelse(!grepl("^MSTRG", newids),
					 gsub("\\..*", "", newids),
					 newids)
	# Write into the copy only (rule 2 above).
	h5write(newids, new_h5_path, "/aux/ids")
	h5closeAll()

	lgr$info(sprintf("PREP: Cleaned copy created for sample: %s", sample_name))
}

lgr$info(sprintf("PREP: Abundance Files Updated."))

lgr$info("PREP: Loading t2g dataframes...")
t2g_augment_uncollapsed <- read.csv(paste(t2g_uncollapsed, sep=""))
t2g_augment_collapsed <- read.csv(paste(t2g_collapsed, sep=""))

# EXPERIMENTAL DESIGN
# Each design row is paired with its own sample's cleaned h5 file BY NAME.
# (Before Dec 2026 rows were paired by position: the design sorted by sample
# name against a directory listing of the cleaned folder. A difference in sort
# order, such as letter case, or a leftover folder silently gave samples the
# wrong condition.) The run stops if the design and the kallisto inputs do not
# name exactly the same samples.
lgr$info("PREP: Loading in experimental design...")
metadf <- read.table(paste(design_matrix, sep=""), sep = '\t', header = TRUE, colClasses = c("character"))
metadf$sample <- metadf$sample_name

if (anyDuplicated(metadf$sample)) {
	stop(sprintf("PREP: duplicated sample_name(s) in design: %s",
				 paste(unique(metadf$sample[duplicated(metadf$sample)]), collapse = ", ")))
}
not_quantified <- setdiff(metadf$sample, names(h5_files))
not_in_design  <- setdiff(names(h5_files), metadf$sample)
if (length(not_quantified) > 0 || length(not_in_design) > 0) {
	stop(sprintf(paste0("PREP: design and kallisto inputs disagree. ",
						"In design but not quantified: [%s]. Quantified but not in design: [%s]."),
				 paste(not_quantified, collapse = ", "), paste(not_in_design, collapse = ", ")))
}

metadf <- metadf[order(metadf$sample, decreasing=FALSE),]
metadf$path <- file.path(clean_kq_out, metadf$sample, "abundance.h5")
lgr$info("PREP: Loading pairing for each sample...")
metadf

metadf$group <- as.factor(metadf$group)
metadf$group <- relevel(metadf$group, "control")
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
      sleuth_wt(which_beta = 'grouptreated')

sleuth_tx_lrt <- sleuth_results(so, 'reduced:full', 'lrt', show_all = FALSE, pval_aggregate = FALSE)
sleuth_tx_wald <- sleuth_results(so, 'grouptreated', 'Wald', show_all = FALSE, pval_aggregate = FALSE)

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
      sleuth_wt(which_beta = 'grouptreated')

sleuth_gene_mode_lrt <- sleuth_results(so, 'reduced:full', 'lrt', show_all = FALSE, pval_aggregate = FALSE, gene_mode = TRUE)
sleuth_gene_mode_wald <- sleuth_results(so, 'grouptreated', 'Wald', show_all = FALSE, pval_aggregate = FALSE, gene_mode = TRUE)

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