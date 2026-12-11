# SNAKEMAKE PARAMS
gtf_stringtie   <- snakemake@input[["gtf_stringtie"]]
gtf_novel_only <- snakemake@input[["gtf_novel_only"]]
novel_tx_events_tsv <- snakemake@input[["novel_tx_events"]]
organism     <- snakemake@params[["organism"]]
ensembl_ver  <- snakemake@params[["ensembl"]] # Renamed to avoid conflict with biomaRt object
out_uncollapsed <- snakemake@output[["uncollapsed"]]
out_collapsed   <- snakemake@output[["collapsed"]]
out_assignment  <- snakemake@output[["gene_assignment"]]

log_file <- snakemake@log[[1]]
library(lgr)
log_con <- file(log_file, open = "a")
sink(log_con, append = FALSE)
sink(log_con, append = FALSE, type = "message")

# LIBRARIES
suppressMessages({
  library(dplyr)
  library(rtracklayer)
  library(biomaRt)
  library(data.table)
  library(lgr)
})

lgr$info("LOADING: Retrieving and cleaning GTFs...")
# Cleaning Metadata columns
clean_ids <- function(x) {
	x <- gsub("transcript:|gene:", "", as.character(x))
	x <- ifelse(grepl("^MSTRG", x), x, sub("\\..*$", "", x))
	return(x)}

# Load GTFs as dataframe + cleaned IDs
stringtie_gtf_df <- as.data.frame(rtracklayer::import(gtf_stringtie)) %>%
  mutate(across(c(transcript_id, gene_id, ref_gene_id), clean_ids))

filtered_gtf_df <- as.data.frame(rtracklayer::import(gtf_novel_only)) %>%
  mutate(across(c(transcript_id, gene_id), clean_ids))
lgr$info("LOADING: Complete.")

lgr$info("Fetching Reference annotations from BioMart...")
# Connect to Ensembl BioMart
mart <- useEnsembl(biomart = "genes",
                   dataset = ifelse(organism == "Mus_musculus", "mmusculus_gene_ensembl", "hsapiens_gene_ensembl"),
                   version = ensembl_ver)

# Reference Transcript2Gene Map file
t2g_ref <- getBM(attributes = c("ensembl_transcript_id", "ensembl_gene_id", "external_gene_name"), mart = mart) %>%
  dplyr::rename(target_id = ensembl_transcript_id,
                ens_gene = ensembl_gene_id,
                ext_gene = external_gene_name)

lgr$info("Building Augmented T2G...")

# NOVEL TRANSCRIPT -> GENE ASSIGNMENT
# Each novel (MSTRG) transcript is assigned to ONE reference gene: the gene of
# the consensus events that kept it (gtf_consensus.R writes these
# transcript-event pairs). Full rationale and history: docs/gene_assignment.md.
#
# Rule, applied per transcript:
#   1. Split each supporting event's gene_id list (an event in overlapping genes
#      can name several, comma-separated) and count, per gene, how many distinct
#      supporting events name it. The gene named by the most events wins.
#   2. Tie: prefer the tied gene(s) that StringTie's locus is annotated with
#      (ref_gene_id on any transcript of the same MSTRG locus). If exactly one
#      tied gene is in the locus, it wins.
#   3. Still tied: take the smallest gene_id, so the result is deterministic,
#      and log a warning naming the transcript and the tied genes.
#   A transcript with no supporting event row (should not happen) falls back to
#   the first reference gene of its StringTie locus, with a warning; if the
#   locus has none, the MSTRG gene ID is kept.
#
# Before Dec 2026 the gene came from the StringTie locus alone: when a locus
# overlapped several reference genes, the first match won, which could
# assign a transcript to a gene other than the one carrying its event.
lgr$info("Assigning novel transcripts to genes from their supporting consensus events...")

# reference genes annotated on each StringTie locus (from reference-matching transcripts)
locus_genes <- stringtie_gtf_df %>%
  filter(!is.na(ref_gene_id) & ref_gene_id != "") %>%
  dplyr::select(gene_id, ref_gene_id) %>%
  distinct()

novel_tx <- filtered_gtf_df %>%
  filter(type == "transcript" & grepl("^MSTRG", transcript_id)) %>%
  dplyr::select(target_id = transcript_id, gene_id) %>%
  distinct()

tx_events <- fread(novel_tx_events_tsv, colClasses = list(character = c("gene_id", "gene_name"))) %>%
  as.data.frame()

# one row per (transcript, event, gene named by that event)
event_genes <- tx_events %>%
  mutate(event_key = paste(event_type, chr, strand, start, end, sep = ":")) %>%
  dplyr::select(target_id = transcript_id, event_key, gene_id) %>%
  tidyr::separate_rows(gene_id, sep = ",") %>%
  mutate(gene_id = clean_ids(trimws(gene_id))) %>%
  filter(gene_id != "" & !is.na(gene_id)) %>%
  distinct()

gene_support <- event_genes %>%
  count(target_id, gene_id, name = "n_events")

assign_one <- function(tx, locus) {
  sup <- gene_support[gene_support$target_id == tx, , drop = FALSE]
  in_locus <- locus_genes$ref_gene_id[locus_genes$gene_id == locus]
  candidates <- paste(sprintf("%s(%d)", sup$gene_id, sup$n_events), collapse = ",")
  if (nrow(sup) == 0) {
    if (length(in_locus) > 0) {
      lgr$warn("GENE ASSIGNMENT: %s has no supporting event rows; using first locus gene %s", tx, in_locus[1])
      return(c(in_locus[1], "no_events_locus_fallback", candidates))
    }
    lgr$warn("GENE ASSIGNMENT: %s has no supporting event rows and no locus gene; keeping %s", tx, locus)
    return(c(locus, "no_events_no_locus_gene", candidates))
  }
  top <- sup$gene_id[sup$n_events == max(sup$n_events)]
  if (length(top) == 1) {
    rule <- if (nrow(sup) == 1) "single_event_gene" else "most_supporting_events"
    return(c(top, rule, candidates))
  }
  top_in_locus <- intersect(sort(top), in_locus)
  if (length(top_in_locus) == 1) return(c(top_in_locus, "tie_broken_by_locus", candidates))
  pick <- sort(if (length(top_in_locus) > 1) top_in_locus else top)[1]
  lgr$warn("GENE ASSIGNMENT: %s tied between %s; picked %s (smallest gene_id)", tx, paste(sort(top), collapse = ","), pick)
  c(pick, "tie_smallest_gene_id", candidates)
}

assignment <- do.call(rbind, lapply(seq_len(nrow(novel_tx)), function(i) {
  a <- assign_one(novel_tx$target_id[i], novel_tx$gene_id[i])
  data.frame(target_id = novel_tx$target_id[i], stringtie_locus = novel_tx$gene_id[i],
             ens_gene = a[1], rule = a[2], candidate_genes_n_events = a[3])
}))
if (is.null(assignment)) {
  assignment <- data.frame(target_id = character(), stringtie_locus = character(), ens_gene = character(),
                           rule = character(), candidate_genes_n_events = character())
}
lgr$info("GENE ASSIGNMENT: rules used: %s",
         paste(sprintf("%s=%d", names(table(assignment$rule)), table(assignment$rule)), collapse = ", "))

t2g_novel <- assignment %>%
  dplyr::select(target_id, ens_gene) %>%
  # cross reference with biomart for gene name
  left_join(distinct(t2g_ref, ens_gene, ext_gene), by = "ens_gene") %>%
  mutate(ext_gene = ifelse(is.na(ext_gene), ens_gene, ext_gene)) %>%
  dplyr::select(target_id, ens_gene, ext_gene)

assignment %>%
  left_join(t2g_novel %>% dplyr::select(target_id, ext_gene), by = "target_id") %>%
  dplyr::select(target_id, stringtie_locus, ens_gene, ext_gene, rule, candidate_genes_n_events) %>%
  fwrite(out_assignment, sep = "\t")
lgr$info(sprintf("Gene assignment table saved at %s", out_assignment))

# Final: Ref + Novel
t2g_final <- bind_rows(t2g_ref, t2g_novel) %>%
	# remove duplicates
	distinct(target_id, .keep_all = TRUE) %>%
	# if Gene_Name is NA, add Gene_Id
	mutate(ext_gene = ifelse(is.na(ext_gene) | ext_gene == "", ens_gene, ext_gene))

write.csv(t2g_final, file = out_uncollapsed, row.names = FALSE)
lgr$info(sprintf("Uncollapsed T2G saved at %s",(out_uncollapsed)))

lgr$info("Creating Collapsed Groups...")
# Vectorized collapse logic

t2g_final <- t2g_final %>%
  mutate(collapsed_target_id = ifelse(grepl("MSTRG", target_id),
                                      paste0(ens_gene, ".NovelGroup"),
                                      target_id))

write.csv(t2g_final, file = out_collapsed, row.names = FALSE)

lgr$info("Collapsed T2G saved at %s",(out_collapsed))