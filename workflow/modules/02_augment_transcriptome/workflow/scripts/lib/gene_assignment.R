# Assigning novel (MSTRG) transcripts to reference genes.
#
# Used by collapse_transcripts.R and by the unit tests in
# tests/testthat/test-gene-assignment.R. Base R only, so the tests need no
# Snakemake run. The rule and its history are described in
# docs/gene_assignment.md; keep that page in step with any change here.

# Count, per (transcript, gene), how many distinct supporting events name the
# gene. An event's gene_id may list several genes, comma-separated (events in
# overlapping genes); each listed gene is credited with the event.
#
# tx_events: data.frame with transcript_id, event_type, chr, strand, start,
#            end, gene_id (one row per transcript-event pair, as written by
#            gtf_consensus.R to novel_transcript_events.tsv)
# clean_ids: function applied to each gene ID (e.g. to drop version suffixes)
# Returns data.frame(target_id, gene_id, n_events).
count_gene_support <- function(tx_events, clean_ids = identity) {
  empty <- data.frame(target_id = character(), gene_id = character(),
                      n_events = integer(), stringsAsFactors = FALSE)
  if (nrow(tx_events) == 0) return(empty)
  event_key <- paste(tx_events$event_type, tx_events$chr, tx_events$strand,
                     tx_events$start, tx_events$end, sep = ":")
  genes <- strsplit(as.character(tx_events$gene_id), ",", fixed = TRUE)
  n <- lengths(genes)
  long <- data.frame(target_id = rep(as.character(tx_events$transcript_id), n),
                     event_key = rep(event_key, n),
                     gene_id   = clean_ids(trimws(unlist(genes))),
                     stringsAsFactors = FALSE)
  long <- unique(long[!is.na(long$gene_id) & long$gene_id != "", ])
  if (nrow(long) == 0) return(empty)
  support <- aggregate(event_key ~ target_id + gene_id, data = long, FUN = length)
  names(support)[3] <- "n_events"
  support[order(support$target_id, support$gene_id), , drop = FALSE]
}

# Choose the gene for one transcript.
#
# tx:           transcript ID
# locus:        its StringTie locus (MSTRG.N)
# gene_support: output of count_gene_support()
# locus_genes:  data.frame(gene_id = StringTie locus, ref_gene_id) listing the
#               reference genes annotated on each locus
# warn:         function(message) called for every warning
# Returns list(gene, rule, candidates). Rules, in order:
#   single_event_gene / most_supporting_events: the gene named by the most
#     supporting events;
#   tie_broken_by_locus: tie, and exactly one tied gene is on the locus;
#   tie_smallest_gene_id: still tied; smallest gene ID (of the tied genes on
#     the locus if more than one is, else of all tied genes), with a warning;
#   no_events_locus_fallback / no_events_no_locus_gene: no supporting event
#     (should not happen): first locus gene, else the MSTRG locus ID; warning.
assign_novel_gene <- function(tx, locus, gene_support, locus_genes,
                              warn = function(msg) invisible(NULL)) {
  sup <- gene_support[gene_support$target_id == tx, , drop = FALSE]
  sup <- sup[order(sup$gene_id), , drop = FALSE]
  in_locus <- locus_genes$ref_gene_id[locus_genes$gene_id == locus]
  candidates <- paste(sprintf("%s(%d)", sup$gene_id, sup$n_events), collapse = ",")
  if (nrow(sup) == 0) {
    if (length(in_locus) > 0) {
      warn(sprintf("GENE ASSIGNMENT: %s has no supporting event rows; using first locus gene %s", tx, in_locus[1]))
      return(list(gene = in_locus[1], rule = "no_events_locus_fallback", candidates = candidates))
    }
    warn(sprintf("GENE ASSIGNMENT: %s has no supporting event rows and no locus gene; keeping %s", tx, locus))
    return(list(gene = locus, rule = "no_events_no_locus_gene", candidates = candidates))
  }
  top <- sup$gene_id[sup$n_events == max(sup$n_events)]
  if (length(top) == 1) {
    rule <- if (nrow(sup) == 1) "single_event_gene" else "most_supporting_events"
    return(list(gene = top, rule = rule, candidates = candidates))
  }
  top_in_locus <- intersect(sort(top), in_locus)
  if (length(top_in_locus) == 1) {
    return(list(gene = top_in_locus, rule = "tie_broken_by_locus", candidates = candidates))
  }
  pick <- sort(if (length(top_in_locus) > 1) top_in_locus else top)[1]
  warn(sprintf("GENE ASSIGNMENT: %s tied between %s; picked %s (smallest gene_id)",
               tx, paste(sort(top), collapse = ","), pick))
  list(gene = pick, rule = "tie_smallest_gene_id", candidates = candidates)
}

# Assign every novel transcript.
# novel_tx: data.frame(target_id, gene_id = StringTie locus)
# Returns data.frame(target_id, stringtie_locus, ens_gene, rule,
#                    candidate_genes_n_events).
assign_novel_genes <- function(novel_tx, gene_support, locus_genes,
                               warn = function(msg) invisible(NULL)) {
  out <- data.frame(target_id = character(), stringtie_locus = character(),
                    ens_gene = character(), rule = character(),
                    candidate_genes_n_events = character(), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(novel_tx))) {
    a <- assign_novel_gene(novel_tx$target_id[i], novel_tx$gene_id[i],
                           gene_support, locus_genes, warn)
    out[i, ] <- list(novel_tx$target_id[i], novel_tx$gene_id[i], a$gene, a$rule, a$candidates)
  }
  out
}
