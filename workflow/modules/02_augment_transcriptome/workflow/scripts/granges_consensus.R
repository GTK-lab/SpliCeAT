# Snakemake Parameters
gene_events      <- snakemake@input[["consensus_events"]]
consensus_events <- snakemake@output[["consensus_events_LSVs"]]
consensus_counts <- snakemake@output[["consensus_events_counts"]]
log_file         <- snakemake@log[[1]]

# Logger Setup
library(lgr)
log_con <- file(log_file, open = "a")
sink(log_con, append = FALSE)
sink(log_con, append = FALSE, type = "message")
lgr$info("Starting Consensus Analysis...")

lgr$info("Loading libraries...")
# Libraries
suppressMessages({
  library(data.table)
  library(dplyr)
  library(GenomicRanges)
  library(tidyr)
  library(gtools)
})

# Helper Function
clean_paste <- function(x) {
  x <- x[!is.na(x) & x != "" & x != "NA"]
  if(length(x) == 0) return(NA_character_)
  paste(unique(x), collapse = ",")
}

# 1. Loading and Indexing
lgr$info("Loading input file...")
all_lsvs <- fread(gene_events) %>%
  as.data.frame() %>%
  mutate(start = as.numeric(start),
         end = as.numeric(end),
         dpsi = as.numeric(dpsi),
         row_idx = row_number())

# Split by Type
junctions <- all_lsvs %>% filter(feature_type == "splice_junction")
exons     <- all_lsvs %>% filter(feature_type == "exon_node")
ir_events <- all_lsvs %>% filter(feature_type == "intron_retention")

# GRanges Objects
j_gr  <- GRanges(junctions$chr, IRanges(junctions$start, junctions$end), junctions$strand)
e_gr  <- GRanges(exons$chr, IRanges(exons$start, exons$end), exons$strand)
ir_gr <- GRanges(ir_events$chr, IRanges(ir_events$start, ir_events$end), ir_events$strand)

# 2. MATCHING LOGIC (maxgap=1)
# 2.1. Range Matching -> J-vs-J and IR-vs-IR
lgr$info("Direct Range matching...")
hits_j  <- as.data.frame(findOverlaps(j_gr, j_gr, type="equal", maxgap=1)) %>% filter(queryHits != subjectHits)
hits_ir <- as.data.frame(findOverlaps(ir_gr, ir_gr, type="equal", maxgap=1)) %>% filter(queryHits != subjectHits)

# 2.2. Boundary Handshakes -> for Junctions flanked by Exons
lgr$info("Boundary Matching...")
j_starts <- GRanges(seqnames(j_gr), IRanges(start(j_gr), width=1), strand(j_gr))
j_ends   <- GRanges(seqnames(j_gr), IRanges(end(j_gr), width=1), strand(j_gr))
e_starts <- GRanges(seqnames(e_gr), IRanges(start(e_gr), width=1), strand(e_gr))
e_ends   <- GRanges(seqnames(e_gr), IRanges(end(e_gr), width=1), strand(e_gr))

h_start <- as.data.frame(findOverlaps(j_starts, e_ends,   maxgap=1))
h_end   <- as.data.frame(findOverlaps(j_ends,   e_starts, maxgap=1))

strict_junctions <- bind_rows(
  h_start %>% mutate(exon_tool = exons$tool[subjectHits]),
  h_end   %>% mutate(exon_tool = exons$tool[subjectHits])
) %>%
  distinct(queryHits, exon_tool)

# Added # NEW lines to complete cross validation between whippet and the junction based tools which previously 
# did not yet account for CE (whippet contigs are entirely within a junction)
# Track which junction row_idxs were validated by boundary matching
# (used later to distinguish boundary-only vs within-only vs both)
boundary_junc_idx <- unique(junctions$row_idx[strict_junctions$queryHits]) # NEW

# 2.3. IR vs Leafcutter Splice Junction
lgr$info("Matching IR events against Leafcutter Splice Junctions...")
leaf_j_idx <- which(junctions$tool == "Leafcutter")
if(length(leaf_j_idx) > 0){
  ir_leaf_val <- as.data.frame(findOverlaps(ir_gr, j_gr[leaf_j_idx], type="equal", maxgap=1)) %>%
    mutate(ir_row = ir_events$row_idx[queryHits],
           lc_row = junctions$row_idx[leaf_j_idx[subjectHits]],
           ir_dpsi = ir_events$dpsi[queryHits],
           lc_dpsi = junctions$dpsi[leaf_j_idx[subjectHits]],
           ir_tool = ir_events$tool[queryHits]) %>%
	filter(sign(ir_dpsi) != sign(lc_dpsi))
} else { ir_leaf_val <- data.frame() }

# 2.4. Whippet Exon (dpsi < 0) Fully Within Majiq/Leafcutter Junctions
# A skipped exon (negative dPSI) whose full extent falls inside a junction span
# is treated as an independent line of evidence alongside boundary matching —
# both match types may apply to the same junction simultaneously.
lgr$info("Matching Whippet exons (dpsi < 0) contained within Majiq/Leafcutter junctions...") # NEW

whippet_neg_idx <- which(exons$tool == "Whippet" & exons$dpsi < 0) # NEW
majiq_j_idx     <- which(junctions$tool == "Majiq") # NEW

within_majiq <- data.frame() # NEW
within_leaf  <- data.frame() # NEW

if(length(whippet_neg_idx) > 0 && length(majiq_j_idx) > 0){ # NEW
  within_majiq <- as.data.frame( # NEW
    findOverlaps(e_gr[whippet_neg_idx], j_gr[majiq_j_idx], type = "within") # NEW
  ) %>% # NEW
    mutate( # NEW
      exon_row  = exons$row_idx[whippet_neg_idx[queryHits]], # NEW
      junc_row  = junctions$row_idx[majiq_j_idx[subjectHits]], # NEW
      exon_tool = exons$tool[whippet_neg_idx[queryHits]], # NEW
      junc_tool = junctions$tool[majiq_j_idx[subjectHits]] # NEW
    ) # NEW
} # NEW

if(length(whippet_neg_idx) > 0 && length(leaf_j_idx) > 0){ # NEW
  within_leaf <- as.data.frame( # NEW
    findOverlaps(e_gr[whippet_neg_idx], j_gr[leaf_j_idx], type = "within") # NEW
  ) %>% # NEW
    mutate( # NEW
      exon_row  = exons$row_idx[whippet_neg_idx[queryHits]], # NEW
      junc_row  = junctions$row_idx[leaf_j_idx[subjectHits]], # NEW
      exon_tool = exons$tool[whippet_neg_idx[queryHits]], # NEW
      junc_tool = junctions$tool[leaf_j_idx[subjectHits]] # NEW
    ) # NEW
} # NEW

within_junctions <- bind_rows(within_majiq, within_leaf) # NEW
# Junction row_idxs confirmed by a within-exon (may overlap with boundary_junc_idx)
within_junc_idx  <- unique(within_junctions$junc_row) # NEW

# 3. EVIDENCE AGGREGATION
lgr$info("Aggregating evidence across tools...")
evidence_list <- list()
if(nrow(hits_j) > 0)  evidence_list[[1]] <- data.frame(idx = junctions$row_idx[hits_j$queryHits], other_tool = junctions$tool[hits_j$subjectHits])
if(nrow(hits_ir) > 0) evidence_list[[2]] <- data.frame(idx = ir_events$row_idx[hits_ir$queryHits], other_tool = ir_events$tool[hits_ir$subjectHits])
if(nrow(strict_junctions) > 0) evidence_list[[3]] <- data.frame(idx = junctions$row_idx[strict_junctions$queryHits], other_tool = strict_junctions$exon_tool)
# Within-match: credit only the junction (the Whippet exon is the matching signal,
# not a reported event) — mirrors the boundary-match convention in evidence_list[[3]]
if(nrow(within_junctions) > 0){ # NEW
  evidence_list[[4]] <- data.frame( # NEW
    idx        = within_junctions$junc_row, # NEW
    other_tool = within_junctions$exon_tool # NEW
  ) # NEW 
} # NEW
if(nrow(ir_leaf_val) > 0) {
  evidence_list[[5]] <- data.frame(idx = ir_leaf_val$ir_row, other_tool = "Leafcutter")
  evidence_list[[6]] <- data.frame(idx = ir_leaf_val$lc_row, other_tool = ir_leaf_val$ir_tool)
}

valid_evidence <- bind_rows(evidence_list) %>% filter(!is.na(idx)) %>% distinct()
validated_rows <- valid_evidence %>% group_by(idx) %>% summarise(n_tools = n_distinct(other_tool) + 1) %>% filter(n_tools >= 2)

lgr$info(sprintf("Total 3-tool agreement events: %d", sum(validated_rows$n_tools == 3)))

# 4. FINAL MATRIX
lgr$info("Formatting final output matrix...")
consensus_matrix <- all_lsvs %>%
  filter(row_idx %in% validated_rows$idx) %>%
  left_join(valid_evidence, by = c("row_idx" = "idx"), relationship = "many-to-many") %>%
  group_by(chr, strand, start, end) %>%
  summarise(
    gene_id = clean_paste(gene_id),
    gene_name = clean_paste(gene_name),

    # --- MAJIQ ---
    # A junction may be labelled boundary_match, within_match, or both if
    # it was independently validated by both mechanisms.
    majiq_feature_type = case_when(
        "Majiq" %in% tool ~ feature_type[tool == "Majiq"][1],
        "Majiq" %in% other_tool & any(row_idx %in% within_junc_idx) & any(row_idx %in% boundary_junc_idx) ~ "(boundary_match + within_match)", # NEW
        "Majiq" %in% other_tool & any(row_idx %in% within_junc_idx) ~ "(within_match)", # NEW
        "Majiq" %in% other_tool ~ "(boundary_match)",
        TRUE ~ NA_character_
    )[1],
    majiq_dpsi = clean_paste(dpsi[tool == "Majiq"]),
	majiq_prob = clean_paste(prob[tool == "Majiq"]),

    # --- WHIPPET ---
    # Whippet exons involved in within-matching are present in `tool` directly,
    # so their actual feature_type is preserved by the first case_when branch.
    whippet_feature_type = case_when(
        "Whippet" %in% tool ~ feature_type[tool == "Whippet"][1],
        "Whippet" %in% other_tool ~ "(boundary_match)",
        TRUE ~ NA_character_
    )[1],
    whippet_dpsi = clean_paste(dpsi[tool == "Whippet"]),
	whippet_prob = clean_paste(prob[tool == "Whippet"]),

    # --- LEAFCUTTER ---
    leafcutter_feature_type = case_when(
      "Leafcutter" %in% tool ~ feature_type[tool == "Leafcutter"][1],
      "Leafcutter" %in% other_tool & any(feature_type == "intron_retention") ~ "(IR_sign_match)",
      "Leafcutter" %in% other_tool & any(row_idx %in% within_junc_idx) & any(row_idx %in% boundary_junc_idx) ~ "(boundary_match + within_match)", # NEW
      "Leafcutter" %in% other_tool & any(row_idx %in% within_junc_idx) ~ "(within_match)", # NEW
      "Leafcutter" %in% other_tool ~ "(boundary_match)",
      TRUE ~ NA_character_
    )[1],
    leafcutter_dpsi = clean_paste(dpsi[tool == "Leafcutter"]),
	leafcutter_p_adj = clean_paste(p_adj[tool == "Leafcutter"]),

    # --- IRFINDER ---
    irfinder_feature_type = case_when(
        "IRFinder" %in% tool ~ feature_type[tool == "IRFinder"][1],
        "IRFinder" %in% other_tool ~ "(IR_match)",
        TRUE ~ NA_character_
    )[1],
      irfinder_dpsi = clean_paste(dpsi[tool == "IRFinder"]),
    irfinder_p_adj = clean_paste(p_adj[tool == "IRFinder"]),

    n_tools = n_distinct(c(tool, other_tool), na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  filter(n_tools >= 2) %>%
  select(chr, strand, start, end, gene_id, gene_name, n_tools,
         starts_with("majiq"), starts_with("whippet"), starts_with("leafcutter"), starts_with("irfinder")) %>%
  arrange(chr, start)

# gtools sorting
consensus_matrix <- consensus_matrix[gtools::mixedorder(consensus_matrix$chr), ]

write.table(consensus_matrix, consensus_events, sep="\t", row.names=FALSE, quote=FALSE)

lgr$info("Generating count matrix...")
# Generate Gene Summary
gene_summary <- all_lsvs %>%
  filter(row_idx %in% validated_rows$idx) %>%
  group_by(gene_id, gene_name) %>%
  summarise(n_tools = n_distinct(tool),
            total_events = n(),
            .groups = "drop") %>%
  filter(n_tools >= 2) %>%
  arrange(desc(n_tools), desc(total_events))

write.table(gene_summary, consensus_counts, sep="\t", row.names=FALSE, quote=FALSE)
lgr$info(sprintf("Complete. %d consensus events identified.", nrow(consensus_matrix)))