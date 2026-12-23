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
# 2.1. Range Matching -> J-vs-J and IR-vs-IR, Same dPSI Sign
# Two tools reporting the same junction (MAJIQ vs LeafCutter) or the same
# retained intron (MAJIQ IR vs IRFinder vs Whippet RI) measure the same event,
# and all report dPSI as GROUPS[1] - GROUPS[0], so they support each other only
# if they agree on its direction. A pair with opposite signs is a contradiction,
# not support: its mutual support is dropped (either row can still be supported
# by other matches). Missing dPSI counts as disagreement.
same_sign_hits <- function(gr, events, kind) {
  hits <- as.data.frame(findOverlaps(gr, gr, type = "equal", maxgap = 1)) %>%
    filter(queryHits != subjectHits) %>%
    mutate(same_sign = sign(events$dpsi[queryHits]) == sign(events$dpsi[subjectHits]),
           same_sign = !is.na(same_sign) & same_sign)
  # each unordered pair appears twice (q, s) and (s, q): count it once
  pairs <- hits %>% filter(queryHits < subjectHits,
                           events$tool[queryHits] != events$tool[subjectHits])
  lgr$info("%s matches: %d cross-tool pairs, %d dropped for opposite dPSI sign.",
           kind, nrow(pairs), sum(!pairs$same_sign))
  hits %>% filter(same_sign) %>% select(queryHits, subjectHits)
}
lgr$info("Direct Range matching...")
hits_j  <- same_sign_hits(j_gr,  junctions, "Junction-junction")
hits_ir <- same_sign_hits(ir_gr, ir_events, "IR-IR")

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

# Track which junction row_idxs were validated by Whippet boundary matching
# (used later to distinguish boundary-only vs within-only vs both)
boundary_junc_idx <- unique(junctions$row_idx[strict_junctions$queryHits[strict_junctions$exon_tool == "Whippet"]])

# 2.3. IR vs Leafcutter/Majiq Splice Junction
# A retained intron and the junction that splices it out move in opposite
# directions, so an IR event is supported by a LeafCutter or MAJIQ junction with
# the same coordinates (+-1) and the opposite dPSI sign. MAJIQ often reports a
# retained intron only in pieces, cut by exons that other transcripts have inside
# the intron, while it still reports the whole junction; matching its junctions
# lets IRFinder's call of the whole intron find its second tool.
# Credit back to the junction: a LeafCutter junction is credited by the IR tool,
# as before. A MAJIQ junction is not: a MAJIQ junction alone is not evidence of
# retention, and a fall in a junction is not specific to retention (an exon
# included inside the intron lowers it too), so the IR call does not lift every
# junction whose use falls.
lgr$info("Matching IR events against Leafcutter and Majiq Splice Junctions...")
leaf_j_idx <- which(junctions$tool == "Leafcutter")
ir_j_idx <- which(junctions$tool %in% c("Leafcutter", "Majiq"))
if(length(ir_j_idx) > 0){
  ir_leaf_val <- as.data.frame(findOverlaps(ir_gr, j_gr[ir_j_idx], type="equal", maxgap=1)) %>%
    mutate(ir_row = ir_events$row_idx[queryHits],
           lc_row = junctions$row_idx[ir_j_idx[subjectHits]],
           ir_dpsi = ir_events$dpsi[queryHits],
           lc_dpsi = junctions$dpsi[ir_j_idx[subjectHits]],
           ir_tool = ir_events$tool[queryHits],
           j_tool = junctions$tool[ir_j_idx[subjectHits]]) %>%
	filter(sign(ir_dpsi) != sign(lc_dpsi), ir_tool != j_tool)
} else { ir_leaf_val <- data.frame() }
lgr$info("IR-junction pairs with opposite dPSI sign: %d with LeafCutter, %d with MAJIQ.",
         sum(ir_leaf_val$j_tool == "Leafcutter"), sum(ir_leaf_val$j_tool == "Majiq"))

# 2.4. Whippet Exon Fully Within a Majiq/Leafcutter Junction, Opposite dPSI Sign
# An exon whose full extent falls inside a junction span is treated as an
# independent line of evidence alongside boundary matching (both match types may
# apply to the same junction). All tools report dPSI as GROUPS[1] - GROUPS[0],
# so a skipping change has the exon and the junction moving in opposite
# directions: exon dPSI < 0 with junction dPSI > 0 (more skipping in GROUPS[1]),
# or exon dPSI > 0 with junction dPSI < 0 (less skipping). Requiring opposite
# signs counts both directions, so the result does not depend on group order,
# and leaves out unrelated exons that only happen to sit inside a long junction.
lgr$info("Matching Whippet exons contained within Majiq/Leafcutter junctions with opposite dPSI sign...")

whippet_idx <- which(exons$tool == "Whippet")
majiq_j_idx <- which(junctions$tool == "Majiq")

within_opposite <- function(j_idx) {
  if (length(whippet_idx) == 0 || length(j_idx) == 0) return(data.frame())
  as.data.frame(findOverlaps(e_gr[whippet_idx], j_gr[j_idx], type = "within")) %>%
    mutate(
      exon_row  = exons$row_idx[whippet_idx[queryHits]],
      junc_row  = junctions$row_idx[j_idx[subjectHits]],
      exon_tool = exons$tool[whippet_idx[queryHits]],
      junc_tool = junctions$tool[j_idx[subjectHits]],
      exon_dpsi = exons$dpsi[whippet_idx[queryHits]],
      junc_dpsi = junctions$dpsi[j_idx[subjectHits]]
    ) %>%
    filter(sign(exon_dpsi) * sign(junc_dpsi) == -1)
}

within_majiq <- within_opposite(majiq_j_idx)
within_leaf  <- within_opposite(leaf_j_idx)

within_junctions <- bind_rows(within_majiq, within_leaf)
# Junction row_idxs confirmed by a within-exon (may overlap with boundary_junc_idx)
within_junc_idx  <- unique(within_junctions$junc_row)
lgr$info("Within-match: %d (exon, junction) pairs, %d with exon dPSI > 0; %d junctions credited.",
         nrow(within_junctions), sum(within_junctions$exon_dpsi > 0), length(within_junc_idx))

# 3. EVIDENCE AGGREGATION
lgr$info("Aggregating evidence across tools...")
evidence_list <- list()
if(nrow(hits_j) > 0)  evidence_list[[1]] <- data.frame(idx = junctions$row_idx[hits_j$queryHits], other_tool = junctions$tool[hits_j$subjectHits])
if(nrow(hits_ir) > 0) evidence_list[[2]] <- data.frame(idx = ir_events$row_idx[hits_ir$queryHits], other_tool = ir_events$tool[hits_ir$subjectHits])
if(nrow(strict_junctions) > 0) evidence_list[[3]] <- data.frame(idx = junctions$row_idx[strict_junctions$queryHits], other_tool = strict_junctions$exon_tool)
# Within-match: credit only the junction (the Whippet exon is the matching signal,
# not a reported event) — mirrors the boundary-match convention in evidence_list[[3]]
if(nrow(within_junctions) > 0){
  evidence_list[[4]] <- data.frame(
    idx        = within_junctions$junc_row,
    other_tool = within_junctions$exon_tool
  )
}
if(nrow(ir_leaf_val) > 0) {
  evidence_list[[5]] <- data.frame(idx = ir_leaf_val$ir_row, other_tool = ir_leaf_val$j_tool)
  # Only LeafCutter junctions get credit back from the IR call (see 2.3)
  lc_pairs <- ir_leaf_val$j_tool == "Leafcutter"
  if(any(lc_pairs)) evidence_list[[6]] <- data.frame(idx = ir_leaf_val$lc_row[lc_pairs], other_tool = ir_leaf_val$ir_tool[lc_pairs])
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
    majiq_feature_type = case_when(
        "Majiq" %in% tool ~ feature_type[tool == "Majiq"][1],
        "Majiq" %in% other_tool & any(feature_type == "intron_retention") ~ "(IR_sign_match)",
        "Majiq" %in% other_tool ~ "(boundary_match)",
        TRUE ~ NA_character_
    )[1],
    majiq_dpsi = clean_paste(dpsi[tool == "Majiq"]),
	majiq_prob = clean_paste(prob[tool == "Majiq"]),

    # --- WHIPPET ---
    # A junction credited by Whippet is labelled boundary_match, within_match,
    # or both if it was validated by both mechanisms.
    whippet_feature_type = case_when(
        "Whippet" %in% tool ~ feature_type[tool == "Whippet"][1],
        "Whippet" %in% other_tool & any(row_idx %in% within_junc_idx) & any(row_idx %in% boundary_junc_idx) ~ "(boundary_match + within_match)",
        "Whippet" %in% other_tool & any(row_idx %in% within_junc_idx) ~ "(within_match)",
        "Whippet" %in% other_tool ~ "(boundary_match)",
        TRUE ~ NA_character_
    )[1],
    whippet_dpsi = clean_paste(dpsi[tool == "Whippet"]),
	whippet_prob = clean_paste(prob[tool == "Whippet"]),

    # --- LEAFCUTTER ---
    leafcutter_feature_type = case_when(
      "Leafcutter" %in% tool ~ feature_type[tool == "Leafcutter"][1],
      "Leafcutter" %in% other_tool & any(feature_type == "intron_retention") ~ "(IR_sign_match)",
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