# Snakemake Parameters
consensus_events <- snakemake@input[["consensus_events_LSVs"]]
stringtie_gtf    <- snakemake@input[["stringtie_gtf"]]
reference_gtf    <- snakemake@input[["reference_gtf"]]

species                <- snakemake@params[["species"]]
novel_gtf    <- snakemake@output[["novel_gtf"]]
augmented_gtf          <- snakemake@output[["augmented_gtf"]]
consensus_GTF_LSVs     <- snakemake@output[["validated_lsv_tsv"]]
novel_tx_events_tsv    <- snakemake@output[["novel_tx_events"]]
reference_matches_tsv  <- snakemake@output[["reference_matches"]]

log_file               <- snakemake@log[[1]]

# Logger Setup
library(lgr)
log_con <- file(log_file, open = "a")
sink(log_con, append = FALSE)
sink(log_con, append = FALSE, type = "message")

# Libraries
suppressMessages({
    library(rtracklayer)
    library(GenomicFeatures)
    library(txdbmaker)
    library(data.table)
    library(dplyr)
})

# Exact intron-chain matching against the full reference (section 3.4)
snakemake@source("lib/reference_match.R")

# Remove ensembl version numbers and clean metadata columns for matching with LSV file
clean_ids <- function(x) {
    x <- gsub("transcript:|gene:", "", as.character(x))
    x <- ifelse(grepl("^MSTRG", x), x, sub("\\..*$", "", x))
    return(x) }

# 1. TRUTH SET (Ref + ds_detection consensus)
lgr$info("TRUTH SET: Processing Reference GTF and Granges Consensus File...")

official_ref <- rtracklayer::import(reference_gtf)
mcols(official_ref)$transcript_id <- clean_ids(mcols(official_ref)$transcript_id)
mcols(official_ref)$gene_id <- clean_ids(mcols(official_ref)$gene_id)

ref_txdb <- txdbmaker::makeTxDbFromGRanges(official_ref)
ref_introns <- GenomicFeatures::intronsByTranscript(ref_txdb) %>% unlist() %>% unique()
ref_exons <- official_ref[official_ref$type == "exon"]


consensus_matrix <- fread(consensus_events) %>% as.data.frame()

lgr$info("TRUTH SET: Collapsing feature types from Granges Consensus File...")


use_granges <- snakemake@params[["overlap_type"]]

consensus_matrix <- fread(consensus_events) %>% as.data.frame()

if (use_granges) {
  # Event Level Consensus
  lgr$info("TRUTH SET: Collapsing feature types from Granges Consensus File...")
  collapse_feature_type <- function(m, w, l, i) {
    types <- c(as.character(m), as.character(w), as.character(l), as.character(i))
    types <- gsub("\\[|\\]", "", types)
    if (any(grepl("intron_retention|IR_sign_match", types, ignore.case = TRUE), na.rm = TRUE)) {
      return("intron_retention") }
    if (any(grepl("splice_junction|boundary[_ ]match", types, ignore.case = TRUE), na.rm = TRUE)) {
      return("splice_junction")}
    return(NA_character_)
  }
  consensus_matrix <- consensus_matrix %>%
    rowwise() %>%
    mutate(event_type = collapse_feature_type(
      majiq_feature_type,
      whippet_feature_type,
      leafcutter_feature_type,
      irfinder_feature_type
    )) %>%
    ungroup()
} else {
  lgr$info("TRUTH SET: Using gene-level consensus feature types directly...")
  consensus_matrix <- consensus_matrix %>%
    rename(event_type = feature_type)
}

consensus_matrix <- consensus_matrix %>%
  select(chr, strand, start, end, gene_id, gene_name, event_type) %>%
  filter(!is.na(event_type))


lgr$info("TRUTH SET: Extracting ranges from Granges Consensus File...")
consensus_ranges <- GRanges(
    seqnames = consensus_matrix$chr,
    ranges = IRanges(start = consensus_matrix$start, end = consensus_matrix$end),
    strand = consensus_matrix$strand,
	event_type = consensus_matrix$event_type
)

sj_consensus <- consensus_ranges[consensus_ranges$event_type == "splice_junction"]
lgr$info("TRUTH SET: Splice Junctions Extracted.")
ir_consensus <- consensus_ranges[consensus_ranges$event_type == "intron_retention"]
lgr$info("TRUTH SET: Intron Retention events Extracted.")

exon_consensus <- consensus_ranges[consensus_ranges$event_type == "exon_node"]
if(!use_granges) {
	lgr$info("TRUTH SET: Exon Nodes Extracted.")
}

# 2. TEST SET (StringTie)
lgr$info("STRINGTIE: Building TxDb and extracting genomic features...")
gtf_raw <- rtracklayer::import(stringtie_gtf)
gtf_clean <- gtf_raw[strand(gtf_raw) %in% c("+", "-")]
mcols(gtf_clean)$transcript_id <- clean_ids(mcols(gtf_clean)$transcript_id)
mcols(gtf_clean)$gene_id <- clean_ids(mcols(gtf_clean)$gene_id)

txdb_st <- txdbmaker::makeTxDbFromGRanges(gtf_clean)
st_introns_grl <- GenomicFeatures::intronsByTranscript(txdb_st, use.names=TRUE)
st_introns_flat <- unlist(st_introns_grl)

#extracting exons
st_exons_grl <- GenomicFeatures::exonsBy(txdb_st, by="tx", use.names=TRUE)
st_exons_flat <- unlist(st_exons_grl)


all_st_tx_names <- names(st_introns_grl)
novel_st_tx_names <- all_st_tx_names[grepl("^MSTRG", all_st_tx_names)]


# 3. FILTERING
lgr$info("FILTER: Validating Splice Junctions and Intron Retentions...")

# 3.1. Remove transcripts with stringtie-only novel events
# 3.1.1 Event is splice junction
safe_SJ_ranges <- unique(c(ref_introns, sj_consensus)) #combined truth set
matches_safe <- findOverlaps(st_introns_flat, safe_SJ_ranges, type="equal", maxgap=1)

unsupported_sj_indices <- setdiff(seq_along(st_introns_flat), queryHits(matches_safe)) # stringtie SJ minus truth set SJ
unsupported_sj_tx <- unique(names(st_introns_flat[unsupported_sj_indices]))
lgr$info("FILTER: Splice Junction Validation Complete. Removed %d transcripts with unsupported splice junctions.", length(unsupported_sj_tx))

# 3.1.2 Event is intron retention
# A StringTie transcript "retains" a reference intron when one of its exons
# runs through that intron. Such a transcript is removed unless a consensus
# intron-retention event supports it. HOW the retained introns are found is
# set by config experiment.ir_filter_mode (full description, rationale and
# cortex numbers: docs/intron_retention_filter.md):
#
#   legacy           the original test: ALL exons of a StringTie
#                    transcript lie inside one reference intron (a wholly
#                    intronic transcript). This is not a retention test. On
#                    the cortex IRFinder run every transcript it flags is
#                    already removed by other filters, so it changes no
#                    output there. Kept so earlier results can be reproduced
#                    exactly.
#   strict           a reference intron lying entirely within a StringTie
#                    exon (the intron is retained), from any reference
#                    transcript.
#   annotation_aware as strict, but ignores reference introns whose whole
#                    span is exonic in some other annotated transcript
#                    (alternative splice sites, annotated retained-intron
#                    isoforms). Keeping such a stretch is not novel retention.
#   annotation_aware_per_intron
#                    as annotation_aware, but support is checked for each
#                    retained intron: a consensus IR event must equal that
#                    intron (1 bp tolerance). One supported IR no longer
#                    excuses other retained introns of the same transcript.
#   annotation_aware_per_region (default)
#                    as annotation_aware_per_intron, but overlapping retained
#                    introns of a transcript (alternative splice sites) form
#                    one region, supported by an IR equal to any of them.
# The logic lives in lib/ir_filter.R (shared with the unit tests).
snakemake@source("lib/ir_filter.R")
ir_filter_mode <- check_ir_filter_mode(snakemake@params[["ir_filter_mode"]])
lgr$info("FILTER: Intron retention filter mode: %s", ir_filter_mode)

# case 1: transcripts that retain (or, in legacy mode, sit inside) a reference intron
# case 2: consensus IR support (whole transcript, or per intron in
#         annotation_aware_per_intron mode)
ir_res <- unsupported_retained_intron_tx(ir_filter_mode, st_exons_grl, ref_introns, ref_exons, ir_consensus)
tx_skipping_ref_introns <- ir_res$flagged
if (ir_filter_mode %in% c("annotation_aware", "annotation_aware_per_intron", "annotation_aware_per_region")) {
    lgr$info("FILTER: %s: %d of %d reference introns are exonic in another annotated transcript and are not treated as retention.",
             ir_filter_mode, ir_res$n_excluded, length(ref_introns))
}
lgr$info("FILTER: %d StringTie transcripts flagged by the intron retention test.", length(tx_skipping_ref_introns))
if (ir_filter_mode %in% c("annotation_aware_per_intron", "annotation_aware_per_region")) {
    lgr$info("FILTER: %s: %d (retained intron, transcript) pairs, %d without an equal consensus IR event.",
             ir_filter_mode, ir_res$n_pairs, ir_res$n_unsupported_pairs)
}
if (ir_filter_mode == "annotation_aware_per_region") {
    lgr$info("FILTER: annotation_aware_per_region: %d retained regions, %d without support.",
             ir_res$n_regions, ir_res$n_unsupported_regions)
}
unsupported_ir_tx <- ir_res$unsupported
lgr$info("FILTER: Intron Retention Validation Complete. Removed %d transcripts with unsupported intron retention events.", length(unsupported_ir_tx))

# 3.1.3 Event is exon node (for gene_overlap input)
tx_with_exon_support <- character(0)

if (!use_granges) {
    lgr$info("FILTER: Validating Exon Nodes")

	# identify transcripts with at least one supported exon node
    matches_exon_lsv <- findOverlaps(st_exons_grl, exon_consensus, type="equal")
    tx_with_exon_support <- unique(names(st_exons_grl[queryHits(matches_exon_lsv)]))
}

# COMBINED UNSUPPORTED TRANSCRIPTS
unsupported_tx_names <- unique(c(unsupported_sj_tx, unsupported_ir_tx))
lgr$info("FILTER: %d transcripts contains unvalidated events. They have been removed", length(unsupported_tx_names))

# 3.2. Remove events without a single novel event (already in reference)
lgr$info("FILTER: Checking for novel events...")
# 3.2.1 Event is splice junction
matches_sj_lsv <- findOverlaps(st_introns_flat, sj_consensus, type="equal", maxgap=1)
tx_with_sj_support <- unique(names(st_introns_flat[queryHits(matches_sj_lsv)]))

# 3.2.2 Event is intron retention
# matches_ir_lsv <- findOverlaps(st_exons_grl, ir_consensus, type="within") # intron spans within long exon
# tx_with_ir_support <- unique(names(st_exons_grl[queryHits(matches_ir_lsv)]))
matches_ir_lsv <- findOverlaps(ir_consensus, st_exons_grl, type="within")
tx_with_ir_support <- unique(names(st_exons_grl)[subjectHits(matches_ir_lsv)])

supported_by_truth <- unique(c(tx_with_sj_support, tx_with_ir_support, tx_with_exon_support))

# 3.3 Combined filters to identify valid transcripts
valid_tx_names <- intersect(supported_by_truth, setdiff(novel_st_tx_names, unsupported_tx_names))
lgr$info(sprintf("FILTER: Overall Filtering Complete. %d transcripts contains at least one validated novel event.", length(valid_tx_names)))

# 3.4 Remove "novel" transcripts that are identical to a reference transcript.
# StringTie only knows the (filtered) guide, so an MSTRG transcript can have
# exactly the intron chain of an annotated transcript the guide left out. Such
# a transcript is not novel, and keeping it would put the same sequence in the
# kallisto index twice. Compared against the FULL reference, by intron chain
# (gffcompare "="); single-exon transcripts are never matched.
# See lib/reference_match.R and docs/reference_match.md.
ref_introns_by_tx <- GenomicFeatures::intronsByTranscript(ref_txdb, use.names = TRUE)
reference_matches <- exact_reference_matches(st_introns_grl[valid_tx_names], ref_introns_by_tx)
fwrite(reference_matches, reference_matches_tsv, sep = "\t")
valid_tx_names <- setdiff(valid_tx_names, reference_matches$transcript_id)
lgr$info(sprintf("FILTER: Removed %d transcripts whose intron chain is identical to a reference transcript (listed in %s). %d novel transcripts remain.",
                 nrow(reference_matches), reference_matches_tsv, length(valid_tx_names)))


# 4. EXPORT
# 4.1. EXPORT CONSENSUS MATRIX
lgr$info("EXPORT: Generating validated consensus matrix...")

#Subset features to the final "winning" novel transcripts
st_final_introns <- st_introns_flat[names(st_introns_flat) %in% valid_tx_names]
st_final_exons <- st_exons_grl[names(st_exons_grl) %in% valid_tx_names]

# Match consensus events back to these novel transcripts
valid_sj_idx <- unique(queryHits(findOverlaps(sj_consensus, st_final_introns, type="equal", maxgap=1)))
valid_ir_idx <- unique(queryHits(findOverlaps(ir_consensus, st_final_exons, type="within")))

valid_exon_idx <- if(!use_granges) {
    unique(queryHits(findOverlaps(exon_consensus, st_final_exons, type="equal")))
} else { numeric(0) }

final_consensus_matrix <- rbind(
    consensus_matrix %>% filter(event_type == "splice_junction") %>% slice(valid_sj_idx),
    consensus_matrix %>% filter(event_type == "intron_retention") %>% slice(valid_ir_idx),
    consensus_matrix %>% filter(event_type == "exon_node") %>% slice(valid_exon_idx)
)

fwrite(final_consensus_matrix,consensus_GTF_LSVs, sep="\t")
lgr$info(sprintf("EXPORT: Consensus Matrix Complete. File Saved at %s",consensus_GTF_LSVs))

# 4.1.1. EXPORT TRANSCRIPT-EVENT PAIRS
# One row per (kept novel transcript, consensus event that supports it), using
# the same matching as section 3.2: splice junctions equal to a transcript
# intron (maxgap = 1), intron retention events lying within a transcript exon,
# and (gene-level mode only) exon nodes equal to a transcript exon.
# collapse_transcripts.R uses this table to assign each novel transcript to the
# gene of the events that support it. See docs/gene_assignment.md.
event_pairs <- function(type, events, features, hits) {
    if (length(hits) == 0) return(NULL)
    ev <- consensus_matrix %>% filter(event_type == type)
    data.frame(
        transcript_id = names(features)[subjectHits(hits)],
        event_type    = type,
        chr           = ev$chr[queryHits(hits)],
        strand        = ev$strand[queryHits(hits)],
        start         = ev$start[queryHits(hits)],
        end           = ev$end[queryHits(hits)],
        gene_id       = ev$gene_id[queryHits(hits)],
        gene_name     = ev$gene_name[queryHits(hits)]
    )
}
novel_tx_events <- rbind(
    event_pairs("splice_junction", sj_consensus, st_final_introns,
                findOverlaps(sj_consensus, st_final_introns, type="equal", maxgap=1)),
    event_pairs("intron_retention", ir_consensus, st_final_exons,
                findOverlaps(ir_consensus, st_final_exons, type="within")),
    if (!use_granges) event_pairs("exon_node", exon_consensus, st_final_exons,
                findOverlaps(exon_consensus, st_final_exons, type="equal"))
)
if (is.null(novel_tx_events)) {
    novel_tx_events <- data.frame(transcript_id=character(), event_type=character(), chr=character(),
                                  strand=character(), start=integer(), end=integer(),
                                  gene_id=character(), gene_name=character())
}
novel_tx_events <- unique(novel_tx_events)
fwrite(novel_tx_events, novel_tx_events_tsv, sep="\t")
lgr$info(sprintf("EXPORT: %d transcript-event pairs for %d novel transcripts saved at %s",
                 nrow(novel_tx_events), length(unique(novel_tx_events$transcript_id)), novel_tx_events_tsv))

# 4.2. EXPORT GTF
# 4.2.1. Novel transcripts only (filtered StringTie)
lgr$info("EXPORT: Generating validated consensus matrix (supported by StringTie)...")
gtf_novel_only <- gtf_clean[mcols(gtf_clean)$transcript_id %in% valid_tx_names]
rtracklayer::export(gtf_novel_only, novel_gtf, format="gtf")
lgr$info(sprintf("EXPORT: Novel-only GTF Construction Complete. File Saved at %s",novel_gtf))

# 4.2.2. Augmented GTF (Ref + Validated Novel)
# ref_pattern <- ifelse(species == "Mus_musculus", "ENSMUST", "ENST")
gtf_with_ref <- c(
    official_ref,
	gtf_novel_only
)
rtracklayer::export(gtf_with_ref, augmented_gtf, format="gtf")
lgr$info(sprintf("EXPORT: Augmented GTF Construction Complete. File Saved at %s", augmented_gtf))