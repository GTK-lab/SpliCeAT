# False-novel transcript report (reporting only).
# Spec: Claude/tasks/01_novelty_report.md (decision brief section 9).
#
# For every MSTRG transcript after stringtie_merge ("merged") and after
# gtf_consensus ("final"): gffcompare class vs the UNFILTERED reference, verdict,
# reference identity (biotype, TSL), whether that reference was in StringTie's
# guide, and - at the final checkpoint - event-level checks and identical sequences.

# Snakemake parameters -----------------------------------------------------------
in_merged     <- snakemake@input[["merged"]]
in_final      <- snakemake@input[["final"]]
in_reference  <- snakemake@input[["reference_gtf"]]
in_guide      <- snakemake@input[["guide_gtf"]]
in_consensus  <- snakemake@input[["consensus_events"]]
in_tmap       <- list(merged = snakemake@input[["merged_tmap"]], final = snakemake@input[["final_tmap"]])
in_final_md5  <- snakemake@input[["final_md5"]]
in_ref_md5    <- snakemake@input[["ref_md5"]]
in_versions   <- snakemake@input[["versions"]]

out_transcripts <- snakemake@output[["transcripts"]]
out_events      <- snakemake@output[["events"]]
out_identical   <- snakemake@output[["identical"]]
out_summary     <- snakemake@output[["summary"]]
out_run_info    <- snakemake@output[["run_info"]]

use_granges <- isTRUE(as.logical(snakemake@params[["overlap_type"]]))

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con); sink(log_con, type = "message")

suppressMessages({
  library(rtracklayer)
  library(GenomicRanges)
  library(data.table)
})
msg <- function(...) message(format(Sys.time(), "%H:%M:%S "), sprintf(...))

# Tolerances (spec section "Event-level checks")
RETENTION_SLACK <- 5L   # exon spans reference intron, +/- 5 bp
EXON_SIDE_SLACK <- 5L   # retained intron inside one reference exon, +/- 5 bp on the exon side
SJ_MAXGAP       <- 1L   # consensus junction equals reference intron, +/- 1 bp
SINGLE_EXON_MIN <- 0.8  # reciprocal overlap for single-exon matches

# Same ID cleaning as gtf_consensus.R: drop "transcript:"/"gene:" prefixes and versions
clean_ids <- function(x) {
  x <- gsub("transcript:|gene:", "", as.character(x))
  ifelse(is.na(x) | grepl("^MSTRG", x), x, sub("\\..*$", "", x))
}

read_gtf <- function(path, tags) {
  df <- as.data.table(rtracklayer::readGFF(path, tags = tags,
                                           filter = list(type = c("transcript", "exon"))))
  for (t in setdiff(tags, names(df))) df[[t]] <- NA_character_
  df[, seqid := as.character(seqid)]
  df[, strand := as.character(strand)]
  df[, type := as.character(type)]
  df
}

# Introns from exon tables: consecutive exons per transcript (same convention as
# GenomicFeatures::intronsByTranscript: start = previous exon end + 1, end = next start - 1)
introns_from_exons <- function(ex) {
  ex <- ex[order(transcript_id, start)]
  ex[, .(seqid = seqid[-1], strand = strand[-1],
         start = head(end, -1) + 1L, end = start[-1] - 1L), by = transcript_id][start <= end]
}
to_gr <- function(dt, keep = character(0)) {
  gr <- GRanges(dt$seqid, IRanges(dt$start, dt$end), strand = ifelse(dt$strand %in% c("+", "-"), dt$strand, "*"))
  for (k in keep) mcols(gr)[[k]] <- dt[[k]]
  gr
}
collapse_ids <- function(x) if (length(x) == 0) NA_character_ else paste(sort(unique(x)), collapse = ",")

# 1. Reference (yardstick) and guide --------------------------------------------
msg("Reading reference GTF %s", in_reference)
ref <- read_gtf(in_reference, c("gene_id", "gene_name", "gene_biotype", "transcript_id",
                                "transcript_biotype", "transcript_support_level"))
ref[, `:=`(transcript_id = clean_ids(transcript_id), gene_id = clean_ids(gene_id))]
ref_ex <- ref[type == "exon" & !is.na(transcript_id)]
ref_tx <- unique(ref_ex[, .(transcript_id, gene_id, gene_name, gene_biotype, transcript_biotype,
                            transcript_support_level)], by = "transcript_id")
# TSL as the leading token ("1", "NA", "1 (assigned to previous version 3)" -> "1")
ref_tx[, ref_tsl := sub(" .*$", "", transcript_support_level)]
ref_intr <- introns_from_exons(ref_ex)
ref_intr_gr <- to_gr(ref_intr, "transcript_id")
ref_intr_u <- unique(granges(ref_intr_gr))
ref_ex_gr <- to_gr(ref_ex, "transcript_id")
msg("Reference: %d transcripts, %d unique introns", nrow(ref_tx), length(ref_intr_u))

guide <- read_gtf(in_guide, c("transcript_id"))
guide_ids <- unique(clean_ids(guide$transcript_id))

# Intron-chain keys ("chr|strand|start-end,...") for multi-exon transcripts
chain_keys <- function(ex) {
  intr <- introns_from_exons(ex)
  intr[order(transcript_id, start), .(chain = paste0(seqid[1], "|", strand[1], "|",
                                                     paste(start, end, sep = "-", collapse = ","))),
       by = transcript_id]
}
# guide transcripts' chains, taken from the reference so coordinates use one source
guide_chains <- chain_keys(ref_ex[transcript_id %in% guide_ids])
msg("Guide: %d transcripts", length(guide_ids))

# 2. Query transcripts per checkpoint --------------------------------------------
read_query <- function(path) {
  q <- read_gtf(path, c("gene_id", "transcript_id", "ref_gene_id"))
  q[, transcript_id := clean_ids(transcript_id)]
  q <- q[grepl("^MSTRG", transcript_id)]
  ex <- q[type == "exon"]
  tx <- ex[, .(st_gene_id = gene_id[1], n_exons = .N, length = sum(end - start + 1L),
               seqid = seqid[1], strand = strand[1], start = min(start), end = max(end)),
           by = transcript_id]
  rg <- unique(q[!is.na(ref_gene_id), .(transcript_id, ref_gene_id_st = clean_ids(ref_gene_id))],
               by = "transcript_id")
  list(tx = merge(tx, rg, by = "transcript_id", all.x = TRUE), ex = ex)
}
query <- list(merged = read_query(in_merged), final = read_query(in_final))

read_tmap <- function(path) {
  tm <- fread(path, sep = "\t", colClasses = "character")
  tm <- tm[, .(transcript_id = clean_ids(qry_id), class_code,
               ref_transcript_id = ifelse(ref_id == "-", NA_character_, clean_ids(ref_id)))]
  tm[grepl("^MSTRG", transcript_id)]
}

verdict_of <- function(cc) {
  fifelse(cc == "=", "false_novel",
  fifelse(cc %in% c("c", "k", "j", "n", "m"), "candidate_novel",
  fifelse(cc == "u", "novel_locus",
  fifelse(cc %in% c("o", "e", "i", "y", "p", "s", "x"), "other_review", "other_review"))))
}

# single-exon queries: best single-exon reference with >= 80% reciprocal overlap
single_exon_match <- function(tx) {
  se <- tx[n_exons == 1]
  if (nrow(se) == 0) return(data.table(transcript_id = character(), se_ref = character()))
  ref_se_ids <- ref_ex[, .N, by = transcript_id][N == 1, transcript_id]
  ref_se <- ref_ex[transcript_id %in% ref_se_ids]
  qg <- to_gr(se, "transcript_id"); rg <- to_gr(ref_se, "transcript_id")
  hits <- findOverlaps(qg, rg)
  if (length(hits) == 0) return(data.table(transcript_id = se$transcript_id, se_ref = NA_character_))
  ov <- width(pintersect(qg[queryHits(hits)], rg[subjectHits(hits)], ignore.strand = TRUE))
  h <- data.table(transcript_id = qg$transcript_id[queryHits(hits)], se_ref = rg$transcript_id[subjectHits(hits)],
                  frac = pmin(ov / width(qg)[queryHits(hits)], ov / width(rg)[subjectHits(hits)]))
  h <- h[frac >= SINGLE_EXON_MIN][order(transcript_id, -frac)][, .SD[1], by = transcript_id]
  merge(data.table(transcript_id = se$transcript_id), h[, .(transcript_id, se_ref)], all.x = TRUE)
}

classify <- function(cp) {
  tx <- query[[cp]]$tx
  tm <- read_tmap(in_tmap[[cp]])
  d <- merge(tx, tm, by = "transcript_id", all.x = TRUE)
  if (anyNA(d$class_code)) stop(sprintf("[%s] %d MSTRG transcripts missing from gffcompare tmap",
                                        cp, sum(is.na(d$class_code))))
  d[, verdict := verdict_of(class_code)]
  d[, contained := fifelse(class_code == "c", "yes", "no")]
  se <- single_exon_match(d)
  d <- merge(d, se, by = "transcript_id", all.x = TRUE)
  d[n_exons == 1, `:=`(verdict = "single_exon_review", ref_transcript_id = se_ref)]
  d[, se_ref := NULL]
  # gffcompare reports one '=' match even when several reference transcripts share the intron
  # chain. If any of them is in the guide, name that one, so in_guide/likely_cause are not
  # biased towards guide_filter (review point 2; gffcompare also runs with -K).
  qc <- chain_keys(query[[cp]]$ex)
  gmatch <- merge(qc, guide_chains[, .(chain, guide_ref = transcript_id)], by = "chain")[
    , .(guide_ref = sort(guide_ref)[1]), by = transcript_id]
  d <- merge(d, gmatch, by = "transcript_id", all.x = TRUE)
  d[class_code == "=" & n_exons > 1 & !is.na(guide_ref) & !(ref_transcript_id %in% guide_ids),
    ref_transcript_id := guide_ref]
  d[, guide_ref := NULL]
  d <- merge(d, ref_tx[, .(ref_transcript_id = transcript_id, ref_gene_id = gene_id, ref_gene_name = gene_name,
                           ref_transcript_biotype = transcript_biotype, ref_gene_biotype = gene_biotype, ref_tsl)],
             by = "ref_transcript_id", all.x = TRUE)
  d[, in_guide := fifelse(is.na(ref_transcript_id), NA_character_,
                          fifelse(ref_transcript_id %in% guide_ids, "yes", "no"))]
  d[, likely_cause := fifelse(verdict == "false_novel",
                              fifelse(in_guide == "no", "guide_filter", "stringtie_merge"), NA_character_)]
  d[, checkpoint := cp]
  d
}
tx_tab <- rbindlist(lapply(c("merged", "final"), classify), use.names = TRUE)

# 3. Event-level checks (final checkpoint) --------------------------------------
msg("Event-level checks on final transcripts")
fin_ex <- query$final$ex
fin_ex_gr <- to_gr(fin_ex, "transcript_id")
fin_intr <- introns_from_exons(fin_ex)
fin_intr_gr <- to_gr(fin_intr, "transcript_id")

# unannotated junctions: no exact match among reference introns
hit_sj <- overlapsAny(fin_intr_gr, ref_intr_u, type = "equal")
n_unann <- data.table(transcript_id = fin_intr_gr$transcript_id, unann = !hit_sj)[, .(n_unannotated_junctions = sum(unann)), by = transcript_id]

# retained introns: a final exon spans a reference intron (+/- 5 bp)
core <- ref_intr_u[width(ref_intr_u) > 2L * RETENTION_SLACK]
core_narrow <- narrow(core, start = RETENTION_SLACK + 1L, end = -(RETENTION_SLACK + 1L))
ri_hits <- findOverlaps(core_narrow, fin_ex_gr, type = "within")
ri <- unique(data.table(intron_idx = queryHits(ri_hits), transcript_id = fin_ex_gr$transcript_id[subjectHits(ri_hits)]))
# annotated retention: that intron lies inside one exon of any reference transcript (+/- 5 bp exon side)
ref_ex_wide <- ref_ex_gr + EXON_SIDE_SLACK
ar_hits <- findOverlaps(core, ref_ex_wide, type = "within")
ar <- data.table(intron_idx = queryHits(ar_hits), ret_ref = ref_ex_wide$transcript_id[subjectHits(ar_hits)])
ar <- merge(ar, ref_tx[, .(ret_ref = transcript_id, ret_bt = transcript_biotype)], by = "ret_ref", all.x = TRUE)
ar_by_intron <- ar[, .(ret_refs = list(unique(ret_ref)), ret_bts = list(unique(ret_bt))), by = intron_idx]
ri <- merge(ri, ar_by_intron, by = "intron_idx", all.x = TRUE)
ri[, annotated := !vapply(ret_refs, is.null, logical(1))]
ri_tab <- ri[, .(n_retained_introns = .N, n_annotated_retentions = sum(annotated),
                 retention_ref_transcripts = collapse_ids(unlist(ret_refs[annotated])),
                 retention_ref_biotypes = collapse_ids(unlist(ret_bts[annotated]))), by = transcript_id]

ev_tab <- merge(data.table(transcript_id = unique(fin_ex$transcript_id)), n_unann, by = "transcript_id", all.x = TRUE)
ev_tab <- merge(ev_tab, ri_tab, by = "transcript_id", all.x = TRUE)
ev_tab[is.na(n_unannotated_junctions), n_unannotated_junctions := 0L]
ev_tab[is.na(n_retained_introns), `:=`(n_retained_introns = 0L, n_annotated_retentions = 0L)]
ev_tab[, checkpoint := "final"]
tx_tab <- merge(tx_tab, ev_tab, by = c("checkpoint", "transcript_id"), all.x = TRUE)

# intronic terminus: first/last exon ending inside a reference intron (lib/intronic_terminus.R)
msg("Intronic-terminus check on final transcripts")
snakemake@source("lib/intronic_terminus.R")
term_tab <- intronic_termini(fin_ex, ref_ex)[, checkpoint := "final"]
tx_tab <- merge(tx_tab, term_tab, by = c("checkpoint", "transcript_id"), all.x = TRUE)

# tiers (final, candidate_novel): tier 3 = any unannotated junction or unannotated retention;
# tier 2 = class j/k with none; other candidate_novel (c, n, m without new events) -> NA
tx_tab[, new_events := n_unannotated_junctions + (n_retained_introns - n_annotated_retentions)]
tx_tab[, tier := NA_character_]
tx_tab[checkpoint == "final" & verdict == "candidate_novel" & new_events > 0, tier := "3"]
tx_tab[checkpoint == "final" & verdict == "candidate_novel" & new_events == 0 & class_code %in% c("j", "k"), tier := "2"]
tx_tab[, new_events := NULL]

# 4. Identical-sequence check (final vs all reference transcripts) --------------
msg("Identical-sequence check")
fin_md5 <- fread(in_final_md5, colClasses = c(transcript_id = "character", md5 = "character"))
fin_md5[, transcript_id := clean_ids(transcript_id)]
fin_md5 <- fin_md5[grepl("^MSTRG", transcript_id)]
ref_md5 <- fread(in_ref_md5, colClasses = c(transcript_id = "character", md5 = "character"))
ref_md5[, ref_transcript_id := clean_ids(transcript_id)]
ident <- merge(fin_md5[, .(transcript_id, length, md5)], ref_md5[, .(ref_transcript_id, md5)], by = "md5")
ident <- merge(ident, ref_tx[, .(ref_transcript_id = transcript_id, ref_gene_name = gene_name,
                                 ref_transcript_biotype = transcript_biotype)], by = "ref_transcript_id", all.x = TRUE)
ident[, in_guide := fifelse(ref_transcript_id %in% guide_ids, "yes", "no")]
setcolorder(ident, c("transcript_id", "ref_transcript_id", "ref_gene_name", "ref_transcript_biotype", "in_guide", "length", "md5"))
setorder(ident, transcript_id, ref_transcript_id)
ident_by_tx <- ident[, .(identical_to = collapse_ids(ref_transcript_id)), by = transcript_id][, checkpoint := "final"]
tx_tab <- merge(tx_tab, ident_by_tx, by = c("checkpoint", "transcript_id"), all.x = TRUE)

# 5. Consensus events: annotated or not ------------------------------------------
msg("Consensus event checks (%s mode)", if (use_granges) "event" else "gene")
cons <- fread(in_consensus, colClasses = c(chr = "character", strand = "character"))
if (use_granges) {
  ft <- function(...) gsub("\\[|\\]", "", paste(..., sep = ";"))
  cons[, types := ft(majiq_feature_type, whippet_feature_type, leafcutter_feature_type, irfinder_feature_type)]
  # same collapse as gtf_consensus.R, with "(boundary_match)" spelled as granges_consensus.R
  # writes it (fixed in gtf_consensus.R in PR #5). "(IR_match)" is deliberately NOT treated as
  # retention, matching the pipeline: see PR #5 for why that is a separate decision.
  cons[, event_type := fifelse(grepl("intron_retention|IR_sign_match", types, ignore.case = TRUE), "intron_retention",
                        fifelse(grepl("splice_junction|boundary[_ ]match", types, ignore.case = TRUE), "splice_junction",
                                NA_character_))]
} else {
  cons[, event_type := feature_type]
}
cons <- unique(cons[!is.na(event_type), .(chr, strand, start, end, gene_id, gene_name, event_type)],
               by = c("chr", "strand", "start", "end", "event_type"))
cons_gr <- GRanges(cons$chr, IRanges(cons$start, cons$end),
                   strand = ifelse(cons$strand %in% c("+", "-"), cons$strand, "*"))
cons[, `:=`(annotated = "no", ref_transcript_ids = NA_character_, n_final_transcripts = 0L)]

match_events <- function(idx, subject, type, maxgap = -1L) {
  if (length(idx) == 0) return(data.table(i = integer(), id = character()))
  h <- findOverlaps(cons_gr[idx], subject, type = type, maxgap = maxgap)
  data.table(i = idx[queryHits(h)], id = subject$transcript_id[subjectHits(h)])
}
sj <- which(cons$event_type == "splice_junction")
ir <- which(cons$event_type == "intron_retention")
en <- which(cons$event_type == "exon_node")
ref_hits <- rbind(match_events(sj, ref_intr_gr, "equal", SJ_MAXGAP),
                  match_events(ir, ref_ex_wide, "within"),
                  match_events(en, ref_ex_gr, "equal", SJ_MAXGAP))
fin_hits <- rbind(match_events(sj, fin_intr_gr, "equal", SJ_MAXGAP),
                  match_events(ir, fin_ex_gr, "within"),
                  match_events(en, fin_ex_gr, "equal", SJ_MAXGAP))
if (nrow(ref_hits)) {
  rh <- ref_hits[, .(ids = collapse_ids(id)), by = i]
  cons[rh$i, `:=`(annotated = "yes", ref_transcript_ids = rh$ids)]
}
if (nrow(fin_hits)) {
  fh <- fin_hits[, .(n = uniqueN(id)), by = i]
  cons[fh$i, n_final_transcripts := fh$n]
}

# 6. Write transcript table ------------------------------------------------------
cols <- c("checkpoint", "transcript_id", "st_gene_id", "ref_gene_id_st", "n_exons", "length", "class_code",
          "verdict", "contained", "ref_transcript_id", "ref_gene_id", "ref_gene_name", "ref_transcript_biotype",
          "ref_gene_biotype", "ref_tsl", "in_guide", "likely_cause", "n_unannotated_junctions",
          "n_retained_introns", "n_annotated_retentions", "identical_to",
          "tier", "retention_ref_transcripts", "retention_ref_biotypes",  # last three: additions to the spec
          "intronic_terminus", "terminus_5p", "tail_5p", "terminus_3p", "tail_3p")  # see lib/intronic_terminus.R
tx_tab[, checkpoint := factor(checkpoint, levels = c("merged", "final"))]
setorder(tx_tab, checkpoint, transcript_id)
tx_out <- tx_tab[, ..cols]
fwrite(tx_out, out_transcripts, sep = "\t", na = "")
fwrite(cons, out_events, sep = "\t", na = "")
fwrite(ident, out_identical, sep = "\t", na = "")

# 7. Summary ---------------------------------------------------------------------
summ <- list()
add <- function(cp, metric, category, n) summ[[length(summ) + 1]] <<- data.table(checkpoint = cp, metric = metric, category = as.character(category), n = as.integer(n))
for (cp in c("merged", "final")) {
  d <- tx_tab[checkpoint == cp]
  add(cp, "mstrg_total", "all", nrow(d))
  for (v in c("false_novel", "candidate_novel", "other_review", "novel_locus", "single_exon_review"))
    add(cp, "verdict", v, sum(d$verdict == v))
  cc <- d[, .N, by = class_code][order(class_code)]
  for (k in seq_len(nrow(cc))) add(cp, "class_code", cc$class_code[k], cc$N[k])
  fn <- d[verdict == "false_novel"]
  for (lc in c("guide_filter", "stringtie_merge")) add(cp, "false_novel_by_cause", lc, sum(fn$likely_cause == lc, na.rm = TRUE))
  bt <- fn[, .N, by = .(ref_transcript_biotype, in_guide)][order(-N)]
  for (k in seq_len(nrow(bt))) add(cp, "false_novel_by_biotype_in_guide", paste(bt$ref_transcript_biotype[k], bt$in_guide[k], sep = "|"), bt$N[k])
  add(cp, "contained", "yes", sum(d$contained == "yes"))
  if (cp == "final") {
    add(cp, "tier", "tier2", sum(d$tier == "2", na.rm = TRUE))
    add(cp, "tier", "tier3", sum(d$tier == "3", na.rm = TRUE))
    add(cp, "tier", "candidate_no_tier", sum(d$verdict == "candidate_novel" & is.na(d$tier)))
    add(cp, "with_annotated_retention", "all", sum(d$n_annotated_retentions > 0, na.rm = TRUE))
    add(cp, "identical_sequence_pairs", "all", nrow(ident))
    add(cp, "identical_sequence_transcripts", "all", uniqueN(ident$transcript_id))
    for (k in c("past_splice_site", "past_annotated_end", "no"))
      add(cp, "intronic_terminus", k, sum(d$intronic_terminus == k, na.rm = TRUE))
    for (e in c("5p", "3p")) for (k in c("exon", "past_splice_site", "past_annotated_end", "intronic_exon", "beyond_annotation"))
      add(cp, paste0("terminus_", e), k, sum(d[[paste0("terminus_", e)]] == k, na.rm = TRUE))
  }
}
ev_s <- cons[, .N, by = .(event_type, annotated)][order(event_type, annotated)]
for (k in seq_len(nrow(ev_s))) add("final", "consensus_events", paste(ev_s$event_type[k], ev_s$annotated[k], sep = "|annotated="), ev_s$N[k])
summ <- rbindlist(summ)

# counts must reconcile
for (cp in c("merged", "final")) {
  tot <- summ[checkpoint == cp & metric == "mstrg_total", n]
  if (sum(summ[checkpoint == cp & metric == "verdict", n]) != tot) stop(sprintf("[%s] verdict counts do not sum to MSTRG total", cp))
}
fwrite(summ, out_summary, sep = "\t")

# git commit of the pipeline code, worked out here rather than as a rule param, so a new
# commit does not make Snakemake rerun the report (review, minor point)
git_commit <- function() {
  dir <- tryCatch(snakemake@scriptdir, error = function(e) ".")
  out <- tryCatch(suppressWarnings(system2("git", c("-C", dir, "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE)),
                  error = function(e) character(0))
  if (length(out) != 1 || !nzchar(out)) return("unknown")
  dirty <- tryCatch(suppressWarnings(system2("git", c("-C", dir, "status", "--porcelain", "--untracked-files=no"),
                                             stdout = TRUE, stderr = FALSE)), error = function(e) character(0))
  paste0(out, if (length(dirty)) "-dirty" else "")
}

# 8. Run info ----------------------------------------------------------------------
st_header <- grep("^#", readLines(in_merged, n = 5), value = TRUE)
st_version <- sub("^# *StringTie version *", "", grep("StringTie version", st_header, value = TRUE))
versions <- fread(in_versions, header = FALSE, sep = "\t", col.names = c("key", "value"))
info <- c(
  sprintf("species\t%s", snakemake@params[["species"]]),
  sprintf("build\t%s", snakemake@params[["build"]]),
  sprintf("ensembl_release\t%s", snakemake@params[["ensembl_release"]]),
  sprintf("reference_gtf\t%s", snakemake@params[["reference_name"]]),
  sprintf("event_overlap\t%s", if (use_granges) "True" else "False"),
  sprintf("biotype\t%s", snakemake@params[["biotype"]]),
  sprintf("transcript_biotype_filter\t%s", snakemake@params[["transcript_biotype_filter"]]),
  sprintf("transcript_filter\t%s", snakemake@params[["transcript_filter"]]),
  sprintf("max_transcript_support_level\t%s", snakemake@params[["max_tsl"]]),
  sprintf("%s\t%s", versions$key, versions$value),
  sprintf("stringtie_version\t%s", if (length(st_version)) st_version[1] else "not in merged GTF header"),
  sprintf("R_version\t%s", R.version.string),
  sprintf("git_commit\t%s", git_commit()),
  sprintf("generated\t%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
)
writeLines(info, out_run_info)
msg("Done")

# 9. Short summary to the terminal (the log above stays in the log file) ---------
sink(type = "message"); sink(); close(log_con)
g <- function(cp, m, cat = "all") { v <- summ[checkpoint == cp & metric == m & category == cat, n]; if (length(v)) v else 0L }
pct <- function(a, b) if (b > 0) sprintf("%.1f%%", 100 * a / b) else "NA"
lines <- c(
  "",
  sprintf("Novelty report (%s %s, Ensembl %s, %s mode) -> %s", snakemake@params[["species"]],
          snakemake@params[["build"]], snakemake@params[["ensembl_release"]],
          if (use_granges) "event" else "gene", dirname(out_summary)),
  sprintf("  %-10s %8s %18s %10s %12s", "checkpoint", "MSTRG", "false_novel", "contained", "tier2/tier3")
)
for (cp in c("merged", "final")) {
  tot <- g(cp, "mstrg_total"); fn <- g(cp, "verdict", "false_novel")
  tiers <- if (cp == "final") sprintf("%d/%d", g(cp, "tier", "tier2"), g(cp, "tier", "tier3")) else "-"
  lines <- c(lines, sprintf("  %-10s %8d %18s %10d %12s", cp, tot, sprintf("%d (%s)", fn, pct(fn, tot)),
                            g(cp, "contained", "yes"), tiers))
}
lines <- c(lines,
  sprintf("  final false_novel by cause: guide_filter %d, stringtie_merge %d; identical-sequence pairs: %d",
          g("final", "false_novel_by_cause", "guide_filter"), g("final", "false_novel_by_cause", "stringtie_merge"),
          g("final", "identical_sequence_pairs")),
  sprintf("  final intronic terminus: %d transcripts (%d past an annotated splice site, %d past an annotated start/end)",
          g("final", "intronic_terminus", "past_splice_site") + g("final", "intronic_terminus", "past_annotated_end"),
          g("final", "intronic_terminus", "past_splice_site"), g("final", "intronic_terminus", "past_annotated_end")),
  "")
message(paste(lines, collapse = "\n"))
