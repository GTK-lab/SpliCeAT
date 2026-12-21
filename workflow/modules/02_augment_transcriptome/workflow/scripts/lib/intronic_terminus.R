# Intronic terminus: a novel transcript whose first or last exon ends inside a
# reference intron.
#
# StringTie can extend the outer end of a terminal exon into the next intron
# (reads from unspliced RNA, imprecise transcript starts and ends). Such a tail
# creates no new junction and covers only part of the intron, so no event tool
# tests it and the consensus filters in gtf_consensus.R never look at it. This
# labels those ends for the novelty report; it removes nothing.
# See docs/intronic_terminus.md.
#
# Each outer end of a multi-exon transcript (5' end of the first exon and 3'
# end of the last exon, in transcription order) is compared with the full
# reference on the same strand:
#   exon                the end lies in a reference exon
#   past_splice_site    the end lies in a reference intron, and the terminal
#                       exon reads through an annotated splice site into it:
#                       the nearest reference exon boundary inside the exon is
#                       a donor (3' end) or acceptor (5' end) in every reference
#                       transcript that has it
#   past_annotated_end  the end lies in a reference intron, past an annotated
#                       transcript start or end (that boundary is a TSS/TES in
#                       at least one reference transcript): the intron of a
#                       longer isoform
#   intronic_exon       the whole terminal exon lies in a reference intron. It
#                       is an alternative first/last exon with its own new
#                       junction, which the junction filter already checks:
#                       not a tail
#   beyond_annotation   the end lies outside every reference transcript
#                       (UTR or gene-end extension): not in an intron
# tail_5p / tail_3p = bases from the end to the reference exon boundary, for
# the two past_* classes only. intronic_terminus is past_splice_site if either
# end is, else past_annotated_end if either end is, else "no".
#
# Used by novelty_report.R; tested by tests/testthat/test-intronic-terminus.R.

# intronic_termini(query_ex, ref_ex)
#   query_ex, ref_ex: data.tables of exons with columns transcript_id, seqid,
#                     strand, start, end (1-based, inclusive).
#   Returns one row per multi-exon query transcript: transcript_id,
#   terminus_5p, tail_5p, terminus_3p, tail_3p, intronic_terminus.
intronic_termini <- function(query_ex, ref_ex) {
  empty <- data.table::data.table(transcript_id = character(), terminus_5p = character(), tail_5p = integer(),
                                  terminus_3p = character(), tail_3p = integer(), intronic_terminus = character())
  q <- data.table::as.data.table(query_ex)[, .(transcript_id, seqid = as.character(seqid),
                                               strand = as.character(strand), start, end)]
  r <- data.table::as.data.table(ref_ex)[, .(transcript_id, seqid = as.character(seqid),
                                             strand = as.character(strand), start, end)]
  data.table::setorder(q, transcript_id, start)
  term <- q[, .(n = .N, seqid = seqid[1], strand = strand[1],
                l_x = start[1], l_b = end[1], r_a = start[.N], r_x = end[.N]), by = transcript_id][n > 1]
  if (nrow(term) == 0) return(empty)

  gr <- function(chr, s, e, st) GenomicRanges::GRanges(chr, IRanges::IRanges(s, e), strand = st)
  ref_exons <- GenomicRanges::reduce(gr(r$seqid, r$start, r$end, r$strand))  # strand-aware
  spans <- r[, .(seqid = seqid[1], strand = strand[1], start = min(start), end = max(end)), by = transcript_id]
  ref_spans <- GenomicRanges::reduce(gr(spans$seqid, spans$start, spans$end, spans$strand))

  # Each reference exon boundary is a transcript end (first/last exon in genomic
  # order) or a splice site. A boundary counts as a splice site only if it is one
  # in every reference transcript that has it.
  data.table::setorder(r, transcript_id, start)
  r[, `:=`(left_end = seq_len(.N) == 1L, right_end = seq_len(.N) == .N), by = transcript_id]
  splice_only <- list(
    left = r[, .(ss_only = !any(left_end)), by = .(seqid, strand, B = start)],
    right = r[, .(ss_only = !any(right_end)), by = .(seqid, strand, B = end)])

  # one genomic side: x = outer end, [a, b] = the terminal exon on that side
  side <- function(which) {
    d <- if (which == "left") term[, .(transcript_id, seqid, strand, x = l_x, a = l_x, b = l_b)]
         else term[, .(transcript_id, seqid, strand, x = r_x, a = r_a, b = r_x)]
    pt <- gr(d$seqid, d$x, d$x, d$strand)
    d[, `:=`(in_exon = GenomicRanges::overlapsAny(pt, ref_exons),
             in_span = GenomicRanges::overlapsAny(pt, ref_spans))]
    # nearest reference exon base inside the terminal exon, walking inwards from x
    h <- GenomicRanges::findOverlaps(gr(d$seqid, d$a, d$b, d$strand), ref_exons)
    hh <- data.table::data.table(i = S4Vectors::queryHits(h),
                                 s = GenomicRanges::start(ref_exons)[S4Vectors::subjectHits(h)],
                                 e = GenomicRanges::end(ref_exons)[S4Vectors::subjectHits(h)])
    bnd <- if (which == "left") hh[, .(B = min(s)), by = i] else hh[, .(B = max(e)), by = i]
    d[, B := NA_integer_]
    d[bnd$i, B := bnd$B]
    d[, tail := if (which == "left") B - x else x - B]
    d[, ord := .I]
    d <- merge(d, splice_only[[which]], by = c("seqid", "strand", "B"), all.x = TRUE, sort = FALSE)
    data.table::setorder(d, ord)
    d[, cls := data.table::fifelse(in_exon, "exon",
               data.table::fifelse(!in_span, "beyond_annotation",
               data.table::fifelse(is.na(B), "intronic_exon",
               data.table::fifelse(ss_only %in% TRUE, "past_splice_site", "past_annotated_end"))))]
    d[!cls %in% c("past_splice_site", "past_annotated_end"), tail := NA_integer_]
    d[, .(transcript_id, strand, cls, tail = as.integer(tail))]
  }
  L <- side("left"); R <- side("right")
  out <- merge(L[, .(transcript_id, strand, l_cls = cls, l_tail = tail)],
               R[, .(transcript_id, r_cls = cls, r_tail = tail)], by = "transcript_id")
  minus <- out$strand == "-"
  out[, `:=`(terminus_5p = data.table::fifelse(minus, r_cls, l_cls), tail_5p = data.table::fifelse(minus, r_tail, l_tail),
             terminus_3p = data.table::fifelse(minus, l_cls, r_cls), tail_3p = data.table::fifelse(minus, l_tail, r_tail))]
  out[, intronic_terminus := data.table::fifelse(terminus_5p == "past_splice_site" | terminus_3p == "past_splice_site",
                                                 "past_splice_site",
                             data.table::fifelse(terminus_5p == "past_annotated_end" | terminus_3p == "past_annotated_end",
                                                 "past_annotated_end", "no"))]
  out[, .(transcript_id, terminus_5p, tail_5p, terminus_3p, tail_3p, intronic_terminus)]
}
