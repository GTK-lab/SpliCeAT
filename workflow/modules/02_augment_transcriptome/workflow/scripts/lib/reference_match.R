# Novel transcripts that are really reference transcripts.
#
# StringTie names every transcript it could not match to its guide "MSTRG.*",
# and gtf_consensus.R treated every MSTRG transcript as novel. The guide is a
# filtered subset of the annotation (protein-coding, TSL or GENCODE Basic), so
# an MSTRG transcript can be identical to an annotated transcript that the
# guide left out: an NMD or retained-intron isoform, for example. Once the
# kallisto index is built from the full augmented GTF, such a transcript would
# be in the index twice, and kallisto would split its reads between the two
# copies. See docs/reference_match.md.
#
# A transcript counts as a reference transcript when its intron chain is
# identical to that of a transcript in the full reference: same chromosome,
# same strand, and the same introns with the same coordinates, in order. The
# transcript ends may differ. This is gffcompare's "=" class code, which the
# novelty report uses for its false_novel verdict.
#
# Single-exon transcripts have no introns, so they are never matched here.
#
# Used by gtf_consensus.R; tested by tests/testthat/test-reference-match.R.

# intron_chain_keys(introns_grl)
#   introns_grl: GRangesList of introns per transcript, named by transcript ID
#                (GenomicFeatures::intronsByTranscript(txdb, use.names = TRUE)).
#   Returns a data.frame with one row per transcript that has at least one
#   intron: transcript_id, n_introns, key. The key is
#   "chr:strand:start1-end1,start2-end2,..." with introns in genomic order.
intron_chain_keys <- function(introns_grl) {
  flat <- unlist(introns_grl, use.names = TRUE)
  if (length(flat) == 0) {
    return(data.frame(transcript_id = character(), n_introns = integer(),
                      key = character(), stringsAsFactors = FALSE))
  }
  dt <- data.table::data.table(
    transcript_id = names(flat),
    chr           = as.character(GenomicRanges::seqnames(flat)),
    strand        = as.character(GenomicRanges::strand(flat)),
    start         = GenomicRanges::start(flat),
    end           = GenomicRanges::end(flat)
  )
  data.table::setorderv(dt, c("transcript_id", "start", "end"))
  keys <- dt[, list(
    n_introns = .N,
    key = paste0(chr[1], ":", strand[1], ":", paste(start, end, sep = "-", collapse = ","))
  ), by = "transcript_id"]
  as.data.frame(keys, stringsAsFactors = FALSE)
}

# exact_reference_matches(candidate_introns_grl, ref_introns_grl)
#   candidate_introns_grl: introns of the transcripts to test (e.g. the novel
#                          transcripts that passed every other filter).
#   ref_introns_grl:       introns of every transcript in the full reference.
#   Returns a data.frame with one row per candidate whose intron chain equals
#   that of at least one reference transcript:
#     transcript_id, n_introns, reference_transcript_ids
#   reference_transcript_ids lists every identical reference transcript,
#   sorted and comma-separated (the annotation can hold redundant copies).
exact_reference_matches <- function(candidate_introns_grl, ref_introns_grl) {
  cand <- intron_chain_keys(candidate_introns_grl)
  ref  <- intron_chain_keys(ref_introns_grl)
  hit  <- cand[cand$key %in% ref$key, , drop = FALSE]
  if (nrow(hit) == 0) {
    return(data.frame(transcript_id = character(), n_introns = integer(),
                      reference_transcript_ids = character(),
                      stringsAsFactors = FALSE))
  }
  ref <- ref[ref$key %in% hit$key, , drop = FALSE]
  ref_ids <- tapply(ref$transcript_id, ref$key,
                    function(x) paste(sort(unique(x)), collapse = ","))
  out <- data.frame(
    transcript_id            = hit$transcript_id,
    n_introns                = hit$n_introns,
    reference_transcript_ids = unname(ref_ids[hit$key]),
    stringsAsFactors         = FALSE
  )
  out[order(out$transcript_id), , drop = FALSE]
}
