#!/usr/bin/env bash
# Extract transcript sequences for the kallisto index with gffread.
#
# Usage: transcript_sequences.sh GENOME_FA NOVEL_GTF AUGMENTED_GTF OUT_NOVEL_FA OUT_AUGMENTED_FA
#
# OUT_AUGMENTED_FA gets one full-length sequence (exons joined, UTRs included)
# for every transcript in AUGMENTED_GTF, the full reference annotation plus the
# kept novel transcripts. The script fails if the FASTA does not hold exactly
# one sequence per transcript that has exons in the GTF. Called by rule
# get_novel_sequence and by tests/test_transcript_sequences.sh. Background:
# docs/reference_transcriptome.md.
set -euo pipefail
unset CDPATH

if [ "$#" -ne 5 ]; then
	echo "usage: $0 GENOME_FA NOVEL_GTF AUGMENTED_GTF OUT_NOVEL_FA OUT_AUGMENTED_FA" >&2
	exit 2
fi
genome=$1; novel_gtf=$2; augmented_gtf=$3; out_novel=$4; out_augmented=$5

gffread -w "$out_novel" -g "$genome" "$novel_gtf"
gffread -w "$out_augmented" -g "$genome" "$augmented_gtf"

# every transcript in the augmented GTF must have exactly one sequence
n_gtf=$(awk -F'\t' '$3=="exon"' "$augmented_gtf" | grep -o 'transcript_id "[^"]*"' | sort -u | wc -l)
n_fa=$(grep -c '^>' "$out_augmented" || true)
n_fa_unique=$(grep '^>' "$out_augmented" | cut -d' ' -f1 | sort -u | wc -l)
echo "augmented GTF transcripts with exons: $n_gtf; sequences written: $n_fa; distinct IDs: $n_fa_unique"
if [ "$n_gtf" -ne "$n_fa" ] || [ "$n_fa" -ne "$n_fa_unique" ]; then
	echo "ERROR: augmented FASTA must hold exactly one sequence per GTF transcript" >&2
	exit 1
fi
