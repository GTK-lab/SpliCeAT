#!/usr/bin/env bash
# Tests for transcript sequence extraction for the kallisto index
# (review finding 1). Behaviour: docs/reference_transcriptome.md.
# Code: 02_augment_transcriptome/workflow/scripts/transcript_sequences.sh.
# Needs gffread on PATH (tests/run_tests.sh uses workflow/envs/genomic_utils.yaml).
set -euo pipefail
unset CDPATH
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SCRIPT=$HERE/../workflow/modules/02_augment_transcriptome/workflow/scripts/transcript_sequences.sh
work=$(mktemp -d); trap 'rm -rf "$work"' EXIT
fail=0
check() { if [ "$2" = "$3" ]; then echo "  ok   $1"; else echo "  FAIL $1: expected [$3], got [$2]"; fail=1; fi; }
seq_of() { awk -v id=">$2" '/^>/{p=($1==id); next} p{printf "%s",$0}' "$1"; }

# genome: chromosome 1 = 10 blocks of 10 bp, each block one repeated letter pair
cat > "$work/genome.fa" <<'FA'
>1
AAAAAAAAAACCCCCCCCCCGGGGGGGGGGTTTTTTTTTTACACACACACAGAGAGAGAGATATATATATCGCGCGCGCGCTCTCTCTCTGTGTGTGTGT
FA
# reference: a + strand transcript with two exons whose ends are UTR (no CDS
# lines needed: the whole exon must be used), a - strand single-exon
# transcript; novel: one MSTRG transcript
cat > "$work/novel.gtf" <<'GTF'
1	StringTie	transcript	41	80	.	+	.	gene_id "MSTRG.1"; transcript_id "MSTRG.1.1";
1	StringTie	exon	41	50	.	+	.	gene_id "MSTRG.1"; transcript_id "MSTRG.1.1";
1	StringTie	exon	71	80	.	+	.	gene_id "MSTRG.1"; transcript_id "MSTRG.1.1";
GTF
cat > "$work/augmented.gtf" <<'GTF'
1	ensembl	transcript	1	30	.	+	.	gene_id "G1"; transcript_id "T1";
1	ensembl	exon	1	10	.	+	.	gene_id "G1"; transcript_id "T1";
1	ensembl	CDS	5	10	.	+	0	gene_id "G1"; transcript_id "T1";
1	ensembl	five_prime_utr	1	4	.	+	.	gene_id "G1"; transcript_id "T1";
1	ensembl	exon	21	30	.	+	.	gene_id "G1"; transcript_id "T1";
1	ensembl	transcript	31	40	.	-	.	gene_id "G2"; transcript_id "T2";
1	ensembl	exon	31	40	.	-	.	gene_id "G2"; transcript_id "T2";
GTF
cat "$work/novel.gtf" >> "$work/augmented.gtf"

echo "== transcript_sequences.sh: extraction"
bash "$SCRIPT" "$work/genome.fa" "$work/novel.gtf" "$work/augmented.gtf" "$work/novel.fa" "$work/augmented.fa" > "$work/log" 2>&1
check "exit status 0" "$?" "0"
check "one sequence per transcript" "$(grep -c '^>' "$work/augmented.fa")" "3"
check "full-length + strand transcript, UTR included" "$(seq_of "$work/augmented.fa" T1)" "AAAAAAAAAAGGGGGGGGGG"
check "- strand transcript is reverse-complemented" "$(seq_of "$work/augmented.fa" T2)" "AAAAAAAAAA"
check "novel transcript in the augmented FASTA" "$(seq_of "$work/augmented.fa" MSTRG.1.1)" "ACACACACACCGCGCGCGCG"
check "novel-only FASTA has only the novel transcript" "$(grep '^>' "$work/novel.fa" | cut -d' ' -f1)" ">MSTRG.1.1"
check "count line in the log" "$(grep -c 'transcripts with exons: 3; sequences written: 3; distinct IDs: 3' "$work/log")" "1"

echo "== transcript_sequences.sh: the count check"
# a transcript on a contig the genome lacks gets no sequence: must fail
cp "$work/augmented.gtf" "$work/missing.gtf"
printf '2\tensembl\texon\t1\t10\t.\t+\t.\tgene_id "G3"; transcript_id "T3";\n' >> "$work/missing.gtf"
set +e
bash "$SCRIPT" "$work/genome.fa" "$work/novel.gtf" "$work/missing.gtf" "$work/n2.fa" "$work/a2.fa" > "$work/log2" 2>&1
rc=$?
set -e
check "fails when a transcript has no sequence" "$([ $rc -ne 0 ] && echo failed || echo passed)" "failed"
check "says why" "$(grep -c 'exactly one sequence per GTF transcript' "$work/log2")" "1"

set +e; bash "$SCRIPT" "$work/genome.fa" > /dev/null 2>&1; rc=$?; set -e
check "wrong number of arguments is a usage error" "$rc" "2"

[ "$fail" -eq 0 ] && echo "transcript_sequences: all checks passed"
exit $fail
