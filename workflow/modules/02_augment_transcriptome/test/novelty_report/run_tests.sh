#!/usr/bin/env bash
# Acceptance tests for the novelty report (task 01).
# Builds toy result trees for event_overlap True and False, runs only the two
# novelty rules with Snakemake, then checks the outputs and that no existing
# module-02 file changed.
#
# Usage: run_tests.sh [snakemake executable] [extra snakemake args...]
set -euo pipefail

SNAKEMAKE="${1:-snakemake}"; shift || true
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MODULE="$(cd "$HERE/../.." && pwd)"          # 02_augment_transcriptome
REPO="$(cd "$MODULE/../../.." && pwd)"
FIX="$HERE/fixtures"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/novelty_test.XXXXXX")"
echo "work dir: $WORK"

REF_NAME="Toy_species_T1_1"
status=0

for mode in event gene; do
  overlap=$([ "$mode" = event ] && echo True || echo False)
  RES="$WORK/$mode/results"
  RF="$RES/r0_get_ref/Toy_species"
  R2="$RES/r2_augment_transcriptome__${mode}_mode"
  mkdir -p "$RF" "$R2/stringtie_assemblies" "$R2/augmented_transcriptome" "$R2/masterlists"
  cp "$FIX/toy_reference.gtf" "$RF/${REF_NAME}.gtf"
  cp "$FIX/toy_guide.gtf"     "$RF/${REF_NAME}_filtered.gtf"
  cp "$FIX/toy_genome.fa"     "$RF/${REF_NAME}_dna.fa"
  cp "$FIX/toy_merged.gtf"    "$R2/stringtie_assemblies/stringtie_assembly.gtf"
  cp "$FIX/toy_final.gtf"     "$R2/augmented_transcriptome/consensus_novel_transcripts.gtf"
  if [ "$mode" = event ]; then
    cp "$FIX/toy_consensus_event.tsv" "$R2/masterlists/consensus_granges_LSV.tsv"
  else
    cp "$FIX/toy_consensus_gene.tsv"  "$R2/masterlists/consensus_genes_LSV.tsv"
  fi
  printf "sample_name\tgroup\tbam_file\ns1\tcontrol\t/nonexistent/s1.bam\ns2\ttreated\t/nonexistent/s2.bam\n" > "$WORK/$mode/design.tsv"
  cat > "$WORK/$mode/config.yaml" <<EOF
pipeline_dir: "$REPO"
results_dir: "$WORK/$mode"
samples: "$WORK/$mode/design.tsv"
ref: {species: "Toy_species", build: "T1", ensembl_release: 1, flavor: ""}
experiment: {name: toy, biotype: protein_coding, max_transcript_support_level: 3,
             strandedness: reverse, readlen: 150, groups: [control, treated], event_overlap: $overlap}
STAR: {activate: False}
EOF

  # checksums of everything that exists before the run (inputs = "existing outputs")
  before="$WORK/$mode/before.md5"; after="$WORK/$mode/after.md5"
  (cd "$RES" && find . -type f -exec md5sum {} + | LC_ALL=C sort) > "$before"

  NR="$R2/augmented_transcriptome/novelty_report"
  TARGETS="$NR/novelty_transcripts.tsv $NR/novelty_events.tsv $NR/identical_sequences.tsv $NR/novelty_summary.tsv $NR/run_info.txt"
  SMK=("$SNAKEMAKE" --configfile "$WORK/$mode/config.yaml" --allowed-rules novelty_compare novelty_report
       --cores 2 --use-conda "$@")

  echo "=== [$mode] dry run"
  (cd "$MODULE" && "${SMK[@]}" -n $TARGETS) | tee "$WORK/$mode/dryrun.txt"
  planned=$(awk '/^Job stats:/{f=1;next} f&&/^total/{f=0} f&&NF==2&&$1!="job"&&$1!~/^-/{print $1}' "$WORK/$mode/dryrun.txt" | sort -u | tr '\n' ' ')
  if [ "$planned" = "novelty_compare novelty_report " ]; then echo "PASS dry run plans only the novelty rules"
  else echo "FAIL dry run plans: $planned"; status=1; fi

  echo "=== [$mode] run"
  (cd "$MODULE" && "${SMK[@]}" $TARGETS) 2>&1 | tee "$WORK/$mode/run.txt"
  if grep -q "Novelty report (" "$WORK/$mode/run.txt" && grep -qE "^ +final +3 +1 \(33.3%\)" "$WORK/$mode/run.txt"; then
    echo "PASS summary printed to the terminal"
  else echo "FAIL summary not printed to the terminal"; status=1; fi

  (cd "$RES" && find . -type f -not -path "*/novelty_report/*" -exec md5sum {} + | LC_ALL=C sort) > "$after"
  # every file that existed before must be byte-identical afterwards; new files are listed
  changed=$(LC_ALL=C comm -23 "$before" "$after")
  if [ -z "$changed" ]; then echo "PASS no existing file changed"
  else echo "FAIL existing files changed or removed:"; echo "$changed"; status=1; fi
  echo "new files outside novelty_report (expected: samples.tsv, genome .fai if it was missing):"
  LC_ALL=C comm -13 "$before" "$after" | sed 's/^/    /'

  echo "=== [$mode] checks"
  python3 "$HERE/check_results.py" "$NR" "$mode" || status=1
done

echo; [ $status -eq 0 ] && echo "ALL TESTS PASSED" || echo "SOME TESTS FAILED (work dir kept: $WORK)"
exit $status
