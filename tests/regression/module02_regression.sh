#!/usr/bin/env bash
# Regression check for module 02 on a real dataset.
#
# Reruns module 02 from the per-tool event tables onwards (gene_consensus,
# granges_consensus, gtf_consensus, collapse_transcripts, get_novel_sequence)
# on the inputs of an earlier, complete run, then compares summary metrics
# with a recorded expectation. The per-tool tables (masterlists/*_lsvs_final.tsv),
# the StringTie assemblies and the reference come from the earlier run; the
# consensus tables are rebuilt, so changes to the consensus rules are caught. It does not write into the source results: it builds its own
# work folder with links to the inputs it needs.
#
# Usage:
#   tests/regression/module02_regression.sh \
#       --source-results DIR   results folder of a complete run (holds
#                              r0_get_ref, r1_ds_detection, samples.tsv and
#                              r2_augment_transcriptome__<mode>/)
#       --config FILE          config used for that run
#       --workdir DIR          new or empty folder for this check
#       --expected FILE        expected metrics (metric<TAB>value)
#       [--record]             write the metrics to --expected instead of comparing
#       [--extra-ir-modes "strict annotation_aware"]
#                              also run gtf_consensus in these
#                              experiment.ir_filter_mode values and record the
#                              number and identity of the kept transcripts
#   Extra arguments for snakemake (e.g. --conda-prefix DIR) can be given in
#   the SNAKEMAKE_EXTRA environment variable. Needs snakemake and conda.
#
# Takes about 30 minutes on a mouse dataset with four extra IR modes;
# biomaRt (collapse_transcripts) needs network access.
# See tests/README.md.
set -euo pipefail
unset CDPATH
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
MODULE=$REPO/workflow/modules/02_augment_transcriptome
record=0; extra_modes=""
while [ $# -gt 0 ]; do
	case $1 in
		--source-results) src=$(cd "$2" && pwd); shift 2;;
		--config) config=$(realpath "$2"); shift 2;;
		--workdir) work=$2; shift 2;;
		--expected) expected=$(realpath -m "$2"); shift 2;;
		--record) record=1; shift;;
		--extra-ir-modes) extra_modes=$2; shift 2;;
		*) echo "unknown argument $1" >&2; exit 2;;
	esac
done
: "${src:?--source-results is required}" "${config:?--config is required}" "${work:?--workdir is required}" "${expected:?--expected is required}"
mkdir -p "$work"; work=$(cd "$work" && pwd)

overlap=$(python3 -c "import yaml,sys; print('event' if yaml.safe_load(open(sys.argv[1]))['experiment'].get('event_overlap', True) else 'gene')" "$config")
r2_name=r2_augment_transcriptome__${overlap}_mode

# setup_results DIR: a results folder whose inputs link to the source run
setup_results() {
	local res=$1/results r2=$1/results/$r2_name
	mkdir -p "$r2/masterlists" "$r2/augmented_transcriptome" "$r2/transcript_mapping"
	for f in r0_get_ref r1_ds_detection samples.tsv; do ln -sfn "$src/$f" "$res/$f"; done
	ln -sfn "$src/$r2_name/stringtie_assemblies" "$r2/stringtie_assemblies"
	# per-tool event tables only; the consensus_* tables are rebuilt
	for f in "$src/$r2_name"/masterlists/*_lsvs_final.tsv; do
		ln -sfn "$f" "$r2/masterlists/$(basename "$f")"
	done
}

# run_module02 RUNDIR CONFIG TARGET RULE...
run_module02() {
	local rundir=$1 cfg=$2 target=$3; shift 3
	(cd "$MODULE" && snakemake "$target" -s workflow/Snakefile --use-conda --cores 4 \
		--allowed-rules "$@" --configfile "$cfg" \
		--config results_dir="$rundir" pipeline_dir="$REPO" ${SNAKEMAKE_EXTRA:-}) > "$rundir/snakemake.log" 2>&1 \
		|| { echo "snakemake failed; see $rundir/snakemake.log" >&2; exit 1; }
}

main=$work/configured_mode
setup_results "$main"
r2=$main/results/$r2_name
steps="gene_consensus granges_consensus gtf_consensus collapse_transcripts get_novel_sequence"
echo "== running $steps ($overlap mode)"
run_module02 "$main" "$config" "$r2/transcript_mapping/augmented_transcripts.fa" $steps
run_module02 "$main" "$config" "$r2/transcript_mapping/t2g_augment_collapsed.csv" $steps

metrics=$work/metrics.tsv
python3 "$HERE/module02_metrics.py" "$r2" > "$metrics"

for mode in $extra_modes; do
	echo "== running gtf_consensus with ir_filter_mode=$mode"
	d=$work/ir_mode_$mode; setup_results "$d"
	python3 - "$config" "$d/config.yaml" "$mode" <<'PY'
import sys, yaml
c = yaml.safe_load(open(sys.argv[1])); c["experiment"]["ir_filter_mode"] = sys.argv[3]
yaml.safe_dump(c, open(sys.argv[2], "w"))
PY
	run_module02 "$d" "$d/config.yaml" "$d/results/$r2_name/augmented_transcriptome/consensus_novel_transcripts.gtf" \
		gene_consensus granges_consensus gtf_consensus
	python3 "$HERE/module02_metrics.py" --novel-only --prefix "ir_mode_${mode}_" "$d/results/$r2_name" >> "$metrics"
done

if [ "$record" -eq 1 ]; then
	cp "$metrics" "$expected"; echo "recorded $(wc -l < "$expected") metrics in $expected"; exit 0
fi
if diff <(sort "$expected") <(sort "$metrics") > "$work/metrics.diff"; then
	echo "REGRESSION CHECK PASSED ($(wc -l < "$metrics") metrics match)"
else
	echo "REGRESSION CHECK FAILED: metrics differ (< expected, > this run):"; cat "$work/metrics.diff"; exit 1
fi
