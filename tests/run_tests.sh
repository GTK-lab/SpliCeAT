#!/usr/bin/env bash
# Run SpliCeAT's unit tests.
#
# Usage: tests/run_tests.sh [--envs-only]
#
# Each test group runs in a conda environment built from the pipeline's OWN
# environment file (workflow/envs/*.yaml) plus the test tools, so the tests
# see the same packages the pipeline does. Environments are created once
# under tests/.envs/ (git-ignored) and rebuilt when their pipeline file
# changes. Needs mamba, micromamba or conda on PATH.
#
# Groups:
#   for_R          tests/testthat/test-gene-assignment.R, test-reference-match.R, test-ir-filter.R,
#                  test-consensus-sign.R, test-ir-junction-match.R, test-intronic-terminus.R
#   sleuth         tests/testthat/test-sleuth-inputs.R
#   genomic_utils  tests/test_transcript_sequences.sh, tests/test_filter_annotation.py
#   base           the other tests/test_*.py (pytest; for the pipeline's Python scripts)
set -euo pipefail
unset CDPATH

TESTS_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(dirname "$TESTS_DIR")
ENVS_DIR=${SPLICEAT_TEST_ENVS:-$TESTS_DIR/.envs}

if command -v mamba >/dev/null; then CONDA=mamba
elif command -v micromamba >/dev/null; then CONDA=micromamba
elif command -v conda >/dev/null; then CONDA=conda
else echo "need mamba, micromamba or conda on PATH" >&2; exit 2; fi

# ensure_env NAME EXTRA_PACKAGE...: env from workflow/envs/NAME.yaml + extras.
# The extras are added to the dependency list and solved TOGETHER with the
# pipeline's own pins, so the test env has exactly the versions the pipeline
# file asks for (installing extras afterwards would let the solver change them).
ensure_env() {
	local name=$1; shift
	local spec=$REPO/workflow/envs/$name.yaml prefix=$ENVS_DIR/$name
	local stamp=$prefix/.spliceat_spec_sha
	local want; want=$( (cat "$spec"; echo "$@") | sha256sum | cut -c1-16)
	if [ -f "$stamp" ] && [ "$(cat "$stamp")" = "$want" ]; then return; fi
	echo "== building test env $name (from workflow/envs/$name.yaml + $*)"
	rm -rf "$prefix"; mkdir -p "$ENVS_DIR"
	local merged; merged=$(mktemp --suffix=.yaml)
	python3 - "$spec" "$merged" "$@" <<'PY'
import sys, yaml
spec = yaml.safe_load(open(sys.argv[1]))
spec["dependencies"] = list(spec.get("dependencies", [])) + sys.argv[3:]
spec.pop("name", None)
yaml.safe_dump(spec, open(sys.argv[2], "w"), sort_keys=False)
PY
	$CONDA env create -y -q -p "$prefix" -f "$merged" || $CONDA env create -q -p "$prefix" -f "$merged"
	rm -f "$merged"
	echo "$want" > "$stamp"
}

ensure_env for_R r-testthat
ensure_env sleuth r-testthat
ensure_env genomic_utils pytest
ensure_env base pytest
[ "${1:-}" = "--envs-only" ] && exit 0

status=0
run_r_tests() {  # run_r_tests ENV FILE...
	local env=$1; shift
	for f in "$@"; do
		[ -f "$f" ] || continue
		echo "== $(basename "$f")  [env: $env]"
		"$ENVS_DIR/$env/bin/Rscript" -e "res <- testthat::test_file('$f', reporter = 'summary', stop_on_failure = TRUE)" || status=1
	done
}
run_r_tests for_R "$TESTS_DIR"/testthat/test-gene-assignment.R "$TESTS_DIR"/testthat/test-reference-match.R "$TESTS_DIR"/testthat/test-ir-filter.R \
	"$TESTS_DIR"/testthat/test-consensus-sign.R "$TESTS_DIR"/testthat/test-ir-junction-match.R "$TESTS_DIR"/testthat/test-intronic-terminus.R
run_r_tests sleuth "$TESTS_DIR"/testthat/test-sleuth-inputs.R

echo "== test_transcript_sequences.sh  [env: genomic_utils]"
PATH=$ENVS_DIR/genomic_utils/bin:$PATH bash "$TESTS_DIR/test_transcript_sequences.sh" || status=1

# pytest files for the pipeline's Python scripts, run in the env those
# scripts use: genomic_utils for the gffutils scripts listed here, base
# (workflow/envs/base.yaml) for the rest. Skipped when there are none.
gu_tests=("$TESTS_DIR"/test_filter_annotation.py)
echo "== pytest: test_filter_annotation.py  [env: genomic_utils]"
"$ENVS_DIR/genomic_utils/bin/python" -m pytest -q -p no:cacheprovider "${gu_tests[@]}" || status=1
shopt -s nullglob
py_tests=()
for f in "$TESTS_DIR"/test_*.py; do
	[[ " ${gu_tests[*]} " == *" $f "* ]] || py_tests+=("$f")
done
shopt -u nullglob
if [ ${#py_tests[@]} -gt 0 ]; then
	echo "== pytest: $(for f in "${py_tests[@]}"; do basename "$f"; done | tr '\n' ' ') [env: base]"
	"$ENVS_DIR/base/bin/python" -m pytest -q -p no:cacheprovider "${py_tests[@]}" || status=1
fi

if [ "$status" -eq 0 ]; then echo "ALL TESTS PASSED"; else echo "SOME TESTS FAILED"; fi
exit $status
