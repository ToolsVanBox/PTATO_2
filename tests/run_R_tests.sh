#!/usr/bin/env bash
# Runs every R test (tests/R/test_*.R, tests/resolveome/test_*.R) on synthetic data; exit 1 if any fails.
# Needs Rscript with VariantAnnotation, MutationalPatterns, BSgenome.Hsapiens.UCSC.hg38 and randomForest, e.g. the
# pipeline's R image:  singularity exec <ptato_r image> tests/run_R_tests.sh
# Optional: test file names (or parts) to run only those:  tests/run_R_tests.sh cutoff filter
set -uo pipefail
cd "$(dirname "$0")/.."
tests=(tests/R/test_*.R tests/resolveome/test_*.R)
if [ $# -gt 0 ]; then
  selected=()
  for t in "${tests[@]}"; do for p in "$@"; do [[ $t == *"$p"* ]] && selected+=("$t") && break; done; done
  tests=("${selected[@]}")
fi
failed=0
for t in "${tests[@]}"; do
  start=$SECONDS
  if out=$(Rscript "$t" 2>&1); then
    echo "ok    $t ($((SECONDS - start)) s)"
  else
    echo "FAIL  $t"
    echo "$out" | grep -v '^$' | tail -15 | sed 's/^/      /'
    failed=$((failed + 1))
  fi
done
echo "${#tests[@]} tests, $failed failed"
[ "$failed" -eq 0 ]
