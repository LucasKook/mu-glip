#!/usr/bin/env bash
### Small-scale smoke test of every experiment pipeline in the paper, runnable
### on a laptop in about 10-20 minutes (needs Gurobi with a licence and, for the
### LPCMCI competitor, LPCMCI_PYTHON pointing to a Python with tigramite; for
### the cut encoding, GLIPCUT_PYTHON pointing to a Python with gurobipy).
### Each experiment runs its complete design stage but only a few cases
### (CASES): the launcher then reports the other cases as "not run" and exits
### with status 1, which is expected. This script checks instead that the
### selected cases were fitted and that no task failed.
### Usage (from the package root): bash reproduce/smoke.sh [out_dir]
set -uo pipefail
cd "$(dirname "$0")/.."
out="${1:-runs/smoke}"
export THREADS="${THREADS:-2}" LPCMCI_SECONDS="${LPCMCI_SECONDS:-60}"
fail=0
mkdir -p "$out"

check() { # <root> <expected number of fits>
  local root="$1" want="$2" got failed
  got=$(find "$root" -name fit.rds | wc -l | tr -d ' ')
  failed=$(cat "$root"/logs/*/failed.txt 2>/dev/null | grep -c . || true)
  if [ "$got" -ge "$want" ] && [ "$failed" -eq 0 ]; then
    echo "   OK: $got fit(s), no failed tasks"
  else
    echo "   FAILED: $got of $want fit(s), $failed failed task(s); see $root/logs"; fail=1
  fi
}

echo "== Robustness to test errors (oracle corruption): d = 3, one graph, mixed errors at rates 0 and 0.3"
GRAPHS=1 RUN_ROOT="$out/e1" CASES='^d3_bid0\.3_s1_r1_mixed_p0(\.3)?(_primary)?$' \
  bash inst/code/run-experiment.sh oracle all > "$out-e1.log" 2>&1
check "$out/e1" 2

echo "== Finite-sample recovery: VAR(1), spectral radius 0.95, d = 3, n = 400, partially observed, with LPCMCI"
GRAPHS=1 DGP=var1 RADIUS=0.95 BID=0.1 RUN_ROOT="$out/e2" \
  CASES='^(full_)?d3_bid0p1_g01_n400_r0p95(_primary|_alpha0\.01)?$' \
  bash inst/code/run-experiment.sh simulation all > "$out-e2.log" 2>&1
check "$out/e2" 1

echo "== Finite-sample recovery, weak learning (|Z| <= 1): d = 3, n = 400"
GRAPHS=1 DGP=var1 RADIUS=0.95 BID=0.1 SCOPE=weak WEAK_SECONDS=60 RUN_ROOT="$out/e2-weak" \
  CASES='^(weak_)?d3_bid0_g01_n400_r0p95(_primary)?$' \
  bash inst/code/run-experiment.sh simulation all > "$out-e2-weak.log" 2>&1
check "$out/e2-weak" 1

echo "== Air-quality data: download and audit (once), then the first one-year window"
Rscript inst/code/beijing-data-audit.R inst/data/beijing-air "$out/e3-audit" > "$out-e3-audit.log" 2>&1 || fail=1
RUN_ROOT="$out/e3" CASES='^years1_20130301_20140228_(primary|weight|alpha0\.01)' \
  bash inst/code/run-experiment.sh beijing all > "$out-e3.log" 2>&1
check "$out/e3" 2

echo "== Air-quality data: full-series fit of the default subset"
Rscript inst/code/beijing-subsets.R "$out/e3-subsets" 50 > "$out-e3-subsets.log" 2>&1 || fail=1
if Rscript inst/code/beijing-fullseries.R fit "$out/e3-subsets/subsets.csv" "$out/e3-fullseries" s01 \
     "$LPCMCI_SECONDS" "$THREADS" "$out/e3-audit" > "$out-e3-fullseries.log" 2>&1 &&
   [ -f "$out/e3-fullseries/s01.rds" ]; then echo "   OK"; else echo "   FAILED: see $out-e3-fullseries.log"; fail=1; fi

echo "== Size of the encoding (closed form, appendix D)"
Rscript inst/code/dmg-encoding-size.R "$out/encoding-size" > "$out-size.log" 2>&1 && echo "   OK: encoding size" || { echo "   FAILED: encoding size"; fail=1; }

echo "== Cut encoding: same optima as the min-length encoding (package tests)"
if Rscript -e 'devtools::load_all(quiet = TRUE); r <- as.data.frame(testthat::test_file("tests/testthat/test-dmg-cut-optim.R", reporter = "silent")); if (any(r$failed > 0 | r$error | r$skipped)) quit(status = 1)' \
     > "$out-cut.log" 2>&1; then echo "   OK"; else echo "   FAILED: see $out-cut.log"; fail=1; fi

[ "$fail" -eq 0 ] && echo "== Smoke test passed" || echo "== Smoke test FAILED"
exit "$fail"
