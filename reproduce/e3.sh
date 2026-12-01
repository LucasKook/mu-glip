#!/usr/bin/env bash
### Stability on air-quality data (Section 4.3, Appendix C).
###  1. Download and audit the UCI data (once; also used by the full-series fits).
###  2. Single subset PM2.5, NO2, TEMP, WSPM: 37 one-year and 25 two-year
###     windows, three profiles (186 mu-GLIP fits, LPCMCI on one-year windows).
###  3. 50 four-process subsets (primary profile, 3,100 fits; 1 thread per fit,
###     as in the paper: which of several optimal graphs Gurobi returns can depend
###     on the thread count). SUBSET_JOBS subsets run in parallel (default 4).
###  4. Full-series fits of every subset and their comparison with the windows.
###  5. Tie breaking and background knowledge (App. C.4, C.8): on the same
###     evidence, mu-GLIP is refitted without and with the tie-breaking edge
###     penalty and with the illustrative knowledge "no pollutant causes a
###     weather process", in all windows and on the full series; the paper's
###     E3 figures use the tie-broken mu-GLIP (inputs in runs/e3-knowledge/
###     paper-inputs). 1 thread per fit, SUBSET_JOBS subsets in parallel.
### Usage (from the package root): bash reproduce/e3.sh   (outputs under runs/)
set -uo pipefail
cd "$(dirname "$0")/.."
Rscript inst/code/beijing-data-audit.R inst/data/beijing-air runs/e3-audit || exit 1

RUN_ROOT=runs/e3 bash inst/code/run-experiment.sh beijing all
Rscript inst/code/dmg-figures.R e3 runs/e3/analysis-selected runs/e3/analysis-lpcmci runs/e3/figures
Rscript inst/code/beijing-report-tables.R runs/e3/analysis-selected runs/e3/analysis-lpcmci runs/e3/tables

root=runs/e3-subsets
Rscript inst/code/beijing-subsets.R "$root" 50 || exit 1
run_subset() {
  local sid="$1" vars
  vars=$(awk -F'"' -v s="$sid" '$2 == s {print $4}' "$root/subsets.csv")
  VARS="$vars" PROFILES=primary THREADS=1 CORES=4 LPCMCI_WORKERS=4 RUN_ROOT="$root/$sid" \
    bash inst/code/run-experiment.sh beijing all > "$root/$sid.log" 2>&1
  echo "subset $sid ($vars) status $?"
}
export -f run_subset
export root
tail -n +2 "$root/subsets.csv" | cut -d'"' -f2 | xargs -P "${SUBSET_JOBS:-4}" -I{} bash -c 'run_subset {}'
Rscript inst/code/beijing-subset-summary.R "$root/subsets.csv" "$root" "$root/summary"

for sid in $(tail -n +2 "$root/subsets.csv" | cut -d'"' -f2); do
  Rscript inst/code/beijing-fullseries.R fit "$root/subsets.csv" runs/e3-fullseries "$sid" 3600 1 runs/e3-audit
done
Rscript inst/code/beijing-fullseries.R compare "$root/subsets.csv" "$root" runs/e3-fullseries runs/e3-fullseries/compare

# ---- Tie breaking and background knowledge ----------------------------------------
K=runs/e3-knowledge
Rscript inst/code/beijing-daily-windows.R runs/e3-audit "$K/windows" || exit 1
knowledge_subset() {
  local sid="$1" vars
  vars=$(awk -F'"' -v s="$sid" '$2 == s {print $4}' "$root/subsets.csv")
  mkdir -p "$K/$sid"
  { Rscript inst/code/beijing-daily-prepare.R runs/e3-audit "$K/windows" "$K/$sid/inputs" "$vars" &&
    Rscript inst/code/beijing-daily-evidence.R "$K/$sid/inputs" "$K/$sid/evidence" &&
    Rscript inst/code/beijing-knowledge.R fit "$root/subsets.csv" "$K" "$sid" "$root"
  } > "$K/$sid/run.log" 2>&1
  echo "knowledge $sid status $?"
}
export -f knowledge_subset
export K
tail -n +2 "$root/subsets.csv" | cut -d'"' -f2 | xargs -P "${SUBSET_JOBS:-4}" -I{} bash -c 'knowledge_subset {}'
Rscript inst/code/beijing-knowledge.R summary "$root/subsets.csv" "$K" "$root"
Rscript inst/code/beijing-knowledge.R fullseries "$root/subsets.csv" "$K" runs/e3-fullseries

# Figure inputs with tie-broken mu-GLIP; the script reads the original outputs in
# the layout of the paper's runs, provided here by links to the outputs above.
orig=runs/e3-originals
mkdir -p "$orig/beijing-subsets" "$orig/figures-20261026" "$orig/beijing-subsets-fullseries"
ln -sfn ../../e3-subsets/summary "$orig/beijing-subsets/summary-20261027"
ln -sfn ../../e3-subsets/s01 "$orig/beijing-subsets/s01"
ln -sfn ../../e3/figures "$orig/figures-20261026/E3"
ln -sfn ../../e3-fullseries/compare "$orig/beijing-subsets-fullseries/compare"
Rscript inst/code/beijing-tiebreak-inputs.R "$K" "$K/paper-inputs" "$orig"
