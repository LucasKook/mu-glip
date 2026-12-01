#!/usr/bin/env bash
### Robustness to test errors (Section 4.1, Appendix A): 6,300 fits
### (d = 3, 4, 5; 50 graphs; no/with bidirected edges; three error types; seven
### rates). Then the figure and table inputs for paper-figures.R.
### Usage (from the package root): bash reproduce/e1.sh   (RUN_ROOT default runs/e1)
set -uo pipefail
cd "$(dirname "$0")/.."
root="${RUN_ROOT:-runs/e1}"
RUN_ROOT="$root" bash inst/code/run-experiment.sh oracle all
Rscript inst/code/dmg-figures.R e1 "$root/analysis-selected" "$root/figures"
Rscript inst/code/dmg-recovery-table-export.R "$root/analysis-selected" "$root/tables" final
