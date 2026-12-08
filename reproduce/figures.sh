#!/usr/bin/env bash
### All figures and generated tables of the paper. Writes <out_dir>/<id>.pdf
### and <out_dir>/<id>.tex.
### Usage (from the package root): bash reproduce/figures.sh [root] [out_dir]
###   root = runs     outputs of e1.sh, e2.sh, e3.sh and appendix.sh (default)
###   root = results  the figure inputs shipped with this repository
set -euo pipefail
cd "$(dirname "$0")/.."
r="${1:-runs}"
out="${2:-figures}"
Rscript inst/code/paper-figures.R e1 "$r/e1/figures" "$r/e1/tables" "$out"
Rscript inst/code/paper-figures.R e2 "$out" "$r/e2-weak/analysis-selected" \
  "$r/e2-var1/fallback" "$r/e2-var2/fallback" "$r/e2-var3/fallback" "$r/e2-var4/fallback"
# Air quality: mu-GLIP with the sparsest optimum (inputs from e3.sh, step 5).
Rscript inst/code/paper-figures.R e3 "$r/e3-knowledge/paper-inputs/fig" "$r/e3/tables" \
  "$r/e3-knowledge/paper-inputs/subsets" "$r/e3-knowledge/paper-inputs/drift" "$out"
Rscript inst/code/paper-figures.R pq "$r/appendix/pvalue-quality/summary.csv" "$out"
Rscript inst/code/paper-figures.R size "$r/appendix/encoding-size/sizes.csv" "$out"
# Tables of the additional analyses (reproduce/extensions.sh), if present.
if [ -f "$r/appendix/granger-district/summary.csv" ]; then
  Rscript inst/code/appendix/granger-table.R "$r/appendix/granger-bid0p1/summary.csv" \
    "$r/appendix/granger-bid0p3/summary.csv" "$r/appendix/granger-log/summary.csv" \
    "$r/appendix/granger-bid0p1/population.csv" "$r/appendix/granger-bid0p3/population.csv" \
    "$r/appendix/granger-district/summary.csv" "$out/e2-granger.tex"
fi
if [ -f "$r/appendix/gcm-nonlinear/results.csv" ]; then
  Rscript inst/code/appendix/gcm-table.R "$r/appendix/gcm-nonlinear/results.csv" "$out/e2-gcm"
fi
