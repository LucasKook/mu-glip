#!/usr/bin/env bash
### Supporting analyses of the appendix (no graph learning except where noted).
### Usage (from the package root): bash reproduce/appendix.sh   (outputs under runs/appendix)
###   B.1 sortability of the simulated processes (population quantities)
###   B.2 F-test errors on the first ten graphs of each setting
###   B.3 calibration of the F-tests and of LPCMCI's partial-correlation test
###   B.4 finite-history approximation (population partial R^2, VAR(1)-VAR(4))
###   D   size of the encoding (closed form; "verify" builds the models with
###       Gurobi for small d, without solving)
###   C.7 weather and edge checks for the drift appendix (needs reproduce/e3.sh)
set -uo pipefail
cd "$(dirname "$0")/.."
a=runs/appendix
Rscript inst/code/appendix/sortability.R "$a/sortability"
Rscript inst/code/appendix/test-quality.R "$a/test-quality"
Rscript inst/code/appendix/pvalue-quality.R "$a/pvalue-quality"
for p in 1 2 3 4; do
  Rscript inst/code/dmg-population-audit.R "$a/population-var$p" 50 3,4,5 1,10,20,40 simulation "$p" 0,0.1 0.95
done
Rscript inst/code/dmg-encoding-size.R "$a/encoding-size" verify
if [ -d runs/e3-fullseries/compare ]; then
  Rscript inst/code/appendix/winter-check.R runs/e3-audit runs/e3-subsets runs/e3-fullseries/compare "$a/winter-check"
fi
