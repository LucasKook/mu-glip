#!/usr/bin/env bash
### Finite-sample recovery (Section 4.2, Appendix B): VAR(1)-VAR(4) at spectral
### radius 0.95, d = 3, 4, 5, n = 400, 1,600, 6,400, fully and partially
### observed (bidirected probability 0.1), 50 graphs each: 900 mu-GLIP fits and
### 900 LPCMCI runs per lag order; then the weak-learning panel (|Z| <= 1,
### d = 3..8, VAR(1)): 1,800 fits. LPCMCI timeouts are scored with the mu-FCI
### graph (dmg-lpcmci-fallback.R).
### Usage (from the package root): bash reproduce/e2.sh   (outputs under runs/)
set -uo pipefail
cd "$(dirname "$0")/.."
for p in 1 2 3 4; do
  root="runs/e2-var$p"
  DGP="var$p" RADIUS=0.95 BID=0.1 RUN_ROOT="$root" bash inst/code/run-experiment.sh simulation all
  DMG_FALLBACK_X=n Rscript inst/code/dmg-lpcmci-fallback.R "$root/fallback" \
    "$root/analysis-selected" "$root/analysis-lpcmci"
done
DGP=var1 RADIUS=0.95 BID=0.1 SCOPE=weak WEAK_SECONDS=300 RUN_ROOT=runs/e2-weak \
  bash inst/code/run-experiment.sh simulation all
