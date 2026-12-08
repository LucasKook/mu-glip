#!/usr/bin/env bash
### Additional analyses of the appendix: robustness bound and exact
### alternatives (after e1.sh), full-conditioning Granger baseline (after
### e2.sh; also runs the VAR(1) panel with bidirected-edge probability 0.3,
### without LPCMCI, mu-GLIP with log weights on both panels, and graphs with
### one large district), and the nonlinear experiment with the GCM test.
### Usage (from the package root): bash reproduce/extensions.sh
###   (WORKERS default 8 for the parallel R steps)
set -uo pipefail
cd "$(dirname "$0")/.."
a=runs/appendix
w="${WORKERS:-8}"

# Robustness bound (App. "Robustness and consistency") and exact alternatives
# (App. A, Corruption); reads runs/e1.
Rscript inst/code/appendix/robustness-bound.R runs/e1 "$a/robustness-bound" "$w"

# Granger baseline (App. "A full-conditioning Granger baseline").
# VAR(1) panel of e2.sh (bidirected-edge probability 0.1).
Rscript inst/code/dmg-granger-baseline.R runs/e2-var1/data runs/e2-var1 "$a/granger-bid0p1" "$w"
Rscript inst/code/appendix/granger-population.R runs/e2-var1/data "$a/granger-bid0p1" 0.1
# VAR(1) panel with bidirected-edge probability 0.3: mu-GLIP and mu-FCI only.
root=runs/e2-var1-bid0p3
for s in design data cache fit select analyse; do
  DGP=var1 RADIUS=0.95 RUN_ROOT="$root" bash inst/code/run-experiment.sh simulation "$s"
done
Rscript inst/code/dmg-granger-baseline.R "$root/data" "$root" "$a/granger-bid0p3" "$w" 0.3
Rscript inst/code/appendix/granger-population.R "$root/data" "$a/granger-bid0p3" 0.3
# mu-GLIP with log weights on both panels (column "log"; 1,350 fits, 300 s each,
# most well under a second).
g="$a/granger-log"
for k in 3:1 4:2 5:3; do
  Rscript inst/code/dmg-server-cache.R "$g/constraint-cache" "$k"
done
{ for i in $(ls runs/e2-var1/data | grep -E '_bid0(p1)?_'); do echo "runs/e2-var1/data $i"; done
  for i in $(ls "$root/data"); do echo "$root/data $i"; done
} | xargs -n 2 -P 4 Rscript inst/code/appendix/granger-log.R fit "$g"
Rscript inst/code/appendix/granger-log.R summary "$g"
# Graphs with one large district (rows "district"): 1,000 series, four
# learners each (mu-GLIP 300 s, most fits a few seconds).
gd="$a/granger-district"
Rscript inst/code/appendix/granger-district.R design "$gd"
ids=$(Rscript -e 'cat(read.csv(commandArgs(TRUE)[1])$data_id, sep = "\n")' "$gd/design.csv")
echo "$ids" | xargs -n 1 -P "$w" Rscript inst/code/appendix/granger-district.R prepare "$gd"
for k in 3:1 4:2 5:3; do
  Rscript inst/code/dmg-server-cache.R "$gd/constraint-cache" "$k"
done
echo "$ids" | THREADS=4 xargs -n 1 -P "$(( w > 1 ? w / 2 : 1 ))" Rscript inst/code/appendix/granger-district.R fit "$gd"
Rscript inst/code/appendix/granger-district.R summary "$gd"

# Nonlinear VAR(1) with the GCM test (App. "Nonlinear dynamics and a
# nonparametric test"): 400 series, mu-GLIP 60 s per fit, about an hour.
Rscript inst/code/dmg-gcm-nonlinear.R "$a/gcm-nonlinear" 50 "$w" 3,4 1000,4000 5 100 60
