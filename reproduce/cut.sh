#!/usr/bin/env bash
### Cut encoding on the robustness experiment (Appendix "The Cut Encoding"):
### reruns the 6,300 fits of e1.sh with dmg_cut_optim() (60 s, one thread) and
### compares them with the min-length encoding. Run e1.sh first.
### Needs the Python environment of inst/code/setup-python-glipcut.sh
### (gurobipy) in GLIPCUT_PYTHON. Usage (from the package root):
###   bash reproduce/cut.sh   (RUN_ROOT default runs/cut, E1_ROOT default runs/e1,
###                            WORKERS default 8)
set -euo pipefail
cd "$(dirname "$0")/.."
root="${RUN_ROOT:-runs/cut}"; e1="${E1_ROOT:-runs/e1}"; workers="${WORKERS:-8}"
mkdir -p "$root"
Rscript -e '
args <- commandArgs(trailingOnly = TRUE)
e1 <- read.csv(file.path(args[1], "design/fits.csv"), stringsAsFactors = FALSE)
e1 <- e1[e1$profile == "primary", ]
t1 <- data.frame(experiment = "E1", case_id = e1$case_id, d = e1$d,
  max_size = e1$max_size, path = "", subset = "", vars = "",
  graph_seed = e1$graph_seed, error_seed = e1$error_seed, M1prob = e1$M1prob,
  M2prob = e1$M2prob, regime = e1$regime, rate = e1$rate)
t1$row <- seq_len(nrow(t1))
write.csv(t1, file.path(args[2], "tasks.csv"), row.names = FALSE)' "$e1" "$root"
seq 1 "$workers" | xargs -P "$workers" -I{} \
  Rscript inst/code/dmg-cut-rerun.R run "$root" {} "$workers" 60 1 > "$root/run.log" 2>&1
Rscript inst/code/dmg-cut-rerun.R collect "$root"
Rscript inst/code/appendix/cut-compare.R "$root/E1.csv" "$e1/analysis-selected/methods.csv" "$root/compare"
