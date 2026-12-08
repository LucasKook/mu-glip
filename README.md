# μ-GLIP: exact learning of time series graphs via integer programming

Reproducibility materials for

> Lucas Kook and Søren Wengel Mogensen. Exact Learning of Time Series Graphs via
> Integer Programming. arXiv preprint (link to follow).

This repository contains the code for every experiment in the paper, as the R
package `muglip` (μ-GLIP: the integer-programming encoding of
μ-separation, the tests of conditional Granger noncausality and the LPCMCI
interface) together with the experiment scripts. All commands below are run
from the repository root (the package root). The figure inputs of the paper
are included in `results/`, so all figures can be redrawn without rerunning
the experiments (see below).

## Contents

| Path | Content |
|---|---|
| `R/`, `man/`, `NAMESPACE`, `DESCRIPTION`, `tests/` | The R package (μ-GLIP with the min-length encoding is `dmg_optim()` in `R/dmg_optim.R`, with the cut encoding `dmg_cut_optim()` in `R/dmg_cut_optim.R`; μ-FCI is `dmg_oracle_learn()`; LPCMCI is called through `R/lpcmci-for-dmg-learning.R`) |
| `inst/python/glipcut/` | Python module of the cut encoding (state graphs, closure and cut inequalities, subset consistency cuts, branch and cut with gurobipy), called by `dmg_cut_optim()` |
| `inst/code/run-experiment.sh` | Launcher for the three experiments (stages: design, data, lpcmci, cache, fit, select, analyse) |
| `inst/code/*.R` | Experiment, analysis and figure scripts used by the launcher and by `reproduce/` |
| `inst/code/appendix/` | Supporting analyses of the appendix (sortability, test errors, calibration, drift checks) |
| `reproduce/` | One script per step: `setup.sh`, `smoke.sh`, `e1.sh`, `e2.sh`, `e3.sh`, `appendix.sh`, `extensions.sh`, `cut.sh`, `figures.sh` |
| `results/` | Figure inputs of the paper (same layout as the run directories `runs/`, trimmed to what the figure scripts read) |

## Requirements

* R (>= 4.2; the experiments used R 4.6.1) with the CRAN packages installed
  by `inst/code/install-packages.R`, and the package
  [`comets`](https://github.com/LucasKook/comets) at commit `5eb19ab`
  (installed by the same script).
* Gurobi (the experiments used 14.0 for the min-length encoding and 13.0.3 for the cut encoding) with its R package `gurobi` and a licence (free for academic
  use). Gurobi is not on CRAN: install it from the Gurobi distribution
  (`install.packages("<gurobi_home>/R/gurobi_<version>.tar.gz", repos = NULL)`)
  and set `GRB_LICENSE_FILE`. The constraint matrices of the integer programs
  are cached in the run directories.
* Python 3 with tigramite 5.2.10.1 for the LPCMCI competitor (created by
  `inst/code/setup-python.sh`); point `LPCMCI_PYTHON` to its interpreter.
* For the cut encoding (Appendix "The Cut Encoding"), Python 3 with gurobipy
  13.0.3, numpy and networkx at the versions in `inst/python/requirements.txt`
  (created by `inst/code/setup-python-glipcut.sh`); point `GLIPCUT_PYTHON` to
  its interpreter.
* For the air-quality experiment, internet access once: the UCI Beijing
  Multi-Site Air Quality data (CC BY 4.0) are downloaded and checked against a
  fixed MD5 sum.

Setup:

```sh
bash reproduce/setup.sh            # R packages, .venv-lpcmci and .venv-glipcut
export LPCMCI_PYTHON=$PWD/.venv-lpcmci/bin/python
export GLIPCUT_PYTHON=$PWD/.venv-glipcut/bin/python
```

## Smoke test (local, about 10-20 minutes)

```sh
bash reproduce/smoke.sh            # outputs in runs/smoke, logs in runs/smoke-*.log
```

It runs every experiment pipeline end to end on a few cases: one oracle
corruption setting (2 fits), one simulated series with LPCMCI and one
weak-learning fit, the first one-year window of the air-quality data
(2 profiles, LPCMCI) and one full-series fit, plus the closed-form size of the
encoding. Each launcher builds the complete design but runs only the selected
cases (environment variable `CASES`), so it reports the remaining cases as
"not run" and exits with status 1; `smoke.sh` checks instead that the selected
fits exist and that no task failed, and prints "Smoke test passed".
`THREADS` (default 2) sets the Gurobi threads per fit.

## Full reproduction

Every stage is resumable: finished tasks are recognised from their checkpoints
and not recomputed, and outputs record checksums of code and inputs. Failed
tasks are listed in `<run>/logs/<stage>/failed.txt` and stay missing in the
analysis (never filled). The settings of the paper are the defaults:
mu-GLIP is warm-started from the μ-FCI graph, solved once per fit with a
300-second limit, 4 Gurobi threads per fit (`THREADS`) and seed 1; LPCMCI has
the same 300-second limit; F-tests use lags 1-10 (simulations) or 1-7 days
(air quality) at α = 0.01. In the air-quality experiment μ-GLIP breaks ties
between optimal equivalence classes with a small edge penalty (fewest edges;
App. C.4). Because fits stop at a time limit, results of fits
that are not certified optimal depend on the hardware and the number of
parallel fits; the paper's runs used one 32-vCPU machine (96 GB RAM, eight
parallel fits). Only one machine should use a Gurobi WLS licence at a time.

| Step | Command | Size | Time on 32 vCPUs |
|---|---|---|---|
| Robustness to test errors (Sec. 4.1, App. A) | `bash reproduce/e1.sh` | 6,300 fits | several hours |
| Finite-sample recovery (Sec. 4.2, App. B) | `bash reproduce/e2.sh` | 3,600 fits + 3,600 LPCMCI runs; weak learning 1,800 fits | about 5 h + 11 h |
| Air-quality data (Sec. 4.3, App. C) | `bash reproduce/e3.sh` | 186 + 3,100 window fits, 50 full-series fits; refits with tie breaking and knowledge (3 x 3,100 + 100) | a few hours |
| Supporting analyses (App. B.1-B.4, C.7, D) | `bash reproduce/appendix.sh` | data and tests only | under an hour |
| Robustness bound, Granger baseline, nonlinear data with the GCM test (appendices "Robustness and consistency", "A full-conditioning Granger baseline", "Nonlinear dynamics and a nonparametric test"; after `e1.sh` and `e2.sh`) | `bash reproduce/extensions.sh` | 900 fits of a VAR(1) panel with bidirected-edge probability 0.3; 1,350 log-weight fits; 1,000 series with one large district (4,000 fits); 400 series with GCM tests | a few hours |
| Cut encoding (appendix "The Cut Encoding"; after `e1.sh`) | `bash reproduce/cut.sh` | 6,300 fits, 60 s and one thread each | about an hour |
| Figures and generated tables | `bash reproduce/figures.sh` | | minutes |

`reproduce/figures.sh` writes every figure of the paper to `figures/<id>.pdf`
(main-text figures end in `-main`) and the generated tables to
`figures/<id>.tex`. Without rerunning the experiments, the same figures are
drawn from the shipped inputs with

```sh
bash reproduce/figures.sh results figures
Rscript inst/code/appendix/cut-compare.R results/cut/e1-paired.csv results/cut
```

(the second command recomputes the numbers of the cut-encoding appendix). The numbers quoted in the text come from the analysis
outputs of the runs:

| Paper | Source |
|---|---|
| Sec. 4.1, App. A | `runs/e1/analysis-selected` (paired summaries, coverage, solver status), `runs/e1/tables` |
| Sec. 4.2, App. B.5 | `runs/e2-var*/analysis-selected`, `analysis-lpcmci` (LPCMCI completion, run times), `runs/e2-var*/fallback/scores.csv` |
| App. B, weak learning | `runs/e2-weak/analysis-selected` |
| App. A (corrupted sets of tests that equal another graph's model), appendix "Robustness and consistency" (size of D) | `runs/appendix/robustness-bound` |
| App. B, Granger baseline | `runs/appendix/granger-bid0p1`, `runs/appendix/granger-bid0p3` (incl. `population.csv`, oracle decisions), `runs/appendix/granger-log` (μ-GLIP with log weights), `runs/appendix/granger-district` (graphs with one large district; `per-case.csv` incl. the Granger graph from oracle decisions) |
| App. B, nonlinear data and the GCM test | `runs/appendix/gcm-nonlinear` |
| App. B.1, B.2, B.3, B.4 | `runs/appendix/{sortability,test-quality,pvalue-quality,population-var*}` |
| Sec. 4.3, App. C.1-C.3, C.5 | LPCMCI and log weights: `runs/e3/analysis-selected`, `runs/e3/analysis-lpcmci`, `runs/e3/tables`; μ-GLIP and μ-FCI (tie breaking): `runs/e3-knowledge/paper-inputs/single-subset.csv`, `runs/e3-knowledge/paper-inputs/subsets` |
| App. C.4 (tie breaking) | `runs/e3-knowledge/summary/{per-window,per-subset}.csv` (methods GLIP, GLIPTB) |
| App. C.6 (variable subsets) | `runs/e3-knowledge/paper-inputs/subsets` |
| App. C.7 (drift) | `runs/e3-knowledge/paper-inputs/drift`, `runs/appendix/winter-check` |
| App. C.8 (background knowledge) | `runs/e3-knowledge/summary/{per-window,per-subset,paired,drift-per-window,drift-paired}.csv` (method GLIPBK) |
| Appendix "The Cut Encoding" | `runs/cut/compare/{e1-paired,summary}.csv` (shipped in `results/cut`) |
| Sec. 4.4, App. D (size of the encoding) | `runs/appendix/encoding-size/sizes.csv` (`verify.csv` checks the closed form against built models) |

## Launcher settings

`inst/code/run-experiment.sh <oracle|simulation|beijing> <stage|all>` reads its
settings from environment variables (documented in its header), e.g.
`RUN_ROOT` (output directory), `THREADS`, `CORES`, `WORKERS` (parallel fits),
`GRAPHS` (graphs per setting, default 50), `LPCMCI_SECONDS`, `LPCMCI_WORKERS`,
and for the simulations `DGP` (var1-var4), `RADIUS`, `BID`, `SCOPE=weak`,
`WEAK_SECONDS`; for the air-quality data `VARS` and `PROFILES`. The scripts in
`reproduce/` set these to the values of the paper.

## License

GPL-3 (see `DESCRIPTION`). The air-quality data are downloaded from the UCI
Machine Learning Repository (CC BY 4.0) and not redistributed here.
