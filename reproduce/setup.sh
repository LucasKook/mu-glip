#!/usr/bin/env bash
### Install the R packages (CRAN plus 'comets' from GitHub at the commit used),
### the Python environment for the LPCMCI competitor and, for the cut encoding,
### the Python environment with gurobipy.
### Usage (from the package root): bash reproduce/setup.sh
### Gurobi (14.0) and its R package are not on CRAN; install them from the
### Gurobi distribution and set up a licence first (see README.md).
set -euo pipefail
cd "$(dirname "$0")/.."
Rscript inst/code/install-packages.R
bash inst/code/setup-python.sh .venv-lpcmci
bash inst/code/setup-python-glipcut.sh .venv-glipcut
echo "Done. Before running the experiments:"
echo "  export LPCMCI_PYTHON=$PWD/.venv-lpcmci/bin/python"
echo "  export GLIPCUT_PYTHON=$PWD/.venv-glipcut/bin/python"
