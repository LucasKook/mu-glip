#!/usr/bin/env bash
### Create the Python environment for the LPCMCI competitor (tigramite).
### Usage: bash inst/code/setup-python.sh <venv_dir>
### Then point the LPCMCI runs to it: export LPCMCI_PYTHON=<venv_dir>/bin/python
### Versions are those used for the experiments (tigramite imports joblib
### without declaring it, so it is listed explicitly). On Ubuntu this needs the
### python3-venv package (installed by setup-ubuntu.sh).

set -euo pipefail

### CLI-ARGS
venv="${1:?Directory for the Python virtual environment}"

python3 -m venv "$venv"
"$venv/bin/pip" install --quiet --upgrade pip
"$venv/bin/pip" install --quiet \
  numpy==2.4.6 scipy==1.17.1 six==1.17.0 joblib==1.6.0 cloudpickle==3.1.2 \
  tigramite==5.2.10.1
"$venv/bin/python" -c "import tigramite.lpcmci; print('tigramite LPCMCI available')"
