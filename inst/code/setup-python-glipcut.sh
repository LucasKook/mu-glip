#!/usr/bin/env bash
### Create the Python environment for the glipcut solver (cut/reachability MIP
### for DMG learning, inst/python/glipcut).
### Usage: bash inst/code/setup-python-glipcut.sh <venv_dir> [test]
### With "test", pytest is installed too (inst/python/requirements-test.txt).
### Then point R to it: export GLIPCUT_PYTHON=<venv_dir>/bin/python
### gurobipy needs a Gurobi licence (GRB_LICENSE_FILE), as the R gurobi package.

set -euo pipefail

### CLI-ARGS
venv="${1:?Directory for the Python virtual environment}"
mode="${2:-}"
here="$(cd "$(dirname "${BASH_SOURCE[0]}")/../python" && pwd)"
req="$here/requirements.txt"
[ "$mode" = "test" ] && req="$here/requirements-test.txt"

python3 -m venv "$venv"
"$venv/bin/pip" install --quiet --upgrade pip
"$venv/bin/pip" install --quiet -r "$req"
PYTHONPATH="$here" "$venv/bin/python" -c "import glipcut; print('glipcut', glipcut.__version__, 'available')"
