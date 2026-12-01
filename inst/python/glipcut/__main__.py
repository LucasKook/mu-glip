"""CLI: python -m glipcut <case.json> <result.json>

The case JSON holds d, max_size, queries [{i, j, C, p, w}] (0-based; C
contains j), optional start {M1, M2}, knowledge and options (see solver.py).
Errors are written to the result JSON as {"status": "ERROR", "message": ...}
and the exit code is 1.
"""

import json
import sys
import traceback

from .solver import solve


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    try:
        with open(argv[0]) as f:
            case = json.load(f)
        res = solve(case)
        code = 0
    except Exception as e:  # recorded for the R wrapper
        res = {"status": "ERROR", "message": f"{type(e).__name__}: {e}",
               "traceback": traceback.format_exc()}
        code = 1
    with open(argv[1], "w") as f:
        json.dump(res, f)
    return code


if __name__ == "__main__":
    sys.exit(main())
