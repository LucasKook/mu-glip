"""Tests of glipcut against R references (fixtures from make-fixtures.R).

Run from inst/python: python -m pytest glipcut/tests
Solver tests need a Gurobi licence (GRB_LICENSE_FILE) and are skipped
without one.
"""

import itertools
import json
import os
import subprocess
import sys

import pytest

from glipcut import (LOCAL_QUERIES, local_models, maximal_dmg, mu_connected,
                     solve)

FX = os.path.join(os.path.dirname(__file__), "fixtures")


def load(name):
    with open(os.path.join(FX, name)) as f:
        return json.load(f)


def as_list(C):
    return C if isinstance(C, list) else [C]


def gurobi_ok():
    try:
        import gurobipy as gp
        env = gp.Env(empty=True)
        env.setParam("OutputFlag", 0)
        env.start()
        env.dispose()
        return True
    except Exception:
        return False


needs_gurobi = pytest.mark.skipif(not gurobi_ok(), reason="no Gurobi licence")


def loss_of(M1, M2, case):
    return sum(q["w"] * (mu_connected(M1, M2, q["i"], q["j"], as_list(q["C"])) != (q["p"] == 1))
               for q in case["queries"])


### Oracle and local models -------------------------------------------------

def test_oracle_matches_r_brute_banks():
    bad = n = 0
    for g in load("oracle-banks.json"):
        for q in g["queries"]:
            con = mu_connected(g["M1"], g["M2"], q["i"], q["j"], as_list(q["C"]))
            n += 1
            bad += con == (q["sep"] == 1)
    assert n == 8800 and bad == 0


def test_local_models_and_marginalization():
    models = set(local_models())
    assert len(models) == 85 and len(LOCAL_QUERIES) == 12
    checked = 0
    for g in load("oracle-banks.json"):
        sep = {(q["i"], q["j"], tuple(sorted(as_list(q["C"])))): q["sep"] for q in g["queries"]}
        for S in itertools.combinations(range(g["d"]), 3):
            vec = tuple(1 - sep[(S[i], S[j], tuple(sorted(S[c] for c in C)))]
                        for i, j, C in LOCAL_QUERIES)
            assert vec in models
            checked += 1
    assert checked == 600


### Maximal element ---------------------------------------------------------

def test_maximal_matches_r_find_max_dmg():
    for g in load("maximal.json"):
        M1, M2 = maximal_dmg(g["M1"], g["M2"])
        assert M1 == g["max_M1"] and M2 == g["max_M2"]


def test_maximal_refuses_restricted_bank():
    g = load("maximal.json")[-1]
    with pytest.raises(ValueError):
        maximal_dmg(g["M1"], g["M2"], max_size=1)


### Solver ------------------------------------------------------------------

@needs_gurobi
def test_solver_reproduces_r_certified_optima():
    for case in load("cases.json"):
        res = solve(case, time_limit=60, threads=1)
        assert res["status"] == "OPTIMAL" and res["certified"]
        assert abs(res["objval"] - case["r_optimal_loss"]) < 1e-6, case["case"]
        ### the returned (maximal) graph has the same loss as the member
        assert abs(loss_of(res["M1"], res["M2"], case) - res["objval"]) < 1e-6
        assert res["maximalized"] == (case["max_size"] >= case["d"] - 2)


@needs_gurobi
def test_start_completed_and_time_limited_objective():
    """With almost no time the start must be the incumbent (connection
    variables are started from the oracle, so Gurobi need not complete it), and
    a time-limited incumbent reports its oracle loss: the model objective may
    only be higher (r above, y below the true connection)."""
    for case in [c for c in load("cases.json") if c["d"] == 5]:
        res = solve(case, time_limit=0.001, threads=1, subset="none", nodecuts="none")
        assert res["objval"] is not None, case["case"]
        assert res["objval"] <= case["pc_loss"] + 1e-6
        assert abs(res["objval"] - res["loss"]) < 1e-6
        assert abs(loss_of(res["member_M1"], res["member_M2"], case) - res["loss"]) < 1e-6
        assert res["objval_model"] >= res["objval"] - 1e-6


@needs_gurobi
def test_all_configurations_agree():
    cases = [c for c in load("cases.json") if c["d"] == 4][:3]
    configs = [dict(subset=s, joint=j, prune=p, nodecuts=n)
               for s in ("none", "static", "lp") for j in (False, True)
               for p in (False, True) for n in ("root", "none")]
    for case in cases:
        vals = {solve(case, time_limit=60, threads=1, **cfg)["objval"] for cfg in configs}
        assert len(vals) == 1 and abs(vals.pop() - case["r_optimal_loss"]) < 1e-6


@needs_gurobi
def test_cli_writes_result(tmp_path):
    case = load("cases.json")[0]
    inp, out = tmp_path / "in.json", tmp_path / "out.json"
    inp.write_text(json.dumps(case))
    env = dict(os.environ, PYTHONPATH=os.path.dirname(os.path.dirname(os.path.dirname(__file__))))
    r = subprocess.run([sys.executable, "-m", "glipcut", str(inp), str(out)], env=env)
    assert r.returncode == 0
    res = json.loads(out.read_text())
    assert res["status"] == "OPTIMAL" and abs(res["objval"] - case["r_optimal_loss"]) < 1e-6


def test_cli_records_errors(tmp_path):
    inp, out = tmp_path / "in.json", tmp_path / "out.json"
    inp.write_text(json.dumps({"d": 3}))
    env = dict(os.environ, PYTHONPATH=os.path.dirname(os.path.dirname(os.path.dirname(__file__))))
    r = subprocess.run([sys.executable, "-m", "glipcut", str(inp), str(out)], env=env)
    assert r.returncode == 1
    assert json.loads(out.read_text())["status"] == "ERROR"


### Background knowledge and edge penalty (step 2) ----------------------------

def _ancestors(M1):
    """reach[a][b] = 1 if there is a directed path a -> ... -> b (a != b)."""
    d = len(M1)
    reach = [[bool(M1[a][b]) and a != b for b in range(d)] for a in range(d)]
    for k in range(d):
        for a in range(d):
            for b in range(d):
                if reach[a][k] and reach[k][b] and a != b:
                    reach[a][b] = True
    return reach


def _satisfies(K, M1, M2):
    d = len(M1)
    off = [(a, b) for a in range(d) for b in range(d) if a != b]
    anc = _ancestors(M1)
    checks = [("forbidden", M1, 0), ("required", M1, 1),
              ("forbidden_bi", M2, 0), ("required_bi", M2, 1),
              ("forbidden_anc", anc, 0), ("required_anc", anc, 1)]
    for key, G, val in checks:
        B = K.get(key)
        if B is None:
            continue
        for a, b in off:
            if B[a][b] == 1 and int(G[a][b]) != val:
                return False
    for ec in K.get("edge_constraints") or []:
        lhs = 0.0
        if ec.get("coef") is not None:
            lhs += sum(ec["coef"][a][b] * M1[a][b] for a, b in off)
        if ec.get("coef_bi") is not None:
            lhs += sum(ec["coef_bi"][a][b] * M2[a][b] for a, b in off if a < b)
        ok = {"<=": lhs <= ec["rhs"] + 1e-9, ">=": lhs >= ec["rhs"] - 1e-9,
              "=": abs(lhs - ec["rhs"]) < 1e-9}[ec["sense"]]
        if not ok:
            return False
    return True


@needs_gurobi
def test_knowledge_and_penalty_match_dmg_optim():
    for case in load("knowledge.json"):
        res = solve(case, time_limit=60, threads=1)
        tag = f'{case["case"]} {case["spec"]}'
        assert res["status"] == "OPTIMAL", tag
        assert abs(res["objval"] - case["r_objval"]) < 1e-6, (tag, res["objval"], case["r_objval"])
        assert _satisfies(case["knowledge"], res["member_M1"], res["member_M2"]), tag
