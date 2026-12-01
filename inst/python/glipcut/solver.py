"""Cut/reachability MIP for exact DMG learning under mu-separation.

Problem (identical to muglip::dmg_optim()): choose a DMG (directed edges
x_ab, bidirected edges x_{a<->b}; self-loops always present) minimising
  sum_q w_q * |connected_q(G) - p_q|  (+ edge_penalty * #edges),
where query q = (i, j, C) asks whether i is mu-connected to j given C (j in
C, i not in C) and p_q = 1 is a dependence decision, p_q = 0 a separation.
The search is over all DMGs (members of Markov equivalence classes); the loss
is a class invariant, and the maximal element of the optimal member is
returned for full banks (maximal.py).

Formulation (see AGENTS.md, IDEAS/PLAN 2026-11-13):
- Separated decisions (p = 0, objective w r): closure rows per (source i, C)
  over the states of oracle.state_arcs(): r_t >= r_s + x_e - 1 (r_t >= x_e
  from the source); minimisation makes r the exact reachability.
- Dependent decisions (p = 1, objective w (1 - y)): cuts y <= sum of edges
  leaving a state set S that contains the source but not (j, 1): a static
  cut from the fixed-edge closure, lazy cuts at integer solutions (S = the
  reachable set, exact) and user cuts at the root by min cut.
- Joint cuts: y <= r_(j,1) when the block (i, C) has a closure system; root
  min cuts with arc capacities min(x_e, r_head).
- Subset consistency cuts: for every 3-node subset S, the queries inside S form
  a 3-node DMG model (closure under marginalization): sum w mismatch >= local
  minimum, plus root separation over the local polytope (lambda cuts).
- Background knowledge as in dmg_optim() (member semantics): forbidden /
  required edges as bounds, forbidden ancestry by reachability rows, required
  ancestry by a unit flow, general linear edge constraints; edge_penalty on
  every non-self edge indicator (the member's edges).
"""

import itertools
import math
import time

import gurobipy as gp
from gurobipy import GRB
import networkx as nx

from .oracle import state_arcs, reachable, fixed, mu_connected
from .localmodels import LOCAL_QUERIES, local_models
from .maximal import maximal_dmg

DEFAULTS = {
    "time_limit": 60.0,
    "threads": 1,
    "seed": 1,
    "mip_gap": 0.0,
    "mip_gap_abs": 0.0,
    "nodecuts": "root",      # min-cut user cuts: "root", "all", "none"
    "subset": "lp",          # subset cuts: "none", "static", "lp"
    "joint": True,           # joint cuts y <= r_target and lifted min cuts
    "prune": False,          # drop closure states that reach no separated target
    "subset_rounds": 50,     # root rounds of lambda separation
    "maximalize": True,      # return the maximal element (full banks)
    "gurobi_params": None,   # extra Gurobi parameters {name: value}
}

_STATUS = {getattr(GRB.Status, k): k for k in dir(GRB.Status) if k.isupper()}


def _matrix(K, key, d):
    B = (K or {}).get(key)
    if B is None:
        return None
    return [[int(B[a][b]) if a != b else 0 for b in range(d)] for a in range(d)]


def _max_mem_used(m):
    """Gurobi's peak memory of the solve in GB (None if not available)."""
    try:
        return m.MaxMemUsed
    except (AttributeError, gp.GurobiError):
        return None


def solve(case, **overrides):
    opts = dict(DEFAULTS)
    opts.update(case.get("options", {}) or {})
    opts.update(overrides)
    d = int(case["d"])
    max_size = int(case.get("max_size", d - 2))
    queries = [q for q in case["queries"] if q["w"] > 0]
    K = case.get("knowledge") or {}
    penalty = float(K.get("edge_penalty", 0) or 0)

    ### environment without console output (also silences the licence banner)
    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
    m = gp.Model("glipcut", env=env)
    m.Params.TimeLimit = float(opts["time_limit"])
    m.Params.Threads = int(opts["threads"])
    m.Params.Seed = int(opts["seed"])
    m.Params.MIPGap = float(opts["mip_gap"])
    m.Params.MIPGapAbs = float(opts["mip_gap_abs"])
    for k, v in (opts.get("gurobi_params") or {}).items():
        m.setParam(k, v)

    ### Edge variables
    X = {}
    for a in range(d):
        for b in range(d):
            if a != b:
                X[("d", a, b)] = m.addVar(vtype=GRB.BINARY, name=f"x_{a}_{b}")
    for a in range(d):
        for b in range(a + 1, d):
            X[("b", a, b)] = m.addVar(vtype=GRB.BINARY, name=f"b_{a}_{b}")
    for v in X.values():
        v.BranchPriority = 1

    ### Background knowledge: bounds
    for key, kind, bound in (("forbidden", "d", "UB"), ("required", "d", "LB"),
                             ("forbidden_bi", "b", "UB"), ("required_bi", "b", "LB")):
        B = _matrix(K, key, d)
        if B is None:
            continue
        for a in range(d):
            for b in range(d):
                if a != b and B[a][b] == 1 and (kind == "d" or a < b):
                    setattr(X[(kind, a, b)], bound, 0 if bound == "UB" else 1)

    obj = gp.LinExpr()
    if penalty > 0:
        obj += penalty * gp.quicksum(X.values())

    ### Background knowledge: ancestry and general edge constraints
    arcs_d = [(a, b) for a in range(d) for b in range(d) if a != b]
    Fa = _matrix(K, "forbidden_anc", d)
    if Fa is not None:
        for i in range(d):
            if not any(Fa[i]):
                continue
            a_ = [m.addVar(lb=1 if k == i else 0, ub=0 if Fa[i][k] else 1) for k in range(d)]
            for k, l in arcs_d:
                m.addConstr(a_[l] >= a_[k] + X[("d", k, l)] - 1)
    Ra = _matrix(K, "required_anc", d)
    if Ra is not None:
        for i in range(d):
            for j in range(d):
                if i == j or not Ra[i][j]:
                    continue
                f = {kl: m.addVar(lb=0, ub=1) for kl in arcs_d}
                for kl in arcs_d:
                    m.addConstr(f[kl] <= X[("d",) + kl])
                for v in range(d):
                    out = gp.quicksum(f[(v, u)] for u in range(d) if u != v)
                    inn = gp.quicksum(f[(u, v)] for u in range(d) if u != v)
                    m.addConstr(out - inn == (1 if v == i else -1 if v == j else 0))
    for k, ec in enumerate(K.get("edge_constraints") or []):
        lhs = gp.LinExpr()
        cf = ec.get("coef")
        if cf is not None:
            for a in range(d):
                for b in range(d):
                    if a != b and cf[a][b] != 0:
                        lhs += float(cf[a][b]) * X[("d", a, b)]
        cb_ = ec.get("coef_bi")
        if cb_ is not None:
            for a in range(d):
                for b in range(a + 1, d):
                    if cb_[a][b] != 0:
                        lhs += float(cb_[a][b]) * X[("b", a, b)]
        sense = {"<=": GRB.LESS_EQUAL, ">=": GRB.GREATER_EQUAL, "=": GRB.EQUAL}[ec["sense"]]
        m.addLConstr(lhs, sense, float(ec["rhs"]))

    arcs_cache = {}

    def arcs_of(i, C):
        if (i, C) not in arcs_cache:
            arcs_cache[(i, C)] = state_arcs(d, set(C), i)
        return arcs_cache[(i, C)]

    proxy = {}  # (i, j, C) -> (kind, var, p, w): mismatch r (p = 0) or 1 - y (p = 1)
    stats = {"closure_rows": 0, "joint_rows": 0, "lazy": 0, "user": 0,
             "subset_static": 0, "subset_lp": 0, "subset_rounds": 0}

    ### Separated decisions: closure systems per (i, C)
    sep_targets = {}
    for q in queries:
        if q["p"] == 0:
            sep_targets.setdefault((q["i"], tuple(sorted(q["C"]))), set()).add((q["j"], 1))
    R = {}
    for key, targets in sep_targets.items():
        arcs = arcs_of(*key)
        states = {st for s, t, _ in arcs for st in (s, t) if st != "S"}
        if opts["prune"]:
            back = {}
            for s, t, _ in arcs:
                back.setdefault(t, []).append(s)
            keep, stack = set(targets), list(targets)
            while stack:
                t = stack.pop()
                for s in back.get(t, []):
                    if s != "S" and s not in keep:
                        keep.add(s)
                        stack.append(s)
            states = keep
        r = {st: m.addVar(lb=0, ub=1) for st in states}
        for s, t, e in arcs:
            if t not in r or (s != "S" and s not in r):
                continue
            if s == "S":
                if fixed(e):
                    r[t].LB = 1
                else:
                    m.addConstr(r[t] >= X[e])
            elif fixed(e):
                m.addConstr(r[t] >= r[s])
            else:
                m.addConstr(r[t] >= r[s] + X[e] - 1)
            stats["closure_rows"] += 1
        R[key] = r
    for q in queries:
        if q["p"] == 0:
            key = (q["i"], tuple(sorted(q["C"])))
            obj += q["w"] * R[key][(q["j"], 1)]
            proxy[(q["i"], q["j"], key[1])] = ("r", R[key][(q["j"], 1)], 0, q["w"])

    ### Dependent decisions: cut variables
    dep = []
    for q in queries:
        if q["p"] == 1:
            key = (q["i"], tuple(sorted(q["C"])))
            arcs = arcs_of(*key)
            target = (q["j"], 1)
            y = m.addVar(lb=0, ub=1)
            obj += q["w"] * (1 - y)
            dep.append((y, arcs, target, key))
            proxy[(q["i"], q["j"], key[1])] = ("y", y, 1, q["w"])
            S0 = reachable(arcs, lambda e: False)
            edges = {e for s, t, e in arcs if s in S0 and t not in S0 and not fixed(e)}
            m.addConstr(y <= gp.quicksum(X[e] for e in edges))
            if opts["joint"] and key in R and target in R[key]:
                m.addConstr(y <= R[key][target])
                stats["joint_rows"] += 1
    m.setObjective(obj, GRB.MINIMIZE)

    ### Subset consistency cuts
    subsets = []
    if opts["subset"] != "none" and d >= 3:
        models = local_models()
        lp_env = env if opts["subset"] == "lp" else None
        for S in itertools.combinations(range(d), 3):
            items = []
            for lq, (a, b, C) in enumerate(LOCAL_QUERIES):
                key = (S[a], S[b], tuple(sorted(S[c] for c in C)))
                if key in proxy:
                    items.append((lq,) + proxy[key])
            if not items:
                continue
            rows = sorted({tuple(int(M[lq] != p) for lq, _, _, p, _ in items) for M in models})
            exprs = [var if kind == "r" else 1 - var for _, kind, var, _, _ in items]
            w = [it[4] for it in items]
            mS = min(sum(wi * ri for wi, ri in zip(w, row)) for row in rows)
            if mS > 1e-9:
                m.addConstr(gp.quicksum(wi * e for wi, e in zip(w, exprs)) >= mS)
                stats["subset_static"] += 1
            lp = None
            if lp_env is not None:
                lpm = gp.Model(env=lp_env)
                lpm.Params.Threads = 1
                lam = lpm.addVars(len(items), lb=0, ub=1)
                t = lpm.addVar(lb=-GRB.INFINITY)
                for row in rows:
                    lpm.addConstr(t <= gp.quicksum(lam[k] * row[k] for k in range(len(items))))
                lpm.ModelSense = GRB.MAXIMIZE
                lpm.update()
                lp = (lpm, lam, t)
            subsets.append((items, exprs, lp))

    ### Warm start
    start = case.get("start")
    if start:
        sval = {}
        for e, var in X.items():
            kind, a, b = e
            sval[e] = int(round(float(start["M1"][a][b] if kind == "d" else start["M2"][a][b])))
            var.Start = sval[e]
        ### Complete the start for the connection variables from the oracle
        ### (reachability in the start graph), so Gurobi need not complete a
        ### partial start itself (failed for large weak models at the limit).
        present = lambda e: fixed(e) or sval[e] == 1
        for key, r in R.items():
            reach = reachable(arcs_of(*key), present)
            for st, v in r.items():
                v.Start = 1 if st in reach else 0
        for y, arcs, target, _ in dep:
            y.Start = 1 if target in reachable(arcs, present) else 0

    rlist = [((key, st), v) for key, rb in R.items() for st, v in rb.items()] if opts["joint"] else []

    def subset_separation(model):
        allvars = [it[2] for items, _, _ in subsets for it in items]
        vals = model.cbGetNodeRel(allvars)
        pos = 0
        for items, exprs, (lpm, lam, t) in subsets:
            v = []
            for it in items:
                x = vals[pos]
                pos += 1
                v.append(x if it[1] == "r" else 1 - x)
            lpm.setObjective(t - gp.quicksum(lam[k] * v[k] for k in range(len(items))))
            lpm.optimize()
            if lpm.Status == GRB.OPTIMAL and lpm.ObjVal > 1e-4:
                lv = [lam[k].X for k in range(len(items))]
                model.cbCut(gp.quicksum(lv[k] * exprs[k] for k in range(len(items))
                                        if lv[k] > 1e-9) >= t.X)
                stats["subset_lp"] += 1

    errors = []

    def cb(model, where):
        try:
            if where == GRB.Callback.MIPSOL:
                xv = model.cbGetSolution(list(X.values()))
                val = dict(zip(X.keys(), xv))
                yv = model.cbGetSolution([y for y, _, _, _ in dep]) if dep else []
                present = lambda e: val[e] > 0.5
                for (y, arcs, target, _), yy in zip(dep, yv):
                    if yy > 1e-6:
                        S = reachable(arcs, present)
                        if target not in S:
                            edges = {e for s, t, e in arcs if s in S and t not in S and not fixed(e)}
                            model.cbLazy(y <= gp.quicksum(X[e] for e in edges))
                            stats["lazy"] += 1
            elif where == GRB.Callback.MIPNODE:
                if model.cbGet(GRB.Callback.MIPNODE_STATUS) != GRB.OPTIMAL:
                    return
                root = model.cbGet(GRB.Callback.MIPNODE_NODCNT) == 0
                if subsets and opts["subset"] == "lp" and root and \
                        stats["subset_rounds"] < opts["subset_rounds"]:
                    stats["subset_rounds"] += 1
                    subset_separation(model)
                if opts["nodecuts"] == "none" or (opts["nodecuts"] == "root" and not root) or not dep:
                    return
                xv = model.cbGetNodeRel(list(X.values()))
                val = dict(zip(X.keys(), xv))
                yv = model.cbGetNodeRel([y for y, _, _, _ in dep])
                rval = {}
                if rlist:
                    rv = model.cbGetNodeRel([v for _, v in rlist])
                    rval = {k: x for (k, _), x in zip(rlist, rv)}
                for (y, arcs, target, key), yy in zip(dep, yv):
                    if yy < 1e-4:
                        continue
                    rb = R.get(key, {}) if opts["joint"] else {}
                    G = nx.DiGraph()
                    term = {}
                    for s, t, e in arcs:
                        cap = 1e9 if fixed(e) else max(val[e], 0.0)
                        use_r = False
                        if t in rb and rval.get((key, t), 1.0) < cap:
                            cap = max(rval[(key, t)], 0.0)
                            use_r = True
                        term[(s, t, e)] = use_r
                        if G.has_edge(s, t):
                            G[s][t]["capacity"] += cap
                        else:
                            G.add_edge(s, t, capacity=cap)
                    if target not in G:
                        continue
                    cut, (Sset, _) = nx.minimum_cut(G, "S", target)
                    if cut < yy - 1e-4:
                        edges, heads = set(), set()
                        for (s, t, e), use_r in term.items():
                            if s in Sset and t not in Sset:
                                if use_r:
                                    heads.add(t)
                                elif not fixed(e):
                                    edges.add(e)
                        rhs = sum(val[e] for e in edges) + sum(rval[(key, t)] for t in heads)
                        if rhs < yy - 1e-4:
                            model.cbCut(y <= gp.quicksum(X[e] for e in edges) +
                                        gp.quicksum(rb[t] for t in heads))
                            stats["user"] += 1
        except Exception as ex:
            errors.append(repr(ex))
            model.terminate()

    m.Params.LazyConstraints = 1
    m.Params.PreCrush = 1
    t0 = time.time()
    m.optimize(cb)
    wall = time.time() - t0
    if errors:
        raise RuntimeError(errors)

    res = {
        "status": _STATUS.get(m.Status, str(m.Status)),
        "objval": m.ObjVal if m.SolCount else None,
        ### no bound yet (stopped before the root relaxation): -inf -> None
        "objbound": (m.ObjBound if (m.SolCount or m.Status == GRB.OPTIMAL)
                     and math.isfinite(m.ObjBound) else None),
        "mipgap": m.MIPGap if m.SolCount and math.isfinite(m.MIPGap) else None,
        "runtime": m.Runtime,
        "wall": wall,
        "nodecount": m.NodeCount,
        "maxmemused": _max_mem_used(m),
        "nvars": m.NumVars,
        "nconstrs": m.NumConstrs,
        "options": opts,
        "edge_penalty": penalty,
        **stats,
    }
    if m.SolCount:
        M1 = [[1 if a == b else int(round(X[("d", a, b)].X)) for b in range(d)] for a in range(d)]
        M2 = [[0] * d for _ in range(d)]
        for a in range(d):
            M2[a][a] = 1
            for b in range(a + 1, d):
                M2[a][b] = M2[b][a] = int(round(X[("b", a, b)].X))
        loss = 0.0
        for q in queries:
            z = mu_connected(M1, M2, q["i"], q["j"], q["C"])
            loss += q["w"] * (z != (q["p"] == 1))
        nedges = sum(M1[a][b] for a in range(d) for b in range(d) if a != b) + \
            sum(M2[a][b] for a in range(d) for b in range(a + 1, d))
        ### The model objective is an upper bound on the incumbent's true
        ### objective: r >= true connection and y <= true connection at every
        ### integer point, with equality at an optimum, but at a time-limited
        ### incumbent r may be too high or y too low. So a model objective
        ### below the oracle value is an error; above it, the oracle value is
        ### reported (the raw model value is kept as objval_model).
        true_obj = loss + penalty * nedges
        res["objval_model"] = res["objval"]
        if true_obj > res["objval"] + 1e-5:
            raise RuntimeError("objective below the oracle loss of the incumbent")
        if m.Status == GRB.OPTIMAL and abs(true_obj - res["objval"]) > 1e-5:
            raise RuntimeError("optimal objective does not match the oracle loss")
        res["objval"] = true_obj
        if res["objbound"] is not None:
            res["mipgap"] = (abs(true_obj - res["objbound"]) / abs(true_obj)
                             if abs(true_obj) > 1e-10 else 0.0)
        res["loss"] = loss
        res["member_M1"], res["member_M2"] = M1, M2
        full = max_size >= d - 2
        res["maximalized"] = bool(opts["maximalize"] and full)
        if res["maximalized"]:
            res["M1"], res["M2"] = maximal_dmg(M1, M2, max_size)
        else:
            res["M1"], res["M2"] = M1, M2
        ### integer certificate (unit weights, no penalty): ceil(bound) >= objective
        integral = penalty == 0 and all(float(q["w"]).is_integer() for q in queries)
        res["certified"] = m.Status == GRB.OPTIMAL or (
            integral and res["objbound"] is not None and
            math.ceil(res["objbound"] - 1e-6) >= res["objval"] - 1e-6)
    else:
        res["certified"] = False
    return res
