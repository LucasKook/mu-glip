"""mu-connection in DMGs by reachability over (node, arrival mark) states.

i is mu-connected to j given C (i not in C) iff state (j, 1) is reachable
from the source in this state graph (mark 1 = arrived with an arrowhead,
0 = with a tail):
  source -> (u, 1) via i -> u or i <-> u;   source -> (u, 0) via u -> i
  (v, h) -> (u, 1) via v -> u     if v not in C                (noncollider)
  (v, h) -> (u, 0) via u -> v     if (h = 1, v in C) or (h = 0, v not in C)
  (v, h) -> (u, 1) via v <-> u    same condition
Self-loops v -> v and v <-> v are always present (fixed edges). This is the
walk version of mu-separation (colliders in C, noncolliders not in C), which
agrees with muglip's brute-force oracle (tested).
Edges are keys ("d", a, b) for a -> b and ("b", a, b), a <= b, for a <-> b.
"""

from collections import deque
from itertools import combinations


def state_arcs(d, C, i):
    """Arcs (s, t, edge) of the state graph for source i given the set C."""
    C = set(C)
    arcs = []
    for u in range(d):
        arcs.append(("S", (u, 1), ("d", i, u)))
        arcs.append(("S", (u, 0), ("d", u, i)))
        arcs.append(("S", (u, 1), ("b", min(i, u), max(i, u))))
    for v in range(d):
        vin = v in C
        for h in (0, 1):
            head_ok = (h == 1 and vin) or (h == 0 and not vin)
            for u in range(d):
                if not vin:
                    arcs.append(((v, h), (u, 1), ("d", v, u)))
                if head_ok:
                    arcs.append(((v, h), (u, 0), ("d", u, v)))
                    arcs.append(((v, h), (u, 1), ("b", min(u, v), max(u, v))))
    return arcs


def fixed(edge):
    """Self-loops are always present."""
    return edge[1] == edge[2]


def reachable(arcs, present):
    """States reachable from the source; present(edge) -> bool."""
    out = {}
    for s, t, e in arcs:
        if fixed(e) or present(e):
            out.setdefault(s, []).append(t)
    seen = {"S"}
    queue = deque(["S"])
    while queue:
        s = queue.popleft()
        for t in out.get(s, []):
            if t not in seen:
                seen.add(t)
                queue.append(t)
    return seen


def graph_present(M1, M2):
    def present(e):
        kind, a, b = e
        return (M1[a][b] if kind == "d" else M2[a][b]) > 0.5
    return present


def mu_connected(M1, M2, i, j, C):
    """Is i mu-connected to j given C in the DMG (M1, M2)?"""
    if i in set(C):
        return False
    arcs = state_arcs(len(M1), C, i)
    return (j, 1) in reachable(arcs, graph_present(M1, M2))


def csets(d, max_size):
    """Conditioning sets in the order of muglip (sizes 0..max_size + 1,
    lexicographic within a size)."""
    out = []
    for s in range(0, max_size + 2):
        out.extend(combinations(range(d), s))
    return out


def connection_bank(M1, M2, CC):
    """z[C][i][j] = 1 if i is mu-connected to j given CC[C] (0 if i in C)."""
    d = len(M1)
    present = graph_present(M1, M2)
    z = []
    for C in CC:
        Cs = set(C)
        zc = [[0] * d for _ in range(d)]
        for i in range(d):
            if i in Cs:
                continue
            reach = reachable(state_arcs(d, Cs, i), present)
            for j in range(d):
                zc[i][j] = int((j, 1) in reach)
        z.append(zc)
    return z
