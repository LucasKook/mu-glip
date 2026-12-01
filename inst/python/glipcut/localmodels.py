"""Local (3-node) mu-separation models for the subset consistency cuts.

LOCAL_QUERIES: the 12 queries (i, j, C) of a 3-node graph (i != j, j in C,
i not in C, C a subset of {0, 1, 2}). local_models(): the distinct connection
vectors (1 = mu-connected) of all 512 DMGs on 3 nodes (85 distinct). DMGs are
closed under marginalization, so the queries of a larger graph inside any
3-node subset form one of these models (tested against R's brute oracle).
"""

from functools import lru_cache

from .oracle import mu_connected

LOCAL_QUERIES = []
for _i in range(3):
    for _j in range(3):
        if _i == _j:
            continue
        _k = 3 - _i - _j
        LOCAL_QUERIES.append((_i, _j, (_j,)))
        LOCAL_QUERIES.append((_i, _j, tuple(sorted((_j, _k)))))


@lru_cache(maxsize=None)
def local_models():
    pairs = [(a, b) for a in range(3) for b in range(3) if a != b]
    bpairs = [(0, 1), (0, 2), (1, 2)]
    models = set()
    for bits in range(2 ** 9):
        M1 = [[1 if a == b else 0 for b in range(3)] for a in range(3)]
        M2 = [[1 if a == b else 0 for b in range(3)] for a in range(3)]
        for k, (a, b) in enumerate(pairs):
            M1[a][b] = (bits >> k) & 1
        for k, (a, b) in enumerate(bpairs):
            M2[a][b] = M2[b][a] = (bits >> (6 + k)) & 1
        models.add(tuple(int(mu_connected(M1, M2, i, j, list(C)))
                         for i, j, C in LOCAL_QUERIES))
    return tuple(sorted(models))
