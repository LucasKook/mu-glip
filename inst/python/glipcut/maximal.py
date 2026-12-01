"""Maximal element of a DMG's Markov equivalence class (full bank).

Port of muglip::find_max_dmg(method = "closed"): the maximality conditions
encoded in dmg_optim() (J1/J2 with the I2-I4 and I7-I8 terms) evaluated on the
graph's own mu-connection bank, iterated to a fixed point. Valid for the full
bank (max_size >= d - 2) only; with restricted banks a greatest element need
not exist.
"""

import numpy as np

from .oracle import connection_bank, csets


def maximal_dmg(M1, M2, max_size=None, max_iter=10):
    d = len(M1)
    if max_size is None:
        max_size = d - 2
    if max_size < d - 2:
        raise ValueError("closed-form maximalization needs the full bank")
    CC = csets(d, max_size)
    inC = np.zeros((len(CC), d), dtype=bool)
    for c, C in enumerate(CC):
        inC[c, list(C)] = True
    cur1 = np.array(M1, dtype=int)
    cur2 = np.array(M2, dtype=int)
    np.fill_diagonal(cur1, 1)
    np.fill_diagonal(cur2, 1)
    for _ in range(max_iter):
        z = np.array(connection_bank(cur1.tolist(), cur2.tolist(), CC), dtype=int)
        N1 = np.ones((d, d), dtype=int)
        N2 = np.ones((d, d), dtype=int)
        for i in range(d):
            for j in range(d):
                if i == j:
                    continue
                m = 1
                for c in np.nonzero(~inC[:, i])[0]:
                    zc = z[c]
                    vals = [zc[i, j], (1 - zc[:, i] + zc[:, j]).min()]  # J1, I2
                    if inC[c, j]:
                        vals.append((2 - zc[:, j][:, None] - zc[i, :][None, :] + zc).min())  # I3
                    else:
                        vals.append((1 - zc[i, :] + zc[j, :]).min())  # I4
                    m = min(m, min(vals))
                    if m == 0:
                        break
                N1[i, j] = m
                if i < j:
                    m = 1
                    for c in range(len(CC)):
                        zc = z[c]
                        vals = []
                        if not inC[c, i]:
                            vals.append(zc[i, j])
                        if not inC[c, j]:
                            vals.append(zc[j, i])
                        if inC[c, j]:
                            vals.append((1 - zc[:, j] + zc[:, i]).min())  # I7
                        if inC[c, i]:
                            vals.append((1 + zc[:, j] - zc[:, i]).min())  # I8
                        m = min([m] + vals)
                        if m == 0:
                            break
                    N2[i, j] = N2[j, i] = m
        if np.array_equal(N1, cur1) and np.array_equal(N2, cur2):
            break
        cur1, cur2 = N1, N2
    return cur1.tolist(), cur2.tolist()
