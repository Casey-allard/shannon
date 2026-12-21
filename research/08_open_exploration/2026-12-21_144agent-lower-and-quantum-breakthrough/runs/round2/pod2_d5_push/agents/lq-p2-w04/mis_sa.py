#!/usr/bin/env python3
"""Fixed-size simulated annealing for independent sets in the quotient graphs.

State: subset S of G=F_7^4 of size k. Energy: number of conflicting unordered
pairs inside S (0 <=> independent). Swap move u in S, v not in S.
Delta E = c(v) - c(u) - [u~v], where c(x) = |N(x) cap S|.
"""
from __future__ import annotations

import math
import random

import numpy as np

N = 2401


def adj_masks_from_F(F):
    """Adjacency bitmasks (closed minus self) via fast numpy index math."""
    from mis_tools import COORDS, W
    adj = [0] * N
    for f in F:
        g = np.array(f, dtype=np.int64)
        nb = (COORDS + g[None, :]) % 7
        nidx = (nb @ W).tolist()
        for v in range(N):
            adj[v] |= 1 << int(nidx[v])
    return adj


def energy_of(S, members, adj):
    e = 0
    for u in members:
        e += (adj[u] & S).bit_count()
    return e // 2


def sa_fixed_size(adj, k, rng, steps=1_000_000, T0=4.0, T1=0.05,
                  record_every=100000, verbose=False, bestE_init=None):
    members = rng.sample(range(N), k)
    S = 0
    for u in members:
        S |= (1 << u)
    E = energy_of(S, members, adj)
    bestE = E
    bestS = S
    best_members = members[:]
    if bestE_init is not None and bestE_init <= E:
        pass
    logT = math.log(T1 / T0) / steps
    T = T0
    for step in range(steps):
        if E == 0:
            break
        ui = rng.randrange(k)
        u = members[ui]
        # random v not in S
        while True:
            v = rng.randrange(N)
            if not ((S >> v) & 1):
                break
        cu = (adj[u] & S).bit_count()
        cv = (adj[v] & S).bit_count()
        uv = 1 if ((adj[u] >> v) & 1) else 0
        dE = cv - cu - uv
        if dE <= 0 or rng.random() < math.exp(-dE / T):
            S ^= (1 << u) | (1 << v)
            members[ui] = v
            E += dE
            if E < bestE:
                bestE = E
                bestS = S
                best_members = members[:]
                if verbose:
                    print("  step", step, "bestE", bestE, "T %.3f" % T, flush=True)
                if bestE == 0:
                    break
        T = T0 * math.exp(logT * (step + 1))
    return {"bestE": bestE, "bestS": bestS, "best_members": best_members,
            "finalE": E, "steps_done": step + 1}


def conflict_details(S, adj):
    m = S.bit_count()
    e = 0
    for u in range(N):
        if (S >> u) & 1:
            e += (adj[u] & S).bit_count()
    return e // 2
