#!/usr/bin/env python3
"""Rank of structured clique-incidence matrices for Q_H.

Find a size-8 clique, take its translates (the 49 size-8 cliques), form the
clique-incidence matrix K and the fitting matrix M=(1/8) K K^T.  Also rank of
adjacency and adjacency+cI over several fields.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
from qh_common import adjacency_Q, S0  # noqa: E402

verts, A = adjacency_Q((1, 2, 3))
vid = {v: i for i, v in enumerate(verts)}


def rank_mod(X, p):
    M = np.array(X, dtype=object) % p
    m, n = M.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if M[i, c] % p:
                piv = i; break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c] % p), p - 2, p)
        M[r] = (M[r] * inv) % p
        for i in range(r + 1, m):
            if M[i, c] % p:
                f = M[i, c] % p
                M[i] = (M[i] - f * M[r]) % p
        r += 1
    return r


def find_clique8():
    # greedy + small search using adjacency bit masks from S0
    S = sorted(S0((1, 2, 3)) - {(0, 0)})
    # find clique through (0,0) greedily in its neighborhood
    nbr = [vid[tuple(((s[0]) % 7, (s[1]) % 7))] for s in S]
    # Use Bron-Kerbosch limited for max size
    adj = [set(np.where(A[i])[0].tolist()) for i in range(49)]
    best = []

    def expand(R, P):
        nonlocal best
        if len(R) + len(P) <= len(best):
            return
        if not P:
            if len(R) > len(best):
                best = list(R)
            return
        while P:
            if len(R) + len(P) <= len(best):
                return
            v = P.pop()
            expand(R + [v], P & adj[v])

    expand([], set(range(49)))
    return best


def main():
    cl = find_clique8()
    print("found clique size", len(cl), [verts[i] for i in cl], flush=True)
    # translates of clique
    cliques = []
    for t in verts:
        C = frozenset(vid[((verts[i][0] + t[0]) % 7, (verts[i][1] + t[1]) % 7)] for i in cl)
        if C not in cliques:
            cliques.append(C)
    print("distinct translates", len(cliques), flush=True)
    K = np.zeros((49, len(cliques)), dtype=int)
    for j, C in enumerate(cliques):
        for i in C:
            K[i, j] = 1
    KK = K @ K.T
    print("diag range", KK.diagonal().min(), KK.diagonal().max(),
          "nonedge max", KK[~A & ~np.eye(49, dtype=bool)].max(), flush=True)
    ranks = {str(p): rank_mod(KK, p) for p in (2, 3, 5, 7, 11, 13)}
    ranksK = {str(p): rank_mod(K, p) for p in (2, 3, 5, 7, 11, 13)}
    # adjacency and A+cI ranks over primes
    adj_ranks = {}
    for p in (2, 3, 5, 7, 11, 13):
        adj_ranks[str(p)] = [rank_mod(A.astype(int), p),
                             rank_mod(A.astype(int) + np.eye(49, dtype=int), p)]
    print("KK ranks", ranks, "K ranks", ranksK, "adj ranks", adj_ranks, flush=True)
    out = {
        "clique_size": len(cl),
        "translate_cliques": len(cliques),
        "KK_diagonal": int(KK.diagonal()[0]),
        "KK_nonedges_max": int(KK[~A & ~np.eye(49, dtype=bool)].max()),
        "KK_ranks_mod": ranks,
        "K_ranks_mod": ranksK,
        "adjacency_A_and_AplusI_ranks": adj_ranks,
        "K_matrix": K.tolist(),
        "KK_matrix": KK.tolist(),
    }
    (OUT / "06_qh_structures.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "06_qh_structures.json", flush=True)


if __name__ == "__main__":
    main()
