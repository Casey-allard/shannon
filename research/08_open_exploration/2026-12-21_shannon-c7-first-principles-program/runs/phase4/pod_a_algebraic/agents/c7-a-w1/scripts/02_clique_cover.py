#!/usr/bin/env python3
"""Enumerate maximal cliques of Q_H, integer/fractional clique-cover number,
and build the clique-cover fitting matrix."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
from qh_common import adjacency_Q  # noqa: E402


def bron_kerbosch(A):
    n = A.shape[0]
    adj = [set(np.where(A[i])[0].tolist()) for i in range(n)]
    cliques = []

    def bk(R, P, X):
        if not P and not X:
            if len(R) >= 2:
                cliques.append(tuple(sorted(R)))
            return
        # pivot
        u = next(iter(P | X))
        for v in list(P - adj[u]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    return sorted(set(cliques), key=lambda c: (-len(c), c))


def main():
    verts, A = adjacency_Q((1, 2, 3))
    cliques = bron_kerbosch(A)
    print("num maximal cliques", len(cliques), "size dist",
          {s: sum(1 for c in cliques if len(c) == s) for s in sorted(set(len(c) for c in cliques))},
          flush=True)
    ncl = len(cliques)
    rows, cols = [], []
    for k, C in enumerate(cliques):
        for v in C:
            rows.append(v); cols.append(k)
    Bmat = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(49, ncl))
    lp = linprog(c=np.ones(ncl), A_ub=-Bmat, b_ub=-np.ones(49),
                 bounds=[(0, None)] * ncl, method="highs")
    res = milp(c=np.ones(ncl), integrality=np.ones(ncl),
               bounds=Bounds(np.zeros(ncl), np.ones(ncl)),
               constraints=LinearConstraint(Bmat, np.ones(49), np.full(49, np.inf)),
               options={"mip_rel_gap": 0.0})
    chosen = [int(i) for i in np.where(res.x > 0.5)[0]] if res.x is not None else []
    print("fractional clique cover", lp.fun, "integer", res.fun, res.message,
          "chosen sizes", [len(cliques[i]) for i in chosen], flush=True)
    # Build M=sum 1_C 1_C^T (diagonal positive; zeros on nonedges)
    M = np.zeros((49, 49), dtype=int)
    for i in chosen:
        C = cliques[i]
        idx = np.array(C)
        M[np.ix_(idx, idx)] += 1
    # verify diag>0 and nonedges zero
    nonedge_mask = ~A & ~np.eye(49, dtype=bool)
    ok = bool(np.all(np.diag(M) > 0) and np.all(M[nonedge_mask] == 0))
    print("M valid", ok, "diag range", int(np.diag(M).min()), int(np.diag(M).max()), flush=True)
    # compute rank over primes and Q/float
    def rank_mod(X, p):
        X = X.astype(object) % p
        m, n = X.shape
        r = 0
        for c in range(n):
            piv = None
            for i in range(r, m):
                if X[i, c] % p:
                    piv = i; break
            if piv is None:
                continue
            X[[r, piv]] = X[[piv, r]]
            inv = pow(int(X[r, c] % p), p - 2, p)
            X[r] = (X[r] * inv) % p
            for i in range(m):
                if i != r and X[i, c] % p:
                    X[i] = (X[i] - X[i, c] * X[r]) % p
            r += 1
        return r
    ranks = {str(p): rank_mod(M, p) for p in (2, 3, 5, 7, 11, 13)}
    rank_float = int(np.linalg.matrix_rank(M.astype(float)))
    # nonzero eigenvalues / characteristic rank over Q; rank over Q equals max modular rank if full? use sympy-free Bareiss optional
    print("M ranks mod", ranks, "float", rank_float, flush=True)
    out = {
        "num_maximal_cliques": len(cliques),
        "max_clique_size": max(len(c) for c in cliques),
        "clique_size_distribution": {str(s): sum(1 for c in cliques if len(c) == s)
                                     for s in sorted(set(len(c) for c in cliques))},
        "fractional_clique_cover_lp": float(lp.fun),
        "integer_clique_cover": None if res.x is None else int(round(res.fun)),
        "chosen_clique_sizes": [len(cliques[i]) for i in chosen],
        "chosen_cliques": [list(cliques[i]) for i in chosen],
        "M_diagonal_min": int(np.diag(M).min()),
        "M_diagonal_max": int(np.diag(M).max()),
        "M_valid": ok,
        "M_ranks_mod": ranks,
        "M_rank_float": rank_float,
        "M_matrix": M.tolist(),
    }
    (OUT / "02_clique_cover.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "02_clique_cover.json", flush=True)


if __name__ == "__main__":
    main()
