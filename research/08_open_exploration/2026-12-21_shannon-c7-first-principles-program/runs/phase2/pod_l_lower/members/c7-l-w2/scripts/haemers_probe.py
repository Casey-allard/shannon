#!/usr/bin/env python3
"""Haemers minrank probes for Q_H over F2,F3,F5,F7.

Admissible Haemers matrix M: M_ij = 0 whenever i,j are distinct nonadjacent,
and M_ii != 0.  rank(M) is an upper bound on alpha(Q_H), hence on
Theta(Q_H) when minimized over fields (Haemers bound is submultiplicative).
"""
import itertools, json, os, random, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qh_fourier_lp import build_S_H

P = 7


def adjacency():
    S, _ = build_S_H()
    S = S - {(0, 0)}
    verts = [(i, j) for i in range(7) for j in range(7)]
    idx = {v: k for k, v in enumerate(verts)}
    A = np.zeros((49, 49), dtype=np.int64)
    for k, u in enumerate(verts):
        for s in S:
            v = ((u[0] + s[0]) % P, (u[1] + s[1]) % P)
            A[k, idx[v]] = 1
    return A, S


def rank_mod(M, p):
    """Gaussian elimination rank of integer matrix mod prime p."""
    A = (M % p).astype(np.int64).copy()
    n, m = A.shape
    rank = 0
    for col in range(m):
        piv = None
        for r in range(rank, n):
            if A[r, col] % p:
                piv = r
                break
        if piv is None:
            continue
        if piv != rank:
            A[[rank, piv]] = A[[piv, rank]]
        inv = pow(int(A[rank, col]), -1, p)
        A[rank] = (A[rank] * inv) % p
        for r in range(n):
            if r != rank and A[r, col] % p:
                A[r] = (A[r] - A[r, col] * A[rank]) % p
        rank += 1
        if rank == n:
            break
    return rank


def main():
    A, S = adjacency()
    out = {"alpha=4": True, "theta_Q": 5.216754752740535}
    ranks = {}
    for p in [2, 3, 5, 7]:
        rA = rank_mod(A, p)
        rAI = rank_mod(A + np.eye(49, dtype=np.int64), p)
        ranks[str(p)] = {"rank_A": rA, "rank_A_plus_I": rAI}
    out["constant_diagonal"] = ranks
    print("constant diagonal ranks", ranks, flush=True)

    # Local search over arbitrary nonzero diagonal D: minimize rank(A+diag(d)) over F_p.
    rng = np.random.default_rng(0)
    best_all = {}
    for p in [2, 3, 5, 7]:
        nz = list(range(1, p))
        best_rank = 10 ** 9
        best_d = None
        t0 = time.time()
        for restart in range(8):
            d = np.array([int(rng.choice(nz)) for _ in range(49)], dtype=np.int64)
            cur = rank_mod(A + np.diag(d), p)
            improved = True
            while improved and time.time() - t0 < 20:
                improved = False
                pos = list(range(49)); rng.shuffle(pos)
                for i in pos:
                    old = d[i]
                    for val in nz:
                        if val == old:
                            continue
                        d[i] = val
                        r = rank_mod(A + np.diag(d), p)
                        if r < cur:
                            cur = r
                            old = val
                            improved = True
                            break
                    d[i] = old
                    if improved:
                        break
            if cur < best_rank:
                best_rank = cur
                best_d = d.copy()
                print(f"p={p} restart={restart} rank={best_rank} d={best_d.tolist()}", flush=True)
        best_all[str(p)] = {"best_rank": best_rank, "diag": best_d.tolist() if best_d is not None else None}
    out["diagonal_local_search"] = best_all
    out["note"] = "circulant/full-rank experiments only; diagonal ansatz is a restriction"
    print(json.dumps(out, indent=1))
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as fh:
            json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
