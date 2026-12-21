#!/usr/bin/env python3
"""Exploratory numeric screening of q(G boxtimes H) >= q(G)q(H) on 5-vertex classes.
Not a final deliverable; prints ranked candidate violations. Writes JSON to argv[1] if given.
"""
from __future__ import annotations
import json, sys, time
from itertools import permutations
from fractions import Fraction as F
import numpy as np


def solve_frac(A, b):
    n = len(b)
    M = [list(map(F, row)) + [F(bi)] for row, bi in zip(A, b)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [v / piv for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [M[r][j] - f * M[c][j] for j in range(n + 1)]
    return [M[i][n] for i in range(n)]


def exact_q_edges(n, edges):
    A = [[0] * n for _ in range(n)]
    for i, j in edges:
        A[i][j] = A[j][i] = 1
    B = [[7 if i == j else 4 * A[i][j] for j in range(n)] for i in range(n)]
    best = None
    for mask in range(1, 1 << n):
        S = [i for i in range(n) if mask >> i & 1]
        BS = [[B[i][j] for j in S] for i in S]
        y = solve_frac(BS, [1] * len(S))
        sy = sum(y)
        if sy == 0:
            continue
        x = [v / sy for v in y]
        if any(v < 0 for v in x):
            continue
        lam = F(1) / sy
        if best is None or lam < best:
            best = lam
    return best / 7


def iso_classes(n):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    seen = set()
    reps = []
    for em in range(1 << len(pairs)):
        edges = [pairs[k] for k in range(len(pairs)) if em >> k & 1]
        A = [[0] * n for _ in range(n)]
        for i, j in edges:
            A[i][j] = A[j][i] = 1
        canon = None
        for perm in permutations(range(n)):
            bits = tuple(A[perm[i]][perm[j]] for i in range(n) for j in range(i + 1, n))
            if canon is None or bits < canon:
                canon = bits
        if canon not in seen:
            seen.add(canon)
            reps.append(edges)
    return reps


def proj(Y):
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


def q_num(M, n_starts=72, iters=5000, seed=7):
    n = M.shape[0]
    rng = np.random.default_rng(seed)
    cols = [np.ones(n) / n]
    for i in range(n):
        v = np.zeros(n); v[i] = 1.0; cols.append(v)
    # sparse + dense random starts
    for k in range((n_starts - len(cols) + 1) // 2):
        cols.append(rng.dirichlet(np.ones(n) * 0.25))
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols[:n_starts], axis=1)
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-9
    for it in range(iters):
        Xn = proj(X - (M @ X) / L)
        if it % 100 == 0 and np.max(np.abs(Xn - X)) < 1e-14:
            X = Xn
            break
        X = Xn
    vals = np.einsum("ij,ij->j", X, M @ X)
    j = int(np.argmin(vals))
    return float(vals[j]), X[:, j]


def main():
    t0 = time.time()
    reps = {}
    qs = {}
    for n in range(1, 6):
        reps[n] = iso_classes(n)
        qs[n] = [exact_q_edges(n, e) for e in reps[n]]
        print("n", n, "classes", len(reps[n]), "q computed", round(time.time() - t0, 2), flush=True)
    results = []
    worst = []
    for n in (5,):
        for ei, eg in enumerate(reps[n]):
            qG = qs[n][ei]
            for m in (5, 4, 3, 2, 1):
                for fj, fh in enumerate(reps[m]):
                    if m == n and fj < ei:
                        continue
                    qH = qs[m][fj]
                    NG = np.eye(n)
                    NH = np.eye(m)
                    for i, j in eg:
                        NG[i, j] = NG[j, i] = 1
                    for i, j in fh:
                        NH[i, j] = NH[j, i] = 1
                    M = 3 * np.eye(n * m) + 4 * np.kron(NG, NH)
                    M = M / 7.0
                    prod = float(qG * qH)
                    qn, x = q_num(M)
                    ratio = qn / prod
                    rec = {
                        "n": n, "ei": ei, "edges_G": eg,
                        "m": m, "fj": fj, "edges_H": fh,
                        "qG": str(qG), "qH": str(qH),
                        "q_prod_numeric": qn, "ratio": ratio,
                        "violation": bool(qn < prod - 1e-7),
                    }
                    results.append(rec)
                    if rec["violation"]:
                        print("CANDIDATE VIOLATION", rec, flush=True)
                    worst.append((ratio, n, ei, m, fj, qn, prod))
            if ei % 5 == 0:
                print("progress", ei, "/", len(reps[5]), "time", round(time.time() - t0, 1), "min ratio", min(w[0] for w in worst), flush=True)
    worst.sort()
    print("DONE", len(results), "pairs time", round(time.time() - t0, 1), "min ratios", worst[:8], flush=True)
    out = {
        "classes": {str(n): [[list(map(int, e)) for e in reps[n]]] for n in range(1, 6)},
        "q_exact_classes": {str(n): [str(q) for q in qs[n]] for n in range(1, 6)},
        "pairs_tested": len(results),
        "violations": [r for r in results if r["violation"]],
        "min_ratios": worst[:20],
        "results": results,
    }
    if len(sys.argv) > 1:
        open(sys.argv[1], "w").write(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
