#!/usr/bin/env python3
"""Scratch: search uniform-point tensor-closure violations of P2-W04-CLOSEDWALK-FCC
on small unlabeled graphs (n<=5)."""
from __future__ import annotations
import itertools, math, sys, time
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

A4, A5 = 3.0, -2.23


def perms(n):
    return list(itertools.permutations(range(n)))


def adj_from_mask(n, mask):
    A = np.zeros((n, n), dtype=bool)
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            if (mask >> k) & 1:
                A[i, j] = A[j, i] = True
            k += 1
    return A


def canonical(n, A, P):
    best = None
    for p in P:
        bits = []
        for i in range(n):
            for j in range(i + 1, n):
                bits.append(bool(A[p[i], p[j]]))
        val = 0
        for b in bits:
            val = (val << 1) | int(b)
        if best is None or val < best:
            best = val
    return best


def all_unlabeled(maxn=5):
    out = []
    for n in range(1, maxn + 1):
        m = n * (n - 1) // 2
        P = perms(n)
        seen = {}
        for mask in range(1 << m):
            A = adj_from_mask(n, mask)
            c = canonical(n, A, P)
            if c not in seen:
                seen[c] = A
        for c, A in sorted(seen.items()):
            out.append((n, A))
    return out


def maximal_cliques(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        best_u = -1
        best_cnt = -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def alpha_milp(A):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    cons = []
    if edges:
        rows = np.zeros((len(edges), n))
        for r, (i, j) in enumerate(edges):
            rows[r, i] = rows[r, j] = 1
        cons = [LinearConstraint(rows, -np.inf, 1)]
    res = milp(c=-np.ones(n), constraints=cons, integrality=np.ones(n), bounds=Bounds(0, 1))
    if not res.success:
        raise RuntimeError(res.message)
    return int(round(-res.fun))


def weights(A):
    n = A.shape[0]
    N = A.astype(float) + np.eye(n)
    c4 = np.round(np.diag(np.linalg.matrix_power(N, 4)), 9)
    c5 = np.round(np.diag(np.linalg.matrix_power(N, 5)), 9)
    return (c4 ** A4) * (c5 ** A5), c4, c5


def c_uniform(A, w):
    n = A.shape[0]
    alpha = alpha_milp(A)
    c_stab = 1.0 / alpha
    cliques = [c for c in maximal_cliques(A) if c]
    m = len(cliques)
    # variables: lambda_0..m-1, c
    cobj = np.zeros(m + 1)
    cobj[-1] = -1.0  # maximize c
    A_ub = []
    b_ub = []
    # sum lambda <= 1
    row = np.zeros(m + 1)
    row[:m] = 1.0
    A_ub.append(row)
    b_ub.append(1.0)
    # c/w_v - sum_{C ni v} lambda_C <= 0
    for v in range(n):
        row = np.zeros(m + 1)
        row[-1] = 1.0 / w[v]
        for j, C in enumerate(cliques):
            if v in C:
                row[j] = -1.0
        A_ub.append(row)
        b_ub.append(0.0)
    res = linprog(cobj, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(0, None)] * m + [(0, None)], method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    c_q = float(res.x[-1])
    c = min(c_stab, c_q)
    return c, c_q, c_stab, alpha, len(cliques)


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def main():
    t0 = time.time()
    graphs = all_unlabeled(5)
    print("unlabeled graphs n<=5:", len(graphs), "time", time.time() - t0)
    data = []
    for idx, (n, A) in enumerate(graphs):
        w, c4, c5 = weights(A)
        c, c_q, c_st, alpha, ncl = c_uniform(A, w)
        data.append({"idx": idx, "n": n, "A": A, "w": w, "c": c, "cq": c_q, "cst": c_st,
                     "alpha": alpha, "ncl": ncl,
                     "phi": 1.0 / c, "dominant": "STAB" if c_st <= c_q + 1e-12 else "QSTAB"})
    print("STAB-dominant graphs:", sum(1 for x in data if x["dominant"] == "STAB"))
    for x in data:
        if x["dominant"] == "STAB":
            print("  STAB dominant n=%d idx=%d alpha=%d phi=%.6f cq=%.6f cst=%.6f" %
                  (x["n"], x["idx"], x["alpha"], x["phi"], x["cq"], x["cst"]))
    # find supermultiplicative alpha among STAB-dominant pairs and all pairs uniform violation
    bad = []
    for a in range(len(data)):
        for b in range(a, len(data)):
            x, y = data[a], data[b]
            Aprod = strong_product(x["A"], y["A"])
            ap = alpha_milp(Aprod)
            mass = ap * x["c"] * y["c"]
            if mass > 1 + 1e-9:
                bad.append((mass, x["idx"], y["idx"], x["n"], y["n"], x["alpha"], y["alpha"], ap,
                            x["dominant"], y["dominant"], x["phi"], y["phi"]))
    bad.sort(reverse=True)
    print("uniform violations found:", len(bad))
    for row in bad[:20]:
        print("  mass=%.9f G idx%d(n%d,dom%s,phi%.5f) H idx%d(n%d,dom%s,phi%.5f) alphas %d,%d -> %d" %
              (row[0], row[1], row[3], row[8], row[10], row[2], row[4], row[9], row[11], row[5], row[6], row[7]))
    # save graph edge lists for top witness
    for row in bad[:5]:
        idx = row[1]
        n, A = graphs[idx]
        edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
        print("G edges", edges, "idx", idx)
        idx2 = row[2]
        n2, A2 = graphs[idx2]
        print("H edges", [(i, j) for i in range(n2) for j in range(i + 1, n2) if A2[i, j]], "idx", idx2)
    print("total time", time.time() - t0)


if __name__ == "__main__":
    main()
