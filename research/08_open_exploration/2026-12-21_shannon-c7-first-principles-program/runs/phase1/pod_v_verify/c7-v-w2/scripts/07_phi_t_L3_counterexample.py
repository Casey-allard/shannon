#!/usr/bin/env python3
"""c7-v-w2 adversarial search for a strong-product submultiplicativity (L3)
failure of phi_t(G)=1/min_{x in simplex} x^T(I+tA_G)x at t=4/7 (and t=0.6).

A witness is a graph pair (G,H) and an explicit probability vector x on
V(G)xV(H) with  x^T (I+t A_{G boxtimes H}) x < q_t(G) q_t(H),
where q_t(G), q_t(H) are EXACT global minima from support enumeration (n<=12).
This rigorously refutes submultiplicativity at that t.

Also reports exact q_t(G) for small graphs / pairs and SLSQP minima for larger
products (numerical only).
"""
from __future__ import annotations

import itertools
import json
import math
import sys

import numpy as np
from scipy.optimize import minimize

T_STAR = 4.0 / 7.0


def adj_cycle(n):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1.0
    return A


def adj_complete(n):
    return np.ones((n, n)) - np.eye(n)


def adj_empty(n):
    return np.zeros((n, n))


def adj_from_edges(n, es):
    A = np.zeros((n, n))
    for u, v in es:
        A[u, v] = A[v, u] = 1.0
    return A


def adj_strong(A, B):
    MA = np.eye(A.shape[0]) + A
    MB = np.eye(B.shape[0]) + B
    M = np.kron(MA, MB) - np.eye(A.shape[0] * B.shape[0])
    return (M > 0).astype(float)


def q_exact(A, t, tol=1e-10):
    n = A.shape[0]
    Q = np.eye(n) + t * A
    best = float("inf")
    bestx = None
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            S = list(S)
            QS = Q[np.ix_(S, S)]
            if r == 1:
                val = Q[S[0], S[0]]
                if val < best:
                    best = val
                    bestx = np.zeros(n)
                    bestx[S[0]] = 1.0
                continue
            K = np.zeros((r + 1, r + 1))
            K[:r, :r] = QS
            K[:r, r] = -np.ones(r)
            K[r, :r] = np.ones(r)
            rhs = np.zeros(r + 1)
            rhs[r] = 1.0
            try:
                sol = np.linalg.solve(K, rhs)
            except np.linalg.LinAlgError:
                continue
            x = sol[:r]
            if np.any(x <= tol):
                continue
            basis = []
            for j in range(1, r):
                v = np.zeros(r)
                v[0] = -1.0
                v[j] = 1.0
                basis.append(v)
            if basis:
                Bmat = np.array(basis).T
                Ht = Bmat.T @ QS @ Bmat
                ev = np.linalg.eigvalsh(0.5 * (Ht + Ht.T))
                if ev.min() < -1e-9:
                    continue
            xx = np.zeros(n)
            xx[S] = x
            val = float(x @ QS @ x)
            if val < best - 1e-12:
                best = val
                bestx = xx
    return best, bestx


def q_slsqp(A, t, n_starts=40, seed=0, warm=None):
    n = A.shape[0]
    Q = np.eye(n) + t * A
    rng = np.random.default_rng(seed)

    def f(x):
        return float(x @ Q @ x)

    def jac(x):
        return 2.0 * (Q @ x)

    starts = [np.ones(n) / n]
    if warm:
        starts += [w / w.sum() for w in warm]
    for _ in range(n_starts):
        starts.append(rng.dirichlet(np.ones(n) * rng.uniform(0.1, 3.0)))
    for i in range(n):
        e = np.zeros(n)
        e[i] = 1.0
        starts.append(e)
    cons = ({"type": "eq", "fun": lambda x: x.sum() - 1.0},)
    bnds = [(0.0, 1.0)] * n
    best = float("inf")
    bestx = None
    for x0 in starts:
        res = minimize(f, x0, jac=jac, method="SLSQP", bounds=bnds, constraints=cons,
                       options={"ftol": 1e-15, "maxiter": 3000})
        x = np.clip(res.x, 0, None)
        if x.sum() <= 0:
            continue
        x /= x.sum()
        val = f(x)
        if val < best:
            best, bestx = val, x
    return best, bestx


def main():
    out = {}
    t = T_STAR
    C5, C7 = adj_cycle(5), adj_cycle(7)
    K2, K3, K4 = adj_complete(2), adj_complete(3), adj_complete(4)
    E2 = adj_empty(2)
    named = {"C5": C5, "C7": C7, "K2": K2, "K3": K3, "K4": K4, "E2": E2}
    # exact single-graph q for named graphs (n<=7)
    qn = {}
    for k, A in named.items():
        q, x = q_exact(A, t)
        qn[k] = {"q": q, "x": x.tolist()}
        print(f"q_{k}(t=4/7) = {q:.15f}  phi={1/q:.9f}  support={np.nonzero(x>1e-12)[0].tolist()}")

    # targeted pairs, checked with SLSQP; for n_product<=12 also exact
    pairs = [("C5", "C7"), ("C5", "C5"), ("C7", "C7"), ("C5", "K3"), ("C7", "K3"),
             ("C5", "K4"), ("C5", "C7")]
    for a, b in pairs:
        A = named[a]
        B = named[b]
        n = A.shape[0] * B.shape[0]
        P = adj_strong(A, B)
        prod = qn[a]["q"] * qn[b]["q"]
        xa = np.array(qn[a]["x"])
        xb = np.array(qn[b]["x"])
        warm = [np.kron(xa, xb), np.kron(xa, np.ones(len(xb)) / len(xb)),
                np.kron(np.ones(len(xa)) / len(xa), xb)]
        if n <= 12:
            q, x = q_exact(P, t)
            method = "exact-enum"
        else:
            q, x = q_slsqp(P, t, n_starts=60, seed=3, warm=warm)
            method = "SLSQP-multistart"
        ratio = q / prod
        viol = q < prod - 1e-10
        out[f"{a}x{b}"] = {"n": n, "q": q, "phi": 1 / q, "qprod": prod,
                           "ratio_q_over_qprod": ratio, "violation": bool(viol),
                           "method": method}
        print(f"[{a} x {b}] n={n} {method}: q_GH={q:.12f} q_G*q_H={prod:.12f} "
              f"ratio={ratio:.9f} VIOLATION={viol}")

    # ---- randomized small-graph search for L3 violations at t=4/7 and t=0.6 ----
    rng = np.random.default_rng(20261221)
    print("\n-- randomized small-graph L3 search (exact q on product when |V|<=12) --")
    for tt in [T_STAR, 0.6]:
        found = []
        tested = 0
        for trial in range(400):
            n1 = int(rng.integers(1, 5))
            n2 = int(rng.integers(1, 5))
            if n1 * n2 > 12:
                continue
            def rnd(n):
                A = np.zeros((n, n))
                for i in range(n):
                    for j in range(i + 1, n):
                        if rng.random() < 0.5:
                            A[i, j] = A[j, i] = 1.0
                return A
            A, B = rnd(n1), rnd(n2)
            qa, _ = q_exact(A, tt)
            qb, _ = q_exact(B, tt)
            P = adj_strong(A, B)
            qp, _ = q_exact(P, tt)
            tested += 1
            if qp < qa * qb - 1e-10:
                found.append({"n1": n1, "n2": n2, "qA": qa, "qB": qb, "qprod": qa * qb,
                              "qAB": qp, "ratio": qp / (qa * qb),
                              "A": A.astype(int).tolist(), "B": B.astype(int).tolist()})
                if len(found) >= 3:
                    break
        out[f"random_L3_search_t={tt}"] = {"tested": tested, "n_found": len(found),
                                            "examples": found}
        print(f"t={tt}: tested {tested} random pairs, violations found: {len(found)}")
        for ex in found[:3]:
            print("   ", ex["n1"], ex["n2"], "ratio", ex["ratio"])
    with open(sys.argv[1] if len(sys.argv) > 1 else "/dev/stdout", "w") as fh:
        json.dump(out, fh, indent=2)


if __name__ == "__main__":
    main()
