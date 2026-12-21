#!/usr/bin/env python3
"""c7-v-w2 deeper search for a strong-product submultiplicativity failure of
phi_t at t=4/7 (and, for contrast, t=0.6 where failure is guaranteed by
phi(C7)<Theta_lo).

For a witness pair (G,H): q_t(G), q_t(H) are EXACT via support enumeration
(n<=6 each); then SLSQP multistart on the product finds a probability vector x
with x^T(I+t A_{G boxtimes H})x < q_t(G) q_t(H), which rigorously refutes L3.
Also tests structured pairs with larger graphs (C5^n, C7^n).
"""
from __future__ import annotations

import itertools
import json
import math
import sys

import numpy as np
from scipy.optimize import minimize


def adj_from_edges(n, es):
    A = np.zeros((n, n))
    for u, v in es:
        A[u, v] = A[v, u] = 1.0
    return A


def adj_cycle(n):
    return adj_from_edges(n, [(i, (i + 1) % n) for i in range(n)])


def adj_complete(n):
    return np.ones((n, n)) - np.eye(n)


def adj_empty(n):
    return np.zeros((n, n))


def adj_strong(A, B):
    MA = np.eye(A.shape[0]) + A
    MB = np.eye(B.shape[0]) + B
    M = np.kron(MA, MB) - np.eye(A.shape[0] * B.shape[0])
    return (M > 0).astype(float)


def adj_power(A, k):
    out = A
    for _ in range(k - 1):
        out = adj_strong(out, A)
    return out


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


def q_slsqp(A, t, n_starts=12, seed=0, warm=None):
    n = A.shape[0]
    Q = np.eye(n) + t * A
    rng = np.random.default_rng(seed)

    def f(x):
        return float(x @ Q @ x)

    def jac(x):
        return 2.0 * (Q @ x)

    starts = [np.ones(n) / n]
    if warm is not None:
        starts += warm
    for _ in range(n_starts):
        starts.append(rng.dirichlet(np.ones(n) * rng.uniform(0.05, 1.0)))
    cons = ({"type": "eq", "fun": lambda x: x.sum() - 1.0},)
    bnds = [(0.0, 1.0)] * n
    best = float("inf")
    bestx = None
    for x0 in starts:
        res = minimize(f, x0, jac=jac, method="SLSQP", bounds=bnds, constraints=cons,
                       options={"ftol": 1e-14, "maxiter": 1000})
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
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    K2, K3, K4, K5 = (adj_complete(k) for k in (2, 3, 4, 5))
    E2 = adj_empty(2)

    for tt in [4.0 / 7.0, 0.6]:
        res = {"random_pairs": [], "structured": []}
        # exact singles
        q_ex = {}
        def qex(A):
            key = A.tobytes()
            if key not in q_ex:
                q_ex[key] = q_exact(A, tt)
            return q_ex[key]

        rng = np.random.default_rng(12345 + int(tt * 1000))
        found = 0
        tested = 0
        trials = 140
        for trial in range(trials):
            n1 = int(rng.integers(2, 6))
            n2 = int(rng.integers(2, 6))
            if n1 * n2 > 25:
                continue

            def rnd(n):
                A = np.zeros((n, n))
                for i in range(n):
                    for j in range(i + 1, n):
                        if rng.random() < 0.45:
                            A[i, j] = A[j, i] = 1.0
                return A

            A, B = rnd(n1), rnd(n2)
            qA, xA = qex(A)
            qB, xB = qex(B)
            P = adj_strong(A, B)
            warm = [np.kron(xA, xB), np.kron(xA, np.ones(n2) / n2),
                    np.kron(np.ones(n1) / n1, xB)]
            # also basis-ish starts at uniform supports of product of supports
            qP, xP = q_slsqp(P, tt, n_starts=8, seed=trial, warm=warm)
            tested += 1
            if qP < qA * qB - 1e-9:
                found += 1
                res["random_pairs"].append({
                    "n1": n1, "n2": n2, "qA": qA, "qB": qB, "qprod": qA * qB,
                    "qAB_candidate": qP, "ratio": qP / (qA * qB),
                    "A": A.astype(int).tolist(), "B": B.astype(int).tolist(),
                    "x": xP.tolist()})
                print(f"t={tt}: VIOLATION found: n=({n1},{n2}) ratio={qP/(qA*qB):.9f}")
                if found >= 4:
                    break
        res["random_summary"] = {"tested": tested, "found": found}
        print(f"t={tt}: random pairs tested={tested}, violations={found}")

        # structured pairs with larger graphs (SLSQP on product, candidate only)
        struct = []
        for nameG, A, nameH, B in [
            ("C5", C5, "K5", K5), ("C5^2", adj_power(C5, 2), "C5", C5),
            ("C7", C7, "K5", K5), ("C7^2", adj_power(C7, 2), "C7", C7),
            ("C7^2", adj_power(C7, 2), "K2", K2), ("C5", C5, "C7", C7),
        ]:
            P = adj_strong(A, B)
            if len(P) > 140:
                struct.append({"G": nameG, "H": nameH, "n": len(P), "skipped": "too large for SLSQP"})
                continue
            if len(A) <= 12 and len(B) <= 12:
                qA, _ = qex(A)
                qB, _ = qex(B)
                exact = True
            else:
                qA = None
                qB = None
                exact = False
            qP, _ = q_slsqp(P, tt, n_starts=6, seed=77)
            rec = {"G": nameG, "H": nameH, "n": len(P), "qGH_candidate": qP, "exact_singles": exact}
            if exact:
                rec.update({"qG": qA, "qH": qB, "qprod": qA * qB,
                            "ratio": qP / (qA * qB), "VIOLATION": bool(qP < qA * qB - 1e-9)})
            struct.append(rec)
            print(f"t={tt}: [{nameG} x {nameH}] n={len(P)} qGH={qP:.12f} "
                  + (f"qprod={qA*qB:.12f} ratio={qP/(qA*qB):.9f} VIOL={qP<qA*qB-1e-9}" if exact else "(numeric only)"))
        res["structured"] = struct
        out[f"t={tt}"] = res

    with open(sys.argv[1] if len(sys.argv) > 1 else "/dev/stdout", "w") as fh:
        json.dump(out, fh, indent=2)


if __name__ == "__main__":
    main()
