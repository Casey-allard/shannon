#!/usr/bin/env python3
"""Wedge D / D1 : Product-Predicate Collapse checks (KCBS_7 parallel repetition).

d independent KCBS-type exclusivity scenarios with exclusivity graph G compose to the
CO-NORMAL (OR) product G*H (joint events exclusive iff exclusive in SOME coordinate).
  NCHV value  = alpha(G*H) = alpha(G) alpha(H)          (multiplicative -> rate alpha(G))
  quantum     = theta(G*H) = theta(G) theta(H)
Shannon capacity only appears for the STRONG (AND-exclusivity) product G⊠H.
We certify by exact MILP (HiGHS) + SDP (Clarabel) on C_5, C_7, C_7^c, K_{1,3}.
Run:  PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python d1_product_predicate.py
"""
import itertools, json, time
import numpy as np
import cvxpy as cp


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = True
    return A


def compl(A):
    B = ~A
    np.fill_diagonal(B, False)
    return B


def star(k):
    A = np.zeros((k + 1, k + 1), dtype=bool)
    A[0, 1:] = A[1:, 0] = True
    return A


def strong(A, B):
    I_A = A | np.eye(len(A), dtype=bool)
    I_B = B | np.eye(len(B), dtype=bool)
    C = np.kron(I_A, I_B).astype(bool)
    np.fill_diagonal(C, False)
    return C


def conormal(A, B):
    nA, nB = len(A), len(B)
    C = np.kron(A, np.ones((nB, nB), dtype=bool)) | np.kron(np.ones((nA, nA), dtype=bool), B)
    np.fill_diagonal(C, False)
    return C.astype(bool)


def power(A, d, prod):
    P = A
    for _ in range(d - 1):
        P = prod(P, A)
    return P


def alpha(A):
    n = len(A)
    x = cp.Variable(n, boolean=True)
    E = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    cons = [x[i] + x[j] <= 1 for i, j in E]
    prob = cp.Problem(cp.Maximize(cp.sum(x)), cons)
    prob.solve(solver=cp.HIGHS)
    return int(round(prob.value))


def lovasz(A):
    n = len(A)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    cons += [X[i, j] == 0 for i in range(n) for j in range(i + 1, n) if A[i, j]]
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL)
    return float(prob.value)


if __name__ == "__main__":
    t0 = time.time()
    th7 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
    base = {"C5": cycle(5), "C7": cycle(7), "C7c": compl(cycle(7)), "K1_3": star(3)}
    rows = []
    for name, A in base.items():
        a1, t1 = alpha(A), lovasz(A)
        for d in (2, 3) if len(A) <= 7 else (2,):
            if len(A) ** d > 130:  # C_7^{⊠3}=33 is Lean-certified (ShannonC7); edge-ILP on 343v is needlessly slow
                continue
            S = power(A, d, strong)
            Cn = power(A, d, conormal)
            row = dict(graph=name, d=d, alpha1=a1, theta1=t1,
                       alpha_strong=alpha(S), alpha_conormal=alpha(Cn),
                       theta_conormal=lovasz(Cn) if len(Cn) <= 49 else None,
                       theta1_pow=t1 ** d)
            rows.append(row)
            print(row, flush=True)
    # sanity: alpha(G*H)=alpha(G)alpha(H) on all ordered pairs of base graphs
    mixed = []
    for (n1, A), (n2, B) in itertools.product(base.items(), repeat=2):
        if len(A) * len(B) > 64:
            continue
        mixed.append(dict(G=n1, H=n2, alpha_conormal=alpha(conormal(A, B)),
                          prod=alpha(A) * alpha(B), alpha_strong=alpha(strong(A, B))))
    for m in mixed:
        assert m["alpha_conormal"] == m["prod"], m
    print("alpha(G*H)=alpha(G)alpha(H) verified on %d pairs" % len(mixed))
    checks = {
        "C7_conormal_d2_eq_9": any(r["graph"] == "C7" and r["d"] == 2 and r["alpha_conormal"] == 9 for r in rows),
        "C7_strong_d2_eq_10": any(r["graph"] == "C7" and r["d"] == 2 and r["alpha_strong"] == 10 for r in rows),
        "C5_conormal_d3_eq_8_strong_10": any(r["graph"] == "C5" and r["d"] == 3 and r["alpha_conormal"] == 8 and r["alpha_strong"] == 10 for r in rows),
        "K13_conormal_eq_strong_d2": any(r["graph"] == "K1_3" and r["d"] == 2 and r["alpha_conormal"] == r["alpha_strong"] == 9 for r in rows),
        "C7_theta_conormal_d2_eq_theta_sq": any(r["graph"] == "C7" and r["d"] == 2 and abs(r["theta_conormal"] - th7 ** 2) < 1e-5 for r in rows),
        "C5_conormal_d2_eq_4_strong_5": any(r["graph"] == "C5" and r["d"] == 2 and r["alpha_conormal"] == 4 and r["alpha_strong"] == 5 for r in rows),
    }
    print(checks)
    with open(__file__.replace(".py", "_out.json"), "w") as fh:
        json.dump(dict(rows=rows, mixed=mixed, checks=checks, elapsed_s=time.time() - t0), fh, indent=1)
    print("ALL PASS" if all(checks.values()) else "FAIL", "elapsed %.1fs" % (time.time() - t0))
