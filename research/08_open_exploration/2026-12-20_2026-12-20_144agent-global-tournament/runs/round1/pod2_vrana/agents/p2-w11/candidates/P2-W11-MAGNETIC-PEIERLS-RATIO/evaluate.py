#!/usr/bin/env python3
from __future__ import annotations
import itertools, json, math
import numpy as np

ALPHA_LB = {"Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0, "P3": 2.0, "C4": 2.0, "P6": 3.0,
            "C9": 4.0, "Pet": 4.0, "C5": 2.0, "C7": 3.0, "Cbar7": 2.0,
            "C5_sq": 5.0, "C7_sq": 10.0, "C7_x_Cbar7": 7.0}

def specs():
    def prod(S1, S2):
        return {(a, 0) for a in S1} | {(0, b) for b in S2} | {(a, b) for a in S1 for b in S2}
    return {
        "Kbar_2": ((2,), set()), "Kbar_3": ((3,), set()), "Kbar_4": ((4,), set()),
        "C4": ((4,), {(1,), (3,)}), "C9": ((9,), {(1,), (8,)}),
        "C5": ((5,), {(1,), (4,)}), "C7": ((7,), {(1,), (6,)}),
        "Cbar7": ((7,), {(2,), (3,), (4,), (5,)}),
        "C5_sq": ((5, 5), prod({1, 4}, {1, 4})),
        "C7_sq": ((7, 7), prod({1, 6}, {1, 6})),
        "C7_x_Cbar7": ((7, 7), prod({1, 6}, {2, 3, 4, 5})),
    }

def rep_list(mods, D):
    D = sorted(tuple(d) if isinstance(d, tuple) else (d,) for d in D)
    reps, seen = [], set()
    for d in D:
        if d in seen:
            continue
        nd = tuple((-d[t]) % mods[t] for t in range(len(mods)))
        reps.append(d); seen.add(d); seen.add(nd)
    return reps

def flux_ratio_value(mods, D, nphi=2001):
    n = int(np.prod(mods))
    if not D:
        return float(n)
    reps = rep_list(mods, D)
    ks = [tuple(k) for k in itertools.product(*[range(m) for m in mods])]
    ang = np.array([[2.0 * math.pi * sum(k[t] * d[t] / mods[t] for t in range(len(mods))) for d in reps] for k in ks])
    phis = np.linspace(0.0, math.pi, nphi)
    lam = (2.0 * np.cos(ang[None, :, :] + phis[:, None, None])).sum(axis=2)
    lam0 = lam[:, 0]
    m = lam[:, 1:].min(axis=1)
    valid = (lam0 > m) & (m < 0.0)
    B = n * (-m[valid]) / (lam0[valid] - m[valid])
    return float(B.min())

def path_adj(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A

def petersen_adj():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A

def theta_sdp_value(A, alpha_lb):
    import cvxpy as cp
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    r, c = np.where(np.triu(A, 1))
    if len(r):
        cons.append(X[r, c] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(prob.status)
    return max(float(prob.value), float(alpha_lb))

def compute_values():
    out = {name: flux_ratio_value(mods, D) for name, (mods, D) in specs().items()}
    out["P3"] = theta_sdp_value(path_adj(3), ALPHA_LB["P3"])
    out["P6"] = theta_sdp_value(path_adj(6), ALPHA_LB["P6"])
    out["Pet"] = theta_sdp_value(petersen_adj(), ALPHA_LB["Pet"])
    return {k: out[k] for k in ALPHA_LB}

def main():
    print(json.dumps({"species": "species2", "values": compute_values()}))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
