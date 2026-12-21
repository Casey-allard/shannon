#!/usr/bin/env python3
"""Exploratory reduced SDPs for the m-message frame / beta problem on C7^2.

Two relaxations of the rank-one-per-site frame ansatz
    W_i in C^{49 x r},  W_i = Q_i diag(lam),  Q_i^* Q_i = I_r,
    M o (W_i W_j^*) = 0  (i != j),  sum_a lam_a^2 = 1
(and of the general beta ensemble) after S_m x Aut(C7^2) averaging:

  (R1) 'twirled Shor / row-Gram' relaxation in variables (A,B):
       Y = [A B ...; B A ...] >= 0  (m x m block matrix, 49x49 blocks),
       M o B = 0, Tr A = 1/m.  With S_m invariance, Y>=0 <=>
       A+(m-1)B >= 0 and A-B >= 0.  Feasible set is independent of r.

  (R2) 'Hilbert-Schmidt Gram' (noncommutative Gram) relaxation in (P,Q):
       P_{uv} = Tr(beta_i^u beta_i^v),  Q_{uv} = Tr(beta_i^u beta_j^v) (i!=j).
       G = [P Q ...; Q P ...] >= 0, Q=0 on confusable pairs, P,Q >= 0
       entrywise, (P-Q) 1 = 0 (common sum rho).

Both are averaged over Aut(C7^2), so P,Q,A,B are 10-orbit invariant symmetric
49x49 matrices (only 10/7 free orbit values).  This script is exploratory;
dev-time only, final scripts are separate.
"""
import itertools
import json
import sys
import time

import numpy as np
import cvxpy as cp

N = 7
VERT = [(i, j) for i in range(N) for j in range(N)]
NV = 49


def confusable(a, b):
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


M = np.array([[1.0 if confusable(VERT[u], VERT[v]) else 0.0
               for v in range(NV)] for u in range(NV)])
assert int(M.sum()) == 49 * 9


def cdist(a, b):
    d = abs((a - b) % 7)
    return min(d, 7 - d)


def orb_of(u, v):
    """Orbit label of ordered pair (u,v) under Aut(C7^2): sorted abs
    coordinate differences in {0,1,2,3}."""
    du = VERT[u]
    dv = VERT[v]
    a = cdist(du[0], dv[0])
    b = cdist(du[1], dv[1])
    return tuple(sorted((a, b)))


ORBITS = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
CONF_ORBITS = {(0, 0), (0, 1), (1, 1)}   # cyclic distance <=1 in both coords

orb_index = {o: k for k, o in enumerate(ORBITS)}
PAIR_ORB = np.zeros((NV, NV), dtype=int)
for u in range(NV):
    for v in range(NV):
        PAIR_ORB[u, v] = orb_index[orb_of(u, v)]
assert set(PAIR_ORB.flatten().tolist()) == set(range(10))
# confusable mask agrees with orbits
for u in range(NV):
    for v in range(NV):
        assert (M[u, v] > 0) == (ORBITS[PAIR_ORB[u, v]] in CONF_ORBITS)


def mat_from_orbits(vals):
    X = np.zeros((NV, NV))
    for u in range(NV):
        for v in range(NV):
            X[u, v] = vals[PAIR_ORB[u, v]]
    return X


def solve_hs_gram(m, objective="feas", verbose=False):
    """R2: HS-Gram relaxation, Aut-invariant, S_m-invariant."""
    P = cp.Variable((10,), name="P")
    Q = cp.Variable((10,), name="Q")
    Pmat = cp.Constant(np.zeros((NV, NV)))
    # build via linear combination (cvxpy expression)
    Pmat = sum(P[k] * cp.Constant(mat_from_orbits(np.eye(10)[k]))
               for k in range(10))
    Qmat = sum(Q[k] * cp.Constant(mat_from_orbits(np.eye(10)[k]))
               for k in range(10))
    cons = [Pmat - Qmat >> 0, Pmat + (m - 1) * Qmat >> 0]
    # Q zero on confusable orbits
    for k, o in enumerate(ORBITS):
        if o in CONF_ORBITS:
            cons.append(Q[k] == 0)
    # entrywise nonnegativity
    cons.append(P >= 0)
    cons.append(Q >= 0)
    # common row sum
    r = np.ones(NV)
    cons.append(((Pmat - Qmat) @ r) == 0)
    if objective == "feas":
        obj = cp.Minimize(0)
    elif objective == "maxP":
        obj = cp.Maximize(cp.sum(P))
    elif objective == "minP":
        obj = cp.Minimize(cp.sum(P))
    elif objective == "maxQ":
        obj = cp.Maximize(cp.sum(Q))
    elif objective == "minQ":
        obj = cp.Minimize(cp.sum(Q))
    else:
        raise ValueError(objective)
    prob = cp.Problem(obj, cons)
    t0 = time.time()
    val = prob.solve(solver=cp.CLARABEL, verbose=verbose)
    out = {"relax": "hs_gram", "m": m, "objective": objective,
           "status": str(prob.status), "value": None if val is None else float(val),
           "time": time.time() - t0}
    if P.value is not None:
        out["P_orbits"] = [float(x) for x in P.value]
        out["Q_orbits"] = [float(x) for x in Q.value]
    return out


def solve_twirled_shor(m, objective="feas", verbose=False):
    """R1: twirled Shor / row-Gram relaxation, Aut-invariant, S_m-invariant."""
    A = cp.Variable((10,), name="A")
    B = cp.Variable((10,), name="B")
    Amat = sum(A[k] * cp.Constant(mat_from_orbits(np.eye(10)[k]))
               for k in range(10))
    Bmat = sum(B[k] * cp.Constant(mat_from_orbits(np.eye(10)[k]))
               for k in range(10))
    cons = [Amat - Bmat >> 0, Amat + (m - 1) * Bmat >> 0]
    for k, o in enumerate(ORBITS):
        if o in CONF_ORBITS:
            cons.append(B[k] == 0)
    # Trace(A) = 1/m  (S_m-averaged trace per diagonal block)
    trA = sum(A[k] * float((PAIR_ORB == k).sum()) for k in range(10))
    cons.append(trA == 1.0 / m)
    if objective == "feas":
        obj = cp.Minimize(0)
    elif objective == "minB":
        obj = cp.Minimize(cp.sum(B))
    elif objective == "maxB":
        obj = cp.Maximize(cp.sum(B))
    elif objective == "minA":
        obj = cp.Minimize(cp.sum(A))
    elif objective == "maxA":
        obj = cp.Maximize(cp.sum(A))
    else:
        raise ValueError(objective)
    prob = cp.Problem(obj, cons)
    t0 = time.time()
    val = prob.solve(solver=cp.CLARABEL, verbose=verbose)
    out = {"relax": "twirled_shor", "m": m, "objective": objective,
           "status": str(prob.status), "value": None if val is None else float(val),
           "time": time.time() - t0}
    if A.value is not None:
        out["A_orbits"] = [float(x) for x in A.value]
        out["B_orbits"] = [float(x) for x in B.value]
    return out


if __name__ == "__main__":
    np.set_printoptions(precision=4, suppress=True)
    print("orbits:", ORBITS)
    print("confusable orbits:", CONF_ORBITS)
    for m in (9, 10, 11, 12, 20):
        for rel, fn in (("hs_gram", solve_hs_gram), ("twirled_shor", solve_twirled_shor)):
            try:
                out = fn(m, objective="feas")
                print(f"m={m:2d} {rel:12s} feas: {out['status']:20s} t={out['time']:.2f}s")
            except Exception as e:
                print(f"m={m:2d} {rel:12s} ERROR {type(e).__name__}: {e}")
    print("\nHS-Gram objectives m=11:")
    for obj in ("maxP", "minP", "maxQ", "minQ"):
        try:
            out = solve_hs_gram(11, objective=obj)
            print(obj, out["status"], out["value"], "time", round(out["time"], 2))
            if "P_orbits" in out:
                print("  P", np.round(out["P_orbits"], 5))
                print("  Q", np.round(out["Q_orbits"], 5))
        except Exception as e:
            print(obj, "ERROR", type(e).__name__, e)
    print("\nTwirled Shor objectives m=11:")
    for obj in ("minB", "maxB", "minA", "maxA"):
        try:
            out = solve_twirled_shor(11, objective=obj)
            print(obj, out["status"], out["value"], "time", round(out["time"], 2))
            if "A_orbits" in out:
                print("  A", np.round(out["A_orbits"], 5))
                print("  B", np.round(out["B_orbits"], 5))
        except Exception as e:
            print(obj, "ERROR", type(e).__name__, e)
