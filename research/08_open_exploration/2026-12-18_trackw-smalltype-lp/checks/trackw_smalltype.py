#!/usr/bin/env python3
"""Track W small-type check on C5^n.

Computes for P=(2,1,1,1,1)/6 and P=(2,2,1,1,1)/7 (and uniform calibration):
  * Marton's lambda(C5,P) via the theta-body SDP (H22-001 formula).
  * The exact-type Lovasz theta of G=C5^{box n}[T_P], using the S_n orbital
    reduction of the theta SDP (the orbital algebra is non-commutative, so this
    is an SDP, not a scalar Delsarte LP).
  * The natural "type margin" Delsarte LP over difference-type variables
    (same q=5 Krawtchouk matrix as Q-psi) plus a 5x5 average letter-pair margin
    with row/column sums P, minimizing the diagonal type a_0 = 1/M.
  * The unweighted D5 wr S_n-symmetrised Delsarte LP calibration 5^{n/2},
    n=1..7.

Requires: numpy, scipy, cvxpy (CLARABEL, SCS).  Numerical, not exact algebra.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert"))
from qpsi_lib import build_K, edge_mask  # noqa: E402

OUT = HERE / "trackw_smalltype_results.json"
PENT = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]


# ---------- Marton lambda via theta-body SDP (H22-001 formula) ----------
def marton_lambda(P):
    P = np.asarray(P, float)
    P = P / P.sum()
    n = len(P)
    Y = cp.Variable((n + 1, n + 1), symmetric=True)
    x = cp.hstack([Y[i + 1, i + 1] for i in range(n)])
    cons = [Y >> 0, Y[0, 0] == 1]
    cons += [Y[0, i + 1] == Y[i + 1, i + 1] for i in range(n)]
    cons += [Y[i + 1, j + 1] == 0 for i in range(n) for j in range(i + 1, n)
             if (i, j) in PENT or (j, i) in PENT]
    prob = cp.Problem(cp.Maximize(P @ cp.log(x)), cons)
    prob.solve(solver="CLARABEL")
    H = -float(np.sum(P[P > 0] * np.log(P[P > 0])))
    return H + float(prob.value), prob.status


# ---------- unweighted Delsarte LP for C5^n ----------
def delsarte_unweighted(n):
    ex = build_K(n, q=5, exact=False)
    ty, N, K = ex["types"], ex["N"], ex["K"]
    phi = K / N[:, None]
    em = edge_mask(ty, q=5)
    i0 = ty.index((n, 0, 0))
    rows = [m for m in range(len(ty)) if m != i0]
    A_ub = -phi[rows]
    b_ub = np.zeros(len(rows))
    A_eq = np.eye(len(ty))[i0][None, :]
    b_eq = np.array([1.0])
    bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(len(ty))]
    r = linprog(-np.ones(len(ty)), A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                bounds=bounds, method="highs")
    return float(-r.fun), int(r.status)


# ---------- naive average-type-margin Delsarte LP ----------
def type_margin_lp(n, P):
    """Variables C_t (difference-type probability) and R_ab (5x5 average joint
    letter-pair matrix).  Constraints: sum C=1; R has row/col sums P; the
    distance-category marginal of C equals that of R; Delsarte phi.C>=0;
    edge types C_t=0.  Minimize C_(n,0,0), so the returned bound is 1/C0.
    """
    P = np.asarray(P, float)
    P = P / P.sum()
    ex = build_K(n, q=5, exact=False)
    ty, N, K = ex["types"], ex["N"], ex["K"]
    phi = K / N[:, None]
    em = edge_mask(ty, q=5)
    T = len(ty)
    i0 = ty.index((n, 0, 0))
    cnt = np.array([[t[0], t[1], t[2]] for t in ty], float)
    nv = T + 25
    Aeq, beq = [], []
    r = np.zeros(nv); r[:T] = 1.0; Aeq.append(r); beq.append(1.0)
    for a in range(5):
        r = np.zeros(nv); r[T + a * 5:T + (a + 1) * 5] = 1.0; Aeq.append(r); beq.append(P[a])
        r = np.zeros(nv); r[T + a::5] = 1.0; Aeq.append(r); beq.append(P[a])
    for c in range(3):
        r = np.zeros(nv); r[:T] = cnt[:, c] / n
        for a in range(5):
            for b in range(5):
                if min((a - b) % 5, (b - a) % 5) == c:
                    r[T + a * 5 + b] -= 1.0
        Aeq.append(r); beq.append(0.0)
    Aeq = np.array(Aeq); beq = np.array(beq)
    A_ub, b_ub = [], []
    for m in range(T):
        if m == i0:
            continue
        r = np.zeros(nv); r[:T] = -phi[m]; A_ub.append(r); b_ub.append(0.0)
    bounds = [(0.0, None)] * nv
    for t in range(T):
        if em[t]:
            bounds[t] = (0.0, 0.0)
    c = np.zeros(nv); c[i0] = 1.0
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  A_eq=Aeq, b_eq=beq, bounds=bounds, method="highs")
    if res.status != 0:
        return None, int(res.status)
    return float(1.0 / res.x[i0]), 0


# ---------- fixed-type theta SDP via S_n orbit algebra ----------
def words_type(P):
    arr = []
    for i, c in enumerate(P):
        arr += [i] * c
    return sorted(set(itertools.permutations(arr)))


def orbital_data(ws, q=5):
    N = len(ws)
    maps = {}
    orb = np.empty((N, N), dtype=np.int32)
    for i, x in enumerate(ws):
        for j, y in enumerate(ws):
            M = np.zeros((q, q), dtype=np.int8)
            for a, b in zip(x, y):
                M[a, b] += 1
            t = tuple(M.ravel())
            if t not in maps:
                maps[t] = len(maps)
            orb[i, j] = maps[t]
    K = len(maps)
    rev = {}
    for t, k in maps.items():
        M = np.array(t).reshape(q, q)
        rev[k] = maps[tuple(M.T.ravel())]
    seen = set(); basis = []
    for k in range(K):
        if k in seen:
            continue
        l = rev[k]; seen.add(k); seen.add(l); basis.append((k, l))
    masks, sizes, edges = [], [], []
    for k, l in basis:
        mask = (orb == k) | (orb == l)
        masks.append(mask.astype(float)); sizes.append(int(mask.sum()))
        i, j = np.argwhere(orb == k)[0]
        x, y = ws[i], ws[j]
        e = (x != y) and all(min((a - b) % q, (b - a) % q) <= 1 for a, b in zip(x, y))
        edges.append(e)
    return masks, sizes, edges


def fixed_type_theta(n, P, eps=1e-5):
    ws = words_type(P)
    N = len(ws)
    masks, sizes, edges = orbital_data(ws)
    x = cp.Variable(len(masks))
    X = 0
    for k in range(len(masks)):
        X = X + x[k] * masks[k]
    diag = [k for k, M in enumerate(masks) if M.diagonal().sum() > 0.5]
    cons = [X >> 0, x[diag[0]] == 1.0 / N] + \
           [x[k] == 0 for k, e in enumerate(edges) if e]
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    t0 = time.time()
    prob.solve(solver="SCS", eps_abs=eps, eps_rel=eps, max_iters=20000, verbose=False)
    return float(prob.value), prob.status, time.time() - t0, len(masks), N


def main():
    out = {"theta_c5": float(math.sqrt(5)), "results": {}}
    out["unweighted_delsarte"] = {}
    for n in range(1, 8):
        v, st = delsarte_unweighted(n)
        out["unweighted_delsarte"][str(n)] = {"value": v, "status": st,
                                               "sqrt5_pow_n": float(5 ** (n / 2))}
        print("delsarte n", n, v, "sqrt5^n", 5 ** (n / 2), flush=True)

    for n, P in [(6, (2, 1, 1, 1, 1)), (7, (2, 2, 1, 1, 1))]:
        lam, st = marton_lambda(P)
        th, thst, tsec, nb, N = fixed_type_theta(n, P)
        mrg, mrgst = type_margin_lp(n, P)
        d = {
            "P": list(P), "type": [x / n for x in P],
            "lambda": lam, "exp_n_lambda": float(math.exp(n * lam)),
            "marton_status": st,
            "fixed_type_theta": th,
            "fixed_type_theta_root": th ** (1 / n),
            "fixed_type_theta_status": thst,
            "fixed_type_theta_seconds": tsec,
            "fixed_type_theta_Sn_orbit_basis": nb,
            "type_class_size": N,
            "type_margin_delsarte_lp": mrg,
            "type_margin_status": mrgst,
            "theta_over_marton": th / math.exp(n * lam),
        }
        out["results"][str(n)] = d
        print("n", n, d, flush=True)
    out["notes"] = [
        "theta: S_n-invariant theta SDP, SCS; numerical, integer-looking 45.0000 and 104.9995.",
        "type-margin Delsarte LP: naive average-margin LP; equals the unweighted Delsarte value 5^{n/2}; it does not see P.",
        "Vrana Prop 3.4: lim (1/n) log theta(C5^{box n}[T_P]) = F_theta(C5,P) = lambda(C5,P).",
    ]
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
