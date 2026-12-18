#!/usr/bin/env python3
"""verify_matrix_delsarte.py

Numerical checks for seats/matrix-delsarte.md (C7 founding laboratory).

What this checks
----------------
1. Scalar Delsarte primal/dual LP on C5, C7, C7^2 (abelian Cayley groups)
   and on G27 (SRG(27,10,1,5) association scheme).  All values equal vartheta.
2. Matrix-valued (operator-valued) Delsarte dual SDP with Loewner order:
      min 1 + Tr(F(0))/d  s.t.  Fhat(chi) >= 0,  F(x) <= -I_d
      for allowed nonzero differences x.
   The theorem in the seat says this optimum equals the scalar Delsarte
   optimum for every d.  Tested on C5, C7 (d=1,2,3), C7^2 (d=2,3),
   G27 (d=1,2,3).
3. Matrix-valued autocorrelation primal SDP (matrix weights with
   W(0)=I_d, W(d)=0 on the forbidden box, W(x)>=0, What>=0); tested
   on C5, C7 (d=1,2) and C7^2 (d=2).
4. The block-PSD theta-SDP escape test:
      max <J,X>  s.t. X>=0 (block PSD on |V| x |V| blocks of size d),
      Tr X=1, X_{ij}=0 on graph edges.
   Numerically equals d * vartheta(G) on every tested graph, i.e. the
   escape is in the wrong direction (a factor d worse).  Tested d=1,2,3 on
   C5, C7 and d=1,2 on G27, plus d=2 on C7^2.

Requires: numpy, scipy, cvxpy, clarabel.
Run:  python3 -m venv /tmp/mds_venv
      /tmp/mds_venv/bin/pip install numpy scipy cvxpy clarabel
      /tmp/mds_venv/bin/python -B verify_matrix_delsarte.py --json results.json

All numbers are floating point solver outputs (calibrated with tolerances);
they are not exact certificates.  The reductions proved in the seat are exact.
"""
import argparse
import itertools
import json
import math
import time

import numpy as np
from scipy.optimize import linprog
import cvxpy as cp

THETA5 = math.sqrt(5.0)
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TOL = 2.0e-5


def sign_classes(q, n):
    """Classes of G = Z_q^n under x ~ -x, with zero class first."""
    els = list(itertools.product(range(q), repeat=n))
    seen = set()
    cls = []
    mult = []
    for x in els:
        if x in seen:
            continue
        neg = tuple((-v) % q for v in x)
        seen.add(x)
        seen.add(neg)
        cls.append(x)
        mult.append(1 if all(v == 0 for v in x) else 2)
    forb = []
    for i, x in enumerate(cls):
        if any(v != 0 for v in x) and all(min(v, q - v) <= 1 for v in x):
            forb.append(i)
    return els, cls, np.asarray(mult, dtype=float), forb


def cos_rows(els, cls, mult, q, n):
    """Rows k and columns i: multiplicities times cos(2pi k.cls[i]/q)."""
    A = np.zeros((len(els), len(cls)))
    for ki, k in enumerate(els):
        for i, c in enumerate(cls):
            A[ki, i] = mult[i] * math.cos(
                2.0 * math.pi * sum(k[j] * c[j] for j in range(n)) / q
            )
    return A


def scalar_primal(q, n):
    els, cls, mult, forb = sign_classes(q, n)
    nv = len(cls)
    A = cos_rows(els, cls, mult, q, n)
    c = -mult.copy()
    Aeq = np.zeros((1, nv))
    Aeq[0, 0] = 1.0
    bounds = [(0.0, None)] * nv
    bounds[0] = (1.0, 1.0)
    for i in forb:
        bounds[i] = (0.0, 0.0)
    res = linprog(c, A_ub=-A, b_ub=np.zeros(len(els)),
                  A_eq=Aeq, b_eq=[1.0], bounds=bounds, method="highs")
    if not res.success:
        raise RuntimeError("scalar primal LP failed: " + str(res.message))
    return float(-res.fun), np.asarray(res.x)


def scalar_dual(q, n):
    els, cls, mult, forb = sign_classes(q, n)
    nv = len(cls)
    A = cos_rows(els, cls, mult, q, n)
    c = np.zeros(nv)
    c[0] = 1.0
    bounds = [(None, None)] * nv
    for i in range(1, nv):
        if i not in forb:
            bounds[i] = (None, -1.0)
    res = linprog(c, A_ub=-A, b_ub=np.zeros(len(els)),
                  bounds=bounds, method="highs")
    if not res.success:
        raise RuntimeError("scalar dual LP failed: " + str(res.message))
    return float(1.0 + res.fun), np.asarray(res.x)


def matrix_dual(q, n, d):
    """Trace-objective matrix Delsarte dual SDP (Loewner order)."""
    els, cls, mult, forb = sign_classes(q, n)
    nv = len(cls)
    A = cos_rows(els, cls, mult, q, n)
    I = np.eye(d)
    F = [cp.Variable((d, d), symmetric=True) for _ in range(nv)]
    cons = []
    for ki in range(len(els)):
        H = F[0]
        for i in range(1, nv):
            if A[ki, i] != 0.0:
                H = H + A[ki, i] * F[i]
        cons.append(H >> 0)
    for i in range(1, nv):
        if i not in forb:
            cons.append(F[i] << -I)
    prob = cp.Problem(cp.Minimize(1.0 + cp.trace(F[0]) / d), cons)
    prob.solve(solver="CLARABEL")
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError("matrix dual SDP status " + str(prob.status))
    F0 = np.asarray(F[0].value, dtype=float)
    eigmin = float(np.linalg.eigvalsh(F0)[0])
    return {
        "value": float(prob.value),
        "status": prob.status,
        "F0_min_eig": eigmin,
        "one_plus_lambda_min_F0": float(1.0 + eigmin),
    }


def matrix_primal(q, n, d):
    """Matrix autocorrelation primal SDP, per-dimension objective."""
    els, cls, mult, forb = sign_classes(q, n)
    nv = len(cls)
    A = cos_rows(els, cls, mult, q, n)
    I = np.eye(d)
    W = [cp.Variable((d, d), symmetric=True) for _ in range(nv)]
    cons = [W[0] == I]
    for i in forb:
        cons.append(W[i] == 0)
    for i in range(1, nv):
        if i not in forb:
            cons.append(W[i] >> 0)
    for ki in range(len(els)):
        H = W[0]
        for i in range(1, nv):
            if A[ki, i] != 0.0:
                H = H + A[ki, i] * W[i]
        cons.append(H >> 0)
    obj = 0.0
    for i in range(nv):
        obj = obj + mult[i] * cp.trace(W[i]) / d
    prob = cp.Problem(cp.Maximize(obj), cons)
    prob.solve(solver="CLARABEL")
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError("matrix primal SDP status " + str(prob.status))
    return {"value": float(prob.value), "status": prob.status}


def cycle_adj(q):
    A = np.zeros((q, q))
    for i in range(q):
        A[i, (i + 1) % q] = 1.0
        A[(i + 1) % q, i] = 1.0
    return A


def c7sq_adj():
    els = list(itertools.product(range(7), repeat=2))
    N = len(els)
    A = np.zeros((N, N))
    for i in range(N):
        for j in range(N):
            if i == j:
                continue
            if all((els[i][t] - els[j][t]) % 7 in (0, 1, 6) for t in range(2)):
                A[i, j] = 1.0
    return A


def build_g27():
    """G27 = complement of Schlafli = SRG(27,10,1,5), as in calibration_suite."""
    verts = ([("a", i) for i in range(6)]
             + [("b", i) for i in range(6)]
             + [("c", i, j) for i in range(6) for j in range(i + 1, 6)])

    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tv in ("a", "b") and tu == "c":
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27))
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1.0
    assert np.all(A.sum(axis=1) == 10.0)
    return A


def scalar_dual_g27():
    # SRG eigenvalues of A: 10 (mult 1), 1 (mult 20), -5 (mult 6).
    # A2=J-I-A has eigenvalues 16, -2, 4 on those eigenspaces.
    # Dual LP: min 1+f0, fhat_j >= 0, f_x <= -1 for nonedges (class 2).
    A = np.array([[-1.0, -10.0, -16.0],
                  [-1.0, -1.0, 2.0],
                  [-1.0, 5.0, -4.0]])
    res = linprog(np.array([1.0, 0.0, 0.0]),
                  A_ub=A, b_ub=np.zeros(3),
                  bounds=[(None, None), (None, None), (None, -1.0)],
                  method="highs")
    if not res.success:
        raise RuntimeError("G27 scalar dual LP failed")
    return float(1.0 + res.fun), np.asarray(res.x)


def matrix_dual_g27(d):
    F0 = cp.Variable((d, d), symmetric=True)
    F1 = cp.Variable((d, d), symmetric=True)
    F2 = cp.Variable((d, d), symmetric=True)
    I = np.eye(d)
    cons = [F0 + 10.0 * F1 + 16.0 * F2 >> 0,
            F0 + F1 - 2.0 * F2 >> 0,
            F0 - 5.0 * F1 + 4.0 * F2 >> 0,
            F2 << -I]
    prob = cp.Problem(cp.Minimize(1.0 + cp.trace(F0) / d), cons)
    prob.solve(solver="CLARABEL")
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError("G27 matrix dual SDP status " + str(prob.status))
    F0v = np.asarray(F0.value, dtype=float)
    return {"value": float(prob.value), "status": prob.status,
            "F0_min_eig": float(np.linalg.eigvalsh(F0v)[0]),
            "one_plus_lambda_min_F0": float(1.0 + np.linalg.eigvalsh(F0v)[0])}


def block_theta(adj, d):
    N = adj.shape[0]
    m = N * d
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(N):
        for j in range(i + 1, N):
            if adj[i, j] != 0.0:
                cons.append(X[i * d:(i + 1) * d, j * d:(j + 1) * d] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL")
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError("block theta SDP status " + str(prob.status))
    return {"value": float(prob.value), "status": prob.status}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default=None)
    args = ap.parse_args()
    out = {"theta5": THETA5, "theta7": THETA7, "theta7_sq": THETA7 ** 2,
           "tests": {}}
    t0 = time.time()

    for name, q, n, theta in [
        ("C5", 5, 1, THETA5),
        ("C7", 7, 1, THETA7),
        ("C7_sq", 7, 2, THETA7 ** 2),
    ]:
        sp, _ = scalar_primal(q, n)
        sd, _ = scalar_dual(q, n)
        rec = {"scalar_primal_LP": sp, "scalar_dual_LP": sd,
               "vartheta": theta,
               "abs_err_primal": abs(sp - theta),
               "abs_err_dual": abs(sd - theta)}
        out["tests"][name] = rec
        print(name, "scalar primal/dual", sp, sd, "theta", theta)

    sp, sd = scalar_dual_g27()
    adj27 = build_g27()
    ev = np.linalg.eigvalsh(adj27)
    out["tests"]["G27"] = {
        "scalar_dual_LP": sp, "vartheta": 9.0,
        "adjacency_eigs": [float(ev[0]), float(ev[1]), float(ev[-1])],
        "abs_err_dual": abs(sp - 9.0)}
    print("G27 scalar dual", sp)

    # Matrix dual for C5, C7, C7^2
    for name, q, n, theta, ds in [
        ("C5", 5, 1, THETA5, [1, 2, 3]),
        ("C7", 7, 1, THETA7, [1, 2, 3]),
        ("C7_sq", 7, 2, THETA7 ** 2, [2, 3]),
    ]:
        for d in ds:
            rec = matrix_dual(q, n, d)
            rec["vartheta"] = theta
            rec["abs_err"] = abs(rec["value"] - theta)
            out["tests"][name]["matrix_dual_d%d" % d] = rec
            print(name, "matrix_dual d", d, rec["value"], "err", rec["abs_err"])

    for d in [1, 2, 3]:
        rec = matrix_dual_g27(d)
        rec["vartheta"] = 9.0
        rec["abs_err"] = abs(rec["value"] - 9.0)
        out["tests"]["G27"]["matrix_dual_d%d" % d] = rec
        print("G27 matrix_dual d", d, rec["value"])

    # Matrix primal for C5, C7, C7^2
    for name, q, n, theta, ds in [
        ("C5", 5, 1, THETA5, [1, 2]),
        ("C7", 7, 1, THETA7, [1, 2]),
        ("C7_sq", 7, 2, THETA7 ** 2, [2]),
    ]:
        for d in ds:
            rec = matrix_primal(q, n, d)
            rec["vartheta"] = theta
            rec["abs_err"] = abs(rec["value"] - theta)
            out["tests"][name]["matrix_primal_d%d" % d] = rec
            print(name, "matrix_primal d", d, rec["value"], "err", rec["abs_err"])

    # Block-PSD theta SDP escape test
    A5 = cycle_adj(5)
    A7 = cycle_adj(7)
    A49 = c7sq_adj()
    for name, adj, theta, ds in [
        ("C5", A5, THETA5, [1, 2, 3]),
        ("C7", A7, THETA7, [1, 2, 3]),
        ("G27", adj27, 9.0, [1, 2]),
        ("C7_sq", A49, THETA7 ** 2, [2]),
    ]:
        for d in ds:
            rec = block_theta(adj, d)
            rec["d_times_theta"] = d * theta
            rec["value_over_d"] = rec["value"] / d
            rec["abs_err_value_vs_dtheta"] = abs(rec["value"] - d * theta)
            out["tests"][name]["block_theta_d%d" % d] = rec
            print(name, "block_theta d", d, rec["value"], "d*theta", d * theta,
                  "err", rec["abs_err_value_vs_dtheta"])

    out["elapsed_sec"] = round(time.time() - t0, 2)

    # Summary assertions: every relaxation value equals the appropriate theta
    # (within solver tolerance), except block theta which equals d*theta.
    errs = []
    for name in ["C5", "C7", "C7_sq"]:
        for key, rec in out["tests"][name].items():
            if key.startswith("block_theta"):
                errs.append(rec["abs_err_value_vs_dtheta"])
            elif isinstance(rec, dict) and "abs_err" in rec:
                errs.append(rec["abs_err"])
    for key, rec in out["tests"]["G27"].items():
        if isinstance(rec, dict) and "abs_err" in rec:
            errs.append(rec["abs_err"])
        if isinstance(rec, dict) and "abs_err_value_vs_dtheta" in rec:
            errs.append(rec["abs_err_value_vs_dtheta"])
    out["max_abs_err"] = float(max(errs))
    print("max abs err", out["max_abs_err"], "elapsed", out["elapsed_sec"])
    if out["max_abs_err"] > TOL:
        raise SystemExit("tolerance exceeded: " + str(out["max_abs_err"]))

    if args.json:
        with open(args.json, "w") as fh:
            json.dump(out, fh, indent=2, sort_keys=True)
        print("wrote", args.json)


if __name__ == "__main__":
    main()
