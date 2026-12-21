#!/usr/bin/env python3
"""w5 Phase-2 independent recomputation of the variable-split closure VSC.

Definition (read-only Phase-1 w4):
  VSC(G) = intersection over v of conv( TH(G) cap {x_v=0}  U  TH(G) cap {x_v=1} ).
For vertex-transitive G an optimum may be taken uniform x=c*1 and it suffices to
impose the split at one vertex.  The perspective formulation uses two PSD blocks
U, W of size N+1 with
  U >> 0, W >> 0, lam in [0,1], U00=lam, W00=1-lam,
  diag(U[1:,1:])=U[0,1:], diag(W[1:,1:])=W[0,1:], U[0,1]=0, W[0,1]=1-lam,
  U[0,1:]+W[0,1:]=c, U[i+1,j+1]=0, W[i+1,j+1]=0 for edges ij,
  maximize N*c.
This is an independent implementation from the Phase-1 w4 script (different
file, cvxpy construction written from the definition).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/vsc_cert.py
"""
from __future__ import annotations

import json
import os
import time
import warnings

import cvxpy as cp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))


def cycle_power(q, n):
    verts = []
    for idx in range(q ** n):
        x = idx
        tup = []
        for _ in range(n):
            tup.append(x % q)
            x //= q
        verts.append(tuple(tup))
    N = len(verts)
    edges = []
    for i in range(N):
        for j in range(i + 1, N):
            if all(((a - b) % q) in (0, 1, q - 1) for a, b in zip(verts[i], verts[j])):
                edges.append((i, j))
    return verts, edges


def solve_var_split(q, n, solver, extra=None):
    verts, edges = cycle_power(q, n)
    N = len(verts)
    U = cp.Variable((N + 1, N + 1), symmetric=True)
    W = cp.Variable((N + 1, N + 1), symmetric=True)
    lam = cp.Variable()
    c = cp.Variable()
    cons = [
        U >> 0, W >> 0, lam >= 0, lam <= 1,
        U[0, 0] == lam, W[0, 0] == 1 - lam,
        cp.diag(U[1:, 1:]) == U[0, 1:], cp.diag(W[1:, 1:]) == W[0, 1:],
        U[0, 1] == 0, W[0, 1] == 1 - lam, U[0, 1:] + W[0, 1:] == c,
    ]
    cons += [U[i + 1, j + 1] == 0 for i, j in edges]
    cons += [W[i + 1, j + 1] == 0 for i, j in edges]
    prob = cp.Problem(cp.Maximize(N * c), cons)
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            kw = extra or {}
            prob.solve(solver=solver, **kw)
            status = str(prob.status)
        except Exception as exc:
            return {"solver": solver, "status": "error", "error": repr(exc),
                    "seconds": round(time.time() - t0, 3)}
    out = {"solver": solver, "status": status, "seconds": round(time.time() - t0, 3),
           "value": None if prob.value is None else float(prob.value)}
    if U.value is not None and W.value is not None:
        Uv = np.asarray(U.value); Wv = np.asarray(W.value)
        out["c"] = float(c.value); out["lam"] = float(lam.value)
        out["min_eig_U"] = float(np.min(np.linalg.eigvalsh((Uv + Uv.T) / 2)))
        out["min_eig_W"] = float(np.min(np.linalg.eigvalsh((Wv + Wv.T) / 2)))
    return out


def main():
    out = {"cases": {}, "discrepancies": []}
    prior = {"C5^1": 2.0, "C7^1": 3.0, "C5^2": 5.0, "C7^2": 10.936722072597528}
    for q, n in [(5, 1), (7, 1), (5, 2), (7, 2)]:
        key = f"C{q}^{n}"
        cl = solve_var_split(q, n, "CLARABEL")
        sc = solve_var_split(q, n, "SCS",
                             extra={"eps_abs": 1e-8, "eps_rel": 1e-8, "max_iters": 100000})
        rec = {"N": q ** n, "CLARABEL": cl, "SCS": sc,
               "prior_recorded": prior[key]}
        if cl.get("value") is not None:
            rec["abs_diff_CLARABEL_prior"] = abs(cl["value"] - prior[key])
        if cl.get("value") is not None and sc.get("value") is not None:
            rec["solver_diff"] = abs(cl["value"] - sc["value"])
            if rec["solver_diff"] > 1e-4:
                out["discrepancies"].append(
                    f"VSC {key}: CLARABEL={cl['value']:.9f} vs SCS={sc['value']:.9f} "
                    f"diff={rec['solver_diff']:.3e} > 1e-4 (solver tolerance)")
        out["cases"][key] = rec
        print(key, "CLARABEL", cl.get("value"), cl.get("status"),
              "SCS", sc.get("value"), sc.get("status"),
              "prior", prior[key])
    # exact anchors: C5^2: alpha=5 and theta=5 => VSC(C5^2)=5 exactly by sandwich
    out["exact_sandwich"] = {
        "C5^2": "alpha(C5^2)=5 and theta(C5^2)=5 (exact) => 5 <= VSC(C5^2) <= 5 => VSC(C5^2)=5 exactly",
        "C5": "alpha=2, theta=sqrt5; VSC(C5)=2 reproduced numerically (not exact-certified here)",
        "C7": "alpha=3, theta=3.317667; VSC(C7)=3 reproduced numerically (not exact-certified here)",
        "C7^2": "10.936722... > alpha=10; numeric only, not an all-n bound (non-submultiplicative: VSC(C5)=2 < sqrt5 but VSC(C5^2)=5 > 4)",
    }
    with open(os.path.join(OUT_ROOT, "vsc_recompute.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("wrote vsc_recompute.json; discrepancies:", out["discrepancies"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
