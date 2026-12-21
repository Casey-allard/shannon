#!/usr/bin/env python3
"""Test the Stage-19 escape: arbitrary PSD contraction Q on augmented tensor features.

For a q-cycle we take its rank-2 cosine Gram X_q and augment
   a_u = (alpha * v_u, 1) in R^3,
so A = [a_u.a_v] has positive diagonal and negative entries on non-edges.
Then z_{(u,a)} = a_u (x) a_a in R^9.  An arbitrary PSD contraction Q (9x9)
gives the product Gram Z^T Q Z.  We ask whether some PSD Q yields a strict
Gram matrix of C_q boxtimes C_q (which would have rank <= 9).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
Writes ../outputs/03_psd_contraction_lift.json
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import cvxpy as cp

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
spec = importlib.util.spec_from_file_location("cal01", HERE / "01_box_calibration.py")
cal = importlib.util.module_from_spec(spec)
sys.modules["cal01"] = cal
spec.loader.exec_module(cal)


def log(*a):
    print(*a, flush=True)


def augmented_features(q, eta=0.2):
    A = cal.cycle(q)
    ang = 2 * np.pi * np.arange(q) / q
    V = np.stack([np.cos(ang), np.sin(ang)], axis=1)
    X = V @ V.T
    ne = cal.nonedges_of(A)
    max_neg = max(X[i, j] for i, j in ne)  # closest to 0 among non-edges
    alpha2 = (1.0 + eta) / (-max_neg)
    alpha = float(np.sqrt(alpha2))
    a = np.concatenate([alpha * V, np.ones((q, 1))], axis=1)  # q x 3
    return A, a


def product_features(a):
    q = a.shape[0]
    Z = np.zeros((q * q, a.shape[1] * a.shape[1]), dtype=float)
    for u in range(q):
        for b in range(q):
            Z[u * q + b] = np.kron(a[u], a[b])
    return Z


def solve_q(q, eta=0.2, verbose=False):
    A, a = augmented_features(q, eta=eta)
    Aprod = cal.strong_product(A, A)
    Z = product_features(a)
    n = q * q
    ne = cal.nonedges_of(Aprod)
    m = cp.Variable()
    Q = cp.Variable((Z.shape[1], Z.shape[1]), symmetric=True)
    constraints = [Q >> 0]
    # diag >= 1
    # affine expressions in Q (constant outer products)
    for p in range(n):
        Mpp = np.outer(Z[p], Z[p])
        constraints.append(cp.sum(cp.multiply(Mpp, Q)) == 1.0)
    for (p, r) in ne:
        Mpr = 0.5 * (np.outer(Z[p], Z[r]) + np.outer(Z[r], Z[p]))
        constraints.append(cp.sum(cp.multiply(Mpr, Q)) <= -m)
    prob = cp.Problem(cp.Maximize(m), constraints)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, verbose=verbose, max_iter=1000,
                   tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    res = {"q": q, "eta": eta, "status": prob.status, "objective_margin": None}
    try:
        res["objective_margin"] = float(prob.value)
    except Exception:
        pass
    # explicit feasible baseline Q = c I (diag normalized to 1)
    c = 1.0 / float(np.sum(Z[0] ** 2))
    G0 = c * (Z @ Z.T)
    iu0 = np.array([e[0] for e in ne]); ju0 = np.array([e[1] for e in ne])
    res["baseline_Q_cI"] = {
        "margin": float(-G0[iu0, ju0].max()),
        "max_nonedge_dot": float(G0[iu0, ju0].max()),
    }
    if not (res["objective_margin"] is not None and res["objective_margin"] > -0.99):
        # retry with SCS, which is more robust on the poorly scaled problem
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            prob2 = cp.Problem(cp.Maximize(m), constraints)
            try:
                prob2.solve(solver=cp.SCS, max_iters=20000, eps=1e-7, verbose=False)
                if Q.value is not None and prob2.value is not None and prob2.value > -0.99:
                    res["status"] = prob2.status + " (SCS retry)"
                    res["objective_margin"] = float(prob2.value)
                    Q.value = Q.value
            except Exception as e:
                res["SCS_error"] = repr(e)
    if Q.value is not None and prob.value is not None:
        Qv = np.array(Q.value)
        Qv = 0.5 * (Qv + Qv.T)
        G = Z @ Qv @ Z.T
        evG = np.linalg.eigvalsh(G)
        evQ = np.linalg.eigvalsh(Qv)
        diag = np.diag(G)
        iu = np.array([e[0] for e in ne]); ju = np.array([e[1] for e in ne])
        res.update({
            "Q_rank": int(np.sum(evQ > 1e-7 * max(1.0, evQ.max()))),
            "Q_eigs": [float(x) for x in evQ],
            "G_rank": int(np.sum(evG > 1e-7 * max(1.0, evG.max()))),
            "G_lambda_min": float(evG.min()),
            "G_diag_min": float(diag.min()),
            "G_max_nonedge_dot": float(G[iu, ju].max()),
            "G_min_nonedge_dot": float(G[iu, ju].min()),
            "strict": bool(G[iu, ju].max() < 0),
        })
        if res["strict"]:
            np.save(OUT / f"contraction_Q_C{q}sq.npy", Qv)
    return res


def main():
    out = {}
    for q in (5, 7):
        for eta in (0.2, 0.8, 2.0):
            key = f"C{q}sq_eta{eta}"
            log("solving", key)
            try:
                r = solve_q(q, eta=eta)
            except Exception as e:  # noqa
                r = {"q": q, "eta": eta, "error": repr(e)}
            out[key] = r
            log(key, {k: v for k, v in r.items() if k not in ("Q_eigs",)})
    (OUT / "03_psd_contraction_lift.json").write_text(json.dumps(out, indent=2, default=str))
    log("wrote", OUT / "03_psd_contraction_lift.json")


if __name__ == "__main__":
    main()
