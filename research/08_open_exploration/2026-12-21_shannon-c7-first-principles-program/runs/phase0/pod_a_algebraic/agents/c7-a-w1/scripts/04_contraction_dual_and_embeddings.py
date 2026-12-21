#!/usr/bin/env python3
"""Dual certificate for the C7^2 PSD-contraction obstruction + other rank-3 embeddings.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
Writes ../outputs/04_contraction_dual.json
"""
from __future__ import annotations

import importlib.util
import json
import math
import sys
import warnings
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


def contraction_sdp(V: np.ndarray, Aprod: np.ndarray, want_dual=False, save_name=None):
    """V: (q*q, d) features for each vertex of C_q^2; solve max m over PSD Q."""
    Z = V.astype(float)
    n = Z.shape[0]
    d = Z.shape[1]
    ne = cal.nonedges_of(Aprod)
    Q = cp.Variable((d, d), symmetric=True)
    m = cp.Variable()
    cons = [Q >> 0]
    diag_cons = []
    for p in range(n):
        Mpp = np.outer(Z[p], Z[p])
        c = cp.sum(cp.multiply(Mpp, Q)) == 1.0
        cons.append(c); diag_cons.append(c)
    ne_cons = []
    for (p, r) in ne:
        Mpr = 0.5 * (np.outer(Z[p], Z[r]) + np.outer(Z[r], Z[p]))
        c = cp.sum(cp.multiply(Mpr, Q)) <= -m
        cons.append(c); ne_cons.append(c)
    prob = cp.Problem(cp.Maximize(m), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, max_iter=2000,
                   tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    res = {"status": prob.status, "margin": None if prob.value is None else float(prob.value),
           "d": d, "n": n, "n_nonedges": len(ne)}
    if Q.value is None:
        return res
    Qv = np.array(Q.value); Qv = 0.5 * (Qv + Qv.T)
    G = Z @ Qv @ Z.T
    evG = np.linalg.eigvalsh(G)
    evQ = np.linalg.eigvalsh(Qv)
    iu = np.array([e[0] for e in ne]); ju = np.array([e[1] for e in ne])
    res.update({
        "Q_rank": int(np.sum(evQ > 1e-7 * max(1.0, evQ.max()))),
        "G_rank": int(np.sum(evG > 1e-7 * max(1.0, evG.max()))),
        "G_lambda_min": float(evG.min()),
        "G_diag_min": float(np.diag(G).min()),
        "G_diag_max": float(np.diag(G).max()),
        "G_max_nonedge_dot": float(G[iu, ju].max()),
        "strict": bool(G[iu, ju].max() < 0),
    })
    if want_dual and ne_cons and all(c.dual_value is not None for c in diag_cons + ne_cons):
        y = np.array([float(c.dual_value) for c in diag_cons])
        lam = np.array([float(c.dual_value) for c in ne_cons])
        S = np.zeros((d, d))
        for p in range(n):
            S += y[p] * np.outer(Z[p], Z[p])
        for k, (p, r) in enumerate(ne):
            Mpr = 0.5 * (np.outer(Z[p], Z[r]) + np.outer(Z[r], Z[p]))
            S += lam[k] * Mpr
        evS = np.linalg.eigvalsh(0.5 * (S + S.T))
        res["dual"] = {
            "sum_lam": float(lam.sum()),
            "min_lam": float(lam.min()),
            "sum_y": float(y.sum()),
            "primal_margin": float(prob.value),
            "dual_bound_sum_y": float(y.sum()),
            "stationarity_S_max_eig": float(evS.max()),
            "stationarity_S_min_eig": float(evS.min()),
            "dual_consistent": bool(abs(lam.sum() - 1.0) < 1e-5 and lam.min() > -1e-7
                                    and evS.min() > -1e-5 and abs(y.sum() - prob.value) < 1e-5),
        }
        if res["dual"]["dual_consistent"] and save_name is not None:
            np.savez(OUT / save_name, y=y, lam=lam, S=S)
    return res


def canonical_augmented_V(q, eta=0.2):
    A = cal.cycle(q)
    ang = 2 * np.pi * np.arange(q) / q
    V2 = np.stack([np.cos(ang), np.sin(ang)], axis=1)
    X = V2 @ V2.T
    ne = cal.nonedges_of(A)
    max_neg = max(X[i, j] for i, j in ne)
    alpha = math.sqrt((1.0 + eta) / (-max_neg))
    a = np.concatenate([alpha * V2, np.ones((q, 1))], axis=1)
    Z = np.zeros((q * q, 9))
    for u in range(q):
        for b in range(q):
            Z[u * q + b] = np.kron(a[u], a[b])
    return Z


def random_rank3_features(q, seed):
    """Generate random rank-3 strict unit-vector features for C_q by local optimization."""
    A = cal.cycle(q)
    rng = np.random.default_rng(seed)
    base = rng.standard_normal((q, 3))
    base /= np.linalg.norm(base, axis=1, keepdims=True)
    res = cal.optimize_signrank(A, 3, seed=seed, maxiter=3000, restarts=1, init=base)
    V = res["V"]
    # product features
    Z = np.zeros((q * q, 9))
    for u in range(q):
        for b in range(q):
            Z[u * q + b] = np.kron(V[u], V[b])
    return res["max_nonedge_dot"], Z


def main():
    out = {}
    # canonical C7^2 with dual
    Z7 = canonical_augmented_V(7, 0.2)
    A72 = cal.strong_product(cal.cycle(7), cal.cycle(7))
    r7 = contraction_sdp(Z7, A72, want_dual=True, save_name="contraction_dual_certificate_C7sq.npz")
    r7["expected_minus_half_1_minus_cos_pi_over_7"] = -(1.0 - math.cos(math.pi / 7.0)) / 2.0
    r7["max_nonedge_equals_half_1_minus_cos_pi_over_7"] = (
        1.0 - math.cos(math.pi / 7.0)) / 2.0
    out["C7sq_canonical"] = r7
    log("C7 canonical:", {k: v for k, v in r7.items() if k != "dual"})
    if "dual" in r7:
        log("C7 dual:", r7["dual"])
    # canonical C5^2 with dual
    Z5 = canonical_augmented_V(5, 0.2)
    A52 = cal.strong_product(cal.cycle(5), cal.cycle(5))
    r5 = contraction_sdp(Z5, A52, want_dual=True, save_name="contraction_dual_certificate_C5sq.npz")
    out["C5sq_canonical"] = r5
    log("C5 canonical:", {k: v for k, v in r5.items() if k != "dual"})

    # several random rank-3 embeddings of C7
    out["C7sq_random_rank3_embeddings"] = []
    for seed in range(5):
        mn, Z = random_rank3_features(7, seed=1400 + seed)
        r = contraction_sdp(Z, A72)
        r["base_max_nonedge_dot"] = float(mn)
        out["C7sq_random_rank3_embeddings"].append(r)
        log("C7 random rank3 seed", seed, {k: r[k] for k in
            ("base_max_nonedge_dot", "margin", "strict", "G_max_nonedge_dot", "status")})
    (OUT / "04_contraction_dual.json").write_text(json.dumps(out, indent=2, default=str))
    log("wrote", OUT / "04_contraction_dual.json")


if __name__ == "__main__":
    main()
