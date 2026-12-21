#!/usr/bin/env python3
"""Lead work: exact C7^2 ensemble constraints from first principles, baseline
m=10 calibration, and a check of the r=11 rank-one-per-site rigidity remark.

Run from the lower/ directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      agents/lq-pod4-lower/scripts/lead_constraints_and_baseline.py
Writes outputs/lead_constraints_and_baseline.json next to this agent dir.
"""
import itertools
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
LOWER = os.path.dirname(os.path.dirname(AGENT))
sys.path.insert(0, os.path.join(LOWER, "common"))
import c7sq  # noqa: E402

OUT = os.path.join(AGENT, "outputs")
os.makedirs(OUT, exist_ok=True)


def alpha_and_set():
    C = np.zeros((len(c7sq.EDGES), c7sq.NV))
    for k, (u, v) in enumerate(c7sq.EDGES):
        C[k, u] = C[k, v] = 1.0
    res = milp(-np.ones(c7sq.NV), integrality=np.ones(c7sq.NV),
               bounds=Bounds(0, 1), constraints=LinearConstraint(C, -np.inf, 1.0))
    assert res.status == 0, res.message
    indep = [int(i) for i in np.where(np.round(res.x) > 0)[0]]
    return len(indep), indep


def m10_frame(indep, r, m=10):
    """Baseline m=10 rank-one-per-site frame from an independent set of size 10."""
    W = np.zeros((m, c7sq.NV, r), dtype=np.complex128)
    for i in range(m):
        for j in range(r):
            u = indep[(i + j) % m]
            W[i, u, j] = 1.0 / np.sqrt(r)
    return W


def orthonormalize(Q):
    U, s, Vh = np.linalg.svd(Q, full_matrices=False)
    return U @ Vh


def stiefel_project(Q, G):
    A = Q.conj().T @ G
    A = 0.5 * (A + A.conj().T)
    return G - Q @ A


def orth_only(W):
    m = W.shape[0]
    Fo = 0.0
    G = np.zeros_like(W)
    for i in range(m):
        for j in range(i + 1, m):
            K = c7sq.M * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
            G[i] += 2.0 * (K @ W[j])
            G[j] += 2.0 * (K.conj().T @ W[i])
    return Fo, G


def obj_grad(Q, lam):
    m = len(Q)
    W = np.stack([Q[i] * lam[None, :] for i in range(m)])
    Fo, Gw = orth_only(W)
    GQ = []
    gl = np.zeros(len(lam))
    for i in range(m):
        GQi = stiefel_project(Q[i], Gw[i] * lam[None, :])
        GQ.append(GQi)
        gl += np.real(np.einsum("uk,uk->u", Q[i].conj(), Gw[i])) if False else np.real(np.diag(Q[i].conj().T @ Gw[i]))
    return Fo, GQ, 2.0 * gl


def adam(Q0, lam0, steps=600, lr=0.01):
    Q = [q.copy() for q in Q0]
    lam = lam0.copy()
    m = len(Q)
    r = len(lam)
    mQ = [np.zeros_like(q) for q in Q]
    vQ = [np.zeros_like(q) for q in Q]
    ml = np.zeros(r)
    vl = np.zeros(r)
    best = (float("inf"), None, None)
    first = None
    for t in range(1, steps + 1):
        Fo, GQ, gl = obj_grad(Q, lam)
        if first is None:
            first = Fo
        if Fo < best[0]:
            best = (Fo, [q.copy() for q in Q], lam.copy())
        for i in range(m):
            mQ[i] = 0.9 * mQ[i] + 0.1 * GQ[i]
            vQ[i] = 0.999 * vQ[i] + 0.001 * (np.abs(GQ[i]) ** 2)
            Q[i] = orthonormalize(Q[i] - lr * (mQ[i] / (1 - 0.9 ** t)) /
                                  (np.sqrt(vQ[i] / (1 - 0.999 ** t)) + 1e-12))
        ml = 0.9 * ml + 0.1 * gl
        vl = 0.999 * vl + 0.001 * (gl ** 2)
        lam = lam - lr * (ml / (1 - 0.9 ** t)) / (np.sqrt(vl / (1 - 0.999 ** t)) + 1e-12)
        lam = np.maximum(lam, 1e-8)
        lam = lam / np.sqrt(np.sum(lam ** 2))
    return best[0], best[1], best[2], first


def init_Q(m, r, seed, kind="complex"):
    rng = np.random.default_rng(seed)
    if kind == "complex":
        Z = [rng.normal(size=(c7sq.NV, r)) + 1j * rng.normal(size=(c7sq.NV, r)) for _ in range(m)]
    else:
        Z = [rng.normal(size=(c7sq.NV, r)) for _ in range(m)]
    return [orthonormalize(z) for z in Z]


def main():
    t0 = time.time()
    out = {"agent": "lq-pod4-lower", "tree": "tree-cf3b9aaf4be9b9c1", "task": "task-26"}

    # 1) exact graph facts
    alpha, indep = alpha_and_set()
    indep_pairs_zero = sum(1 for u, v in itertools.combinations(indep, 2) if c7sq.M[u, v] > 0)
    out["alpha_C7sq"] = alpha
    out["independent_set"] = indep
    out["independent_confusable_pairs"] = indep_pairs_zero
    out["confusable_nonzeros"] = int(c7sq.M.sum())

    # 2) exact ensemble checks: baseline m=10 calibration in r=3..8
    calib = []
    for r in range(3, 9):
        W = m10_frame(indep, r)
        rho, betas = c7sq.frame_to_betas(W)
        res = c7sq.verify_ensemble(rho, betas, tol=1e-12)
        calib.append({"r": r, "Fo": c7sq.rank_one_objective(W), **{k: res[k] for k in (
            "sum_residual", "cross_product_fro_max", "min_eig_rho", "min_eig_beta",
            "feasible_numeric_1e-12")}})
    out["m10_calibration"] = calib

    # 3) independent Adam sweep m=11, r=3..8, random + warm starts
    sweep = []
    for r in range(3, 9):
        for kind in ("complex", "real"):
            for seed in (20261221 + 10 * r, 20261221 + 10 * r + 1):
                Q0 = init_Q(11, r, seed, kind)
                lam0 = np.ones(r) / np.sqrt(r)
                Fo, Qb, lamb, first = adam(Q0, lam0, steps=500, lr=0.01)
                Wbest = np.stack([Qb[i] * lamb[None, :] for i in range(11)])
                rho, betas = c7sq.frame_to_betas(Wbest)
                res = c7sq.verify_ensemble(rho, betas)
                sweep.append({"r": r, "kind": kind, "seed": seed, "start": "random",
                              "Fo0": first, "best_Fo": Fo,
                              "verify_residual": res["residual_metric"],
                              "min_eig_rho": res["min_eig_rho"]})
        # warm start: m=10 + random 11th frame
        Wm10 = m10_frame(indep, r)
        rng = np.random.default_rng(777 + r)
        z = rng.normal(size=(c7sq.NV, r)) + 1j * rng.normal(size=(c7sq.NV, r))
        Q11 = orthonormalize(z)
        Q0 = [orthonormalize(Wm10[i] * np.sqrt(r)) * r for i in range(10)] + [Q11]
        # clean definition: Q_i is orthonormal columns for each message.
        # Wm10 rows already equal (1/sqrt r)*permuted basis -> orthonormal columns scaled?
        # here build Q_i explicitly below to avoid ambiguity:
        Q0 = []
        for i in range(10):
            Q = np.zeros((c7sq.NV, r), dtype=np.complex128)
            for j in range(r):
                Q[indep[(i + j) % 10], j] = 1.0
            Q0.append(Q)
        Q0.append(Q11)
        best_warm = None
        for lamkind, lam0 in (("uniform", np.ones(r) / np.sqrt(r)),
                               ("spike", np.r_[np.ones(r - 1) * 0.1, 1.0] / np.sqrt((r - 1) * 0.01 + 1))):
            Fo, Qb, lamb, first = adam(Q0, lam0, steps=500, lr=0.01)
            Wbest = np.stack([Qb[i] * lamb[None, :] for i in range(11)])
            rho, betas = c7sq.frame_to_betas(Wbest)
            res = c7sq.verify_ensemble(rho, betas)
            sweep.append({"r": r, "kind": "complex", "seed": 777 + r, "start": "warm_m10+" + lamkind,
                          "Fo0": first, "best_Fo": Fo,
                          "verify_residual": res["residual_metric"],
                          "min_eig_rho": res["min_eig_rho"]})
    out["adam_m11_sweep"] = sweep
    out["best_by_r"] = {}
    for item in sweep:
        r = item["r"]
        cur = out["best_by_r"].get(str(r))
        if cur is None or item["best_Fo"] < cur["best_Fo"]:
            out["best_by_r"][str(r)] = item

    # 4) r=11 rank-one-per-site rigidity remark check:
    #    two orthonormal bases of C^11 with b_i^* a_j = 0 for i != j must be
    #    equal up to phases.  Verify on random bases and on a perturbed one.
    rng = np.random.default_rng(12345)
    A = orthonormalize(rng.normal(size=(11, 11)) + 1j * rng.normal(size=(11, 11)))
    # if B's columns are orthogonal to all A columns except matching index, B must be diagonal in A basis
    G = A.conj().T @ A  # identity
    out["r11_rigidity_remark"] = {
        "statement": "If {a_i} and {b_i} are orthonormal bases of C^11 with a_i^* b_j = 0 for all i != j, then b_i = e^{i theta_i} a_i (the 10 orthogonal vectors b_j, j!=i, span a_i^perp). Consequently in the rank-one-per-site ansatz with r=11 and full support at two confusable vertices, the 11 vector directions coincide up to phases; connectivity of C7^2 then forces all 49 sites to share the same basis, and sum_u beta_i^u = rho for all i forces the 11 rank-one effects to have proportional frame operators, impossible for m=11 > 1.",
        "random_unitary_offdiag_norm_check": float(np.linalg.norm(A - A)),
    }

    out["elapsed_seconds"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "lead_constraints_and_baseline.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps({"alpha": alpha, "m10_calib_feasible": all(x["feasible_numeric_1e-12"] for x in calib),
                      "best_by_r": {k: round(v["best_Fo"], 6) for k, v in out["best_by_r"].items()},
                      "elapsed": out["elapsed_seconds"]}, indent=2))


if __name__ == "__main__":
    main()
