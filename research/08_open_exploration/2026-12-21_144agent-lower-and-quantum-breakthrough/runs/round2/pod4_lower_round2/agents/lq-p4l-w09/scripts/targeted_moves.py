#!/usr/bin/env python3
"""R2-W09 targeted moves on the top m=11 near-candidates.

Moves tested (all keep Hermitian PSD beta blocks by projection; exact sum
restoration by distribution; no claim of feasibility unless residuals <1e-12):

  1. projected-gradient descent (PGD) on the full general-PSD beta ensemble
     with objective F_beta = 2 sum_{i<j} sum_{u~v} ||beta_i^u beta_j^v||_F^2,
     gradient projected on the affine sum constraint and PSD tangent cone,
     followed by alternating PSD / sum projection;
  2. symmetry-breaking perturbations of the GNS r=16 candidate (its projected
     gradient is ~1e-19: a stationary point of the projected flow) followed
     by PGD;
  3. rank-truncate + residual-redistribution moves on the s=2 W07 candidates
     (their rank budget per vertex is 22 > r, so rank-preserving/lifting moves
     are structurally blocked; truncation reduces rank and the removed PSD
     residual is redistributed to restore the sum exactly).

Writes outputs/targeted_moves.json and best improved arrays under
outputs/candidates/ (with manifests marked as non-certificate unless the
common verifier gives residual < 1e-12).
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
CANDS = os.path.join(OUT, "candidates")
os.makedirs(CANDS, exist_ok=True)
ROUND2 = os.path.dirname(os.path.dirname(AGENT))
COMMON = os.path.join(ROUND2, "common")
sys.path.insert(0, COMMON)
sys.path.insert(0, HERE)
import c7sq  # noqa: E402
import diagnostics as D  # noqa: E402

RL = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(ROUND2))), "runs", "round1",
    "pod4_quantum_alpha", "lower", "agents")


def psd_project(beta):
    b = D.herm(beta.copy())
    out = np.empty_like(b)
    for i in range(b.shape[0]):
        for u in range(b.shape[1]):
            w, V = np.linalg.eigh(b[i, u])
            w = np.maximum(w, 0.0)
            out[i, u] = (V * w[None, :]) @ V.conj().T
    return D.herm(out)


def project_feasible(beta, rho, iters=4):
    b = beta.copy()
    for _ in range(iters):
        b = psd_project(b)
        b = b + (rho[None, None, :, :] - b.sum(axis=1, keepdims=True)) / 49.0
    return D.herm(b)


def metric(rho, beta):
    v = c7sq.verify_ensemble(rho, beta)
    return {"cross_product_fro_max": v["cross_product_fro_max"],
            "residual_metric": v["residual_metric"],
            "sum_residual": v["sum_residual"],
            "min_eig_beta": v["min_eig_beta"], "min_eig_rho": v["min_eig_rho"]}


def pgd(rho, beta0, max_iter=15, n_ls=6, time_budget=240.0, seed=0):
    """Projected gradient descent with monotone line search on F_beta.
    Returns best beta and a history."""
    rng = np.random.default_rng(seed)
    beta = beta0.copy()
    F, _ = D.objective_grad(beta)
    best_beta = beta.copy()
    best_F = F
    hist = [{"iter": 0, "F": float(F), **metric(rho, beta)}]
    t0 = time.time()
    for it in range(1, max_iter + 1):
        if time.time() - t0 > time_budget:
            break
        F, G = D.objective_grad(beta)
        Gs = G - G.mean(axis=1, keepdims=True)
        Gt, _, _ = D.psd_tangent_projection(Gs, beta)
        gn = float(np.linalg.norm(Gt))
        if gn < 1e-18:
            hist.append({"iter": it, "stop": "zero_projected_gradient", "F": float(F)})
            break
        d = -Gt / gn
        bnorm = float(np.linalg.norm(beta))
        accepted = False
        for k in range(n_ls):
            s = bnorm * (10.0 ** (-7 + k))  # 1e-7 .. 1e-2 * ||beta||
            trial = project_feasible(beta + s * d, rho, iters=3)
            Ft, _ = D.objective_grad(trial)
            if Ft < F:
                beta, F = trial, Ft
                accepted = True
                break
        if not accepted:
            hist.append({"iter": it, "stop": "line_search_failed", "F": float(F)})
            break
        if F < best_F:
            best_F, best_beta = F, beta.copy()
        hist.append({"iter": it, "F": float(F), "step": float(s), "grad_norm": gn,
                     **metric(rho, beta)})
        if it % 2 == 0:
            print("    pgd iter %d F=%.6e cross=%.3e" %
                  (it, F, hist[-1]["cross_product_fro_max"]), flush=True)
    out = metric(rho, best_beta)
    out["F_beta"] = float(best_F)
    out["history"] = hist
    out["n_iter"] = len(hist) - 1
    return best_beta, out


def load_candidate(kind, rho, betas):
    tr = np.trace(rho).real
    return rho / tr, betas / tr


def get_candidates():
    c = {}
    z = np.load(os.path.join(RL, "lq-p4l-w05/outputs/candidates/povm_5_cplx_best.npz"))
    c["W05_r5"] = load_candidate("w05", z["rho"], z["betas"])
    for tag in ("uniform", "free"):
        z = np.load(os.path.join(RL, "lq-p4l-w02/outputs/ap_dr/pgd_r3_%s_s0_final.npz" % tag))
        c["W02_r3_" + tag] = load_candidate("w02", z["rho"], z["betas"])
    for r in (9, 12):
        z = np.load(os.path.join(RL, "lq-p4l-w07/outputs/psd_best/best_psd_r%d_s2.npz" % r))
        rho = z["rho"]
        L = z["L"]
        Y = z["Y"]
        LY = np.einsum("ab,ijbg->ijag", L, Y)
        B = np.einsum("ijag,ijhg->ijah", LY, LY.conj())
        tr = np.trace(rho).real
        c["W07_r%d_s2" % r] = (rho / tr, B / tr)
    z = np.load(os.path.join(CANDS, "GNS_d4_r16_trace1.npz"))
    c["GNS_d4_r16"] = load_candidate("gns", z["rho"], z["betas"])
    return c


def rank_truncate_redistribute(rho, beta, k=1, mode="one"):
    """Keep top-k eigencomponents of each beta_i^u, then redistribute the PSD
    residual R_i = rho - sum_u beta_i^u,k to restore the sum exactly.
    mode 'one': put the whole residual R_i at the first site of message i;
    mode 'equal': distribute R_i/49 to all sites."""
    m, nv, r, _ = beta.shape
    b = np.zeros_like(beta)
    for i in range(m):
        for u in range(nv):
            w, V = np.linalg.eigh(D.herm(beta[i, u]))
            idx = np.argsort(w)[::-1][:k]
            ww = np.maximum(w[idx], 0.0)
            b[i, u] = (V[:, idx] * ww[None, :]) @ V[:, idx].conj().T
        R = rho - b[i].sum(axis=0)
        R = 0.5 * (R + R.conj().T)
        wR, VR = np.linalg.eigh(R)
        # residual should be PSD up to roundoff; clip tiny negatives
        wR = np.maximum(wR, 0.0)
        R = (VR * wR[None, :]) @ VR.conj().T
        if mode == "one":
            b[i, 0] += R
        else:
            b[i] += R[None, :, :] / nv
    return D.herm(b)


def main():
    t0 = time.time()
    out = {"note": "targeted moves; any residual >=1e-12 is NOT a code",
           "moves": {}}
    cands = get_candidates()

    # ---- 1. PGD on low-rank and factor candidates -------------------------
    pgd_plan = [("W05_r5", 12, 180.0), ("W02_r3_uniform", 12, 180.0),
                ("W02_r3_free", 10, 150.0), ("W07_r9_s2", 8, 150.0),
                ("W07_r12_s2", 8, 150.0)]
    for name, maxit, budget in pgd_plan:
        rho, beta = cands[name]
        m0 = metric(rho, beta)
        print("PGD", name, "initial cross", m0["cross_product_fro_max"], flush=True)
        best_beta, res = pgd(rho, beta, max_iter=maxit, time_budget=budget, seed=11)
        rec = {"initial": m0, "final": {k: res[k] for k in
                                         ("F_beta", "cross_product_fro_max",
                                          "residual_metric", "sum_residual",
                                          "min_eig_beta", "min_eig_rho")},
               "n_iter": res["n_iter"], "history_tail": res["history"][-6:]}
        improved = res["cross_product_fro_max"] < m0["cross_product_fro_max"]
        rec["improved_cross"] = bool(improved)
        out["moves"][name + "__pgd"] = rec
        if improved:
            npz = os.path.join(CANDS, name + "_pgd_best.npz")
            np.savez(npz, rho=rho, betas=best_beta)
            man = {"candidate": name + "_pgd_best", "source": "R2-W09 PGD targeted move",
                   "npz": os.path.basename(npz),
                   "rho_hash": c7sq.hash_array(rho),
                   "betas_hash": c7sq.hash_array(best_beta),
                   "verify": c7sq.verify_ensemble(rho, best_beta),
                   "is_certified_code": False,
                   "status": "near_candidate_not_code (residual >= 1e-12)"}
            with open(os.path.join(CANDS, name + "_pgd_best.manifest.json"), "w") as fh:
                json.dump(man, fh, indent=2)
        print("  ->", rec["final"], flush=True)

    # ---- 2. GNS symmetry breaking + PGD ------------------------------------
    rho, beta = cands["GNS_d4_r16"]
    m0 = metric(rho, beta)
    gns_records = []
    rng = np.random.default_rng(12345)
    for scale in (1e-5, 1e-4, 1e-3):
        for seed in (0, 1):
            pert = np.zeros_like(beta)
            for i in range(11):
                for u in range(49):
                    Z = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16))
                    H = Z @ Z.conj().T
                    H = H / max(float(np.linalg.norm(H)), 1e-300)
                    pert[i, u] = H
            beta_p = project_feasible(beta + scale * pert, rho, iters=4)
            mp = metric(rho, beta_p)
            best_b, res = pgd(rho, beta_p, max_iter=6, time_budget=60.0, seed=seed)
            rec = {"scale": scale, "seed": seed, "after_perturbation": mp,
                   "after_pgd": {k: res[k] for k in
                                 ("F_beta", "cross_product_fro_max", "residual_metric",
                                  "sum_residual", "min_eig_beta", "min_eig_rho")},
                   "n_iter": res["n_iter"]}
            gns_records.append(rec)
            print("GNS break scale", scale, "seed", seed, "->", rec["after_pgd"], flush=True)
            if res["cross_product_fro_max"] < m0["cross_product_fro_max"]:
                npz = os.path.join(CANDS, "GNS_d4_r16_break_s%g_seed%d.npz" % (scale, seed))
                np.savez(npz, rho=rho, betas=best_b)
                man = {"candidate": "GNS_d4_r16_break_s%g_seed%d" % (scale, seed),
                       "source": "R2-W09 GNS symmetry-breaking + PGD",
                       "npz": os.path.basename(npz),
                       "rho_hash": c7sq.hash_array(rho),
                       "betas_hash": c7sq.hash_array(best_b),
                       "verify": c7sq.verify_ensemble(rho, best_b),
                       "is_certified_code": False,
                       "status": "near_candidate_not_code (residual >= 1e-12)"}
                with open(os.path.join(CANDS, "GNS_d4_r16_break_s%g_seed%d.manifest.json" % (scale, seed)), "w") as fh:
                    json.dump(man, fh, indent=2)
    out["moves"]["GNS_d4_r16__symmetry_break_pgd"] = {"initial": m0, "records": gns_records}

    # ---- 3. rank truncation + redistribution on W07 s=2 --------------------
    trunc_records = []
    for name in ("W07_r9_s2", "W07_r12_s2"):
        rho, beta = cands[name]
        m0 = metric(rho, beta)
        for k in (1, 2):
            for mode in ("one", "equal"):
                bt = rank_truncate_redistribute(rho, beta, k=k, mode=mode)
                mt = metric(rho, bt)
                # PGD few steps from truncated
                best_b, res = pgd(rho, bt, max_iter=5, time_budget=60.0, seed=7)
                rec = {"candidate": name, "k": k, "mode": mode,
                       "after_truncation": mt,
                       "after_pgd": {kk: res[kk] for kk in
                                     ("F_beta", "cross_product_fro_max", "residual_metric",
                                      "sum_residual", "min_eig_beta", "min_eig_rho")}}
                trunc_records.append(rec)
                print("TRUNC", name, k, mode, "->", rec["after_pgd"], flush=True)
                if res["cross_product_fro_max"] < m0["cross_product_fro_max"]:
                    npz = os.path.join(CANDS, name + "_trunc_k%d_%s_pgd.npz" % (k, mode))
                    np.savez(npz, rho=rho, betas=best_b)
                    man = {"candidate": name + "_trunc_k%d_%s_pgd" % (k, mode),
                           "source": "R2-W09 rank-truncate+redistribute + PGD",
                           "npz": os.path.basename(npz),
                           "rho_hash": c7sq.hash_array(rho),
                           "betas_hash": c7sq.hash_array(best_b),
                           "verify": c7sq.verify_ensemble(rho, best_b),
                           "is_certified_code": False,
                           "status": "near_candidate_not_code (residual >= 1e-12)"}
                    with open(os.path.join(CANDS, name + "_trunc_k%d_%s_pgd.manifest.json" % (k, mode)), "w") as fh:
                        json.dump(man, fh, indent=2)
    out["moves"]["W07_truncate_redistribute"] = trunc_records
    out["runtime_sec"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "targeted_moves.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("runtime", out["runtime_sec"])


if __name__ == "__main__":
    main()
