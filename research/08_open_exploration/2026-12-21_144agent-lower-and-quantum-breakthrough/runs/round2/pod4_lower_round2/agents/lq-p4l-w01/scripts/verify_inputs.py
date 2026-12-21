#!/usr/bin/env python3
"""Rapid verification / aggregation of existing round-1 warm sources in the
general-K block-frame parametrisation.  Read-only on round-1 inputs; writes
only outputs/round2_summary.json and outputs/input_verification.json.

NOT a new search: Round-2 wrap-up arrived immediately after activation; this
script only calibrates the library, finite-difference checks the analytic
gradient, and independently recomputes Fo for representative round-1 arrays.
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r2lib as L
import c7sq

AGENT_DIR = os.path.dirname(HERE)
OUT = os.path.join(AGENT_DIR, "outputs")
R1 = os.path.abspath(os.path.join(AGENT_DIR, "..", "..", "..", "..", "round1", "pod4_quantum_alpha", "lower", "agents"))
W01 = os.path.join(R1, "lq-p4l-w01")
W05 = os.path.join(R1, "lq-p4l-w05")
W07 = os.path.join(R1, "lq-p4l-w07")
W11 = os.path.join(R1, "lq-p4l-w11")


def fd_check(r=4, K=2):
    rng = np.random.default_rng(4242)
    Q = L.random_stiefel_blocks(11, K, r, 99)
    theta = rng.normal(size=r) * 0.3
    Fo, GQ, gth, _ = L.blockframe_grad(Q, theta)
    eps = 1e-6
    # theta euclidean gradient
    err_th = 0.0
    for a in range(r):
        tp = theta.copy(); tp[a] += eps
        tm = theta.copy(); tm[a] -= eps
        fd = (L.objective_only(Q, tp) - L.objective_only(Q, tm)) / (2 * eps)
        err_th = max(err_th, abs(fd - gth[a]))
    # Q tangent directional derivative: compare with c * Re<GQ, T>
    # use tangent T from random ambient after projection; retraction polar
    err_Q_rel = []
    for _ in range(3):
        T = rng.normal(size=Q.shape) + 1j * rng.normal(size=Q.shape)
        T = L.stiefel_project_blocks(Q, T)
        tQ = L.polar_blocks(Q + eps * T)
        tmQ = L.polar_blocks(Q - eps * T)
        fd = (L.objective_only(tQ, theta) - L.objective_only(tmQ, theta)) / (2 * eps)
        an = float(np.real(np.sum(GQ.conj() * T)))
        err_Q_rel.append(abs(fd - an) / max(abs(fd), 1e-12))
    # also explicit block-W objective consistency
    Fo_exp = L.explicit_blocks_Fo(Q, theta)
    return {
        "r": r, "K": K, "Fo": float(Fo),
        "max_abs_err_grad_theta": float(err_th),
        "max_rel_err_grad_Q_vs_Re": float(max(err_Q_rel)),
        "Fo_vs_explicit_block_W": float(abs(Fo - Fo_exp)),
    }


def calibration():
    out = []
    for r in range(3, 17):
        for K in sorted(set([2, min(4, r), r])):
            if K < 2 or K > r:
                continue
            Fo, oe = L.classical_m10_check(r, K)
            out.append({"r": r, "K": K, "Fo_classical_m10": Fo, "orth_err": oe})
    return out


def fo_from_betas_general(rho, betas):
    MT = L.m_contract(betas)
    Fo = 0.0
    m = betas.shape[0]
    for i in range(m):
        for j in range(i + 1, m):
            Fo += 2.0 * float(np.real(np.einsum("uab,uba->", betas[i], MT[j])))
    return float(Fo)


def reconstruct_w11(r, K, prefix):
    path = os.path.join(W11, "outputs", "arrays", prefix + ".npz")
    z = np.load(path)
    A = z["A"]; rho = z["rho"]
    lam = np.real(np.diag(rho)).copy()
    lam = np.clip(lam, 1e-300, None); lam = lam / lam.sum()
    theta = np.log(lam)
    Q = np.zeros((11, L.NV, K, r), dtype=np.complex128)
    for i in range(11):
        for u in range(L.NV):
            w, V = np.linalg.eigh(0.5 * (A[i, u] + A[i, u].conj().T))
            idx = np.argsort(w)[::-1][:K]
            for kk, kk_idx in enumerate(idx):
                Q[i, u, kk, :] = math.sqrt(max(w[kk_idx], 0.0)) * V[:, kk_idx].conj()
    Q = L.polar_blocks(Q)
    Fo = L.objective_only(Q, theta)
    z.close()
    return Q, theta, Fo, lam


def verify_w11_examples():
    out = []
    cases = [(3, 2, "blockframe_r3_K2_warm_seed20264921"),
             (5, 5, "blockframe_r5_K5_warm_seed20267221"),
             (8, 4, "blockframe_r8_K4_warm_seed20270121")]
    for r, K, prefix in cases:
        with open(os.path.join(W11, "outputs", "arrays", prefix + ".manifest.json")) as fh:
            man = json.load(fh)
        Q, theta, Fo, lam = reconstruct_w11(r, K, prefix)
        fm = L.fast_metrics(Q, theta)
        out.append({
            "source": "W11", "r": r, "K": K, "prefix": prefix,
            "reported_Fo": float(man["meta"]["Fo_blockframe"]),
            "our_Fo_from_reconstructed_Q": float(Fo),
            "abs_diff": float(abs(Fo - man["meta"]["Fo_blockframe"])),
            "Q_orth_err": fm["Q_orth_err"],
            "cross_product_fro_max_fast": fm["cross_product_fro_max"],
            "reported_cross_product_fro_max": float(man["meta"]["beta_metrics"]["cross_prod_fro_max"]),
        })
    return out


def verify_w05_example():
    path = os.path.join(W05, "outputs", "candidates", "povm_5_cplx_best.npz")
    z = np.load(path)
    rho = z["rho"]; betas = z["betas"]
    r = betas.shape[-1]
    Fo_b = fo_from_betas_general(rho, betas)
    # convert general beta ensemble to K=r block frame
    rho_h = 0.5 * (rho + rho.conj().T)
    dw, U = np.linalg.eigh(rho_h)
    dw = np.clip(dw, 0.0, None); dw = dw / dw.sum()
    T = np.einsum("ba,iubc,cd->iuad", U.conj(), betas, U, optimize=True)
    Q = np.zeros((11, L.NV, r, r), dtype=np.complex128)
    for i in range(11):
        for u in range(L.NV):
            B = 0.5 * (T[i, u] + T[i, u].conj().T)
            w, V = np.linalg.eigh(B)
            idx = np.argsort(w)[::-1]
            for kk, kk_idx in enumerate(idx[:r]):
                v = math.sqrt(max(w[kk_idx], 0.0)) * V[:, kk_idx]
                Q[i, u, kk, :] = v.conj() / np.sqrt(np.maximum(dw, 1e-300))
    Qp = L.polar_blocks(Q)
    theta = np.log(np.maximum(dw, 1e-300))
    Fo_q = L.objective_only(Qp, theta)
    z.close()
    return {"source": "W05", "r": r, "K": r, "file": "povm_5_cplx_best.npz",
            "Fo_from_betas": float(Fo_b), "Fo_from_reconstructed_block_K=r": float(Fo_q),
            "Q_orth_err": L.overall_orth_err(Qp),
            "reported_residual_metric": 4.86169659627599e-05}


def verify_w07_psd_example():
    path = os.path.join(W07, "outputs", "psd_best", "best_psd_r9_s2.npz")
    z = np.load(path)
    Y = z["Y"]; rho = z["rho"]; r = Y.shape[2]; K = Y.shape[3]
    A = np.einsum("iuak,iubk->iuab", Y, Y.conj(), optimize=True)
    # check sum_u A = I
    sumA_err = float(np.max(np.abs(A.sum(axis=1) - np.eye(r)[None])))
    rho_h = 0.5 * (rho + rho.conj().T)
    dw, U = np.linalg.eigh(rho_h)
    dw = np.clip(dw, 0.0, None); dw = dw / dw.sum()
    sd = np.sqrt(dw)
    # beta = rho^{1/2} A rho^{1/2}
    betas = A * sd[None, None, :, None] * sd[None, None, None, :]
    Fo_b = fo_from_betas_general(np.diag(dw).astype(np.complex128), betas)
    T = np.einsum("ba,iubk->iuak", U.conj(), Y, optimize=True)
    Q = np.zeros((11, L.NV, K, r), dtype=np.complex128)
    # Q[i,u,k,a] = conj(T[i,u,a,k]) / sd[a] * sd[a]? derived conj(T[a,k])
    Q = np.conj(T.transpose(0, 1, 3, 2))  # (11,49,K,r)
    Qp = L.polar_blocks(Q)
    theta = np.log(np.maximum(dw, 1e-300))
    Fo_q = L.objective_only(Qp, theta)
    z.close()
    return {"source": "W07_psd_s2", "r": int(r), "K": int(K),
            "Fo_from_betas": float(Fo_b), "Fo_from_reconstructed_block": float(Fo_q),
            "Q_orth_err": L.overall_orth_err(Qp), "sum_u_A_minus_I_max_abs": sumA_err}


def verify_k1_frames():
    out = []
    frames = []
    for r in range(3, 13):
        p = os.path.join(W01, "outputs", "best_frames", "r%02d_best.npz" % r)
        if os.path.exists(p):
            frames.append(("W01", r, p))
    for r in range(9, 17):
        p = os.path.join(W07, "outputs", "frame_best", "best_frame_r%d.npz" % r)
        if os.path.exists(p):
            frames.append(("W07_frame", r, p))
    for src, r, p in frames:
        z = np.load(p)
        Q1 = np.asarray(z["Q"], dtype=np.complex128)
        lam = np.sort(np.abs(np.asarray(z["lam"], dtype=np.float64)))
        rho_eig = np.asarray(z["lam"], dtype=np.float64) ** 2
        rho_eig = rho_eig / rho_eig.sum()
        theta = np.log(np.maximum(rho_eig, 1e-300))
        K = 2 if r >= 2 else 1
        Qk = np.zeros((11, L.NV, K, r), dtype=np.complex128)
        Qk[:, :, 0, :] = Q1
        Fo = L.objective_only(Qk, theta)
        out.append({"source": src, "r": r, "K_test": K, "Fo_K1_embedded": float(Fo),
                    "lam_sorted_abs": [float(x) for x in lam[::-1]]})
        z.close()
    return out


def main():
    t0 = time.time()
    res = {"description": "Rapid verification/aggregation of round-1 warm sources in general-K block frame; no new optimization sweep.",
           "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S%z")}
    res["finite_difference_gradient_check"] = fd_check()
    res["calibration_m10_fo_zero"] = calibration()
    res["calibration_all_zero"] = all(x["Fo_classical_m10"] < 1e-24 and x["orth_err"] < 1e-12
                                      for x in res["calibration_m10_fo_zero"])
    res["W11_reconstruction_checks"] = verify_w11_examples()
    res["W05_general_conversion_check"] = verify_w05_example()
    res["W07_psd_s2_conversion_check"] = verify_w07_psd_example()
    res["K1_frame_embeddings"] = verify_k1_frames()
    res["elapsed_sec"] = time.time() - t0
    L.W_json(os.path.join(OUT, "input_verification.json"), res)
    # compact summary of best known Fo per (r,K) from read-only round-1 inputs
    best = {}
    # W01 / W07 K=1
    for rec in res["K1_frame_embeddings"]:
        key = "r%02d_K01" % rec["r"]
        prev = best.get(key)
        if prev is None or rec["Fo_K1_embedded"] < prev["Fo"]:
            best[key] = {"r": rec["r"], "K": 1, "Fo": rec["Fo_K1_embedded"], "source": rec["source"]}
    # W11 reported values (best per r,K from round1 summary)
    with open(os.path.join(W11, "outputs", "summary.json")) as fh:
        w11 = json.load(fh)
    for rs, kd in w11["blockframe_sweep"]["by_r_K"].items():
        r = int(rs)
        for ks, v in kd.items():
            K = int(ks)
            key = "r%02d_K%02d" % (r, K)
            cand = {"r": r, "K": K, "Fo": float(v["best_Fo"]), "source": "W11_reported",
                    "seed": v.get("best_seed"), "init": v.get("best_init")}
            if key not in best or cand["Fo"] < best[key]["Fo"]:
                best[key] = cand
    # W05 general r=5 candidate K=r Fo computed
    w05 = res["W05_general_conversion_check"]
    key = "r%02d_K%02d" % (w05["r"], w05["K"])
    cand = {"r": w05["r"], "K": w05["K"], "Fo": w05["Fo_from_reconstructed_block_K=r"], "source": "W05_general_candidate"}
    if key not in best or cand["Fo"] < best[key]["Fo"]:
        best[key] = cand
    w07 = res["W07_psd_s2_conversion_check"]
    key = "r%02d_K%02d" % (w07["r"], w07["K"])
    cand = {"r": w07["r"], "K": w07["K"], "Fo": w07["Fo_from_reconstructed_block"], "source": "W07_psd_s2_candidate"}
    if key not in best or cand["Fo"] < best[key]["Fo"]:
        best[key] = cand

    # explicitly include W05 r=3,4 general candidates via direct betas Fo only
    for rr, fn in ((3, "povm_3_cplx_best.npz"), (4, "povm_4_cplx_best.npz")):
        p = os.path.join(W05, "outputs", "candidates", fn)
        if os.path.exists(p):
            z = np.load(p)
            Fo_b = fo_from_betas_general(z["rho"], z["betas"])
            key = "r%02d_K%02d" % (rr, rr)
            cand = {"r": rr, "K": rr, "Fo": Fo_b, "source": "W05_general_betas_Fo_only"}
            if key not in best or cand["Fo"] < best[key]["Fo"]:
                best[key] = cand
            z.close()
    summary = {
        "agent": "lq-p4l-w01", "pod": "pod4_lower",
        "description": "Round-2 R2-6 W01: general-K block-frame implementation + verification/aggregation of round-1 warm sources. NO new R2 optimization sweep was executed: the Round-2 wrap-up directive arrived immediately after activation.",
        "status": "numerical",
        "candidate_below_1e-12": False,
        "m11_povm_manifest_written": False,
        "library": "scripts/r2lib.py (block-frame Fo/gradient, Adam/RCG/L-BFGS-B functions implemented; analytic gradient FD-checked)",
        "warm_sources": ["W01 best_frames r3..12 (K=1)", "W07 frame_best r9..16 (K=1)",
                          "W11 best blockframe arrays r3..8 K in {1,2,4,r}",
                          "W05 general POVM r3..5 (K=r)", "W07 psd s2 r9..12 (K=2)"],
        "verification": {
            "finite_difference_gradient_check": res["finite_difference_gradient_check"],
            "calibration_all_zero": res["calibration_all_zero"],
            "W11_reconstruction_checks": res["W11_reconstruction_checks"],
            "W05_general_conversion_check": res["W05_general_conversion_check"],
            "W07_psd_s2_conversion_check": res["W07_psd_s2_conversion_check"],
        },
        "best_foreknown_by_rK": best,
        "best_foreknown_table": [
            {"r": v["r"], "K": v["K"], "Fo": v["Fo"], "source": v["source"]}
            for k, v in sorted(best.items())],
        "uncompleted": [
            "No new Adam/RCG/L-BFGS-B optimization launched in Round 2 (wrap-up directive).",
            "No multi-start r=3..16 K>1 targeted sweep; only round-1 read-only best values and verification.",
            "No best arrays/manifests resaved for new (r,K) because no new optimization outputs exist.",
        ],
        "elapsed_sec": res["elapsed_sec"],
    }
    L.W_json(os.path.join(OUT, "round2_summary.json"), summary)
    print(json.dumps({
        "fd_check": res["finite_difference_gradient_check"],
        "calibration_all_zero": res["calibration_all_zero"],
        "W11_checks": res["W11_reconstruction_checks"],
        "W05": res["W05_general_conversion_check"],
        "W07psd": res["W07_psd_s2_conversion_check"],
        "elapsed_sec": res["elapsed_sec"],
    }, indent=2))
    print("best known entries:", len(best))
    return 0


if __name__ == "__main__":
    sys.exit(main())
