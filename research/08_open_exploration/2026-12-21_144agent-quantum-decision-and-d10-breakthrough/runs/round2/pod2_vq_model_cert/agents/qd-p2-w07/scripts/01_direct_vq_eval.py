#!/usr/bin/env python3
"""qd-p2-w07 / Round-2: direct V_Q Gram-localizer evaluation on explicit
Round-1 Pod-2 m=11 beta-ensembles.

Mapping used (fixed by VQ_MODEL_INTERFACE.md / prior DEFINITIONS.md):
    H := rho,        A_i^u := beta_i^u        (i=0..10, u=0..48)
because the beta-ensemble conditions sum_u beta_i^u = rho and
beta_i^u beta_j^v = 0 are exactly the protocol conditions
sum_u A_i^u = H, A_i^u A_j^v = 0.
Word space W = span{1} U {A_i^u}, dim 540; word matrices are explicit r x r
matrices.  tau(X) = Tr(X)/d with d = ambient local dimension r (rank(rho)
is also recorded; restricting H,A to range(rho) gives an equivalent smaller
d with the same PSD signs).
Clique Q0 = {(0,0),(0,1),(1,0),(1,1)} (indices 0,1,7,8 in c7sq VERT order).
B_i(Q0) = sum_{u in Q0} A_i^u; V_Q = sum_i B_i(Q0).
Gram blocks L_{XY}[w,w'] = tau(w^dagger X Y w') (w,w' in W).
K_V = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]]
K_i = [[L_{H^2}, L_{H B_i}], [L_{B_i H}, L_{B_i^2}]]
All built directly from matrix products, no model arrays.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
ARR = os.path.join(AGENT, "arrays")
os.makedirs(OUT, exist_ok=True)
os.makedirs(ARR, exist_ok=True)

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAMP = os.path.join(
    ROOT,
    "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
)
PRIOR = os.path.join(
    ROOT,
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2",
)
sys.path.insert(0, os.path.join(PRIOR, "common"))
import c7sq  # noqa: E402

R1 = os.path.join(CAMP, "runs/round1/pod2_quantum_lower/agents")
M = 11
N = 49
# clique Q0 vertices in c7sq.VERT order: (0,0)=0,(0,1)=1,(1,0)=7,(1,1)=8
Q0 = [(0, 0), (0, 1), (1, 0), (1, 1)]
QIDX = [c7sq.VERT.index(q) for q in Q0]
assert QIDX == [0, 1, 7, 8], QIDX

CANDIDATES = [
    ("w02_rlbfgs_d7_r49_best", "qd-p2-w02/outputs/best/rlbfgs_d7_r49_best_arrays.npz",
     "best overall; weakly non-uniform; r49", 49),
    ("w03_lbfgs_gc_d6_cont", "qd-p2-w03/outputs/arrays/lbfgs_gc_d6_cont.npz",
     "w03 L-BFGS gc_d6_cont; r36", 36),
    ("w02_rlbfgs_d6_best", "qd-p2-w02/outputs/best/rlbfgs_d6_best_arrays.npz",
     "w02 RLBFGS d6; r36", 36),
    ("w01_pgd_gc_d6", "qd-p2-w01/outputs/pgd_smoke/gns_gc_d6_pgd2.npz",
     "w01 PGD2 Gc d6; genuinely non-uniform; r36", 36),
    ("w09_K8_r8_best", "qd-p2-w09/outputs/arrays/best_r8_K8_cplx_random_adam_cross_s1081.npz",
     "w09 d=8 K=8 best residual 2.840272e-5; r8", 8),
    ("w01_canonical_Gc_r16", "qd-p2-w01/outputs/canonical/gns_gc_d4_r16.npz",
     "prior canonical Gc r16; r16", 16),
    ("w03_lbfgs_gc_d5_cont", "qd-p2-w03/outputs/arrays/lbfgs_gc_d5_cont.npz",
     "w03 gc_d5_cont; r25", 25),
    ("w02_rlbfgs_d5_best", "qd-p2-w02/outputs/best/rlbfgs_d5_best_arrays.npz",
     "w02 RLBFGS d5; r25", 25),
    ("w01_pgd_cluster_r22", "qd-p2-w01/outputs/pgd_smoke/gns_cc_r22_pgd2.npz",
     "w01 cluster-complete r22 PGD2; r22", 22),
    ("w01_canonical_Gc_d5_r25", "qd-p2-w01/outputs/canonical/gns_gc_d5_r25.npz",
     "canonical raw Gc d5 r25; non-PSD raw", 25),
    ("w02_rlbfgs_d4_uniform_artifact", "qd-p2-w02/outputs/best/rlbfgs_d4_best_arrays.npz",
     "uniform artifact control; r16", 16),
    ("w03_polished_d6_uniform_artifact",
     "qd-p2-w03/outputs/candidates/lbfgs_polished_d6_lbfgs/lbfgs_polished_d6_lbfgs_candidate.npz",
     "uniform artifact control; r36", 36),
]


def sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def herm(x):
    return 0.5 * (x + x.conj().T)


def build_words(H, A):
    """W list of 540 matrices, order: 1, A_0^0..A_0^48, A_1^0.."""
    r = H.shape[0]
    W = np.empty((1 + M * N, r, r), dtype=np.complex128)
    W[0] = np.eye(r, dtype=np.complex128)
    W[1:] = A.reshape(M * N, r, r)
    return W


def gram_WXW(W, X, Y, d):
    """L_{XY}[a,b] = Tr(W[a]^dagger X Y W[b]) / d."""
    r = W.shape[1]
    B = X @ Y
    # T[a,s,q] = sum_p conj(W[a,p,q]) B[p,s]
    T = np.einsum("apq,ps->asq", W.conj(), B, optimize=True)
    G = T.reshape(W.shape[0], r * r) @ W.reshape(W.shape[0], r * r).T
    return G / d


def gram_selftest(rng):
    r = 4
    X = rng.standard_normal((r, r)) + 1j * rng.standard_normal((r, r)); X = herm(X)
    Y = rng.standard_normal((r, r)) + 1j * rng.standard_normal((r, r)); Y = herm(Y)
    W = rng.standard_normal((5, r, r)) + 1j * rng.standard_normal((5, r, r))
    G = gram_WXW(W, X, Y, r)
    G2 = np.array([[np.trace(W[a].conj().T @ X @ Y @ W[b]) / r for b in range(5)] for a in range(5)])
    return float(np.max(np.abs(G - G2)))


def analyze_candidate(name, relpath, note, r_expect):
    t0 = time.time()
    path = os.path.join(R1, relpath)
    z = np.load(path, allow_pickle=True)
    rho = np.asarray(z["rho"], dtype=np.complex128)
    betas = np.asarray(z["betas"], dtype=np.complex128)
    assert rho.shape == (r_expect, r_expect), (rho.shape, r_expect)
    assert betas.shape == (M, N, r_expect, r_expect), betas.shape
    r = r_expect
    H = rho
    A = betas
    # original verifier
    ver = c7sq.verify_ensemble(H, A)
    min_eig_rho = float(np.min(np.linalg.eigvalsh(herm(H))))
    ev_rho = np.linalg.eigvalsh(herm(H))
    rank_rho = int(np.sum(ev_rho > 1e-10 * max(ev_rho.max(), 1e-30)))
    # uniform deviation
    uni = max(float(np.linalg.norm(A[i, u] - H / 49.0)) for i in range(M) for u in range(N))
    # message symmetry
    msgvar = max(float(np.linalg.norm(A[i] - A[0])) for i in range(1, M))
    W = build_words(H, A)
    # Gram blocks needed
    HH = gram_WXW(W, H, H, r)
    HH = herm(HH)
    Bs = np.array([A[i, QIDX].sum(axis=0) for i in range(M)])  # (M,r,r)
    Vq = Bs.sum(axis=0)
    VV = herm(gram_WXW(W, Vq, Vq, r))
    HV = gram_WXW(W, H, Vq, r)
    KV = np.block([[HH, HV], [HV.conj().T, VV]])
    KV = herm(KV)
    def eig_info(K):
        ev = np.linalg.eigvalsh(herm(K))
        return {
            "min_eig": float(ev[0]),
            "max_eig": float(ev[-1]),
            "n_neg_below_-1e-9": int(np.sum(ev < -1e-9)),
            "n_neg_below_-1e-12": int(np.sum(ev < -1e-12)),
            "n_neg_any": int(np.sum(ev < 0.0)),
            "eig_0_1_2": [float(x) for x in ev[:3]],
            "eig_last_2": [float(x) for x in ev[-2:]],
        }
    kv_info = eig_info(KV)
    # K_i blocks. K_0 is always computed; all 11 K_i are expensive (one
    # 1080x1080 eig each), so only compute all when QD_FULL_KI=1.
    full_ki = os.environ.get("QD_FULL_KI", "0") == "1"
    Ki_infos = []
    Bi_diag = []
    for i in range(M):
        if i != 0 and not full_ki:
            Ki_infos.append({"i": i, "min_eig": None, "computed": False})
            continue
        Bi = Bs[i]
        HBi = gram_WXW(W, H, Bi, r)
        BiBi = herm(gram_WXW(W, Bi, Bi, r))
        Ki = herm(np.block([[HH, HBi], [HBi.conj().T, BiBi]]))
        inf = eig_info(Ki)
        inf["i"] = i
        inf["computed"] = True
        Ki_infos.append(inf)
        Bi_diag.append(inf["min_eig"])
    # derived localizer min eig: (H - V_Q)^2 via compression
    HmV = H - Vq
    R2 = herm(gram_WXW(W, HmV, HmV, r))
    r2_info = eig_info(R2)
    # hermiticity/asym checks
    gram_herm_err = {
        "HH_asym": float(np.max(np.abs(HH - HH.conj().T))),
        "VV_asym": float(np.max(np.abs(VV - VV.conj().T))),
        "KV_asym": float(np.max(np.abs(KV - KV.conj().T))),
        "HV_minus_VH_adj": float(np.max(np.abs(HV - gram_WXW(W, Vq, H, r).conj().T))),
    }
    rec = {
        "name": name,
        "path": relpath,
        "note": note,
        "sha256_file": sha_file(path),
        "r": r,
        "rank_rho": rank_rho,
        "d_tau": r,
        "tr_H": float(np.trace(H).real),
        "min_eig_rho": min_eig_rho,
        "residual_metric": ver["residual_metric"],
        "cross_product_fro_max": ver["cross_product_fro_max"],
        "sum_residual": ver["sum_residual"],
        "min_eig_beta": ver["min_eig_beta"],
        "uniform_dev": uni,
        "message_variation_fro_max": msgvar,
        "K_V": kv_info,
        "K_0": Ki_infos[0],
        "K_i_min_eig": {str(i): Ki_infos[i]["min_eig"] for i in range(M)},
        "K_i_all_min_eig": (float(min(Ki_infos[i]["min_eig"] for i in range(M))) if full_ki else None),
        "K_i_full_computed": bool(full_ki),
        "L_HH_min_eig": float(np.min(np.linalg.eigvalsh(HH))),
        "L_VQ2_min_eig": eig_info(VV)["min_eig"],
        "L_HminusVQ_sq_min_eig": r2_info["min_eig"],
        "gram_herm_err": gram_herm_err,
        "elapsed_s": time.time() - t0,
    }
    # violated constraints at tolerance 1e-9 and 1e-12
    def violated(min_eig, tol=1e-9):
        return bool(min_eig < -tol)
    rec["violated_constraints_tol1e-9"] = {
        "K_V": violated(kv_info["min_eig"]),
        "K_0": violated(Ki_infos[0]["min_eig"]),
        "any_K_i": (any(violated(Ki_infos[i]["min_eig"]) for i in range(M)) if full_ki else None),
        "L_HminusVQ_sq": violated(r2_info["min_eig"]),
    }
    rec["violated_constraints_tol1e-12"] = {
        "K_V": violated(kv_info["min_eig"], 1e-12),
        "K_0": violated(Ki_infos[0]["min_eig"], 1e-12),
        "any_K_i": (any(violated(Ki_infos[i]["min_eig"], 1e-12) for i in range(M)) if full_ki else None),
    }
    rec["K_V_negative_eigs_below_tol1e-9"] = kv_info["n_neg_below_-1e-9"]
    rec["K_V_negative_eigs_below_tol1e-12"] = kv_info["n_neg_below_-1e-12"]
    # save compact per-candidate JSON + the full-space K_V spectrum (eigs)
    evkv = np.linalg.eigvalsh(KV)
    np.save(os.path.join(ARR, f"KV_eigs_{name}.npy"), evkv.astype(np.float64))
    with open(os.path.join(OUT, f"candidate_{name}.json"), "w") as f:
        json.dump(rec, f, indent=2)
    print(f"[{name}] r={r} rank={rank_rho} res={ver['residual_metric']:.4e} "
          f"uniform_dev={uni:.3e} K_V_min={kv_info['min_eig']:.6e} "
          f"K_0_min={Ki_infos[0]['min_eig']:.6e} "
          f"minK_i={rec['K_i_all_min_eig']} "
          f"dt={time.time()-t0:.1f}s", flush=True)
    return rec


def main():
    rng = np.random.default_rng(123)
    st = gram_selftest(rng)
    print("gram self-test max err:", st, flush=True)
    assert st < 1e-12
    out = {"agent": "qd-p2-w07", "module": "01_direct_vq_eval", "gram_selftest_err": st,
           "mapping": "H=rho, A_i^u=beta_i^u, tau=Tr/d with d=ambient r",
           "Q0_idx": QIDX, "candidates": []}
    only = sys.argv[1:] if len(sys.argv) > 1 else None
    for name, relpath, note, r_exp in CANDIDATES:
        if only is not None and name not in only:
            continue
        rec = analyze_candidate(name, relpath, note, r_exp)
        out["candidates"].append(rec)
        with open(os.path.join(OUT, "01_direct_vq_eval.json"), "w") as f:
            json.dump(out, f, indent=2)
    print("done", flush=True)


if __name__ == "__main__":
    main()
