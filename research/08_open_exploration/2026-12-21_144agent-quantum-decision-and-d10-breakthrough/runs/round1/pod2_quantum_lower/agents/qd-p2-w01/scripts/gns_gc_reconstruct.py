#!/usr/bin/env python3
"""Canonical reconstruction + independent audit of the corrected site-dependent
GNS multiplication-operator extraction Gc on C7 (strong) C7, m = 11.

Source pseudo-moment (read-only input):
  round-1 upper W08: baseline_m11_x_p0.0005.json (degree-3 SCS m=11, p=0.0005)
Moment builders (read-only):
  2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py
Definitions / verifier (read-only):
  round-2 common/c7sq.py

Authoritative formula (prior W06/W07/W09/lead audit, confirmed numerically here):
  M = build_full_M2(11, par, X)        540 x 540 moment matrix
  L0 = build_full_L(11, par, X, 0, 0)  540 x 540 localizing matrix at a0=(0,0)
  M = U diag(mu) U^*, mu descending, lam = top-r eigenvalues, E = top-r eigenvectors
  D = diag(lam),   newidx = build_newidx(i, u)   (permutation of the 540 words)
  Gc(i,u) = D^{-1/2} ( E[newidx]^T L0 E[newidx] ) D^{-1/2}
  (the transpose is the plain transpose exactly as in prior W07 gns_r16.py;
   E is numerically real so .T and .conj().T agree to ~1e-18).
  H_i = sum_u Gc(i,u), H0 = (H_0 + H_0^*)/2, TrH0 = Tr H0
  rho = H0/TrH0, beta_i^u = Gc(i,u)/TrH0.

Contrast (collapsed W08 Gu formula, NOT a GNS tuple):
  Gu(i,u) = D^{-1/2} ( E[newidx]^T (L0 E)[newidx] ) D^{-1/2}
          = D^{-1/2} (E^T L0 E) D^{-1/2}, independent of (i,u).

Writes only under this agent's outputs/:
  outputs/canonical/gns_gc_d{4,5,6}_r{16,25,36}.{npz,manifest.json}
  outputs/raw/Gc_d{4,5,6}_r{16,25,36}_raw.npz
  outputs/gns_gc_reconstruction.json
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import sys
import time
from pathlib import Path

for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
CANON = OUT / "canonical"
RAW = OUT / "raw"
CANON.mkdir(parents=True, exist_ok=True)
RAW.mkdir(parents=True, exist_ok=True)

# HERE.parents: [0]=agent, [1]=agents, [2]=pod2_quantum_lower, [3]=round1, [4]=runs, [5]=campaign
CAMPAIGN = HERE.parents[5]
ROOT = CAMPAIGN.parents[2]
PRIOR_CAMPAIGN = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
PRIOR = PRIOR_CAMPAIGN / "runs/round2/pod4_lower_round2"
PRIOR_R1 = PRIOR_CAMPAIGN / "runs/round1/pod4_quantum_alpha"

BASELINE = PRIOR_R1 / "upper/agents/lq-p4u-w08/outputs/baseline_m11_x_p0.0005.json"
OLD_MOD = ROOT / "research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py"
C7SQ_PATH = PRIOR / "common/c7sq.py"
W07_JSON = PRIOR / "agents/lq-p4l-w07/outputs/gns_r16.json"
LEAD_JSON = PRIOR / "agents/lq-pod4-lower/outputs/lead_gns_correct.json"
W06_JSON = PRIOR / "agents/lq-p4l-w06/outputs/gns_extract.json"
W09_JSON = PRIOR / "agents/lq-p4l-w09/outputs/gns_reconstruction.json"

for _p in (BASELINE, OLD_MOD, C7SQ_PATH, W07_JSON, LEAD_JSON, W06_JSON, W09_JSON):
    assert _p.is_file(), f"missing read-only input: {_p}"

sys.path.insert(0, str(C7SQ_PATH.parent))
import c7sq  # noqa: E402

N = 49
M_MSG = 11
VERTICES = [(a, b) for a in range(7) for b in range(7)]
VIDX = {v: i for i, v in enumerate(VERTICES)}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def herm(x):
    return 0.5 * (x + np.conj(np.swapaxes(x, -1, -2)))


def build_newidx(itarget: int, utarget: int) -> np.ndarray:
    """Exact permutation used by prior W07 gns_r16.py / lead Gc reconstruction."""
    newidx = np.zeros(1 + M_MSG * N, dtype=int)
    newidx[0] = 0
    pi = list(range(M_MSG))
    if itarget != 0:
        pi[0], pi[itarget] = itarget, 0
    ux, uy = VERTICES[utarget]
    for i2 in range(M_MSG):
        for u2, (a, b) in enumerate(VERTICES):
            vv = ((a + ux) % 7, (b + uy) % 7)
            newidx[1 + i2 * N + u2] = 1 + pi[i2] * N + VIDX[vv]
    return newidx


def cmp(ours, ref, rtol=1e-10, atol=1e-14):
    ours_f = float(ours)
    ref_f = float(ref)
    diff = abs(ours_f - ref_f)
    rel = diff / max(abs(ref_f), 1e-300)
    return {
        "ours": ours_f,
        "ref": ref_f,
        "abs_diff": diff,
        "rel_diff": rel,
        "match": bool(diff <= atol + rtol * abs(ref_f)),
    }


def main():
    t0 = time.time()
    inputs = {
        "baseline_json": str(BASELINE),
        "baseline_sha256": sha256_file(BASELINE),
        "old_npa2_sdp": str(OLD_MOD),
        "old_npa2_sdp_sha256": sha256_file(OLD_MOD),
        "c7sq_py": str(C7SQ_PATH),
        "c7sq_py_sha256": sha256_file(C7SQ_PATH),
        "prior_w07_json": str(W07_JSON),
        "prior_w07_json_sha256": sha256_file(W07_JSON),
        "prior_lead_json": str(LEAD_JSON),
        "prior_lead_json_sha256": sha256_file(LEAD_JSON),
        "prior_w06_json": str(W06_JSON),
        "prior_w06_json_sha256": sha256_file(W06_JSON),
        "prior_w09_json": str(W09_JSON),
        "prior_w09_json_sha256": sha256_file(W09_JSON),
    }
    with open(BASELINE, "r", encoding="utf-8") as fh:
        rec = json.load(fh)
    X = np.array(rec["x_vector"], dtype=float)
    assert X.ndim == 1 and np.isfinite(X).all()
    with open(W07_JSON, "r", encoding="utf-8") as fh:
        w07 = json.load(fh)
    with open(LEAD_JSON, "r", encoding="utf-8") as fh:
        lead = json.load(fh)
    with open(W06_JSON, "r", encoding="utf-8") as fh:
        w06 = json.load(fh)
    with open(W09_JSON, "r", encoding="utf-8") as fh:
        w09 = json.load(fh)

    spec = importlib.util.spec_from_file_location("old_npa2_sdp", str(OLD_MOD))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    par = mod.build_parameterization(M_MSG)
    p_val = float(X[par["idx_p"]])
    t_build = time.time()
    M2 = mod.build_full_M2(M_MSG, par, X)
    L0 = mod.build_full_L(M_MSG, par, X, 0, 0)
    build_seconds = time.time() - t_build

    evM, evecs = np.linalg.eigh(M2)
    order = np.argsort(evM)[::-1]
    Efull = evecs[:, order]
    ev_desc = evM[order]
    pos_sorted = np.sort(np.clip(evM, 0.0, None))[::-1]
    evL = np.linalg.eigvalsh(0.5 * (L0 + L0.conj().T))
    matrix_diag = {
        "dim": int(M2.shape[0]),
        "p": p_val,
        "M2_min_eig": float(evM[0]),
        "M2_max_eig": float(evM[-1]),
        "M2_hermiticity_err": float(np.max(np.abs(M2 - M2.conj().T))),
        "M2_max_abs_imag": float(np.max(np.abs(M2.imag))),
        "M2_rank_gt_1e-10": int(np.sum(evM > 1e-10)),
        "L0_min_eig": float(evL[0]),
        "L0_max_eig": float(evL[-1]),
        "L0_hermiticity_err": float(np.max(np.abs(L0 - L0.conj().T))),
        "L0_max_abs_imag": float(np.max(np.abs(L0.imag))),
        "build_seconds": round(build_seconds, 3),
        "n_positive_eigs": int(np.sum(evM > 0.0)),
    }

    report = {
        "agent": "qd-p2-w01",
        "pod": "pod2_quantum_lower",
        "assignment": "GNS Gc canonical reconstruction and audit",
        "status": "numerical_non_certificate",
        "claim": (
            "Canonical reconstruction and independent audit of the corrected "
            "site-dependent GNS multiplication-operator extraction Gc from the "
            "degree-3 SCS m=11 p=0.0005 pseudo-moment for d=4,5,6 (r=16,25,36). "
            "All candidates are PSD/PSD-like numerical near-ensembles, NOT codes; "
            "residuals are orders of magnitude above 1e-12 and no alpha* claim is made."
        ),
        "inputs": inputs,
        "formula": {
            "authoritative_Gc": (
                "Gc(i,u) = D^{-1/2} (E[newidx]^T L0 E[newidx]) D^{-1/2}, "
                "D = diag(lam_top_r), lam_top_r = top-r eigenvalues of M2, "
                "E = top-r eigenvectors of M2 (540 x r), "
                "newidx = build_newidx(i,u) (540-permutation, newidx[0]=0)."
            ),
            "normalization": "H_i = sum_u Gc(i,u); H0=(H_0+H_0^*)/2; rho=H0/Tr(H0); beta_i^u=Gc(i,u)/Tr(H0)",
            "shorthand_clarification": (
                "The brief's shorthand 'invsqrt(E^T L0 E) E^T L0 E invsqrt(E^T L0 E)' "
                "read literally with E^T L0 E = D would return the identity; the "
                "concrete prior code (W07 gns_r16.py) with conjugation by "
                "D=diag(lam)=E^T M2 E is authoritative and is reproduced here."
            ),
            "collapsed_Gu": (
                "Gu(i,u) = D^{-1/2} E[newidx]^T (L0 E)[newidx] D^{-1/2} = "
                "D^{-1/2} E^T L0 E D^{-1/2} (site/message constant artifact); "
                "computed here only as a cross-check of the prior W06/W09 numbers."
            ),
        },
        "matrix_diagnostics": matrix_diag,
        "d": {},
    }

    for d in (4, 5, 6):
        td = time.time()
        r = d * d
        lam = pos_sorted[:r].copy()
        assert np.all(lam > 0.0), (d, float(np.min(lam)))
        E = Efull[:, :r]
        inv_sqrt = 1.0 / np.sqrt(lam)

        # --- corrected site-dependent Gc (direct convention of W07 gns_r16.py) ---
        Gs_unsym = np.zeros((M_MSG, N, r, r), dtype=np.complex128)
        Gs_conjT = np.zeros((M_MSG, N, r, r), dtype=np.complex128)
        for it in range(M_MSG):
            for ut in range(N):
                ni = build_newidx(it, ut)
                if it == 0 and ut == 0:
                    assert int(ni[0]) == 0 and len(set(ni.tolist())) == ni.size
                Ei = E[ni]
                core = Ei.T @ L0 @ Ei
                Gs_unsym[it, ut] = core * inv_sqrt[:, None] * inv_sqrt[None, :]
                if it == 0 and ut == 0:
                    core_c = Ei.conj().T @ L0 @ Ei
                    Gs_conjT[it, ut] = core_c * inv_sqrt[:, None] * inv_sqrt[None, :]
        conjT_vs_T_at00 = float(np.max(np.abs(Gs_unsym[0, 0] - Gs_conjT[0, 0])))
        herm_err_raw = float(np.max(np.abs(Gs_unsym - np.conj(np.transpose(Gs_unsym, (0, 1, 3, 2))))))
        Gs = herm(Gs_unsym)
        herm_after = float(np.max(np.abs(Gs - np.conj(np.transpose(Gs, (0, 1, 3, 2))))))
        min_eig_all_G_unsym = float(np.min(np.linalg.eigvalsh(herm(Gs_unsym))))
        min_eig_all_G_sym = float(np.min(np.linalg.eigvalsh(Gs)))

        Hs_unsym = Gs_unsym.sum(axis=1)
        Hs = Gs.sum(axis=1)
        H0_unsym = 0.5 * (Hs_unsym[0] + Hs_unsym[0].conj().T)
        H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
        trH0 = float(np.trace(H0).real)
        trH0_unsym = float(np.trace(H0_unsym).real)
        evH0 = np.linalg.eigvalsh(H0)
        rho = H0 / trH0
        betas = Gs / trH0
        rho_unsym = H0_unsym / trH0_unsym
        betas_unsym = Gs_unsym / trH0_unsym

        ver_norm = c7sq.verify_ensemble(rho, betas)
        ver_raw = c7sq.verify_ensemble(H0, Gs)
        ver_norm_unsym = c7sq.verify_ensemble(rho_unsym, betas_unsym)
        ver_raw_unsym = c7sq.verify_ensemble(H0_unsym, Gs_unsym)

        # site / message variation diagnostics
        diff_to_00 = Gs - Gs[0, 0][None, None]
        site_var_max_abs_raw = float(np.max(np.abs(diff_to_00)))
        site_var_fro_raw = float(np.max(np.linalg.norm(diff_to_00.reshape(-1, r, r), axis=(1, 2))))
        site_var_max_abs_norm = float(site_var_max_abs_raw / trH0)
        site_var_fro_norm = float(site_var_fro_raw / trH0)
        Hdiff = float(np.max([np.max(np.abs(Hs[i] - H0)) for i in range(M_MSG)]))
        Hdiff_allpairs = float(max(np.max(np.abs(Hs[i] - Hs[j])) for i in range(M_MSG) for j in range(i + 1, M_MSG)))

        # --- W08 collapsed Gu artifact (cross-check of prior W06/W09 numbers) ---
        Bmat = L0 @ E
        ni00 = build_newidx(0, 0)
        Gu_const = (E[ni00].T @ Bmat[ni00]) * inv_sqrt[:, None] * inv_sqrt[None, :]
        Gu_var = 0.0
        for (it, ut) in [(1, 0), (0, 1), (5, 17), (10, 48)]:
            ni = build_newidx(it, ut)
            Gt = (E[ni].T @ Bmat[ni]) * inv_sqrt[:, None] * inv_sqrt[None, :]
            Gu_var = max(Gu_var, float(np.max(np.abs(Gt - Gu_const))))
        Gus = np.broadcast_to(Gu_const, (M_MSG, N, r, r)).copy()
        Gus = herm(Gus)
        H0u = herm(Gus.sum(axis=1)[0])
        trH0u = float(np.trace(H0u).real)
        rhou = H0u / trH0u
        betasu = Gus / trH0u
        ver_gu = c7sq.verify_ensemble(rhou, betasu)
        gu_const_vs_gc_delta = float(np.max(np.abs(Gu_const - Gs[0, 0])))

        # --- save canonical arrays via common c7sq.save_candidate ---
        meta = {
            "agent": "qd-p2-w01",
            "source": "degree-3 SCS m=11 p=0.0005 pseudo-moment; corrected site-dependent GNS Gc",
            "formula": "Gc(i,u)=D^{-1/2} E[newidx]^T L0 E[newidx] D^{-1/2}",
            "normalization": "rho=H0/Tr(H0), betas=Gc/Tr(H0)",
            "d": d,
            "r": r,
            "m": M_MSG,
            "raw_TrH0": trH0,
            "label": "numerical_near_candidate_NOT_a_code",
            "residual_metric": ver_norm["residual_metric"],
        }
        prefix = f"gns_gc_d{d}_r{r}"
        man = c7sq.save_candidate(CANON, rho, betas, meta=meta, prefix=prefix)
        canon_npz = CANON / (prefix + ".npz")
        canon_man = CANON / (prefix + ".manifest.json")

        # --- save raw Gc matrices and extraction internals ---
        raw_npz = RAW / f"Gc_d{d}_r{r}_raw.npz"
        np.savez_compressed(
            raw_npz,
            Gc=Gs.astype(np.complex128),
            Gc_unsym=Gs_unsym.astype(np.complex128),
            H0=H0.astype(np.complex128),
            Hs=Hs.astype(np.complex128),
            lam=lam.astype(np.float64),
            E=E.astype(np.complex128),
            TrH0=np.float64(trH0),
            Gu_const=Gu_const.astype(np.complex128),
        )

        drec = {
            "d": d,
            "r": r,
            "m": M_MSG,
            "lambda_top_r_min": float(np.min(lam)),
            "lambda_top_r_max": float(np.max(lam)),
            "lambda_top_r_condition": float(np.max(lam) / np.min(lam)),
            "Tr_H0_raw": trH0,
            "Tr_H0_raw_unsym": trH0_unsym,
            "H0_eigs": {
                "min": float(evH0[0]),
                "max": float(evH0[-1]),
                "trace": float(np.sum(evH0)),
                "condition": float(evH0[-1] / max(evH0[0], 1e-300)),
            },
            "raw": {
                "min_eig_all_G_unsym": min_eig_all_G_unsym,
                "min_eig_all_G_sym": min_eig_all_G_sym,
                "hermiticity_err_unsym": herm_err_raw,
                "hermiticity_err_sym": herm_after,
                "conjT_vs_T_at_00_max_abs": conjT_vs_T_at00,
                "H0_min_eig": float(evH0[0]),
                "H0_max_eig": float(evH0[-1]),
                "max_i_diff_Hi_H0": Hdiff,
                "max_allpair_diff_Hi_Hj": Hdiff_allpairs,
                "site_variation_max_abs_raw": site_var_max_abs_raw,
                "site_variation_fro_raw": site_var_fro_raw,
                "site_variation_max_abs_normalized": site_var_max_abs_norm,
                "site_variation_fro_normalized": site_var_fro_norm,
                "verify_ensemble_sym": ver_raw,
                "verify_ensemble_unsym": ver_raw_unsym,
            },
            "normalized": {
                "verify_ensemble": ver_norm,
                "verify_ensemble_unsym": ver_norm_unsym,
                "rho_trace": float(np.trace(rho).real),
                "hermiticity_rho": float(np.max(np.abs(rho - rho.conj().T))),
                "hermiticity_beta_max": float(np.max(np.abs(betas - np.conj(np.transpose(betas, (0, 1, 3, 2)))))),
                "min_eig_rho": ver_norm["min_eig_rho"],
                "min_eig_beta": ver_norm["min_eig_beta"],
                "sum_residual": ver_norm["sum_residual"],
                "cross_product_fro_max": ver_norm["cross_product_fro_max"],
                "residual_metric": ver_norm["residual_metric"],
                "feasible_numeric_1e-12": bool(ver_norm["feasible_numeric_1e-12"]),
                "site_variation_max_abs": site_var_max_abs_norm,
            },
            "gu_collapsed_check": {
                "Tr_H0u_raw": trH0u,
                "site_variation_max_abs": Gu_var,
                "max_abs_diff_Gu_vs_Gc_at_00": gu_const_vs_gc_delta,
                "verify_ensemble_normalized": ver_gu,
            },
            "files": {
                "canonical_npz": str(canon_npz),
                "canonical_npz_sha256": sha256_file(canon_npz),
                "canonical_manifest": str(canon_man),
                "canonical_manifest_sha256": sha256_file(canon_man),
                "raw_npz": str(raw_npz),
                "raw_npz_sha256": sha256_file(raw_npz),
                "rho_hash": c7sq.hash_array(rho),
                "betas_hash": c7sq.hash_array(betas),
                "Gc_hash": c7sq.hash_array(Gs),
            },
            "seconds": round(time.time() - td, 3),
        }
        report["d"][str(d)] = drec
        print(
            "d=%d r=%d TrH0=%.15g min_eig_G=%.6e min_eig_rho=%.6e min_eig_beta=%.6e "
            "cross=%.15e sum=%.3e sitevar_raw=%.3e sitevar_norm=%.3e"
            % (
                d, r, trH0, min_eig_all_G_unsym, ver_norm["min_eig_rho"],
                ver_norm["min_eig_beta"], ver_norm["cross_product_fro_max"],
                ver_norm["sum_residual"], site_var_max_abs_raw,
                site_var_max_abs_norm,
            ),
            flush=True,
        )

    # ---------------- comparisons with prior reports ----------------
    d4 = report["d"]["4"]
    w07d = w07["G_direct"]
    leadd = lead["d"]["4"]
    ref = {}
    ref["W07_G_direct_d4"] = {
        "rho_trace": cmp(d4["Tr_H0_raw"], w07d["rho_trace"]),
        "min_eig_all_G": cmp(d4["raw"]["min_eig_all_G_unsym"], w07d["min_eig_all_G"]),
        "H0_min_eig_before_norm": cmp(d4["raw"]["H0_min_eig"], w07d["H0_min_eig_before_norm"]),
        "H0_max_eig_before_norm": cmp(d4["raw"]["H0_max_eig"], w07d["H0_max_eig_before_norm"]),
        "max_i_diff_Hi_H0": cmp(d4["raw"]["max_i_diff_Hi_H0"], w07d["max_i_diff_Hi_H0"]),
        "hermiticity_err": cmp(d4["raw"]["hermiticity_err_unsym"], w07d["hermiticity_err"]),
        "max_cross_product_fro_scaled": cmp(
            d4["normalized"]["verify_ensemble_unsym"]["cross_product_fro_max"],
            w07d["max_cross_product_fro_scaled"],
        ),
        "sum_residual_scaled": cmp(
            d4["normalized"]["verify_ensemble_unsym"]["sum_residual"],
            w07d["sum_residual_scaled"],
        ),
        "residual_metric_scaled": cmp(
            d4["normalized"]["verify_ensemble_unsym"]["residual_metric"],
            w07d["residual_metric_scaled"],
        ),
    }
    ref["lead_Gc_d4_normalized"] = {
        "min_eig_rho": cmp(d4["normalized"]["min_eig_rho"], leadd["normalized"]["min_eig_rho"]),
        "min_eig_beta": cmp(d4["normalized"]["min_eig_beta"], leadd["normalized"]["min_eig_beta"]),
        "sum_residual": cmp(d4["normalized"]["sum_residual"], leadd["normalized"]["sum_residual"]),
        "cross_product_fro_max": cmp(d4["normalized"]["cross_product_fro_max"], leadd["normalized"]["cross_product_fro_max"]),
        "cross_product_fro_rel": cmp(d4["normalized"]["verify_ensemble"]["cross_product_fro_rel"], leadd["normalized"]["cross_product_fro_rel"]),
        "hermiticity_rho": cmp(d4["normalized"]["hermiticity_rho"], leadd["normalized"]["hermiticity_rho"]),
        "hermiticity_beta_max": cmp(d4["normalized"]["hermiticity_beta_max"], leadd["normalized"]["hermiticity_beta_max"]),
        "feasible_numeric_1e-12_equal": bool(
            d4["normalized"]["feasible_numeric_1e-12"] == leadd["normalized"]["feasible_numeric_1e-12"]
        ),
    }
    for d in (4, 5, 6):
        ds = str(d)
        gu = report["d"][ds]["gu_collapsed_check"]
        vg = gu["verify_ensemble_normalized"]
        ref[f"Gu_d{d}_W06"] = {
            "Tr_H0_raw": cmp(gu["Tr_H0u_raw"], w06["d"][ds]["H0_trace_raw"]),
            "min_eig_all_G_raw": cmp(gu["verify_ensemble_normalized"]["min_eig_beta"] * gu["Tr_H0u_raw"], w06["d"][ds]["min_eig_all_G_raw"]),
            "min_eig_rho": cmp(vg["min_eig_rho"], w06["d"][ds]["verify_ensemble"]["min_eig_rho"]),
            "min_eig_beta": cmp(vg["min_eig_beta"], w06["d"][ds]["verify_ensemble"]["min_eig_beta"]),
            "sum_residual": cmp(vg["sum_residual"], w06["d"][ds]["verify_ensemble"]["sum_residual"]),
            "cross_product_fro_max": cmp(vg["cross_product_fro_max"], w06["d"][ds]["verify_ensemble"]["cross_product_fro_max"]),
        }
        ref[f"Gu_d{d}_W09"] = {
            "Tr_H0_raw": cmp(gu["Tr_H0u_raw"], w09["d"][ds]["Tr_H0_raw"]),
            "min_eig_rho": cmp(vg["min_eig_rho"], w09["d"][ds]["min_eig_rho"]),
            "min_eig_beta": cmp(vg["min_eig_beta"], w09["d"][ds]["min_eig_beta"]),
            "sum_residual": cmp(vg["sum_residual"], w09["d"][ds]["sum_residual"]),
            "cross_product_fro_max": cmp(vg["cross_product_fro_max"], w09["d"][ds]["cross_product_fro_max"]),
        }
    report["reference_comparison"] = ref
    report["all_reference_matches"] = bool(
        all(v["match"] for group in ref.values() for k, v in group.items() if isinstance(v, dict) and "match" in v)
    )
    report["runtime_sec"] = round(time.time() - t0, 3)

    out_json = OUT / "gns_gc_reconstruction.json"
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, allow_nan=False)
    print("all_reference_matches =", report["all_reference_matches"], flush=True)
    print("wrote", out_json, "runtime_sec", report["runtime_sec"], flush=True)


if __name__ == "__main__":
    main()
