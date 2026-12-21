#!/usr/bin/env python3
"""Extend the canonical corrected site-dependent GNS Gc extraction to the
original local dimensions d=7,8,9,10,11 (r=d^2=49,64,81,100,121).

Formula (same as gns_gc_reconstruct.py / W07 gns_r16.py):
  M2 = old_npa2_sdp.build_full_M2(11, par, X)
  L0 = old_npa2_sdp.build_full_L(11, par, X, 0, 0)
  evM, evecs = np.linalg.eigh(M2); order=argsort(evM)[::-1]; pos=sort(clip(evM,0))[::-1]
  E_r = evecs[:, order][:, :r]; lam = pos[:r]
  Gc(i,u) = D^{-1/2} ( E_r[newidx(i,u)]^T L0 E_r[newidx(i,u)] ) D^{-1/2}
  rho = H0/Tr(H0), betas = Gc/Tr(H0).

Writes outputs/gns_gc_highdim_summary.json and canonical rho/betas .npz for
r=49 (d=7) and r=64 (d=8) under outputs/highdim/ (larger r: summary only).
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import sys
import time
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
HIGH = OUT / "highdim"
HIGH.mkdir(parents=True, exist_ok=True)
CAMPAIGN = HERE.parents[5]
ROOT = CAMPAIGN.parents[2]
PRIOR_CAMPAIGN = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
PRIOR = PRIOR_CAMPAIGN / "runs/round2/pod4_lower_round2"
PRIOR_R1 = PRIOR_CAMPAIGN / "runs/round1/pod4_quantum_alpha"
BASELINE = PRIOR_R1 / "upper/agents/lq-p4u-w08/outputs/baseline_m11_x_p0.0005.json"
OLD_MOD = ROOT / "research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py"
C7SQ_PATH = PRIOR / "common/c7sq.py"
sys.path.insert(0, str(C7SQ_PATH.parent))
import c7sq  # noqa: E402

N = 49
M_MSG = 11
VERTICES = [(a, b) for a in range(7) for b in range(7)]
VIDX = {v: i for i, v in enumerate(VERTICES)}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def herm(x):
    return 0.5 * (x + np.conj(np.swapaxes(x, -1, -2)))


def build_newidx(itarget: int, utarget: int) -> np.ndarray:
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


def main():
    t0 = time.time()
    with open(BASELINE, "r", encoding="utf-8") as fh:
        rec = json.load(fh)
    X = np.array(rec["x_vector"], dtype=float)
    spec = importlib.util.spec_from_file_location("old_npa2_sdp", str(OLD_MOD))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    par = mod.build_parameterization(M_MSG)
    M2 = mod.build_full_M2(M_MSG, par, X)
    L0 = mod.build_full_L(M_MSG, par, X, 0, 0)
    evM, evecs = np.linalg.eigh(M2)
    order = np.argsort(evM)[::-1]
    Efull = evecs[:, order]
    pos_sorted = np.sort(np.clip(evM, 0.0, None))[::-1]

    perm = {}
    for it in range(M_MSG):
        for ut in range(N):
            perm[(it, ut)] = build_newidx(it, ut)
    assert len(perm) == M_MSG * N

    report = {
        "agent": "qd-p2-w01",
        "pod": "pod2_quantum_lower",
        "assignment": "Extend canonical corrected GNS Gc to d=7..11 (r=49,64,81,100,121)",
        "formula": (
            "Gc(i,u)=D^{-1/2} E_r[newidx]^T L0 E_r[newidx] D^{-1/2}, "
            "D=diag(lam_top_r), lam_top_r=top-r eigenvalues of M2; "
            "E_r from np.linalg.eigh(M2) ordering (W07 convention). "
            "rho=H0/TrH0, betas=Gc/TrH0, NO PSD projection applied."
        ),
        "input": {"baseline_json": str(BASELINE), "baseline_sha256": sha256_file(BASELINE),
                  "c7sq_py_sha256": sha256_file(C7SQ_PATH),
                  "old_npa2_sdp_sha256": sha256_file(OLD_MOD)},
        "d": {},
    }

    save_canonical_rs = {49, 64}
    for d in (7, 8, 9, 10, 11):
        r = d * d
        td = time.time()
        lam = pos_sorted[:r].copy()
        assert np.all(lam > 0.0), (r, float(np.min(lam)))
        E = Efull[:, :r]
        inv_sqrt = 1.0 / np.sqrt(lam)
        Gs = np.empty((M_MSG, N, r, r), dtype=np.complex128)
        for it in range(M_MSG):
            for ut in range(N):
                idx = perm[(it, ut)]
                Ei = E[idx]
                core = Ei.T @ L0 @ Ei
                Gs[it, ut] = core * inv_sqrt[:, None] * inv_sqrt[None, :]
        herm_err_raw = float(np.max(np.abs(Gs - np.conj(np.transpose(Gs, (0, 1, 3, 2))))))
        Gs = herm(Gs)
        min_eig_all_G_raw = float(np.min(np.linalg.eigvalsh(Gs)))
        Hs = Gs.sum(axis=1)
        H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
        trH0 = float(np.trace(H0).real)
        evH0 = np.linalg.eigvalsh(H0)
        Hdiff = float(np.max([np.max(np.abs(Hs[i] - H0)) for i in range(M_MSG)]))
        diff00 = Gs - Gs[0, 0][None, None]
        site_var_max_abs_raw = float(np.max(np.abs(diff00)))
        site_var_fro_raw = float(np.max(np.linalg.norm(diff00.reshape(-1, r, r), axis=(1, 2))))
        del diff00
        rho = H0 / trH0
        # scale in place to save memory; betas = Gs/TrH0
        Gs /= trH0
        betas = Gs
        uniform = rho / N
        u_norm = float(np.linalg.norm(uniform, "fro"))
        uni_fro = 0.0
        uni_abs = 0.0
        for i in range(M_MSG):
            for u in range(N):
                Dm = betas[i, u] - uniform
                uni_fro = max(uni_fro, float(np.linalg.norm(Dm, "fro")))
                uni_abs = max(uni_abs, float(np.max(np.abs(Dm))))
        ver = c7sq.verify_ensemble(rho, betas)
        rec_d = {
            "d": d,
            "r": r,
            "m": M_MSG,
            "Tr_H0_raw": trH0,
            "H0_min_eig_raw": float(evH0[0]),
            "H0_max_eig_raw": float(evH0[-1]),
            "min_eig_all_G_raw": min_eig_all_G_raw,
            "min_eig_rho": ver["min_eig_rho"],
            "min_eig_beta": ver["min_eig_beta"],
            "min_eig_rho_raw": ver["min_eig_rho"] * trH0,
            "min_eig_beta_raw": ver["min_eig_beta"] * trH0,
            "hermiticity_err_raw": herm_err_raw,
            "hermiticity_rho": ver["hermiticity_rho"],
            "hermiticity_beta_max": ver["hermiticity_beta_max"],
            "max_i_diff_Hi_H0_raw": Hdiff,
            "site_variation_max_abs_raw": site_var_max_abs_raw,
            "site_variation_fro_raw": site_var_fro_raw,
            "site_variation_max_abs_normalized": site_var_max_abs_raw / trH0,
            "uniform_dev_max_fro": uni_fro,
            "uniform_dev_max_abs": uni_abs,
            "uniform_ref_fro": u_norm,
            "uniform_dev_max_fro_rel": float(uni_fro / max(u_norm, 1e-300)),
            "residual_metric": ver["residual_metric"],
            "cross_product_fro_max": ver["cross_product_fro_max"],
            "cross_product_fro_rel": ver["cross_product_fro_rel"],
            "sum_residual": ver["sum_residual"],
            "sum_residual_rel": ver["sum_residual_rel"],
            "rho_fro": ver["rho_fro"],
            "feasible_numeric_1e-12": bool(ver["feasible_numeric_1e-12"]),
            "lambda_min": float(np.min(lam)),
            "lambda_max": float(np.max(lam)),
            "seconds": round(time.time() - td, 3),
        }
        if r in save_canonical_rs:
            meta = {
                "agent": "qd-p2-w01",
                "source": "degree-3 SCS m=11 p=0.0005 pseudo-moment; corrected site-dependent GNS Gc high-d extension",
                "formula": "Gc(i,u)=D^{-1/2} E_r[newidx]^T L0 E_r[newidx] D^{-1/2}",
                "normalization": "rho=H0/Tr(H0), betas=Gc/Tr(H0)",
                "d": d, "r": r, "m": M_MSG, "raw_TrH0": trH0,
                "label": "numerical_near_candidate_NOT_a_code",
                "residual_metric": ver["residual_metric"],
                "min_eig_beta": ver["min_eig_beta"],
                "min_eig_rho": ver["min_eig_rho"],
            }
            pref = f"gns_gc_d{d}_r{r}"
            man = c7sq.save_candidate(HIGH, rho, betas, meta=meta, prefix=pref)
            npz = HIGH / (pref + ".npz")
            manp = HIGH / (pref + ".manifest.json")
            rec_d["saved"] = {
                "npz": str(npz),
                "npz_sha256": sha256_file(npz),
                "manifest": str(manp),
                "manifest_sha256": sha256_file(manp),
                "rho_hash": c7sq.hash_array(rho),
                "betas_hash": c7sq.hash_array(betas),
                "manifest_obj": man,
            }
        report["d"][str(d)] = rec_d
        print("d=%d r=%d TrH0=%.12g cross=%.9e sum=%.2e min_eig_rho=%.4e min_eig_beta=%.4e minG=%.4e sitevar_norm=%.3e uniform_dev_fro=%.4e (%.1fs)"
              % (d, r, trH0, ver["cross_product_fro_max"], ver["sum_residual"],
                 ver["min_eig_rho"], ver["min_eig_beta"], min_eig_all_G_raw,
                 site_var_max_abs_raw / trH0, uni_fro, time.time() - td), flush=True)
        del Gs, betas, rho, Hs, H0

    report["runtime_sec"] = round(time.time() - t0, 3)
    out = OUT / "gns_gc_highdim_summary.json"
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, allow_nan=False)
    print("wrote", out, "runtime_sec", report["runtime_sec"], flush=True)


if __name__ == "__main__":
    main()
