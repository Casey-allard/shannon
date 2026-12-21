#!/usr/bin/env python3
"""Classify the cluster-complete PSD Gc controls r=14 and r=22, save their
canonical rho/betas, and optionally run 2 free-rho PGD steps from r=22.

Cluster-complete truncations are unions of whole degenerate eigenspaces of M2
(no partial-cluster cut), so residual metrics are gauge invariant.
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
CC = OUT / "cluster_complete"
CC.mkdir(parents=True, exist_ok=True)
SMOKE = OUT / "pgd_smoke"
SMOKE.mkdir(parents=True, exist_ok=True)
CAMPAIGN = HERE.parents[5]
ROOT = CAMPAIGN.parents[2]
PRIOR_CAMPAIGN = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
PRIOR = PRIOR_CAMPAIGN / "runs/round2/pod4_lower_round2"
PRIOR_R1 = PRIOR_CAMPAIGN / "runs/round1/pod4_quantum_alpha"
BASELINE = PRIOR_R1 / "upper/agents/lq-p4u-w08/outputs/baseline_m11_x_p0.0005.json"
OLD_MOD = ROOT / "research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py"
sys.path.insert(0, str((PRIOR / "common").resolve()))
import c7sq  # noqa: E402

sys.path.insert(0, str(HERE))
import pgd_stationarity as PG  # noqa: E402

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

    report = {
        "agent": "qd-p2-w01",
        "note": (
            "Cluster-complete GNS Gc controls r=14,22: unions of whole degenerate M2 "
            "eigenspaces; uniform_dev = max ||beta_i^u - rho/49||; no PSD projection."
        ),
        "controls": {},
    }
    for r in (14, 22):
        td = time.time()
        lam = pos_sorted[:r].copy()
        E = Efull[:, :r]
        inv_sqrt = 1.0 / np.sqrt(lam)
        Gs = np.empty((M_MSG, N, r, r), dtype=np.complex128)
        for it in range(M_MSG):
            for ut in range(N):
                idx = build_newidx(it, ut)
                Ei = E[idx]
                Gs[it, ut] = (Ei.T @ L0 @ Ei) * inv_sqrt[:, None] * inv_sqrt[None, :]
        Gs = herm(Gs)
        min_eig_G_raw = float(np.min(np.linalg.eigvalsh(Gs)))
        Hs = Gs.sum(axis=1)
        H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
        trH0 = float(np.trace(H0).real)
        rho = H0 / trH0
        betas = Gs / trH0
        ver = c7sq.verify_ensemble(rho, betas)
        ev_rho = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
        uniform = rho / N
        u_norm = float(np.linalg.norm(uniform, "fro"))
        uni_fro = 0.0
        uni_abs = 0.0
        uni_op2 = 0.0
        for i in range(M_MSG):
            for u in range(N):
                Dm = betas[i, u] - uniform
                uni_fro = max(uni_fro, float(np.linalg.norm(Dm, "fro")))
                uni_abs = max(uni_abs, float(np.max(np.abs(Dm))))
                uni_op2 = max(uni_op2, float(np.linalg.norm(Dm, 2)))
        site_var_raw = float(np.max(np.abs(Gs - Gs[0, 0][None, None])))
        rec_r = {
            "r": r,
            "Tr_H0_raw": trH0,
            "H0_min_eig_raw": float(np.min(np.linalg.eigvalsh(H0))),
            "H0_max_eig_raw": float(np.max(np.linalg.eigvalsh(H0))),
            "min_eig_all_G_raw": min_eig_G_raw,
            "site_variation_max_abs_raw": site_var_raw,
            "site_variation_max_abs_normalized": site_var_raw / trH0,
            "rho_eigen": {
                "min": float(ev_rho[0]),
                "max": float(ev_rho[-1]),
                "spread_max_minus_min": float(ev_rho[-1] - ev_rho[0]),
                "condition_max_over_min": float(ev_rho[-1] / max(ev_rho[0], 1e-300)),
                "trace": float(np.sum(ev_rho)),
                "purity_Tr_rho2": float(np.real(np.trace(rho @ rho))),
                "eigs_ascending": [float(x) for x in ev_rho],
            },
            "uniform_dev": {
                "uniform_ref_fro": u_norm,
                "max_fro": uni_fro,
                "max_abs": uni_abs,
                "max_op2": uni_op2,
                "max_fro_rel": float(uni_fro / max(u_norm, 1e-300)),
                "max_abs_ref": float(np.max(np.abs(uniform))),
                "max_abs_rel": float(uni_abs / max(float(np.max(np.abs(uniform))), 1e-300)),
                "genuinely_nonuniform": bool(uni_fro > 1e-8 * max(u_norm, 1e-300)),
            },
            "verify": {k: ver[k] for k in
                       ("rho_fro", "hermiticity_rho", "hermiticity_beta_max", "min_eig_rho",
                        "min_eig_beta", "sum_residual", "cross_product_fro_max",
                        "cross_product_fro_rel", "residual_metric", "feasible_numeric_1e-12")},
            "label": ("PSD numerical near-ensemble (NOT a code)" if ver["min_eig_beta"] >= -1e-12
                      else "non-PSD near-ensemble (NOT a code)"),
        }
        # save canonical arrays for both controls
        pref = f"gns_cc_r{r}"
        man = c7sq.save_candidate(
            CC, rho, betas,
            meta={"agent": "qd-p2-w01", "source": "cluster-complete corrected GNS Gc control",
                  "r": r, "m": M_MSG, "raw_TrH0": trH0,
                  "label": "numerical_near_candidate_NOT_a_code",
                  "residual_metric": ver["residual_metric"]},
            prefix=pref)
        rec_r["saved"] = {
            "npz": str(CC / (pref + ".npz")),
            "npz_sha256": sha256_file(CC / (pref + ".npz")),
            "manifest": str(CC / (pref + ".manifest.json")),
            "manifest_sha256": sha256_file(CC / (pref + ".manifest.json")),
            "manifest_obj": man,
        }
        # stationarity diagnostics
        F, cross, G = PG.objective_and_grad(betas)
        Gt, pinfo = PG.tangent_projections(G, betas)
        rec_r["F0"] = float(F)
        rec_r["stationarity"] = pinfo
        report["controls"][str(r)] = rec_r
        print("r=%d cross=%.9e sum=%.2e min_eig_rho=%.6e min_eig_beta=%.6e rho_spread=%.6e uniform_fro=%.6e rel=%.4e"
              % (r, ver["cross_product_fro_max"], ver["sum_residual"], ver["min_eig_rho"],
                 ver["min_eig_beta"], ev_rho[-1] - ev_rho[0], uni_fro, uni_fro / u_norm), flush=True)

        if r == 22:
            print("  PGD from cluster-complete r=22 PSD control", flush=True)
            t1 = time.time()
            rho2, beta2, hist = PG.pgd_steps(rho, betas, max_steps=2, proj_iters=3)
            improved = bool(hist[-1].get("F0", np.inf) < F)
            rec_r["pgd2"] = {"history": hist, "improved": improved,
                             "seconds": round(time.time() - t1, 3)}
            if improved:
                pref2 = "gns_cc_r22_pgd2"
                man2 = c7sq.save_candidate(
                    SMOKE, rho2, beta2,
                    meta={"agent": "qd-p2-w01",
                          "source": "2 free-rho PGD steps from cluster-complete r=22 Gc PSD control",
                          "r": 22, "m": M_MSG,
                          "label": "numerical_non_certificate_pgd_smoke",
                          "residual_metric": hist[-1].get("residual_metric")},
                    prefix=pref2)
                rec_r["pgd2"]["saved"] = {
                    "npz": str(SMOKE / (pref2 + ".npz")),
                    "npz_sha256": sha256_file(SMOKE / (pref2 + ".npz")),
                    "manifest": str(SMOKE / (pref2 + ".manifest.json")),
                    "manifest_sha256": sha256_file(SMOKE / (pref2 + ".manifest.json")),
                    "manifest_obj": man2,
                }
            print("  r=22 PGD improved=%s final residual=%s min_eig_beta=%s"
                  % (improved, hist[-1].get("residual_metric"), hist[-1].get("min_eig_beta")), flush=True)
        del Gs, betas, rho, Hs, H0
        _ = td
    report["runtime_sec"] = round(time.time() - t0, 3)
    out = OUT / "cluster_controls.json"
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2, allow_nan=False)
    print("wrote", out, "runtime_sec", report["runtime_sec"], flush=True)


if __name__ == "__main__":
    main()
