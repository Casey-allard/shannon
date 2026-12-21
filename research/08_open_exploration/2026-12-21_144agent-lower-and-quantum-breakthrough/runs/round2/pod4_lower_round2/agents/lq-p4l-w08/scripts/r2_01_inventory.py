#!/usr/bin/env python3
"""R2 W08 -- inventory of Round-1 near-candidates (read-only inputs).

Reproduces residual metrics with the authoritative common/c7sq.py and
reconstructs the rank-16 GNS candidate from the upper W08 falsifier logic.
Saves normalized starting-point arrays under outputs/start/.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/r2_01_inventory.py
"""
from __future__ import annotations

import importlib.util
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
START = OUT / "start"
START.mkdir(parents=True, exist_ok=True)
LOGS = AGENT / "logs"
LOGS.mkdir(exist_ok=True)

CAMPAIGN = HERE.parents[5]  # .../2026-12-21_144agent-lower-and-quantum-breakthrough
COMMON = CAMPAIGN / "runs" / "round2" / "pod4_lower_round2" / "common"
sys.path.insert(0, str(COMMON))
import c7sq  # noqa: E402

R1L = CAMPAIGN / "runs" / "round1" / "pod4_quantum_alpha" / "lower" / "agents"
R1U = CAMPAIGN / "runs" / "round1" / "pod4_quantum_alpha" / "upper" / "agents"


def metrics(rho, betas):
    res = c7sq.verify_ensemble(rho, betas)
    keys = ("m", "r", "rho_fro", "hermiticity_rho", "hermiticity_beta_max",
            "min_eig_rho", "min_eig_beta", "sum_residual", "sum_residual_rel",
            "cross_product_fro_max", "cross_product_fro_rel",
            "trace_product_abs_max_nontrivial", "residual_metric",
            "feasible_numeric_1e-12")
    return {k: res[k] for k in keys}


def rank_hist(betas, tol=1e-8):
    r = betas.shape[-1]
    out = {}
    for i in range(betas.shape[0]):
        for u in range(betas.shape[1]):
            e = np.linalg.eigvalsh(0.5 * (betas[i, u] + betas[i, u].conj().T))
            rk = int(np.sum(e > tol * max(1.0, e[-1])))
            out[str(rk)] = out.get(str(rk), 0) + 1
    return dict(sorted(out.items()))


def save_start(name, **arrs):
    path = START / (name + ".npz")
    np.savez(path, **arrs)
    return str(path.relative_to(AGENT))


def w05():
    names = ["povm_5_cplx_best", "povm_5_real_best", "povm_4_real_best",
             "povm_3_cplx_best", "povm_4_cplx_best", "povm_3_real_best",
             "povm_2_cplx_best", "block_5_4_cplx_best"]
    out = {}
    for nm in names:
        p = R1L / "lq-p4l-w05" / "outputs" / "candidates" / (nm + ".npz")
        if not p.exists():
            continue
        z = np.load(p, allow_pickle=False)
        rho, betas = z["rho"], z["betas"]
        m = metrics(rho, betas)
        m["rank_hist_beta"] = rank_hist(betas)
        m["source"] = str(p.relative_to(CAMPAIGN))
        if nm == "povm_5_cplx_best":
            m["saved_start"] = save_start("w05_r5_cplx", rho=rho, betas=betas)
        out[nm] = m
    return out


def w02():
    files = ["ap_dr/pgd_r3_uniform_s0_final.npz", "ap_dr/pgd_r3_free_s0_final.npz",
             "ap_dr/ap_r3_uniform_ztop1_s0_final.npz",
             "ap_dr/ap_r3_free_ztop1_s0_final.npz",
             "ap_dr/dr_r3_uniform_ztop1_s0_final.npz",
             "ap_dr/pilot_ap_r3_final.npz", "ap_dr/pilot_dr_r3_final.npz",
             "ap_dr/pilot_ap_soft_r3_final.npz"]
    out = {}
    base = R1L / "lq-p4l-w02" / "outputs"
    for rel in files:
        p = base / rel
        if not p.exists():
            continue
        z = np.load(p, allow_pickle=False)
        if "rho" in z and "betas" in z:
            rho, betas = z["rho"], z["betas"]
        else:
            continue
        m = metrics(rho, betas)
        m["rank_hist_beta"] = rank_hist(betas)
        m["source"] = str(p.relative_to(CAMPAIGN))
        if rel == "ap_dr/pgd_r3_uniform_s0_final.npz":
            m["saved_start"] = save_start("w02_r3_uniform", rho=rho, betas=betas)
        out[rel] = m
    return out


def w07():
    out = {}
    for rr in (9, 10, 11, 12):
        p = R1L / "lq-p4l-w07" / "outputs" / "psd_best" / f"best_psd_r{rr}_s2.npz"
        z = np.load(p, allow_pickle=False)
        Y, rho, L = z["Y"], z["rho"], z["L"]
        ev, evec = np.linalg.eigh(0.5 * (rho + rho.conj().T))
        ev = np.clip(ev, 1e-300, None)
        sq = (evec * np.sqrt(ev)) @ evec.conj().T
        A = np.einsum("iurs,iuts->iurt", Y, Y.conj())
        betas = sq[None, None] @ A @ sq[None, None]
        m = metrics(rho, betas)
        m["F_saved"] = float(z["F"])
        m["rank_hist_A"] = rank_hist(A, tol=1e-8)
        m["source"] = str(p.relative_to(CAMPAIGN))
        m["saved_start"] = save_start(f"w07_r{rr}_s2", rho=rho, betas=betas,
                                      Y=Y, L=L, A=A)
        # also verify the A_i^u, rho formulation residual sum
        s = A.sum(axis=1)
        m["sumA_minus_I_max"] = float(np.max(np.abs(s - np.eye(rr))))
        out[f"r{rr}"] = m
    return out


def gns():
    """Reconstruct the GNS multiplication operators from the upper W08 logic."""
    up = R1U / "lq-p4u-w08"
    old = (CAMPAIGN.parent / "2026-12-20_alpha-star-c7-sq-close" / "checks" / "npa2_sdp.py").resolve()
    spec = importlib.util.spec_from_file_location("old_npa2_sdp_r2w08", str(old))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    with open(up / "outputs" / "baseline_m11_x_p0.0005.json", "r", encoding="utf-8") as fh:
        rec = json.load(fh)
    X = np.array(rec["x_vector"], dtype=float)
    par = mod.build_parameterization(11)
    M = mod.build_full_M2(11, par, X)
    L0 = mod.build_full_L(11, par, X, 0, 0)
    evals, evecs = np.linalg.eigh(M)
    order = np.argsort(evals)[::-1]
    Efull = evecs[:, order]
    pos_sorted = np.sort(np.clip(evals, 0.0, None))[::-1]
    VERT = c7sq.VERT
    VIDX = {v: i for i, v in enumerate(VERT)}
    N = 49
    OFFSETS = [(dx, dy) for dx in (-1, 0, 1) for dy in (-1, 0, 1)]
    out = {}
    saved = {}
    for d in (4, 5, 6):
        r = d * d
        lam = pos_sorted[:r].copy()
        lam[lam <= 0] = 1e-300
        E = Efull[:, :r]
        Bmat = L0 @ E
        inv_sqrt = 1.0 / np.sqrt(lam)

        def G_at(itarget, utarget):
            newidx = np.zeros(1 + 11 * N, dtype=int)
            newidx[0] = 0
            pi = list(range(11))
            if itarget != 0:
                pi[0], pi[itarget] = itarget, 0
            ux, uy = VERT[utarget]
            for i2 in range(11):
                for u2, (a, b) in enumerate(VERT):
                    vv = ((a + ux) % 7, (b + uy) % 7)
                    newidx[1 + i2 * N + u2] = 1 + pi[i2] * N + VIDX[vv]
            return (E[newidx].T @ Bmat[newidx]) * inv_sqrt[:, None] * inv_sqrt[None, :]

        Gs = np.zeros((11, N, r, r), dtype=complex)
        for i in range(11):
            for u in range(N):
                Gs[i, u] = G_at(i, u)
        Gs = 0.5 * (Gs + np.conj(np.transpose(Gs, (0, 1, 3, 2))))
        H = Gs.sum(axis=1)
        H0 = 0.5 * (H[0] + H[0].conj().T)
        trH = float(np.trace(H0).real)
        rho = H0 / trH
        betas = Gs / trH
        m = metrics(rho, betas)
        m["d"] = d
        m["r"] = r
        m["TrH0_raw"] = trH
        m["raw_min_eig_G"] = float(np.min(np.linalg.eigvalsh(Gs)))
        m["raw_orth_max_fro"] = float(np.max(np.abs(
            np.einsum("iuxy,juvyz->", Gs[:1, :, :, :], Gs[:1, :, :, :])))) if False else None
        # simple reproduction diagnostics
        m["max_i_diff_Hi_H0"] = float(np.max(np.abs(H - H0[None])))
        m["H0_min_eig"] = float(np.min(np.linalg.eigvalsh(H0)))
        m["source"] = "reconstructed from upper W08 falsifier.py GNS logic (d=%d)" % d
        if d == 4:
            m["saved_start"] = save_start("gns_r16", rho=rho, betas=betas,
                                          Gs_raw=Gs, H0=H0)
        out[str(d)] = m
        saved[str(d)] = (Gs, H0, trH)
    return out


def main():
    t0 = time.time()
    out = {"agent": "lq-p4l-w08", "round": 2, "script": "r2_01_inventory.py"}
    out["w05"] = w05()
    out["w02"] = w02()
    out["w07"] = w07()
    print("reconstructing GNS ...", flush=True)
    out["gns"] = gns()
    out["runtime_sec"] = round(time.time() - t0, 2)
    path = OUT / "inventory.json"
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    print("W05 best:", {k: v["residual_metric"] for k, v in out["w05"].items()})
    print("W02:", {k: v["residual_metric"] for k, v in out["w02"].items()})
    print("W07:", {k: (v["residual_metric"], v["cross_product_fro_max"]) for k, v in out["w07"].items()})
    print("GNS:", {k: (v["residual_metric"], v["min_eig_beta"], v["min_eig_rho"]) for k, v in out["gns"].items()})
    print("wrote", path, "runtime", out["runtime_sec"])


if __name__ == "__main__":
    main()
