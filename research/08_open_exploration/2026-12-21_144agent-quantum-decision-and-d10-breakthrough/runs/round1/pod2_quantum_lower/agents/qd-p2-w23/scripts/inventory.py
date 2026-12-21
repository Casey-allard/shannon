#!/usr/bin/env python3
"""Inventory prior-campaign seeds for qd-p2-w23 (second-order saddle escape).

Read-only over the prior campaign.  Writes only under this agent's outputs.
Prints for each seed: shapes, Fo (frame objective if derivable), and the
independent common/c7sq.verify_ensemble residual metric.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
OLD = ROOT + ("/research/08_open_exploration/"
              "2026-12-21_144agent-lower-and-quantum-breakthrough")
COMMON = OLD + "/runs/round2/pod4_lower_round2/common"
if COMMON not in sys.path:
    sys.path.insert(0, COMMON)
import c7sq  # noqa: E402

M = c7sq.M
NV = c7sq.NV


def frame_Fo(Q, lam):
    W = Q * lam[None, None, :]
    Fo = 0.0
    for i in range(W.shape[0]):
        for j in range(i + 1, W.shape[0]):
            K = M * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
    return Fo


def residual_of(rho, betas):
    return c7sq.verify_ensemble(rho, betas)


def main():
    seeds = {}
    W01 = (OLD + "/runs/round1/pod4_quantum_alpha/lower/agents/"
           "lq-p4l-w01/outputs/best_frames")
    W07F = (OLD + "/runs/round1/pod4_quantum_alpha/lower/agents/"
            "lq-p4l-w07/outputs/frame_best")
    W07P = (OLD + "/runs/round1/pod4_quantum_alpha/lower/agents/"
            "lq-p4l-w07/outputs/psd_best")
    W03 = OLD + "/runs/round2/pod4_lower_round2/agents/lq-p4l-w03/outputs/best"
    W08 = OLD + "/runs/round2/pod4_lower_round2/agents/lq-p4l-w08/outputs/improved"
    W06 = OLD + "/runs/round2/pod4_lower_round2/agents/lq-p4l-w06/outputs/arrays"
    for r in range(7, 13):
        for tag, base in (("w01", W01), ("w07", W07F)):
            f = f"{base}/{'r%02d_best' % r if tag == 'w01' else 'best_frame_r%d' % r}.npz"
            if os.path.exists(f):
                seeds[f"{tag}_frame_r{r}"] = ("frame", f)
    for r in (7, 8, 9, 10, 11, 12):
        for s in (2, 3, 4):
            f = f"{W03}/best_r{r}_s{s}.npz"
            if os.path.exists(f):
                seeds[f"w03_r{r}_s{s}"] = ("blockframe", f)
    for r in (9, 10, 11, 12):
        f = f"{W07P}/best_psd_r{r}_s2.npz"
        if os.path.exists(f):
            seeds[f"w07_psd_r{r}_s2"] = ("blockframe", f)
    for name in ("w07_r9_s2", "w07_r10_s2", "w07_r11_s2", "w07_r12_s2",
                 "w05_r5_cplx", "gns_r16", "w02_r3_uniform"):
        f = f"{W08}/{name}.npz"
        if os.path.exists(f):
            seeds[f"w08_{name}"] = ("ensemble", f)
    for d in (4, 5, 6):
        f = f"{W06}/polished_d{d}.npz"
        if os.path.exists(f):
            seeds[f"w06_polished_d{d}"] = ("ensemble", f)
        f = f"{W06}/gns_raw_d{d}.npz"
        if os.path.exists(f):
            seeds[f"w06_gnsraw_d{d}"] = ("ensemble", f)

    out = {}
    t0 = time.time()
    for name, (kind, f) in sorted(seeds.items()):
        try:
            z = np.load(f)
            rec = {"kind": kind, "path": f}
            if kind == "frame":
                Q = z["Q"].astype(np.complex128)
                lam = z["lam"].astype(np.float64)
                W = Q * lam[None, None, :]
                rho, betas = c7sq.frame_to_betas(W)
                rec["r"] = int(Q.shape[-1])
                rec["Fo"] = frame_Fo(Q, lam)
                rec["lam_min"] = float(lam.min())
                rec["lam_max"] = float(lam.max())
            elif kind == "blockframe":
                r = int(z["r"])
                s = int(z["s"])
                rec["r"] = r
                rec["s"] = s
                if "rho" in z.files and "betas" in z.files:
                    rho = z["rho"].astype(np.complex128)
                    betas = z["betas"].astype(np.complex128)
                else:
                    raise RuntimeError("missing rho/betas")
                rec["has_Q"] = "Q" in z.files
                rec["has_Y"] = "Y" in z.files
            else:
                rho = z["rho"].astype(np.complex128)
                betas = z["betas"].astype(np.complex128)
                rec["r"] = int(rho.shape[0])
            tt = time.time()
            res = residual_of(rho, betas)
            rec["residual"] = {
                k: res[k] for k in (
                    "residual_metric", "cross_product_fro_max", "sum_residual",
                    "min_eig_beta", "min_eig_rho", "feasible_numeric_1e-12")}
            rec["verify_sec"] = round(time.time() - tt, 3)
            out[name] = rec
            print(f"{name:22s} r={rec['r']:2d} Fo={rec.get('Fo', float('nan')):.6g} "
                  f"res={rec['residual']['residual_metric']:.4e} "
                  f"cross={rec['residual']['cross_product_fro_max']:.4e} "
                  f"mineig={rec['residual']['min_eig_beta']:.2e} "
                  f"({rec['verify_sec']}s)", flush=True)
        except Exception as exc:  # noqa: BLE001
            out[name] = {"error": repr(exc), "path": f}
            print("ERROR", name, repr(exc), flush=True)
    with open(os.path.join(AGENT, "outputs", "inventory.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("total_sec", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
