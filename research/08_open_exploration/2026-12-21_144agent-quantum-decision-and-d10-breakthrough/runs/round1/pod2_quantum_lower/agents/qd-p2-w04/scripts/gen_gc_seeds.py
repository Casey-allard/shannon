#!/usr/bin/env python3
"""Generate corrected site-dependent GNS Gc seeds (r=16,25,36) at m=11.

Formula (correct conjugation, matching prior W07/lead G_direct):
    G_i^u = invsqrt(lam) * E[idx]^T L0 E[idx] * invsqrt(lam)
where E is the top-r PSD truncation of the degree-3 SCS pseudo-moment M2,
L0 is the site-(0,0) localizing matrix from the same pseudo-moment, and idx
applies the site/message relabeling permutation (not applied to L0).

Inputs (read-only):
  PRIOR round1 upper W08 baseline_m11_x_p0.0005.json
  2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py
  PRIOR round2 common/c7sq.py

Writes only under this agent's outputs/seeds/ and outputs/logs/.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import sys
import time

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
SEEDS = os.path.join(OUT, "seeds")
LOGS = os.path.join(OUT, "logs")
os.makedirs(SEEDS, exist_ok=True)
os.makedirs(LOGS, exist_ok=True)

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
R1_PRIOR = os.path.join(
    ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha")
R2_PRIOR = os.path.join(
    ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2")
BASELINE = os.path.join(
    R1_PRIOR, "upper/agents/lq-p4u-w08/outputs/baseline_m11_x_p0.0005.json")
OLD_MOD = os.path.join(
    ROOT, "research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py")
sys.path.insert(0, os.path.join(R2_PRIOR, "common"))
import c7sq  # noqa: E402

N = 49
VERTICES = [(a, b) for a in range(7) for b in range(7)]
VIDX = {v: i for i, v in enumerate(VERTICES)}


def load_old():
    spec = importlib.util.spec_from_file_location("old_npa2_sdp", OLD_MOD)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def build_newidx(itarget, utarget):
    newidx = np.zeros(1 + 11 * N, dtype=int)
    newidx[0] = 0
    pi = list(range(11))
    if itarget != 0:
        pi[0], pi[itarget] = itarget, 0
    ux, uy = VERTICES[utarget]
    for i2 in range(11):
        for u2, (a, b) in enumerate(VERTICES):
            vv = ((a + ux) % 7, (b + uy) % 7)
            newidx[1 + i2 * N + u2] = 1 + pi[i2] * N + VIDX[vv]
    return newidx


def sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    t0 = time.time()
    mod = load_old()
    with open(BASELINE, "r", encoding="utf-8") as fh:
        rec = json.load(fh)
    X = np.array(rec["x_vector"], dtype=float)
    par = mod.build_parameterization(11)
    p = float(X[par["idx_p"]])
    M2 = mod.build_full_M2(11, par, X)
    L0 = mod.build_full_L(11, par, X, 0, 0)
    evM, evecs = np.linalg.eigh(M2)
    order = np.argsort(evM)[::-1]
    Efull = evecs[:, order]
    ev_desc = evM[order]

    report = {
        "source": "corrected GNS Gc = invsqrt(lam) E[newidx]^T L0 E[newidx] invsqrt(lam)",
        "baseline_json": BASELINE,
        "baseline_sha256": sha_file(BASELINE),
        "c7sq_sha256": sha_file(os.path.join(R2_PRIOR, "common", "c7sq.py")),
        "p": p,
        "M_dim": int(M2.shape[0]),
        "M_min_eig": float(evM[0]),
        "M_max_eig": float(evM[-1]),
        "d": {},
    }
    for d in (4, 5, 6):
        r = d * d
        t1 = time.time()
        lam = np.clip(ev_desc[:r], 1e-300, None)
        E = Efull[:, :r]
        inv_sqrt = 1.0 / np.sqrt(lam)
        Gs = np.zeros((11, N, r, r), dtype=np.complex128)
        for it in range(11):
            for ut in range(N):
                idx = build_newidx(it, ut)
                G = E[idx].T @ L0 @ E[idx]
                Gs[it, ut] = G * inv_sqrt[:, None] * inv_sqrt[None, :]
        herm = float(np.max(np.abs(Gs - np.conj(np.transpose(Gs, (0, 1, 3, 2))))))
        Gs = 0.5 * (Gs + np.conj(np.transpose(Gs, (0, 1, 3, 2))))
        Hs = Gs.sum(axis=1)
        H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
        trH0 = float(np.trace(H0).real)
        rho = H0 / trH0
        betas = Gs / trH0
        ver = c7sq.verify_ensemble(rho, betas)
        npz_path = os.path.join(SEEDS, "gc_r%d_d%d.npz" % (r, d))
        np.savez(npz_path, rho=rho, betas=betas, G_raw=Gs, H0_raw=H0,
                 lam=lam.astype(np.float64))
        dd = {
            "d": d, "r": r, "Tr_H0_raw": trH0,
            "min_eig_all_G_raw": float(np.min(np.linalg.eigvalsh(Gs))),
            "H0_min_eig_raw": float(np.min(np.linalg.eigvalsh(H0))),
            "lam_top_min": float(lam[-1]),
            "hermiticity_err_raw": herm,
            "max_i_diff_Hi_H0_raw": float(np.max([np.max(np.abs(Hs[i] - Hs[0])) for i in range(11)])),
            "verify": ver,
            "npz": npz_path,
            "npz_sha256": sha_file(npz_path),
            "rho_hash": c7sq.hash_array(rho),
            "betas_hash": c7sq.hash_array(betas),
            "seconds": round(time.time() - t1, 2),
        }
        report["d"][str(d)] = dd
        print("Gc d=%d r=%d TrH0=%.12g metric=%.9e min_eig_beta=%.6e min_eig_rho=%.6e (%.1fs)" % (
            d, r, trH0, ver["residual_metric"], ver["min_eig_beta"],
            ver["min_eig_rho"], time.time() - t1), flush=True)
    report["elapsed_seconds"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "gc_seeds_summary.json"), "w") as fh:
        json.dump(report, fh, indent=2)
    print("saved outputs/gc_seeds_summary.json; elapsed %.1fs" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
