#!/usr/bin/env python3
"""gen_gns.py -- regenerate the Upper-W08 GNS multiplication-operator extraction
of the degree-3 SCS m=11 p=0.0005 pseudo-moment into this seat's outputs.

Reads (read-only):
  campaign/runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w08/outputs/baseline_m11_x_p0.0005.json
  research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py
Writes (own dir only):
  outputs/gns/gns_r{r}.npz with keys betas (11,49,r,r), rho (r,r), G_raw,
  plus outputs/gns/gns_extraction.json.

The extracted G_a (a = message/site operator indices) are Hermitian PSD
(non-PSD parts clipped to zero before saving as beta) and normalised so
rho = H0 / Tr(H0) has trace 1.  This is a numerical near-candidate only.
"""
from __future__ import annotations

import importlib.util
import json
import os
import sys
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_AGENT = os.path.normpath(os.path.join(_HERE, ".."))
_CAMPAIGN = os.path.normpath(os.path.join(_HERE, "..", "..", "..", "..", "..", ".."))
_REPO = os.path.normpath(os.path.join(_CAMPAIGN, "..", "..", ".."))
BASELINE = os.path.join(
    _CAMPAIGN, "runs", "round1", "pod4_quantum_alpha", "upper", "agents",
    "lq-p4u-w08", "outputs", "baseline_m11_x_p0.0005.json")
OLD_CHECKS = os.path.join(
    _REPO, "research", "08_open_exploration", "2026-12-20_alpha-star-c7-sq-close",
    "checks", "npa2_sdp.py")
OUT = os.path.join(_AGENT, "outputs", "gns")
os.makedirs(OUT, exist_ok=True)

sys.path.insert(0, _HERE)
import w02lib as L

N = 49
VERTICES = L.VERT
VIDX = {v: i for i, v in enumerate(VERTICES)}
OFFSETS = [(dx, dy) for dx in (-1, 0, 1) for dy in (-1, 0, 1)]
SHIFT = {}
for dx, dy in OFFSETS:
    SHIFT[(dx, dy)] = np.array([VIDX[((a + dx) % 7, (b + dy) % 7)] for (a, b) in VERTICES], dtype=int)


def load_old_module():
    spec = importlib.util.spec_from_file_location("old_npa2_sdp", OLD_CHECKS)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    t0 = time.time()
    out = {"source_baseline": BASELINE, "old_checks": OLD_CHECKS}
    mod = load_old_module()
    with open(BASELINE, "r") as fh:
        rec = json.load(fh)
    X = np.array(rec["x_vector"], dtype=float)
    par = mod.build_parameterization(11)
    M = mod.build_full_M2(11, par, X)
    L0 = mod.build_full_L(11, par, X, 0, 0)
    evM = np.linalg.eigvalsh(M)
    evecs = np.linalg.eigh(M)[1]
    order = np.argsort(np.linalg.eigvalsh(M))[::-1]
    Efull = evecs[:, order]
    pos_sorted = np.sort(np.clip(evM, 0.0, None))[::-1]
    out["M2_min_eig"] = float(evM[0])
    out["p"] = float(X[par["idx_p"]])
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
            ux, uy = VERTICES[utarget]
            for i2 in range(11):
                for u2, (a, b) in enumerate(VERTICES):
                    vv = ((a + ux) % 7, (b + uy) % 7)
                    newidx[1 + i2 * N + u2] = 1 + pi[i2] * N + VIDX[vv]
            return (E[newidx].T @ Bmat[newidx]) * inv_sqrt[:, None] * inv_sqrt[None, :]

        Gs = np.zeros((11, N, r, r), dtype=complex)
        for i in range(11):
            for u in range(N):
                Gs[i, u] = G_at(i, u)
        Gs = 0.5 * (Gs + Gs.conj().transpose(0, 1, 3, 2))
        evals = np.linalg.eigvalsh(Gs)
        mineig_raw = float(np.min(evals))
        # clip negative eigenvalues (tiny for d=4..6) to get PSD beta
        w, V = np.linalg.eigh(Gs)
        wpos = np.maximum(w, 0.0)
        B = (V * wpos[..., None, :]) @ V.conj().swapaxes(-1, -2)
        Hs = B.sum(axis=1)
        H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
        trH0 = float(np.real(np.trace(H0)))
        Bn = B / trH0
        rho = H0 / trH0
        rep = L.residual_report(Bn, rho)
        am = L.alignment_metrics(Bn)
        # exact smallest eigenvalue after clipping and sum differences
        evals_n = np.linalg.eigvalsh(Bn)
        hdiff = float(max(np.max(np.abs(Hs[i] - Hs[0])) for i in range(11)))
        rec_d = {
            "d": d, "r": r, "raw_min_eig_G": mineig_raw,
            "clip_shift": float(-mineig_raw if mineig_raw < 0 else 0.0),
            "Tr_H0_raw": trH0, "H0_min_eig_raw": float(np.min(np.linalg.eigvalsh(H0))),
            "max_i_diff_Hi_H0_raw": hdiff,
            "min_eig_beta_normalized": float(np.min(evals_n)),
            "residual_report": rep,
            "alignment": am,
            "seconds": round(time.time() - t0, 2),
        }
        out["r%d" % r] = rec_d
        np.savez_compressed(os.path.join(OUT, "gns_r%d.npz" % r),
                            betas=Bn, rho=rho)
        print("d=%d r=%d raw_min_eig=%.3e clipped_resid rawmax=%.4e sumres=%.2e mineig_beta=%.3e align_rms=%.4g (%.1fs)" %
              (d, r, mineig_raw, rep["cross_product_fro_max"], rep["sum_residual"],
               rep["min_eig_beta"], am["rms_align"], time.time() - t0), flush=True)
    with open(os.path.join(OUT, "gns_extraction.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("wrote", os.path.join(OUT, "gns_extraction.json"))


if __name__ == "__main__":
    main()
