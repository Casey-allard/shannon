#!/usr/bin/env python3
"""R2-6 / W10: GNS multiplication-operator extraction from the round-1
degree-3 m=11 SCS pseudo-moment (p=0.0005), for truncation ranks r=d^2.

Reproduces the upper-W08 GNS formula for d=2..6 (r=4,9,16,25,36) with the
round-1 read-only npa2_sdp helpers, normalizes to Tr rho = 1, verifies with the
round-2 shared common.verify_ensemble, and saves arrays for r=4,9,16 in
outputs/arrays/ (near-candidates only; residuals are far above 1e-12).
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
R2ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))  # .../pod4_lower_round2
sys.path.insert(0, os.path.join(R2ROOT, "common"))
import c7sq as C  # noqa: E402

REPO = os.path.abspath(os.path.join(HERE, *([".."] * 9)))
OLD_C = os.path.join(REPO, "research", "08_open_exploration", "2026-12-20_alpha-star-c7-sq-close")
sys.path.insert(0, os.path.join(OLD_C, "checks"))
import npa2_sdp as NPA  # noqa: E402

W08 = os.path.join(REPO, "research", "08_open_exploration",
                   "2026-12-21_144agent-lower-and-quantum-breakthrough",
                   "runs", "round1", "pod4_quantum_alpha", "upper", "agents", "lq-p4u-w08",
                   "outputs", "baseline_m11_x_p0.0005.json")


def main():
    t0 = time.time()
    outdir = os.path.join(AGENT, "outputs")
    arrdir = os.path.join(outdir, "arrays")
    os.makedirs(arrdir, exist_ok=True)
    with open(W08) as fh:
        rec = json.load(fh)
    X = np.array(rec["x_vector"], dtype=float)
    par = NPA.build_parameterization(11)
    M = NPA.build_full_M2(11, par, X)
    L0 = NPA.build_full_L(11, par, X, 0, 0)
    evM = np.linalg.eigvalsh(M)
    evals, evecs = np.linalg.eigh(M)
    order = np.argsort(evals)[::-1]
    Efull = evecs[:, order]
    ev_sorted = evals[order]
    pos_sorted = np.clip(ev_sorted, 0.0, None)
    with open(os.path.join(AGENT, "outputs", "gns_extract.log"), "w") as logf:
        def P(*a):
            s = " ".join(str(x) for x in a)
            print(s, flush=True)
            logf.write(s + "\n")
        P("baseline source:", rec.get("source"))
        P("M2 dim", M.shape, "eig min/max", evM[0], evM[-1])
        out = {"script": "r2_01_gns_extract.py", "agent": "lq-p4l-w10",
               "source": rec.get("source"), "M_eig_min": float(evM[0]), "M_eig_max": float(evM[-1]),
               "runs": {}}
        N = 49
        VERT = [(a, b) for a in range(7) for b in range(7)]
        VIDX = {v: i for i, v in enumerate(VERT)}
        for d in (2, 3, 4, 5, 6):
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
            H = Gs[0].sum(axis=0)
            H = 0.5 * (H + H.conj().T)
            Htr = float(np.trace(H).real)
            rho = H / Htr
            betas = Gs / Htr
            ver = C.verify_ensemble(rho, betas)
            rec2 = {
                "d": d, "r": r, "H_trace_raw": Htr,
                "min_eig_all_G_raw": float(np.min(np.linalg.eigvalsh(Gs))),
                "H0_min_eig_raw": float(np.min(np.linalg.eigvalsh(H))),
                "verify_ensemble": {k: ver[k] for k in
                    ("m", "r", "min_eig_rho", "min_eig_beta", "sum_residual",
                     "cross_product_fro_max", "cross_product_fro_rel",
                     "hermiticity_beta_max", "residual_metric", "feasible_numeric_1e-12")},
            }
            if d <= 4:
                rho_f = rho.astype(np.complex128)
                betas_f = betas.astype(np.complex128)
                npz = os.path.join(arrdir, "gns_r%d_raw.npz" % r)
                np.savez(npz, rho=rho_f, betas=betas_f)
                rec2["arrays"] = {"npz": os.path.relpath(npz, AGENT),
                                  "rho": C.hash_array(rho_f), "betas": C.hash_array(betas_f)}
            out["runs"][str(d)] = rec2
            P("d=%d r=%d TrH=%.6f min_eig_G=%.3e min_eig_H=%.3e sum_res=%.3e cross_max=%.3e resid=%.3e" % (
                d, r, Htr, rec2["min_eig_all_G_raw"], rec2["H0_min_eig_raw"],
                ver["sum_residual"], ver["cross_product_fro_max"], ver["residual_metric"]))
        out["runtime_sec"] = round(time.time() - t0, 2)
        with open(os.path.join(outdir, "gns_extract.json"), "w") as fh:
            json.dump(out, fh, indent=2)
        P("wrote outputs/gns_extract.json; runtime", out["runtime_sec"], "s")


if __name__ == "__main__":
    main()
