#!/usr/bin/env python3
"""Lead Round-2: independently reconstruct the rank-16 GNS near-candidate from
the round-1 upper W08 extraction, normalize to trace-1 rho, verify with
common.verify_ensemble, and save explicit arrays.

Reads (read-only):
  runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w08/outputs/baseline_m11_x_p0.0005.json
  repo research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py
Writes only under round2 lead agent outputs.
"""
import importlib.util
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
R2 = os.path.dirname(os.path.dirname(AGENT))  # pod4_lower_round2
CAMPAIGN = os.path.dirname(os.path.dirname(os.path.dirname(R2)))  # campaign root
REPO = os.path.dirname(os.path.dirname(os.path.dirname(CAMPAIGN)))
OUT = os.path.join(AGENT, "outputs")
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, os.path.join(R2, "common"))
import c7sq  # noqa: E402

BASELINE = os.path.join(
    CAMPAIGN, "runs", "round1", "pod4_quantum_alpha", "upper", "agents",
    "lq-p4u-w08", "outputs", "baseline_m11_x_p0.0005.json")
OLD = os.path.join(REPO, "research", "08_open_exploration",
                   "2026-12-20_alpha-star-c7-sq-close", "checks", "npa2_sdp.py")

N = 49
VERTICES = [(a, b) for a in range(7) for b in range(7)]
VIDX = {v: i for i, v in enumerate(VERTICES)}


def main():
    t0 = time.time()
    spec = importlib.util.spec_from_file_location("old_npa2_sdp", OLD)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    with open(BASELINE) as fh:
        rec = json.load(fh)
    X = np.array(rec["x_vector"], dtype=float)
    par = mod.build_parameterization(11)
    p = float(X[par["idx_p"]])
    M = mod.build_full_M2(11, par, X)
    L0 = mod.build_full_L(11, par, X, 0, 0)
    evM, evecs = np.linalg.eigh(M)
    order = np.argsort(evM)[::-1]
    Efull = evecs[:, order]
    pos_sorted = np.sort(np.clip(evM, 0.0, None))[::-1]

    report = {"p": p, "rank_M_1e-12": int(np.sum(evM > 1e-12)), "d": {}}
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

        Gs = np.zeros((11, N, r, r), dtype=np.complex128)
        for i in range(11):
            for u in range(N):
                Gs[i, u] = G_at(i, u)
        Gs = 0.5 * (Gs + np.conj(np.transpose(Gs, (0, 1, 3, 2))))
        Hs = Gs.sum(axis=1)
        H0 = 0.5 * (Hs[0] + Hs[0].conj().T)
        trH0 = float(np.trace(H0).real)
        rho = H0 / trH0
        betas = Gs / trH0
        raw = c7sq.verify_ensemble(H0, Gs)
        norm = c7sq.verify_ensemble(rho, betas)
        rec_d = {
            "r": r, "Tr_H0_raw": trH0,
            "raw": {k: raw[k] for k in (
                "min_eig_rho", "min_eig_beta", "sum_residual",
                "cross_product_fro_max", "cross_product_fro_rel",
                "feasible_numeric_1e-12")},
            "normalized": {k: norm[k] for k in (
                "min_eig_rho", "min_eig_beta", "sum_residual",
                "cross_product_fro_max", "cross_product_fro_rel",
                "hermiticity_rho", "hermiticity_beta_max",
                "feasible_numeric_1e-12")},
            "second_msg_pair_residuals": {},
        }
        # per message-pair max cross residual for diagnostics
        for (i, j) in ((0, 1), (0, 5), (2, 7), (9, 10)):
            from itertools import product
            mxf = 0.0
            for u in range(N):
                for v in range(N):
                    if c7sq.M[u, v] > 0:
                        mxf = max(mxf, float(np.linalg.norm(betas[i, u] @ betas[j, v])))
            rec_d["second_msg_pair_residuals"]["%d,%d" % (i, j)] = mxf
        report["d"][str(d)] = rec_d
        if d == 4:
            gdir = os.path.join(OUT, "gns_r16")
            os.makedirs(gdir, exist_ok=True)
            man = c7sq.save_candidate(
                gdir, rho, betas,
                meta={"source": "GNS extraction from round1 upper W08 pseudo-moment p=0.0005",
                      "normalization": "rho=H0/Tr(H0), beta=G/Tr(H0)",
                      "raw_Tr_H0": trH0, "d": 4, "r": 16},
                prefix="gns_r16_candidate")
            rec_d["saved_manifest"] = man
            print("d=4 saved", man["npz"])
    report["elapsed_seconds"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "lead_gns_reconstruction.json"), "w") as f:
        json.dump(report, f, indent=2)
    print(json.dumps({k: report[k] for k in ("p", "rank_M_1e-12")}, indent=2))
    for d in ("4", "5", "6"):
        print("d=%s normalized" % d, report["d"][d]["normalized"])


if __name__ == "__main__":
    main()
