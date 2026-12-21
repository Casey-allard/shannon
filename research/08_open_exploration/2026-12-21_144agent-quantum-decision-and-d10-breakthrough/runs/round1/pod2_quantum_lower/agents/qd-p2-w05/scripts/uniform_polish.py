#!/usr/bin/env python3
"""Optimize the uniform branch beta_i^u = rho/49 within the PSD trace-1 set.

On the uniform branch the residual metric is exactly
    mc(rho) = ||rho^2||_F / 2401 = sqrt(Tr rho^4) / 2401.
It depends only on rho, so projected gradient descent on g(rho)=Tr rho^4
(with PSD eigenvalue clipping and trace normalisation after each step)
reaches the unique global minimum rho = I_r/r:
    mc_min(r) = 1/(r^(3/2)*2401).
This is the precise content of the prior W06 PGD polishing on the GNS
uniform seeds; it changes rho only and never leaves the uniform subspace.
Outputs: arrays/uniform_refined_d{4,5,6}.npz and outputs/uniform_polish.json."""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qdl as Q
import optlib as O


def psd_trace1(A):
    H = Q.herm(A)
    w, V = np.linalg.eigh(H)
    wp = np.maximum(w, 0.0)
    tr = float(wp.sum())
    if tr <= 0:
        raise ValueError("nonpositive trace")
    return ((V * (wp / tr)) @ V.conj().T), float(wp.max() / tr), float(wp.min() / tr)


def optimize_rho(rho0, steps=300, alpha0=200.0, tol=1e-15):
    r = rho0.shape[0]
    rho, _, _ = psd_trace1(rho0)
    g = lambda R: float(np.sum(np.linalg.eigvalsh(Q.herm(R)) ** 4))
    best = {"g": g(rho), "rho": rho.copy(), "step": 0}
    hist = []
    alpha = alpha0
    for step in range(1, steps + 1):
        rho3 = rho @ rho @ rho
        G = 4.0 * rho3
        cur = g(rho)
        accepted = False
        trial = alpha
        for ls in range(25):
            cand = rho - trial * G
            cand_p, _, _ = psd_trace1(cand)
            gc = g(cand_p)
            if gc <= cur - 1e-18 * max(1.0, cur):
                accepted = True
                break
            trial *= 0.5
        if not accepted:
            # try tiny step then stop
            break
        rho = cand_p
        alpha = trial * 1.5
        if gc < best["g"]:
            best = {"g": gc, "rho": rho.copy(), "step": step}
        mc = float(np.sqrt(gc) / 2401.0)
        if step <= 5 or step % 10 == 0 or step == steps:
            ev = np.linalg.eigvalsh(Q.herm(rho))
            hist.append({"step": step, "alpha_used": float(trial), "g_Tr_rho4": gc,
                         "mc_uniform": mc, "min_eig_rho": float(ev.min()),
                         "max_eig_rho": float(ev.max()), "elapsed_s": round(time.time() - t0, 2)})
            print(f"d={int(round(np.sqrt(r)))} step={step} g={gc:.12e} mc={mc:.12e} "
                  f"eig[min,max]=[{ev.min():.3e},{ev.max():.6f}] alpha={trial:.3g}", flush=True)
        if abs(cur - gc) < tol * abs(cur) and step > 5:
            hist.append({"step": step, "converged": True, "mc_uniform": mc})
            break
    return best, hist


def main():
    global t0
    t0 = time.time()
    out = {"agent": "qd-p2-w05", "task": "uniform-branch rho polish and floor"}
    base = os.path.join(Q.PRIOR, "agents/lq-p4l-w06/outputs/arrays")
    for d in (4, 5, 6):
        rho0, b0 = Q.load_npz(os.path.join(base, f"polished_d{d}.npz"))
        rho0 = Q.herm(rho0)
        r = rho0.shape[0]
        g0 = float(np.sum(np.linalg.eigvalsh(rho0) ** 4))
        mc0 = float(np.sqrt(g0) / 2401.0)
        print(f"d={d} r={r} start uniform mc={mc0:.12e} floor={1/(r**1.5*2401):.12e}", flush=True)
        best, hist = optimize_rho(rho0, steps=120)
        rho_best = best["rho"]
        mc_best = float(np.sqrt(best["g"]) / 2401.0)
        floor = float(1.0 / (r ** 1.5 * 2401.0))
        betas = np.broadcast_to(rho_best / 49.0, (11, 49, r, r)).copy()
        rec = {"d": d, "r": r, "start_Tr_rho4": g0, "start_mc": mc0,
               "best_Tr_rho4": best["g"], "best_mc": mc_best, "best_step": best["step"],
               "floor_uniform_full_rank": floor, "history": hist,
               "best_rho_eigs": [float(x) for x in np.linalg.eigvalsh(Q.herm(rho_best))[::-1]]}
        if d == 6:
            ver = Q.verify_common(rho_best, betas)
            rec["verify_best_uniform"] = ver
            man = Q.save_arrays("uniform_refined_d6", rho_best, betas,
                                meta={"source": "uniform branch rho polish of prior polished_d6",
                                      "mc": mc_best, "floor": floor})
            rec["arrays"] = man
            # also save exact I/36 ensemble for reference
            rhoI = np.eye(r, dtype=np.complex128) / r
            betasI = np.broadcast_to(rhoI / 49.0, (11, 49, r, r)).copy()
            verI = Q.verify_common(rhoI, betasI)
            manI = Q.save_arrays("uniform_Ifull_d6", rhoI, betasI,
                                 meta={"rho": "I_36/36", "betas": "I_36/(49*36)", "mc": floor})
            rec["uniform_I_verify"] = verI
            rec["uniform_I_arrays"] = manI
        out[f"d{d}"] = rec
        print(f"  d={d}: best mc={mc_best:.12e} floor={floor:.12e} step={best['step']}", flush=True)
    out["seconds"] = round(time.time() - t0, 2)
    Q.write_json("uniform_polish.json", out)
    print("wrote", os.path.join(Q.OUTPUTS, "uniform_polish.json"), "in", out["seconds"], "s")


if __name__ == "__main__":
    main()
