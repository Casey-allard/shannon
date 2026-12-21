#!/usr/bin/env python3
"""Probe 2: z-map soft orthogonalisation, rank caps, AP and DR on small/GNS seeds."""
from __future__ import annotations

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
sys.path.insert(0, HERE)
import apdr_lib as L  # noqa: E402

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
R2 = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2/agents")
SEEDS = {
    "r5": os.path.join(R2, "lq-p4l-w08/outputs/improved/w05_r5_cplx.npz"),
    "r16_gc": os.path.join(AGENT, "outputs/seeds/gc_r16_d4.npz"),
    "r36_d6lead": os.path.join(R2, "lq-p4l-w06/outputs/arrays/polished_d6.npz"),
}


def clean_eval(B, cleanup=3):
    Bc, rho = L.proj_Q(B, iters=cleanup, affine="scale")
    cross = L.fast_cross(Bc)
    S = Bc.sum(axis=1)
    sumres = float(np.max(np.abs(S - rho[None])))
    return max(cross, sumres), cross, float(np.min(np.linalg.eigvalsh(L.herm(Bc)))), Bc, rho


def run_ap(name, B0, steps, q_iters=2, ztop=1, e_eta=1.0, rank_cap=None, affine="scale"):
    B = B0.copy()
    hist = []
    best = (np.inf, None)
    t0 = time.time()
    for k in range(steps):
        B, _ = L.proj_Q(B, iters=q_iters, affine=affine, rank_cap=rank_cap)
        B = L.zmap(B, top=ztop, eta=e_eta)
        raw = L.fast_cross(B)
        met, cross, mineig, Bc, rho = clean_eval(B, cleanup=2)
        if met < best[0]:
            best = (met, B.copy(), cross, mineig)
        hist.append({"it": k, "raw": raw, "clean": met, "cross": cross,
                     "mineig": mineig, "best": best[0]})
        if k in (0, 1, 2, 4, 7, 11, 15, 19, 29, 39, steps - 1) or k == steps - 1:
            print("  %s it=%2d raw=%.3e clean=%.3e best=%.3e mineig=%+.2e (%.1fs)" % (
                name, k, raw, met, best[0], mineig, time.time() - t0), flush=True)
    return hist, best


def run_dr(name, B0, steps, q_iters=3, ztop=1, e_eta=1.0, rank_cap=None, lam=0.7):
    x = B0.copy()
    hist = []
    best = (np.inf, None)
    t0 = time.time()
    for k in range(steps):
        z = L.zmap(x, top=ztop, eta=e_eta)
        # projection onto Q of (2z - x)
        w, _ = L.proj_Q(2.0 * z - x, iters=q_iters, affine="scale", rank_cap=rank_cap)
        x = x + lam * (w - z)
        raw = L.fast_cross(z)
        met, cross, mineig, Bc, rho = clean_eval(z, cleanup=2)
        if met < best[0]:
            best = (met, Bc.copy(), cross, mineig)
        hist.append({"it": k, "raw": raw, "clean": met, "cross": cross,
                     "mineig": mineig, "best": best[0]})
        if k in (0, 1, 2, 4, 7, 11, 15, 19, 29, 39, steps - 1):
            print("  %s it=%2d raw=%.3e clean=%.3e best=%.3e mineig=%+.2e (%.1fs)" % (
                name, k, raw, met, best[0], mineig, time.time() - t0), flush=True)
    return hist, best


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "r5"
    z = np.load(SEEDS[which])
    B0 = z["betas"]
    print("seed", which, "r", B0.shape[-1], "fastcross", L.fast_cross(B0), flush=True)
    out = {}
    if which == "r5":
        variants = [
            ("ap_z1", dict(steps=40, q_iters=2, ztop=1, e_eta=1.0)),
            ("ap_z2", dict(steps=40, q_iters=2, ztop=2, e_eta=1.0)),
            ("ap_z1_d05", dict(steps=40, q_iters=2, ztop=1, e_eta=0.5)),
            ("ap_z1_rc1", dict(steps=40, q_iters=2, ztop=1, e_eta=1.0, rank_cap=1)),
            ("ap_z1_rc2", dict(steps=40, q_iters=2, ztop=1, e_eta=1.0, rank_cap=2)),
            ("dr_z1", dict(steps=40, q_iters=3, ztop=1, e_eta=1.0)),
        ]
        for tag, kw in variants:
            if tag.startswith("dr"):
                hist, best = run_dr("r5_" + tag, B0, **kw)
            else:
                hist, best = run_ap("r5_" + tag, B0, **kw)
            out[tag] = {"hist": hist, "best": best[0],
                        "best_cross": float(best[2]), "best_mineig": float(best[3])}
            if best[1] is not None:
                L.save_arrays(os.path.join(AGENT, "outputs/arrays", "probe_%s_%s.npz" % (which, tag)),
                              *L.affine_scale(best[1]))
    elif which == "r16_gc":
        variants = [
            ("ap_z1", dict(steps=30, q_iters=2, ztop=1, e_eta=1.0)),
            ("ap_z2", dict(steps=30, q_iters=2, ztop=2, e_eta=1.0)),
            ("ap_z1_rc1", dict(steps=30, q_iters=2, ztop=1, e_eta=1.0, rank_cap=1)),
            ("ap_z1_rc2", dict(steps=30, q_iters=2, ztop=1, e_eta=1.0, rank_cap=2)),
            ("dr_z1", dict(steps=30, q_iters=3, ztop=1, e_eta=1.0)),
        ]
        for tag, kw in variants:
            if tag.startswith("dr"):
                hist, best = run_dr("r16_gc_" + tag, B0, **kw)
            else:
                hist, best = run_ap("r16_gc_" + tag, B0, **kw)
            out[tag] = {"hist": hist, "best": best[0],
                        "best_cross": float(best[2]), "best_mineig": float(best[3])}
    else:
        variants = [
            ("ap_z1", dict(steps=15, q_iters=2, ztop=1, e_eta=1.0)),
            ("ap_z2", dict(steps=15, q_iters=2, ztop=2, e_eta=1.0)),
            ("ap_z1_rc2", dict(steps=15, q_iters=2, ztop=1, e_eta=1.0, rank_cap=2)),
            ("ap_z1_rc3", dict(steps=15, q_iters=2, ztop=1, e_eta=1.0, rank_cap=3)),
        ]
        for tag, kw in variants:
            hist, best = run_ap("r36_d6lead_" + tag, B0, **kw)
            out[tag] = {"hist": hist, "best": best[0],
                        "best_cross": float(best[2]), "best_mineig": float(best[3])}
    with open(os.path.join(AGENT, "outputs", "probe2_%s.json" % which), "w") as fh:
        json.dump(out, fh, indent=2)
    print("done", which, flush=True)


if __name__ == "__main__":
    main()
