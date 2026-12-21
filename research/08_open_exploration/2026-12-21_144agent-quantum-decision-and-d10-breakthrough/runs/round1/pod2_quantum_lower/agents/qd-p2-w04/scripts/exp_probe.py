#!/usr/bin/env python3
"""Quick probe of AP/Dykstra/DR variants on small and GNS seeds."""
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
}


def eval_state(B, cleanup_iters=4):
    Bc, rho = L.proj_Q(B, iters=cleanup_iters, affine="scale")
    cross = L.fast_cross(Bc)
    S = Bc.sum(axis=1)
    sumres = float(np.max(np.abs(S - rho[None])))
    return max(cross, sumres), cross, float(np.min(np.linalg.eigvalsh(L.herm(Bc)))), Bc, rho


def run_probe(name, B0, steps=12, **kw):
    print("=== probe %s r=%d seed fastcross=%.4e ===" % (name, B0.shape[-1], L.fast_cross(B0)), flush=True)
    t0 = time.time()
    B = B0.copy()
    hist = []
    for k in range(steps):
        B, rho = L.proj_Q(B, iters=kw.get("q_iters", 3), affine=kw.get("affine", "scale"))
        eta = kw.get("eta", 1.0)
        rt = kw.get("rank_tol", 1e-10)
        B2, info = L.orth_support_kill(B, rank_tol=rt, eta=eta)
        B = B2
        met, cross, mineig, Bc, rhoc = eval_state(B, cleanup_iters=2)
        hist.append({"it": k, "raw_cross": L.fast_cross(B), "clean_metric": met,
                     "clean_cross": cross, "mineig": mineig, **info})
        if k % 2 == 0 or k == steps - 1:
            print(" it=%d raw=%.4e clean=%.4e mineig=%.2e kill=%.3f rank=%.2f (%.1fs)" % (
                k, hist[-1]["raw_cross"], met, mineig, info["kill_ratio"],
                info["rank_before"], time.time() - t0), flush=True)
        if mineig < -1e-6 or not np.isfinite(met) or met == 0:
            break
    return hist


def main():
    out = {}
    for sname, path in SEEDS.items():
        z = np.load(path)
        B0 = z["betas"]
        for tag, kw in [
            ("ap_kill_eta05", dict(eta=0.5, q_iters=3)),
            ("ap_kill_eta10", dict(eta=1.0, q_iters=3)),
            ("ap_kill_eta10_r1e3", dict(eta=1.0, q_iters=3, rank_tol=1e-3)),
        ]:
            hist = run_probe(sname + "_" + tag, B0, steps=12, **kw)
            out[sname + "_" + tag] = hist
    with open(os.path.join(AGENT, "outputs", "probe1.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("done")


if __name__ == "__main__":
    main()
