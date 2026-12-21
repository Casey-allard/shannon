#!/usr/bin/env python3
"""Random-start soft-cube relaxation experiment.

Usage: exp_random.py --M 368 --seed 0 [--init random|seed_plus]
Saves checkpoint y as ckpt_M{M}_s{seed}.npy and appends log line to exp_random_log.txt.
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
sys.path.insert(0, str(HERE))
import pod2_exact  # noqa: E402
import torus_pack as tp  # noqa: E402
import fast_relax as fr  # noqa: E402

R0 = 2.0 / 7.0
SEED = HERE.parents[4] / "seeds" / "d5_M367.txt"


def log(msg, fname):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(HERE / fname, "a") as f:
        f.write(line + "\n")


def random_init(M, rng):
    return rng.random((M, 5))


def seed_plus_init(M, rng, n_extra):
    P = pod2_exact.load_points_txt(str(SEED), d=5)
    y = tp.seed_to_torus(P)
    cur = y.copy()
    for _ in range(n_extra):
        pt, val = tp.best_hole(cur, n_samples=20000, rng=rng)
        cur = np.vstack([cur, pt[None, :]])
    return cur


def run(M, seed, init="random", schedule="std", tag=""):
    rng = np.random.default_rng(seed)
    fname = f"log_exp_random_{M}_{tag or init}.txt"
    t0 = time.time()
    if init == "random":
        y = random_init(M, rng)
    elif init == "seed_plus":
        y = seed_plus_init(M, rng, M - 367)
        log(f"M={M} seed_plus n_extra={M-367} init minsep={tp.min_sep_scaled(y):.5f}", fname)
    else:
        raise ValueError(init)
    if init == "random":
        log(f"M={M} random seed={seed} init minsep={tp.min_sep_scaled(y):.5f}", fname)
    best_y = y.copy()
    best_ms = -1.0

    # Schedule: (tau, r, maxiter, restarts)
    if schedule == "std":
        stages = [
            (0.03, R0, 300, 2),
            (0.01, R0, 300, 2),
            (0.004, R0, 400, 2),
            (0.0015, R0, 400, 2),
        ]
    elif schedule == "gentle":
        stages = [
            (0.03, R0 - 0.02, 200, 1),
            (0.02, R0 - 0.01, 250, 2),
            (0.01, R0, 300, 2),
            (0.004, R0, 400, 2),
            (0.0015, R0, 400, 2),
        ]
    elif schedule == "hard":
        stages = [
            (0.02, R0, 300, 2),
            (None, R0, 500, 3),
        ]
    else:
        raise ValueError(schedule)

    for si, (tau, r, maxiter, restarts) in enumerate(stages):
        y, E = fr.relax_soft(y, r, tau=tau, maxiter=maxiter, restarts=restarts, verbose=False)
        ms = tp.min_sep_scaled(y)
        if ms > best_ms:
            best_ms = ms
            best_y = y.copy()
        log(f"  stage{si} tau={tau} r={r:.5f} E={E:.3e} minsep={ms:.6f} best={best_ms:.6f} t={time.time()-t0:.1f}s", fname)
        if E <= 1e-16:
            # reached soft feasibility; try inflating slightly to gain margin
            y2, E2 = fr.relax_soft(y, r + 0.002, tau=tau, maxiter=300, restarts=2)
            ms2 = tp.min_sep_scaled(y2)
            if ms2 > best_ms:
                best_ms = ms2
                best_y = y2.copy()
            log(f"  inflate E={E2:.3e} minsep={ms2:.6f} best={best_ms:.6f}", fname)
            if ms2 > ms:
                y = y2
            break
    # final hard polish
    y, E = fr.relax_soft(best_y, R0 + 1e-9, tau=None, maxiter=300, restarts=2)
    ms = tp.min_sep_scaled(y)
    if ms > best_ms:
        best_ms = ms
        best_y = y.copy()
    log(f"hard polish E={E:.3e} minsep={ms:.6f} best={best_ms:.6f}", fname)
    np.save(HERE / f"ckpt_M{M}_s{seed}_{tag or init}.npy", best_y)
    log(f"DONE M={M} seed={seed} init={init} best_minsep={best_ms:.6f} (orig {3.5*best_ms:.6f}) feasible={best_ms >= R0} t={time.time()-t0:.1f}s", fname)
    return best_ms


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--M", type=int, default=368)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--init", default="random")
    ap.add_argument("--schedule", default="std")
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    run(a.M, a.seed, a.init, a.schedule, a.tag)
