#!/usr/bin/env python3
"""Seat qd-p3-w14: d=7 non-K5 twisted-phase (k0 != 0) global BP/WP decimation."""
from pathlib import Path
import json
import time
import numpy as np

import bp7
import z7engine as E

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)

GRID = bp7.Grid7(7)


def exact_check(coords):
    pts = np.asarray(coords, dtype=np.int64) % 7
    pk = E.Packing(7)
    pk.load_points(pts)
    ok, pairs = pk.conflicts()
    return ok, len(pairs), int(pk.count)


def static_tilt_decimation(tag, k0, z=84.0, eps=1.0, eta=0.25, iters=45,
                           phases=None, noise=0.05, seed=0, batch_schedule=None):
    """One global twisted BP solve, then pure confidence-ordered decimation."""
    t0 = time.time()
    rng = np.random.default_rng(seed)
    allowed = np.ones(GRID.shape, dtype=bool)
    h, p = bp7.run_bp_real(GRID, allowed, k0, z=z, eps=eps, eta=eta, iters=iters,
                           phases=phases, noise=noise, rng=rng)
    marg = p.astype(np.float32)
    allowed = np.ones(GRID.shape, dtype=bool)
    selected = []
    if batch_schedule is None:
        batch_schedule = [64] * 10 + [128] * 10 + [256] * 10 + [512] * 20
    for b in batch_schedule:
        if not allowed.any():
            break
        sel = bp7.decimate(GRID, allowed, marg, rng, batch=int(b), conf_mode="real")
        if not sel:
            rem = np.flatnonzero(allowed.ravel())
            sel = [int(rem[0])]
            GRID.forbid(allowed, sel[0])
        selected.extend(sel)
    # final exact greedy fill of any remaining allowed vertices using marg order
    rem = np.flatnonzero(allowed.ravel())
    if len(rem):
        order = rem[np.argsort(-marg.ravel()[rem])]
        for i in order:
            i = int(i)
            if allowed.ravel()[i]:
                selected.append(i)
                GRID.forbid(allowed, i)
    coords = np.array([np.unravel_index(int(f), GRID.shape) for f in selected], dtype=np.int64)
    ok, npairs, cnt = exact_check(coords)
    dt = time.time() - t0
    rec = {"tag": tag, "scheme": "real_static", "k0": [int(x) for x in k0],
           "z": z, "eps": eps, "iters": iters, "phases": phases, "noise": noise,
           "seed": seed, "M": cnt, "independent": bool(ok), "conflict_pairs": npairs,
           "seconds": round(dt, 2)}
    print(f"[bp-static] {tag}: M={cnt} ok={ok} pairs={npairs} t={dt:.1f}s", flush=True)
    return rec, coords


def full_decimation(tag, scheme, k0, z=84.0, eps=1.0, eta=0.25, iters=18,
                    phases=None, noise=0.05, seed=0, rounds=12, batch=30.0,
                    growth=1.5):
    t0 = time.time()
    coords = bp7.decimation_run(GRID, k0, scheme=scheme, z=z, eps=eps, eta=eta,
                                iters=iters, phases=phases, noise=noise, seed=seed,
                                rounds=rounds, batch=batch, batch_growth=growth,
                                verbose=False)
    ok, npairs, cnt = exact_check(coords)
    dt = time.time() - t0
    rec = {"tag": tag, "scheme": scheme, "k0": [int(x) for x in k0], "z": z,
           "eps": eps, "eta": eta, "iters": iters, "phases": phases, "noise": noise,
           "seed": seed, "rounds": rounds, "batch": batch, "M": cnt,
           "independent": bool(ok), "conflict_pairs": npairs, "seconds": round(dt, 2)}
    print(f"[bp-{scheme}] {tag}: M={cnt} ok={ok} pairs={npairs} t={dt:.1f}s", flush=True)
    return rec, coords


def main():
    records = []
    best_coords = None
    best_M = -1

    def consider(rec, coords):
        nonlocal best_coords, best_M
        records.append(rec)
        if rec["independent"] and rec["M"] > best_M:
            best_M = rec["M"]
            best_coords = coords.copy()
            np.save(OUT / "bp_best_points.npy", best_coords)

    # --- control: k0=0 Bragg translation-invariant BP (uniform p) -----------
    consider(*full_decimation("bragg_k0_0_control", "real", (0, 0, 0, 0, 0, 0, 0),
                              z=84.0, eps=0.0, eta=0.25, iters=14, noise=0.0,
                              seed=101, rounds=10, batch=40.0, growth=1.5))

    # --- real tilted global BP decimation, several nonzero k0 ---------------
    real_cfgs = [
        ("real_k0_0000013_e1", (0, 0, 0, 0, 0, 1, 3), 84.0, 1.0, 0.05, 201),
        ("real_k0_0000010_e1", (0, 0, 0, 0, 0, 1, 0), 84.0, 1.0, 0.05, 202),
        ("real_k0_1111111_e1", (1, 1, 1, 1, 1, 1, 1), 84.0, 1.0, 0.05, 203),
        ("real_k0_0000021_e1", (0, 0, 0, 0, 0, 2, 1), 84.0, 1.0, 0.05, 204),
        ("real_k0_1234561_e15", (1, 2, 3, 4, 5, 6, 1), 84.0, 1.5, 0.08, 205),
    ]
    for tag, k0, z, eps, noise, seed in real_cfgs:
        consider(*full_decimation(tag, "real", k0, z=z, eps=eps, eta=0.25, iters=16,
                                  noise=noise, seed=seed, rounds=12, batch=30.0,
                                  growth=1.5))

    # --- WP decimation -------------------------------------------------------
    wp_cfgs = [
        ("wp_k0_0000013", (0, 0, 0, 0, 0, 1, 3), [0, 0, 0, 0, 0, 0, 0], 301),
        ("wp_k0_1111111", (1, 1, 1, 1, 1, 1, 1), [0.0, 0.4, 0.8, 1.2, 1.6, 2.0, 2.4], 302),
    ]
    for tag, k0, phases, seed in wp_cfgs:
        consider(*full_decimation(tag, "wp", k0, phases=phases, seed=seed,
                                  rounds=12, batch=30.0, growth=1.5))

    # --- complex (Bloch) BP decimation --------------------------------------
    consider(*full_decimation("complex_k0_0000013", "complex", (0, 0, 0, 0, 0, 1, 3),
                              z=84.0, eps=1.0, eta=0.25, iters=10, noise=0.08,
                              seed=401, rounds=9, batch=40.0, growth=1.5))

    # --- static (single BP solve) confidence-ordered decimation --------------
    for tag, k0, eps, seed in [
        ("static_k0_0000013", (0, 0, 0, 0, 0, 1, 3), 1.0, 501),
        ("static_k0_1111111", (1, 1, 1, 1, 1, 1, 1), 1.0, 502),
        ("static_k0_1234561", (1, 2, 3, 4, 5, 6, 1), 1.5, 503),
        ("static_bragg_k0_0", (0, 0, 0, 0, 0, 0, 0), 0.0, 504),
    ]:
        consider(*static_tilt_decimation(tag, k0, z=84.0, eps=eps, eta=0.25,
                                         iters=40, noise=0.05 if eps else 0.0, seed=seed))

    summary = {
        "seat": "qd-p3-w14",
        "attack": "d=7 twisted-phase k0!=0 global BP/WP decimation",
        "d": 7,
        "target_M": 3904,
        "prior_record": 3686,
        "best_M_this_run": int(best_M),
        "best_config": next((r["tag"] for r in records
                             if r["independent"] and r["M"] == best_M), None),
        "records": records,
    }
    with (OUT / "bp_results.json").open("w") as f:
        json.dump(summary, f, indent=1)
    print("BEST BP/WP twisted decimation M =", best_M, "config:", summary["best_config"])
    print("wrote", OUT / "bp_results.json")


if __name__ == "__main__":
    main()
