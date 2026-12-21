#!/usr/bin/env python3
"""Verify the mapped d5 discrete seed as an exact rational torus witness (M=367).
Also sanity-check the numerical torus_pack routines and gradient.
"""
import json
import os
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parents[1] / "tools"
SEEDS = HERE.parents[4] / "seeds"
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(HERE))

import pod2_exact  # noqa: E402
import torus_pack as tp  # noqa: E402

OUT = HERE / "witnesses"
OUT.mkdir(exist_ok=True)


def main():
    seed_path = SEEDS / "d5_M367.txt"
    P = pod2_exact.load_points_txt(str(seed_path), d=5)
    print("seed loaded:", len(P), "points; sha256", pod2_exact.sha256_file(str(seed_path)))
    # mapped coordinates x/2 on torus R/(7/2)Z : exact Fraction strings
    pts_exact = [[str(Fraction(int(v), 2)) for v in row] for row in P]
    v = pod2_exact.verify_torus(pts_exact, 5)
    print("exact verify mapped seed:", json.dumps(v))
    cb = pod2_exact.check_bound(len(pts_exact), 5)
    print("check_bound:", json.dumps(cb))

    witness = {
        "witness_id": "pod2-w09-torus-d5-M367-mapped-seed-v1",
        "kind": "continuous_torus",
        "d": 5,
        "claimed_M": len(pts_exact),
        "points": pts_exact,
        "source": {
            "pod": "pod2_torus_highd",
            "agent": "lq-p2-w09",
            "method": "discrete d5 M=367 seed mapped x->x/2 into (R/(7/2)Z)^5 (baseline)",
        },
        "notes": "Baseline mapped seed; exact cyclic L_inf minimum >= 1 (in fact = 1).",
    }
    wp = OUT / "torus_d5_M367_seed.json"
    wp.write_text(json.dumps(witness, indent=1) + "\n")
    print("wrote", wp)

    # numerical sanity
    y = tp.seed_to_torus(P)
    ms = tp.min_sep_scaled(y)
    print("numeric min sep (scaled):", ms, "original:", 3.5 * ms)
    print("expected 2/7 =", 2 / 7)

    # finite-difference gradient check on a small random config (soft and hard)
    rng = np.random.default_rng(7)
    yt = rng.random((12, 5))
    for tau in (0.02, None):
        E, G = tp.pair_energy_grad(yt, 0.30, tau=tau)
        eps = 1e-7
        gn = np.zeros_like(yt)
        for i in range(yt.shape[0]):
            for k in range(5):
                yp = yt.copy(); yp[i, k] += eps
                ym = yt.copy(); ym[i, k] -= eps
                gn[i, k] = (tp.energy_only(yp, 0.30, tau=tau) - tp.energy_only(ym, 0.30, tau=tau)) / (2 * eps)
        err = float(np.abs(G - gn).max())
        print(f"grad check tau={tau}: max abs err {err:.3e}  (|G|max={np.abs(G).max():.3e})")

    # baseline energy of seed at r slightly above minsep
    r0 = 2.0 / 7.0
    for extra in (0.0, 0.001, 0.005):
        E = tp.energy_only(y, r0 + extra, tau=None)
        print(f"seed hard energy at r=r0+{extra}: {E:.4e}")


if __name__ == "__main__":
    main()
