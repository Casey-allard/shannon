#!/usr/bin/env python3
"""Probe how much margin the mapped 367 seed can gain by radius inflation."""
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
sys.path.insert(0, str(HERE))
import pod2_exact  # noqa: E402
import torus_pack as tp  # noqa: E402

SEED = HERE.parents[4] / "seeds" / "d5_M367.txt"


def main():
    P = pod2_exact.load_points_txt(str(SEED), d=5)
    y = tp.seed_to_torus(P)
    M = y.shape[0]
    print("M =", M, "start minsep =", tp.min_sep_scaled(y))
    rng = np.random.default_rng(0)

    for tau in (None, 0.01):
        print("=== tau =", tau)
        r = 2.0 / 7.0
        yy = y.copy()
        t0 = time.time()
        for it in range(12):
            r_new = r + 0.002
            yy, E, nit = tp.relax(yy, r_new, tau=tau, maxiter=200)
            ms = tp.min_sep_scaled(yy)
            print(f" it={it} r={r_new:.4f} E={E:.3e} minsep={ms:.6f} orig={3.5*ms:.6f} nit={nit} t={time.time()-t0:.1f}s", flush=True)
            if E > 1e-14:
                print("  inflation stalled; backing off")
                # restore previous? yy may have degraded; keep anyway
                break
            r = r_new
        np.save(HERE / f"ckpt_inflate_{tau}.npy", yy)
        print(" final minsep:", tp.min_sep_scaled(yy), "energy at r:", tp.energy_only(yy, r, tau=tau))


if __name__ == "__main__":
    main()
