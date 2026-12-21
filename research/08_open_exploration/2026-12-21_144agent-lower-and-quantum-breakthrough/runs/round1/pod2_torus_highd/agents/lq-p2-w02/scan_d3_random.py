#!/usr/bin/env python3
"""Random HNF search for d=3 lattice packings M in [30,42]; report best rmin per M."""
import numpy as np, time
from torus_lattice import random_hnf, kernel_elements, rmin_of_R
from explore_d2 import check as _d2check  # noqa

def main():
    rng = np.random.default_rng(12345)
    t0 = time.time()
    for M in range(30, 43):
        need = 2 * M / 7
        best = -1; bestH = None; nvalid = 0; N = 20000
        for it in range(N):
            H = random_hnf(3, M, rng)
            R = kernel_elements(H)
            r = rmin_of_R(R, M)
            if r > best:
                best = r; bestH = H.copy()
                if 7 * r >= 2 * M:
                    pass
            if 7 * r >= 2 * M:
                nvalid += 1
        print(f"M={M:2d} need={need:.3f} best={best} valid={7*best>=2*M} nvalid={nvalid}/{N} t={time.time()-t0:.1f}s", flush=True)
        if 7 * best >= 2 * M:
            print("  H=\n", bestH, flush=True)

if __name__ == "__main__":
    main()
