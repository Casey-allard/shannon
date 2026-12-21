#!/usr/bin/env python3
"""Random HNF scan for d=4 lattice packings M in given range."""
import sys, time
import numpy as np
from torus_lattice import hnf_upper, kernel_elements, rmin_of_R

def divs(n):
    return [k for k in range(1, n + 1) if n % k == 0]

def random_hnf_fast(d, M, rng, dcache):
    rem = M
    diag = []
    for i in range(d - 1):
        ds = dcache[rem]
        x = ds[int(rng.integers(0, len(ds)))]
        diag.append(x)
        rem //= x
    diag.append(rem)
    H = np.zeros((d, d), dtype=np.int64)
    for i in range(d):
        H[i, i] = diag[i]
    for i in range(d):
        for j in range(i + 1, d):
            H[i, j] = int(rng.integers(0, diag[j]))
    return H

def main():
    lo = int(sys.argv[1]) if len(sys.argv) > 1 else 110
    hi = int(sys.argv[2]) if len(sys.argv) > 2 else 150
    N = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
    d = 4
    rng = np.random.default_rng(20261220)
    dcache = {m: divs(m) for m in range(1, hi + 1)}
    t0 = time.time()
    out = []
    for M in range(lo, hi + 1):
        best = -1; bestH = None; nvalid = 0
        for it in range(N):
            H = random_hnf_fast(d, M, rng, dcache)
            R = kernel_elements(H)
            r = rmin_of_R(R, M)
            if r > best:
                best = r; bestH = H.copy()
            if 7 * r >= 2 * M:
                nvalid += 1
                if nvalid == 1:
                    print(f"  FIRST VALID M={M} H={H.tolist()}", flush=True)
        print(f"M={M:3d} need={2*M/7:7.3f} best={best:3d} valid={7*best>=2*M} nvalid={nvalid}/{N} t={time.time()-t0:.1f}s", flush=True)
        out.append({"M": M, "best_rmin": int(best), "valid_found": bool(7 * best >= 2 * M), "nvalid": int(nvalid), "best_H": bestH.tolist()})
    import json
    with open(f"scan_d4_random_{lo}_{hi}.json", "w") as f:
        json.dump(out, f, indent=1)

if __name__ == "__main__":
    main()
