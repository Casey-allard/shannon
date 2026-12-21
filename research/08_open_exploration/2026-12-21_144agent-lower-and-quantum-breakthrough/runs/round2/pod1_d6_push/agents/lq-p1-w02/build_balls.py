"""Build the cached d=6 ball table outputs/balls_d6_int32.npy (343 MB).

balls[v] lists the 729 grid indices in the closed Chebyshev ball of vertex v.
Run once before the fast LNS scripts; freed_structure() memory-maps this file.
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d6lib as L


def main():
    t = time.time()
    dt, deltas = L.get_dt()
    balls = np.empty((L.N, L.BALL), dtype=np.int32)
    pw = np.array(L.POW7, dtype=np.int64)
    CH = 2000
    for s in range(0, L.N, CH):
        e = min(L.N, s + CH)
        shifted = (dt[s:e, None, :].astype(np.int16) + deltas[None, :, :]) % 7
        enc = shifted.astype(np.int64) @ pw
        balls[s:e] = enc.astype(np.int32)
    out = os.path.join(HERE, "outputs", "balls_d6_int32.npy")
    np.save(out, balls)
    print(f"built {out} shape={balls.shape} bytes={balls.nbytes} elapsed={time.time()-t:.1f}s")


if __name__ == "__main__":
    main()
