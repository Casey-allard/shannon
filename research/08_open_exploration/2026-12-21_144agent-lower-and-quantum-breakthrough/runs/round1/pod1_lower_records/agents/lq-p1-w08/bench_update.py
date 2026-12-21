"""Benchmark neighbor-table construction and box updates for d=6 (N=117649)."""
import itertools
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
d = 6
N = 7 ** d
pow7 = (7 ** np.arange(d, dtype=np.int64))


def main():
    t0 = time.time()
    # all points digits (N,6) int8
    idx = np.arange(N, dtype=np.int64)
    digs = np.empty((N, d), dtype=np.int8)
    tmp = idx.copy()
    for j in range(d):
        digs[:, j] = tmp % 7
        tmp //= 7
    print("digits build", time.time() - t0)
    offs = np.array([o for o in itertools.product((-1, 0, 1), repeat=d)],
                    dtype=np.int8)  # (729,6), includes center at index 0?
    print("center offset index:", np.where((offs == 0).all(axis=1))[0])
    t0 = time.time()
    # nbr[p] = flat index of p+o for each o
    nbr = np.empty((N, 729), dtype=np.int32)
    p7 = 7 ** np.arange(d, dtype=np.int64)
    CH = 4096
    for s in range(0, N, CH):
        e = min(s + CH, N)
        nd = (digs[s:e, None, :].astype(np.int16) + offs[None, :, :]) % 7
        nbr[s:e] = (nd.astype(np.int64) @ p7).astype(np.int32)
    print("nbr build", time.time() - t0, "bytes", nbr.nbytes / 1e6, "MB")
    print("nbr[0] center value check:", (nbr[0] == 0).sum())

    F = np.zeros(N, dtype=np.int16)
    rng = np.random.default_rng(0)
    sample = rng.integers(0, N, size=2000)
    t0 = time.time()
    for p in sample[:1000]:
        ix = nbr[p]
        F[ix] -= 1
        F[ix] += 1
    print(f"precomputed nbr fancy update x2: {(time.time()-t0)/1000*1e6:.1f} us")

    # only subtraction
    t0 = time.time()
    for p in sample[:1000]:
        F[nbr[p]] -= 1
    print(f"precomputed nbr subtract only: {(time.time()-t0)/1000*1e6:.1f} us")

    # batch affected cell gather for k removals
    for k in (1, 5, 10, 25, 50):
        t0 = time.time()
        for _ in range(200):
            ps = rng.integers(0, N, size=k)
            aff = nbr[ps].ravel()
            u = np.unique(aff)
        print(f"k={k}: gather+unique {((time.time()-t0)/200)*1e3:.2f} ms, affected={len(u)}")

    # flat candidate check via digit comparison against candidate list
    cand = rng.integers(0, N, size=500)
    cd = digs[cand]
    qd = digs[rng.integers(0, N, size=32)]
    t0 = time.time()
    for _ in range(500):
        # for each q, which cands in q+B : cyclic diff <=1 all coords
        dd = np.abs(cd[None, :, :].astype(np.int16) - qd[:, None, :])
        dd = np.minimum(dd, 7 - dd)
        inbox = (dd.max(axis=2) <= 1)
    print(f"candidate in-box check 32x500: {(time.time()-t0)/500*1e3:.2f} ms")
    # bitset approach: candidate set as python int over flat indices
    t0 = time.time()
    cb = 0
    for v in cand.tolist():
        cb |= (1 << v)
    for _ in range(500):
        m = 0
        for v in rng.integers(0, N, size=32).tolist():
            m |= (1 << v)
        z = cb & m
    print(f"python bigint 32 random candidates x 500: {(time.time()-t0)/500*1e3:.2f} ms")

    np.save(HERE / "tmp" / "nbr_d6.npy", nbr)
    print("saved nbr table")


if __name__ == "__main__":
    main()
