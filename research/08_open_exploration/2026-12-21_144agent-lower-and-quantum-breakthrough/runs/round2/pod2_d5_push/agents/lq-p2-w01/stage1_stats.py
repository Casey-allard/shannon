#!/usr/bin/env python3
"""Round-2 lq-p2-w01: exhaustive statistics over all 2-dim F7-subspaces H <= F7^5
with RREF pivot pair (0,1) (117,649 spaces).

H = span{(1,0,a2,a3,a4), (0,1,b2,b3,b4)}.  Parity-check map
pi(x) = (x2 - a2 x0 - b2 x1, x3 - a3 x0 - b3 x1, x4 - a4 x0 - b4 x1) mod 7
has kernel H.  B = {-1,0,1}^5 (243 vectors).  H feasible iff pi(b) != 0 for all
nonzero b in B.  F = pi(B) minus {0} subset G = F7^3; valid codes that are unions of
H-cosets correspond to independent sets of Cay(G,F).  M = 49*|I|.
"""
from __future__ import annotations
import sys, time, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "stage1"
OUT.mkdir(exist_ok=True)

# B vectors, first row zero
X = np.array([[x] for x in [-1, 0, 1]], dtype=np.int16)
X = np.stack(np.meshgrid(*([np.array([-1, 0, 1], dtype=np.int16)] * 5), indexing="ij"),
             axis=-1).reshape(-1, 5)
# order so that zero vector is first
order = np.lexsort((X[:, 4], X[:, 3], X[:, 2], X[:, 1], X[:, 0]))
# simpler: move zero row to front
zi = np.nonzero((X == 0).all(axis=1))[0][0]
if zi != 0:
    X[[0, zi]] = X[[zi, 0]]
assert (X[0] == 0).all() and len(X) == 243
Xm = (X % 7).astype(np.int16)
X0, X1, X2, X3, X4 = [Xm[:, k] for k in range(5)]
assert len(np.unique(X, axis=0)) == 243


def digits3(codes):
    c = np.atleast_1d(np.asarray(codes, dtype=np.int64))
    return np.stack([c % 7, (c // 7) % 7, (c // 49) % 7], axis=1).astype(np.int16)


def main():
    N = 7 ** 6
    t0 = time.time()
    feas = np.zeros(N, dtype=bool)
    fsize = np.full(N, 65535, dtype=np.int32)
    zero_hit = np.zeros(N, dtype=np.uint8)
    BATCH = 4096
    allcodes = np.arange(N, dtype=np.int64)
    for s in range(0, N, BATCH):
        idx = allcodes[s:s + BATCH]
        n = len(idx)
        A = digits3(idx // 343)
        Bb = digits3(idx % 343)
        # Y[j] shape (n,243)
        Y0 = (X2[None, :] - A[:, 0:1] * X0[None, :] - Bb[:, 0:1] * X1[None, :]) % 7
        Y1 = (X3[None, :] - A[:, 1:2] * X0[None, :] - Bb[:, 1:2] * X1[None, :]) % 7
        Y2 = (X4[None, :] - A[:, 2:3] * X0[None, :] - Bb[:, 2:3] * X1[None, :]) % 7
        codes = (Y0 + 7 * Y1 + 49 * Y2).astype(np.int16)
        assert codes.shape == (n, 243)
        # feasibility: no nonzero B vector maps to 0
        zh = (codes[:, 1:] == 0).sum(axis=1)
        zero_hit[s:s + n] = np.minimum(zh, 255).astype(np.uint8)
        ok = zh == 0
        feas[s:s + n] = ok
        # membership bit counts (only meaningful for feasible)
        if ok.any():
            ok_codes = codes[ok]
            m = ok_codes.shape[0]
            mem = np.zeros((m, 343), dtype=bool)
            mem[np.arange(m)[:, None], ok_codes] = True
            fs = mem.sum(axis=1) - 1
            fsize[s:s + n][ok] = fs
    np.save(OUT / "feasible.npy", feas)
    np.save(OUT / "fsize.npy", fsize)
    np.save(OUT / "zero_hit.npy", zero_hit)
    print("done", time.time() - t0)
    print("feasible count", int(feas.sum()), "of", N)
    fs = fsize[feas]
    vals, cnts = np.unique(fs, return_counts=True)
    hist = {int(v): int(c) for v, c in zip(vals, cnts)}
    print("fsize histogram (feasible):")
    for v, c in zip(vals, cnts):
        print(int(v), int(c))
    print("min fsize", int(fs.min()), "max", int(fs.max()))
    # list feasible H with small |F|
    for thr in [40, 60, 80, 100, 120, 150, 180, 200, 220]:
        print("count |F|<=", thr, int((fs <= thr).sum()))
    # save small-|F| list
    flat = np.nonzero(feas & (fsize <= 160))[0]
    small = [{"code": int(c), "a": [int(v) for v in digits3(c // 343)[0]],
              "b": [int(v) for v in digits3(c % 343)[0]], "Fsize": int(fsize[c])}
             for c in flat]
    small.sort(key=lambda d: d["Fsize"])
    (OUT / "small_F.json").write_text(json.dumps(small[:2000], indent=1) + "\n")
    summary = {"feasible": int(feas.sum()), "of": N,
               "fsize_hist": hist, "min_fsize": int(fs.min()), "max_fsize": int(fs.max()),
               "seconds": time.time() - t0}
    (OUT / "stage1_summary.json").write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    main()
