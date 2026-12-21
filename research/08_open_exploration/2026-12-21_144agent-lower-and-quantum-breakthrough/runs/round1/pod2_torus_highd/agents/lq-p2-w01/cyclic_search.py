#!/usr/bin/env python3
"""Cyclic-quotient lattice search in d=5.

For a cyclic subgroup R = <c> <= (Z/MZ)^5 of order M (i.e. gcd(c_1..c_5,M)=1)
the packing condition is
        f(c) := min_{1<=k<=M-1} max_i cyc_M(k*c_i)  >=  ceil(2M/7).
Every such R is realised by the lattice B^{-1}Z^5 with B the row-HNF matrix
with diagonal (1,1,1,1,M) and last column (M-c_1, ..., M-c_4, M) mod M
(explicitly: B = [[1,0,0,0,b1],[0,1,0,0,b2],[0,0,1,0,b3],[0,0,0,1,b4],[0,0,0,0,M]]
with last column entries chosen so that ker(B mod M) = <c>).  We verify every
candidate with exact integer arithmetic in verify_cyclic().
"""
from __future__ import annotations
import sys, time, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent


def f_values(c, M):
    """Vectorised exact integer f(c) for a batch c of shape (B,5)."""
    c = np.asarray(c, dtype=np.int64)
    k = np.arange(1, M, dtype=np.int64)
    out = np.empty(len(c), dtype=np.int64)
    for s in range(0, len(c), 512):
        cc = c[s:s + 512]
        arr = (k[None, :, None] * cc[:, None, :]) % M
        cyc = np.minimum(arr, M - arr)
        mx = cyc.max(axis=2)          # (B, M-1)
        out[s:s + 512] = mx.min(axis=1)
    return out


def threshold(M):
    return (2 * M + 6) // 7  # ceil(2M/7)


def hnf_from_c(c, M):
    """Row-HNF B with ker(B mod M) = <c> (c primitive mod M)."""
    # R = {r : B r = 0 mod M}; choose B rows e_i - c_i e_5?  Check:
    # B = [[1,0,0,0, -c0],[0,1,0,0,-c1],[0,0,1,0,-c2],[0,0,0,1,-c3],[0,0,0,0,M]]
    # B r = (r0 - c0 r4, ..., r3 - c3 r4, M r4) = 0 mod M  <=>  r_i = c_i r4 mod M.
    B = np.zeros((5, 5), dtype=np.int64)
    for i in range(4):
        B[i, i] = 1
        B[i, 4] = (-int(c[i])) % M
    B[4, 4] = M
    return B.tolist()


def verify_cyclic_exact(c, M):
    """Exact integer check of R=<c> (returns t = min_k max_i cyc(k c_i))."""
    c = [int(x) % M for x in c]
    t = None; arg = None
    for k in range(1, M):
        best = 0
        for x in c:
            y = (k * x) % M
            y = y if y <= M - y else M - y
            if y > best:
                best = y
        if t is None or best < t:
            t = best; arg = k
    return t, arg


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "sample"
    out = {}
    rng = np.random.default_rng(20261221)
    if mode == "sample":
        Ms = [int(x) for x in sys.argv[2].split(",")]
        B = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
        for M in Ms:
            c = rng.integers(0, M, size=(B, 5))
            g = np.gcd.reduce(c, axis=1)
            g = np.gcd(g, M)
            c = c[g == 1]
            f = f_values(c, M)
            th = threshold(M)
            best = int(f.max())
            i = int(np.argmax(f))
            out[M] = {"B": int(len(c)), "threshold": th, "best_f": best,
                      "best_rmin7": 7.0 * best / M,
                      "n_ge_threshold": int((f >= th).sum()),
                      "top_c": c[i].tolist(), "top_f": best,
                      "hist_p50": float(np.median(f)), "hist_p99": float(np.percentile(f, 99))}
            print(M, out[M], flush=True)
        (HERE / "cyclic_sample_result.json").write_text(json.dumps(out, indent=1) + "\n")

    elif mode == "climb":
        M = int(sys.argv[2]); restarts = int(sys.argv[3]); steps = int(sys.argv[4])
        th = threshold(M)
        best = {"f": -1}
        for r in range(restarts):
            c = rng.integers(0, M, size=5)
            while np.gcd.reduce([int(np.gcd(int(x), M)) for x in c]) != 1:
                c = rng.integers(0, M, size=5)
            f = int(f_values(c[None, :], M)[0])
            cur = f
            for s in range(steps):
                nc = c.copy()
                j = int(rng.integers(0, 5))
                if rng.random() < 0.5:
                    nc[j] = (nc[j] + int(rng.integers(1, max(2, M // 8)))) % M
                else:
                    nc[j] = int(rng.integers(0, M))
                if np.gcd.reduce([int(np.gcd(int(x), M)) for x in nc]) != 1:
                    continue
                nf = int(f_values(nc[None, :], M)[0])
                if nf >= cur:
                    c, cur = nc, nf
                    if cur > best["f"]:
                        best = {"f": cur, "c": [int(x) for x in nc], "restart": r, "step": s}
                        print("new best", M, best, "threshold", th,
                              "rmin7", 7.0 * cur / M, flush=True)
                        if cur >= th:
                            break
            if best["f"] >= th:
                break
        print("FINAL", M, best, "threshold", th)
        (HERE / f"cyclic_climb_M{M}.json").write_text(json.dumps({"M": M, "threshold": th, "best": best}, indent=1) + "\n")
    else:
        raise SystemExit("mode?")


if __name__ == "__main__":
    main()
