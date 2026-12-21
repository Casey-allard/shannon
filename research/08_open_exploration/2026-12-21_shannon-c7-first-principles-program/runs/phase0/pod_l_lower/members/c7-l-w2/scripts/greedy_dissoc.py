#!/usr/bin/env python3
"""Randomized greedy construction of dissociated sets in F_7^m.

Start A = {0} (subset sums).  Add c iff (A+c) cap A = empty, i.e. c not in A-A.
A-A is computed by cyclic convolution on (Z/7)^m via FFT.
"""
import numpy as np
import sys, json, argparse, random, time

P = 7


def diff_support(A_mask, m):
    """Return boolean array D[v] = 1 iff v in A-A, where A_mask has shape (7,)*m."""
    shape = (2 * P,) * m
    buf = np.zeros(shape, dtype=np.float64)
    idx = np.nonzero(A_mask)
    buf[idx] = 1.0
    F = np.fft.fftn(buf)
    conv = np.fft.ifftn(F * np.conj(F)).real
    conv = np.rint(conv).astype(np.int64)
    # wrap cyclic: difference mod 7 equals nonzero count at positions with coords 0..6
    # positions 7..13 should be zero; combine coordinate wraps
    D = np.zeros((P,) * m, dtype=np.int64)
    # fold all 2^m corner copies
    for bits in range(1 << m):
        sl = tuple(slice(0, P) if (bits >> j) & 1 == 0 else slice(P, 2 * P) for j in range(m))
        D += conv[sl]
    return D > 0


def coords_to_index(c, m):
    return tuple(c)


def greedy_run(m, rng, seed=None, target=None, heuristic="uniform"):
    shape = (P,) * m
    A = np.zeros(shape, dtype=bool)
    A[(0,) * m] = True
    vecs = []
    while True:
        if target is not None and len(vecs) >= target:
            break
        D = diff_support(A, m)
        cand = np.argwhere(~D)
        if len(cand) == 0:
            break
        if heuristic == "uniform":
            choice = cand[rng.integers(len(cand))]
        elif heuristic == "minnorm":
            # prefer small coordinate sum (keeps A-ish sparse?) / first valid
            choice = cand[rng.integers(len(cand))]
        elif heuristic == "random_weights":
            choice = cand[rng.integers(len(cand))]
        else:
            choice = cand[rng.integers(len(cand))]
        c = tuple(int(x) for x in choice)
        # update A <- A union (A+c)
        shifted = np.roll(A, shift=c, axis=tuple(range(m)))
        assert not (shifted & A).any()
        A = A | shifted
        vecs.append(c)
    return vecs, A


def to_index(c, m):
    v = 0
    for j in range(m):
        v += int(c[j]) * (P ** j)
    return v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--runs", type=int, default=20)
    ap.add_argument("--target", type=int, default=None)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--heuristic", default="uniform")
    args = ap.parse_args()
    m = args.m
    rng = np.random.default_rng(args.seed)
    best = []
    hist = {}
    t0 = time.time()
    for r in range(args.runs):
        vecs, A = greedy_run(m, rng, target=args.target, heuristic=args.heuristic)
        n = len(vecs)
        hist[n] = hist.get(n, 0) + 1
        if n > len(best):
            best = vecs
            print(f"run {r}: new best n={n} in {time.time()-t0:.1f}s", flush=True)
    out = {"m": m, "runs": args.runs, "target": args.target, "seed": args.seed,
           "heuristic": args.heuristic, "best_n": len(best),
           "best_vectors": [list(map(int, v)) for v in best],
           "best_vectors_int": [to_index(v, m) for v in best],
           "histogram": {str(k): v for k, v in sorted(hist.items())},
           "seconds": time.time() - t0}
    print(json.dumps(out))


if __name__ == "__main__":
    main()
