#!/usr/bin/env python3
"""Simulated annealing / hill climbing for dissociated sets in F_7^m.

Objective: number of colliding unordered pairs of subsets of the n vectors
(0 iff dissociated).  Vectors live in F_7^m, encoded as ints in base 7.
"""
import numpy as np
import argparse, json, time, math


def subset_sums_int(M, m, P=7):
    """M: (n,m) int array. Return integer encodings of all 2^n subset sums."""
    n = M.shape[0]
    N = 1 << n
    # weights for encoding
    w = (P ** np.arange(m)).astype(np.int64)
    enc = np.zeros(N, dtype=np.int64)
    # current offsets: encoded vector sums
    # build via DP: for i in range(n): enc[2^i:2^{i+1}] = enc[:2^i] + code(M[i]) (mod 7 digitwise!)
    # Digitwise mod 7 addition is not plain int add; do DP in coordinate form or precompute translation.
    cur = np.zeros((1, m), dtype=np.int64)
    for i in range(n):
        cur = np.concatenate([cur, (cur + M[i]) % P], axis=0)
    return (cur * w).sum(axis=1)


def collisions(enc, N=16807):
    cnt = np.bincount(enc, minlength=N)
    return int((cnt.astype(np.int64) ** 2).sum() - len(enc)) // 2


def search(m, n, seed=0, seconds=30.0, restarts=1000, init=None, verbose=False):
    rng = np.random.default_rng(seed)
    P = 7
    N = P ** m
    best = None
    best_obj = None
    t0 = time.time()
    tries = 0
    while time.time() - t0 < seconds:
        # random init or provided
        if init is not None and tries == 0:
            M = np.array(init, dtype=np.int64)
        else:
            M = rng.integers(0, P, size=(n, m), dtype=np.int64)
        enc = subset_sums_int(M, m, P)
        obj = collisions(enc, N)
        T = max(0.5, 0.02 * obj) if obj > 0 else 0.5
        run_best_obj = obj
        run_best_M = M.copy()
        for step in range(4000):
            if obj == 0:
                return M, 0, time.time() - t0, tries
            i = int(rng.integers(n))
            old = M[i].copy()
            # propose: random new vector, or add small random vector to old
            r = rng.random()
            if r < 0.5:
                new = rng.integers(0, P, size=m, dtype=np.int64)
            else:
                new = (old + rng.integers(-2, 3, size=m)) % P
            if np.array_equal(new, old):
                continue
            M[i] = new
            enc2 = subset_sums_int(M, m, P)
            obj2 = collisions(enc2, N)
            d = obj2 - obj
            if d <= 0 or rng.random() < math.exp(-d / max(T, 1e-9)):
                obj = obj2
                enc = enc2
                if obj < run_best_obj:
                    run_best_obj = obj
                    run_best_M = M.copy()
                if best_obj is None or obj < best_obj:
                    best_obj = obj
                    best = M.copy()
                    if verbose:
                        print(f"t={time.time()-t0:.1f}s best_obj={best_obj} tries={tries}", flush=True)
            else:
                M[i] = old
            T *= 0.9997
        tries += 1
        if time.time() - t0 >= seconds:
            break
    return best, best_obj, time.time() - t0, tries


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--seconds", type=float, default=20.0)
    ap.add_argument("--init", default=None, help="json file with vectors (list of lists)")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()
    init = None
    if args.init:
        with open(args.init) as fh:
            d = json.load(fh)
        if isinstance(d, dict):
            init = d.get("vectors") or d.get("best_vectors")
        else:
            init = d
    M, obj, sec, tries = search(args.m, args.n, args.seed, args.seconds, init=init, verbose=args.verbose)
    out = {"m": args.m, "n": args.n, "seed": args.seed, "seconds": sec,
           "tries": tries, "best_obj": obj,
           "vectors": None if M is None else M.tolist()}
    print(json.dumps(out))


if __name__ == "__main__":
    main()
