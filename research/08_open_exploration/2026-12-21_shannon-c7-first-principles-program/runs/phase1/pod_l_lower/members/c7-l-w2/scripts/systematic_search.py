#!/usr/bin/env python3
r"""Local search over systematic linear maps avoiding the box.

D_7(m) >= n with L = n-m  <=>  exists an L x m matrix B over F_7 such that
for every nonzero u in {-1,0,1}^L,  u B (mod 7) is NOT in {-1,0,1}^m.
(Then H = {(u, uB) : u in F_7^L} <= F_7^n is a linear box-avoiding code.)

Objective R(B) = #{u in B_L\{0} : uB in B_m}.
Random B has E R = (3^L-1) (3/7)^m.
"""
import argparse, json, time, math, sys
import numpy as np

P = 7


def all_box_vectors(L):
    """all u in {-1,0,1}^L as int16, excluding 0, shape (3^L-1, L)."""
    arr = np.zeros((1, L), dtype=np.int16)
    for _ in range(L):
        # append coordinate by coordinate: easier build via meshgrid iterative along last dim
        pass
    # build via itertools-free DP: start [[-1]], expand columns
    cols = []
    # generate all combinations by repeated kron-like tiling
    n = 3 ** L
    U = np.zeros((n, L), dtype=np.int16)
    tmp = np.arange(n)
    # base-3 digits: 0->-1, 1->0, 2->1
    for i in range(L):
        d = tmp % 3
        tmp //= 3
        U[:, i] = d - 1
    # remove zero row
    zero = np.all(U == 0, axis=1)
    return U[~zero]


def bad_mask(V):
    """V: (N,m) residues; return bool mask rows all coordinates in {0,1,6}."""
    small = (V == 0) | (V == 1) | (V == P - 1)
    return np.all(small, axis=1)


def evaluate(U, B):
    V = (U.astype(np.int32) @ B.astype(np.int32)) % P
    return int(bad_mask(V).sum()), V


def row_code(row):
    s = 0
    pw = 1
    for x in row:
        s += int(x) * pw
        pw *= P
    return s


def trivial_count(B):
    """Number of zero rows + number of pairs of rows equal up to sign."""
    rows = [tuple(int(x) for x in r) for r in B]
    zeros = sum(1 for r in rows if all(x == 0 for x in r))
    pairs = 0
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            if rows[i] == rows[j]:
                pairs += 1
            else:
                neg = tuple((-x) % P for x in rows[i])
                if rows[j] == neg:
                    pairs += 1
    return zeros + pairs


TRIVIAL_PENALTY = 1000.0


def run(m, L, seconds=30.0, seed=0, verbose=False, B0=None, T0=0.8):
    rng = np.random.default_rng(seed)
    U = all_box_vectors(L)
    N = U.shape[0]
    if B0 is None:
        B = rng.integers(0, P, size=(L, m), dtype=np.int16)
    else:
        B = np.array(B0, dtype=np.int16)
    R, V = evaluate(U, B)
    tc = trivial_count(B)
    zero_rel = int(np.all(V == 0, axis=1).sum())
    R = R + TRIVIAL_PENALTY * tc + TRIVIAL_PENALTY * zero_rel
    bestR, bestB = R, B.copy()
    t0 = time.time()
    T = T0
    acc = 0
    iters = 0
    while time.time() - t0 < seconds:
        iters += 1
        # move: change one entry (row i, coordinate j) of B
        i = int(rng.integers(L))
        j = int(rng.integers(m))
        old = int(B[i, j])
        r = rng.random()
        if r < 0.5:
            new = int(rng.integers(0, P))
        else:
            new = (old + int(rng.integers(-2, 3))) % P
        if new == old:
            continue
        # incremental update of V[:, j]: add (new-old)*U[:,i]
        delta = new - old
        V[:, j] = (V[:, j] + delta * U[:, i]) % P
        B[i, j] = new
        R2 = (int(bad_mask(V).sum()) + TRIVIAL_PENALTY * trivial_count(B)
              + TRIVIAL_PENALTY * int(np.all(V == 0, axis=1).sum()))
        d = R2 - R
        if d <= 0 or rng.random() < math.exp(-d / max(T, 1e-12)):
            R = R2
            acc += 1
            if R < bestR:
                bestR = R
                bestB = B.copy()
                if verbose:
                    print(f"t={time.time()-t0:.2f}s score={bestR} T={T:.3f} acc={acc}", flush=True)
                if bestR == 0:
                    return bestB, 0, time.time() - t0, iters, acc
        else:
            B[i, j] = old
            V[:, j] = (V[:, j] - delta * U[:, i]) % P
        T *= 0.99999
        if T < 0.015:
            T = T0
    return bestB, bestR, time.time() - t0, iters, acc


def verify_matrix(B, m, L):
    U = all_box_vectors(L)
    V = (U.astype(np.int32) @ B.astype(np.int32)) % P
    bad = (V == 0) | (V == 1) | (V == P - 1)
    return int(np.all(bad, axis=1).sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--L", type=int, required=True)
    ap.add_argument("--seconds", type=float, default=30.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--T0", type=float, default=0.8)
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--init", default=None)
    args = ap.parse_args()
    B0 = None
    if args.init:
        with open(args.init) as fh:
            d = json.load(fh)
        B0 = d.get("B") or d.get("matrix")
    B, R, sec, iters, acc = run(args.m, args.L, args.seconds, args.seed, args.verbose, B0=B0, T0=args.T0)
    out = {"m": args.m, "L": args.L, "n": args.m + args.L,
           "seed": args.seed, "seconds": sec, "iters": iters,
           "accepted": acc, "best_R": R, "verify_R": verify_matrix(B, args.m, args.L),
           "B": B.tolist()}
    print(json.dumps(out))


if __name__ == "__main__":
    main()
