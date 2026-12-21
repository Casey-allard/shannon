#!/usr/bin/env python3
"""Simulated annealing over 5 x n matrices over F_7 minimizing the number of
nonzero {-1,0,1}-relations among the n columns.

Counts relations by meet-in-the-middle:
  split columns into A (first kA) and B (rest).
  cntA[s] = # ternary sums from A equal to s, cntB likewise.
  R = sum_s cntA[s]*cntB[-s] - 1  (# nonzero x in {-1,0,1}^n with Mx = 0).
R = 0  iff columns are dissociated.
"""
import numpy as np
import argparse, json, time, math

P = 7


def make_neg_index(m):
    N = P ** m
    idx = np.zeros(N, dtype=np.int64)
    pows = P ** np.arange(m)
    for x in range(N):
        t = x
        y = 0
        for j in range(m):
            d = t % P
            t //= P
            y += ((P - d) % P) * pows[j]
        idx[x] = y
    return idx


def ternary_sums(cols, m):
    """cols: (k,m) int array. Return encoded ternary sums (3^k,) int64."""
    arr = np.zeros((1, m), dtype=np.int16)
    for c in cols:
        arr = np.concatenate([(arr - c) % P, arr, (arr + c) % P], axis=0)
    enc = (arr.astype(np.int64) * (P ** np.arange(m))).sum(axis=1)
    return enc


class State:
    def __init__(self, M, kA, m, neg):
        self.M = M.astype(np.int16).copy()
        self.kA = kA
        self.m = m
        self.neg = neg
        self.N = P ** m
        self.cntA = None
        self.cntB = None
        self.R = None
        self.recompute_A()
        self.recompute_B()
        self.R = self.calc()

    def recompute_A(self):
        cols = self.M[:self.kA]
        enc = ternary_sums(cols, self.m)
        self.cntA = np.bincount(enc, minlength=self.N).astype(np.int64)

    def recompute_B(self):
        cols = self.M[self.kA:]
        enc = ternary_sums(cols, self.m)
        self.cntB = np.bincount(enc, minlength=self.N).astype(np.int64)

    def calc(self):
        return int(np.dot(self.cntA, self.cntB[self.neg])) - 1


def run(m, n, kA, seed=0, seconds=30.0, verbose=False, M0=None, T0=3.0):
    rng = np.random.default_rng(seed)
    neg = make_neg_index(m)
    if M0 is None:
        M = rng.integers(0, P, size=(n, m), dtype=np.int16)
    else:
        M = np.array(M0, dtype=np.int16)
    st = State(M, kA, m, neg)
    best_R = st.R
    best_M = st.M.copy()
    t0 = time.time()
    T = T0
    iters = 0
    while time.time() - t0 < seconds:
        i = int(rng.integers(n))
        old = st.M[i].copy()
        r = rng.random()
        if r < 0.6:
            new = rng.integers(0, P, size=m).astype(np.int16)
        else:
            new = (old + rng.integers(-2, 3, size=m)) % P
        new = new.astype(np.int16)
        if np.array_equal(new, old):
            continue
        st.M[i] = new
        if i < kA:
            st.recompute_A()
        else:
            st.recompute_B()
        R2 = st.calc()
        d = R2 - st.R
        if d <= 0 or rng.random() < math.exp(-d / max(T, 1e-12)):
            st.R = R2
            iters += 1
            if R2 < best_R:
                best_R = R2
                best_M = st.M.copy()
                if verbose:
                    print(f"t={time.time()-t0:.2f}s R={best_R} T={T:.3f} acc={iters}", flush=True)
                if best_R == 0:
                    return best_M, 0, time.time() - t0, iters
        else:
            st.M[i] = old
            if i < kA:
                st.recompute_A()
            else:
                st.recompute_B()
            # st.R unchanged
        T *= 0.99995
        if T < 0.02:
            T = T0
    return best_M, best_R, time.time() - t0, iters


def verify(M, m):
    # exact: count nonzero ternary relations via brute force meet in middle
    cols = np.array(M, dtype=np.int16)
    enc = ternary_sums(cols, m)
    cnt = np.bincount(enc, minlength=P ** m)
    # number of ordered pairs of colliding ternary sums = # nonzero relations
    return int((cnt.astype(np.int64) ** 2).sum()) - len(enc)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--kA", type=int, default=None)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--seconds", type=float, default=30.0)
    ap.add_argument("--T0", type=float, default=3.0)
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--init", default=None)
    args = ap.parse_args()
    m, n = args.m, args.n
    kA = args.kA or (n // 2)
    M0 = None
    if args.init:
        with open(args.init) as fh:
            d = json.load(fh)
        M0 = d.get("best_vectors") or d.get("vectors") or d
        if M0 and len(M0) == n and len(M0[0]) == n and n != m:
            # assume list of ints? handle encoded ints separately
            pass
    M, R, sec, iters = run(m, n, kA, args.seed, args.seconds, args.verbose, M0=M0, T0=args.T0)
    out = {"m": m, "n": n, "kA": kA, "seed": args.seed, "seconds": sec,
           "accepted_moves": iters, "best_R": R,
           "vectors": M.tolist()}
    print(json.dumps(out))


if __name__ == "__main__":
    main()
