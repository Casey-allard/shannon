"""F7 quotient / coset-union utilities for Z7^d packing experiments.

All arithmetic over F7 (digits 0..6, where 6 == -1).  No floating point is
used in any validity decision.  Fixed write root: this agent directory only.
"""
import numpy as np
import itertools, json, os, hashlib

P = 7

def vec_encode(digits, m):
    """digits: (..., m) int array -> int index base 7 (little endian)."""
    powers = (P ** np.arange(m, dtype=np.int64))
    return (digits.astype(np.int64) @ powers)

def all_digits(m):
    """(7^m, m) uint8 digit table, row index == base-7 encoding."""
    n = P ** m
    x = np.arange(n, dtype=np.int64)
    out = np.empty((n, m), dtype=np.uint8)
    for i in range(m - 1, -1, -1):
        out[:, i] = x % P
        x //= P
    return out

def cube_digits(m):
    """All 3^m vectors in {0,1,6}^m (digits 6 == -1), as uint8 array."""
    return np.array(list(itertools.product((0, 1, 6), repeat=m)), dtype=np.uint8)

def A_to_H(A):
    """Systematic generator matrix [I_k | A] for subspace H <= F7^{k+m}."""
    A = np.asarray(A, dtype=np.int64) % P
    k, m = A.shape
    G = np.zeros((k, k + m), dtype=np.int64)
    G[:, :k] = np.eye(k, dtype=np.int64)
    G[:, k:] = A
    return G

def is_cube_free_systematic(A):
    """H = rowspace [I_k|A] avoids B={0,1,6}^{k+m}\\{0}."""
    A = np.asarray(A, dtype=np.int64) % P
    k, m = A.shape
    U = cube_digits(k).astype(np.int64)
    V = (U @ A) % P
    in_cube = np.all((V == 0) | (V == 1) | (V == 6), axis=1)
    # exclude u = 0 row (all digits zero)
    nonzero = np.any(U != 0, axis=1)
    return not bool(np.any(in_cube & nonzero))

def quotient_S(A):
    """S = pi(B) \\ {0} for H=rowspace[I_k|A], pi(x1,x2)=x2-x1 A mod 7.

    Returns sorted np.int64 array of quotient indices in base-7 encoding.
    """
    A = np.asarray(A, dtype=np.int64) % P
    k, m = A.shape
    U = cube_digits(k).astype(np.int64)      # (3^k, k)
    W = cube_digits(m).astype(np.int64)      # (3^m, m)
    shift = (U @ A) % P                      # (3^k, m)  (b1 A)
    # values = W - shift, all combos
    vals = (W[None, :, :] - shift[:, None, :]) % P   # (3^k, 3^m, m)
    idx = (vals.reshape(-1, m).astype(np.int64) @ (P ** np.arange(m, dtype=np.int64)))
    idx = np.unique(idx)
    idx = idx[idx != 0]
    return idx

def h_intersections(A):
    """Number of nonzero h in H with |B cap (B+h)|>0 (diagnostic)."""
    A = np.asarray(A, dtype=np.int64) % P
    k, m = A.shape
    G = A_to_H(A)
    # enumerate all h in H (7^k rows), H size 7^k (k<=4)
    U = all_digits(k).astype(np.int64)
    H = (U @ G) % P
    # intersection |B cap (B+h)| = prod_i max(0, 3-|h_i in cyclic|-)
    d = np.minimum(H, P - H)  # cyclic abs 0..3
    ok = d <= 2
    cnt = np.prod(np.where(ok, 3 - d, 0), axis=1)
    cnt[0] = 0
    return int(cnt.sum()), int(np.count_nonzero(cnt))

def quotient_stats(A):
    A = np.asarray(A, dtype=np.int64) % P
    k, m = A.shape
    cf = is_cube_free_systematic(A)
    S = quotient_S(A) if cf else np.array([], dtype=np.int64)
    return {"k": k, "m": m, "cube_free": cf, "S_size": int(len(S)),
            "n_quotient": int(P ** m), "degree": int(len(S)),
            "intersections": h_intersections(A)[0] if cf else None}

# ---------------- MIS heuristics on quotient Cayley graph ----------------

class QuotientGraph:
    def __init__(self, A):
        A = np.asarray(A, dtype=np.int64) % P
        self.A = A
        self.k, self.m = A.shape
        self.n = P ** self.m
        self.cube_free = is_cube_free_systematic(A)
        if not self.cube_free:
            raise ValueError("H not cube-free")
        S = quotient_S(A)
        self.S = S
        self.S_bool = np.zeros(self.n, dtype=bool)
        self.S_bool[S] = True
        self.digits = all_digits(self.m).astype(np.int64)
        self.powers = P ** np.arange(self.m, dtype=np.int64)
        self.S_digits = self.digits[S]          # (|S|, m)
        self.S_neg_digits = (P - self.S_digits) % P

    def encode(self, digits):
        return (digits.astype(np.int64) @ self.powers)

    def compatible_mask(self, t, excluded=None):
        """bool array over all vertices: (v - t) mod 7 not in S."""
        td = self.digits[t]
        # diff = v - t
        diff = (self.digits - td) % P
        idx = diff @ self.powers
        bad = self.S_bool[idx]
        bad[t] = True
        if excluded is not None:
            bad[excluded] = True
        return ~bad

    def neighbors_of_set(self, T):
        """Indices of vertices incompatible with at least one t in T (incl. T)."""
        bad = np.zeros(self.n, dtype=bool)
        for t in T:
            td = self.digits[t]
            idx = ((self.digits - td) % P) @ self.powers
            bad[self.S[idx]] = True
            bad[idx] = True   # actually rows where diff==s: index set of vertices
            bad[t] = True
        return bad

    def diff_in_S(self, v, t):
        d = (self.digits[v] - self.digits[t]) % P
        return bool(self.S_bool[int(d @ self.powers)])

    def greedy_from(self, start, rng, mode="random", T0=None):
        """Grow an independent set from `start` (or T0) using compatibility masks."""
        n = self.n
        allowed = np.ones(n, dtype=bool)
        T = list(T0) if T0 is not None else []
        for t in T:
            allowed &= self.compatible_mask(t)
        if T0 is None:
            T.append(int(start)); allowed &= self.compatible_mask(int(start))
        while True:
            cand = np.flatnonzero(allowed)
            if len(cand) == 0:
                break
            if mode == "random":
                v = int(cand[rng.integers(len(cand))])
            elif mode == "first":
                v = int(cand[0])
            else:
                v = int(cand[rng.integers(min(len(cand), 20))])
            T.append(v)
            allowed &= self.compatible_mask(v)
        return T

    def local_improve(self, T, rng, rounds=200):
        """Randomised 1-drop + greedy-repair / 2-exchange improvement."""
        T = list(T)
        sz = len(T)
        best = list(T); best_sz = sz
        for _ in range(rounds):
            if len(T) == 0:
                break
            drop = int(rng.integers(len(T)))
            T2 = T[:drop] + T[drop+1:]
            allowed = np.ones(self.n, dtype=bool)
            for t in T2:
                allowed &= self.compatible_mask(t)
            # forbidden for T2 are already False; try to add up to 3 vertices greedily
            added = []
            for _j in range(3):
                cand = np.flatnonzero(allowed)
                if len(cand) == 0:
                    break
                v = int(cand[rng.integers(len(cand))])
                added.append(v)
                allowed &= self.compatible_mask(v)
            Tnew = T2 + added
            if len(Tnew) >= len(T):
                T = Tnew
                if len(T) > best_sz:
                    best_sz = len(T); best = list(T)
            else:
                # sometimes accept sideways/decline to diversify
                if rng.random() < 0.1:
                    T = Tnew
        return best

# ---------------- exact verification of a Z7^d point set ----------------
def check_independent(points, d):
    """Exact pairwise cyclic Chebyshev check. Returns (ok, witness_pair)."""
    M = len(points)
    if M <= 1:
        return True, None
    arr = np.asarray(points, dtype=np.int64)
    if arr.shape != (M, d):
        raise ValueError("shape")
    if np.any(arr < 0) or np.any(arr > 6):
        raise ValueError("range")
    if len(np.unique(arr, axis=0)) != M:
        return False, "duplicate"
    # chunked pairwise over i
    for i in range(M - 1):
        diff = np.abs(arr[i+1:] - arr[i])
        cyc = np.minimum(diff, 7 - diff)
        bad = np.all(cyc <= 1, axis=1)
        if bool(bad.any()):
            j = i + 1 + int(np.argmax(bad))
            return False, (i, j)
    return True, None

def materialize_cosets(G, T):
    """|T| * 7^k points in Z7^9 from generator G (k x 9) and quotient T (indices
    in F7^{9-k}); returns list of lists of ints."""
    G = np.asarray(G, dtype=np.int64) % P
    k = G.shape[0]; d = G.shape[1]; m = d - k
    Ud = all_digits(k).astype(np.int64)         # (7^k, k)
    H = (Ud @ G) % P                            # (7^k, d)
    Td = all_digits(m).astype(np.int64)         # reuse: need only rows for T
    Tm = Td[np.asarray(T, dtype=np.int64)]      # (|T|, m)
    pts = []
    # representative r(t) = (0,...,0, t) in Z7^d
    for t in Tm:
        block = H.copy()
        block[:, k:] = (block[:, k:] + t[None, :]) % P
        pts.append(block)
    Pmat = np.concatenate(pts, axis=0)
    return Pmat
