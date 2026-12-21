#!/usr/bin/env python3
"""Common exact/vectorized helpers for subgroup-quotient codes Z_7^12 / H.

All quotient arithmetic is exact over F_7.  Only small integer arithmetic is
used; floats appear nowhere in the certificate path.
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np

D = 12
P = 7
N_CUBE = 3 ** D


def cube_vectors(d=D):
    """All vectors of {-1,0,1}^d as int8 arrays with entries in {0,...,6} (mod 7).

    Row i corresponds to base-3 digits of i: digit 0 -> -1 (=6), 1 -> 0, 2 -> 1.
    """
    N = 3 ** d
    idx = np.arange(N, dtype=np.int64)
    p3 = (3 ** np.arange(d, dtype=np.int64))
    digits = (idx[:, None] // p3[None, :]) % 3
    digits = digits.astype(np.int8) - 1
    return (digits % 7).astype(np.int8)


def rref_mod7(rows):
    """Return (RREF basis as list of int lists, pivots) over F_7."""
    A = [[int(x) % 7 for x in r] for r in rows]
    nr = len(A)
    nc = len(A[0]) if nr else 0
    pivots = []
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, nr):
            if A[i][c] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(int(A[r][c]), 5, 7)  # Fermat inverse in F_7
        A[r] = [(x * inv) % 7 for x in A[r]]
        for i in range(nr):
            if i != r and A[i][c] % 7 != 0:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % 7 for j in range(nc)]
        pivots.append(c)
        r += 1
        if r == nr:
            break
    return A, pivots


def random_subspace(k, d=D, rng=None):
    """Random k-dim subspace of F_7^d as RREF rows."""
    rng = rng or np.random.default_rng()
    while True:
        M = rng.integers(0, 7, size=(k, d), dtype=np.int64)
        A, piv = rref_mod7(M.tolist())
        if len(piv) == k:
            return A, piv


class Quotient:
    """Quotient F_7^d / H with canonical representative on the non-pivot columns.

    Attributes after construction:
      rows : RREF basis of H (k x d, int list)
      pivots, nonpivots
      m = d - k, N = 7^m
      cube_zero_hits : number of cube vectors whose class is 0 (== 1 iff H cap B = {0})
      F_idx : sorted unique int64 indices of nonzero forbidden classes
      F_bool : bool array length N, True on F_idx
      F_digits : (|F|, m) int8 base-7 digits of F
    """

    def __init__(self, rows, cube=None, compute=True, d=None):
        self.d = len(rows[0]) if d is None else int(d)
        A, piv = rref_mod7(rows)
        self.rows = A
        self.k = len(piv)
        self.pivots = piv
        self.nonpivots = [c for c in range(self.d) if c not in piv]
        self.m = self.d - self.k
        self.N = 7 ** self.m
        self.pow7 = (7 ** np.arange(self.m, dtype=np.int64))
        self.R = np.array([[A[i][c] for c in self.nonpivots] for i in range(self.k)], dtype=np.int64)  # k x m
        # k x k pivot block should be identity
        if compute:
            self.encode_cube(cube)

    def encode(self, X):
        """Map rows of X (n x d, values in 0..6) to quotient index (n,)."""
        X = np.asarray(X, dtype=np.int64)
        xp = X[:, self.pivots]  # n x k
        ynp = (X[:, self.nonpivots] - xp @ self.R) % 7  # n x m
        return (ynp @ self.pow7).astype(np.int64)

    def encode_one(self, x):
        x = np.asarray(x, dtype=np.int64)
        xp = x[self.pivots]
        ynp = (x[self.nonpivots] - xp @ self.R) % 7
        return int(ynp @ self.pow7)

    def digits_of_indices(self, idx):
        idx = np.asarray(idx, dtype=np.int64)
        digs = np.empty((len(idx), self.m), dtype=np.int8)
        t = idx.copy()
        for j in range(self.m):
            digs[:, j] = (t % 7).astype(np.int8)
            t //= 7
        return digs

    def encode_cube(self, cube=None):
        if cube is None:
            cube = cube_vectors(self.d)
        self.cube = cube
        # chunk to limit memory
        out = np.empty(len(cube), dtype=np.int64)
        step = 1 << 16
        for a in range(0, len(cube), step):
            out[a:a + step] = self.encode(cube[a:a + step])
        self.cube_classes = out
        self.cube_zero_hits = int(np.count_nonzero(out == 0))
        F = np.unique(out[out != 0])
        self.F_idx = F
        self.F_bool = np.zeros(self.N, dtype=bool)
        self.F_bool[F] = True
        self.F_digits = self.digits_of_indices(F)
        return self

    def valid(self):
        return self.cube_zero_hits == 1

    def stats(self):
        return {
            "d": self.d, "k": self.k, "m": self.m, "N": int(self.N),
            "pivots": self.pivots, "nonpivots": self.nonpivots,
            "rows": self.rows,
            "cube_zero_hits": self.cube_zero_hits,
            "valid_H_cap_B_zero": bool(self.cube_zero_hits == 1),
            "F_size": int(len(self.F_idx)),
            "F_density": float(len(self.F_idx)) / float(self.N - 1),
        }

    def is_absent_diff(self, a_digits, b_digits):
        diff = (a_digits - b_digits) % 7
        idx = diff @ self.pow7
        return not self.F_bool[idx]


def greedy_independent(q: Quotient, rng, reps=1, verbose=False):
    """Random greedy independent sets in Cayley graph on F_7^m with forbidden F."""
    m = q.m
    shape = (7,) * m
    F = q.F_bool.reshape(shape)
    best = []
    for rep in range(reps):
        free = ~q.F_bool.copy()
        free[0] = True  # 0 is always allowed as a chosen vertex; F excludes 0
        chosen = []
        # Note: choosing vertex v bans v+F; vertex 0 is never in F so allowed.
        while free.any():
            # choose uniformly among free vertices
            cand = np.flatnonzero(free)
            v = int(cand[rng.integers(len(cand))])
            chosen.append(v)
            # ban v+F (translation of F by v)
            digs = []
            t = v
            for j in range(m):
                digs.append(t % 7)
                t //= 7
            # axis a of shape (7,)*m corresponds to base-7 digit m-1-a
            shifted = F
            for j in range(m):
                if digs[j]:
                    shifted = np.roll(shifted, digs[j], axis=m - 1 - j)
            free &= ~shifted.reshape(-1)
            free[v] = False
        if len(chosen) > len(best):
            best = chosen
        if verbose:
            print(f"  greedy rep {rep}: size {len(chosen)} (best {len(best)})", flush=True)
    return best


def conflicts(q: Quotient, S):
    """Number of conflicting unordered pairs in S (list of quotient indices)."""
    S = np.asarray(S, dtype=np.int64)
    s = len(S)
    if s < 2:
        return 0
    dg = q.digits_of_indices(S)  # s x m
    bad = 0
    for i in range(s - 1):
        diff = (dg[i + 1:] - dg[i]) % 7
        idx = diff @ q.pow7
        bad += int(np.count_nonzero(q.F_bool[idx]))
    return bad


def verify_quotient_independent(q: Quotient, I):
    """Exact check that I is independent in G and return bound data."""
    I = [int(x) for x in I]
    if len(set(I)) != len(I):
        return {"ok": False, "reason": "duplicate quotient index"}
    s = len(I)
    bad = conflicts(q, I)
    ok = bad == 0
    M = s * (7 ** q.k)
    from fractions import Fraction
    base = Fraction("3.2588407547461085")
    beats = Fraction(M) > base ** q.d
    return {"ok": ok, "conflicts": bad, "I_size": s, "k": q.k,
            "M": M, "d": q.d, "beats_certified_baseline": bool(beats),
            "root_float": float(M) ** (1.0 / q.d)}


def load_json(path):
    return json.loads(Path(path).read_text())


def spectrum(q: Quotient):
    """Eigenvalues of the Cayley graph on F_7^m with connection set F via FFT.

    Returns dict with lambda0, lambda_min, lambda_max, hoffman_bound, multiplicities.
    Uses float64 FFT only for diagnostics/bounds (never for certificates).
    """
    m = q.m
    A = q.F_bool.astype(np.float64).reshape((7,) * m)
    E = np.fft.fftn(A)  # DFT with sign convention; real since F symmetric
    # np.fft uses exp(-2pi i ...); Cayley eigenvalues sum chi(f) = E[chi]
    Ereal = E.real.reshape(-1)
    Eimag = np.abs(E.imag).max()
    N = q.N
    lam0 = float(Ereal[0])
    d = float(len(q.F_idx))
    lmin = float(Ereal.min())
    lmax = float(Ereal[1:].max()) if N > 1 else 0.0
    hoff = N * (-lmin) / (d - lmin) if d > lmin else float("nan")
    # count eigenvalues by rounded value
    R = np.rint(Ereal).astype(np.int64)
    vals, cnts = np.unique(R, return_counts=True)
    top_neg = sorted([(int(v), int(c)) for v, c in zip(vals, cnts)])[:8]
    top_pos = sorted([(int(v), int(c)) for v, c in zip(vals, cnts)], reverse=True)[:8]
    return {"lambda0": lam0, "d": d, "lambda_min": lmin, "lambda_max_nonprincipal": lmax,
            "fft_imag_max": float(Eimag), "hoffman_bound": hoff,
            "N": int(N), "smallest_eigs": top_neg, "largest_eigs": top_pos,
            "distinct_eigenvalues": int(len(vals))}
