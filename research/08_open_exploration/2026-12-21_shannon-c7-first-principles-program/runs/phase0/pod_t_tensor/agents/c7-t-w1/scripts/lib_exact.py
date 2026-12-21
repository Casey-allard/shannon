#!/usr/bin/env python3
"""Exact/rigorous small tensor utilities for c7-t-w1 (arithmetic-tensor-geometry transfer).

No installs, no pycache.  A tensor is a dict mapping a tuple of indices (one per
leg) to a Fraction (or int).  Indices are 0..n-1.
"""
import sys
sys.dont_write_bytecode = True
from fractions import Fraction
from itertools import product
import math


# ------------------------------------------------------------------ tensors
def dict_to_dense(T, n, d):
    out = {}
    for idx, v in T.items():
        v = Fraction(v)
        if v != 0:
            out[tuple(idx)] = v
    return out


def scale_tensor(T, c):
    c = Fraction(c)
    return {k: v * c for k, v in T.items() if v * c != 0}


def add_tensors(A, B, sign=1):
    out = dict(A)
    for k, v in B.items():
        w = out.get(k, Fraction(0)) + sign * Fraction(v)
        if w == 0:
            out.pop(k, None)
        else:
            out[k] = w
    return out


def mul_tensors(A, B):
    out = {}
    for ka, va in A.items():
        for kb, vb in B.items():
            k = ka + kb
            out[k] = out.get(k, Fraction(0)) + va * vb
    return {k: v for k, v in out.items() if v != 0}


def tensor_power(T, m):
    out = {(): Fraction(1)}
    base = T
    for _ in range(m):
        # tensor product with concatenated indices
        nxt = {}
        for ka, va in out.items():
            for kb, vb in base.items():
                k = ka + kb
                nxt[k] = nxt.get(k, Fraction(0)) + va * vb
        out = {k: v for k, v in nxt.items() if v != 0}
    return out


# ------------------------------------------------------------------ ranks
def rank_mod_p(rows, p):
    """Exact rank over F_p of a list of rows (lists of ints/Fractions)."""
    a = [[(int(x) if isinstance(x, (int,)) else int(Fraction(x))) % p for x in r] for r in rows]
    if not a:
        return 0
    m = len(a)
    n = len(a[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if a[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][c], p - 2, p)
        ar = a[r]
        for i in range(r + 1, m):
            if a[i][c]:
                f = (a[i][c] * inv) % p
                ai = a[i]
                for j in range(c, n):
                    ai[j] = (ai[j] - f * ar[j]) % p
        r += 1
        if r == m:
            break
    return r


PRIMES = [1000003, 1000033, 1000037, 1000039, 1000081]


def rank_Q(rows):
    """Exact rank over Q via Fraction Gaussian elimination (small matrices)."""
    a = [[Fraction(x) for x in r] for r in rows]
    if not a:
        return 0
    m = len(a)
    n = len(a[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if a[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        pv = a[r][c]
        for i in range(r + 1, m):
            if a[i][c] != 0:
                f = a[i][c] / pv
                ai = a[i]
                ar = a[r]
                for j in range(c, n):
                    ai[j] -= f * ar[j]
        r += 1
        if r == m:
            break
    return r


def rank_any(rows):
    """Rank over Q; for speed first reduce mod a prime and only use Fraction
    elimination when the modular ranks across two primes disagree."""
    a = [[Fraction(x) for x in r] for r in rows]
    if not a:
        return 0
    mods = []
    for p in PRIMES[:2]:
        rr = []
        for r in a:
            rr.append([int(x.numerator) * pow(int(x.denominator), p - 2, p) % p for x in r])
        mods.append(rank_mod_p(rr, p))
    if mods[0] == mods[1]:
        # A common modular rank is a lower bound; verify by a Fraction rank when
        # the all-entries integer version has a known rank upper bound?  For our
        # small exact checks we always confirm with Fraction elimination.
        return rank_Q(rows)
    return rank_Q(rows)


def flatten(T, legs, d, n):
    """Flatten T across the cut `legs` (tuple of leg indices) | complement.
    Returns list of rows (matrix entries as Fractions)."""
    legs = tuple(legs)
    rest = tuple(i for i in range(d) if i not in legs)
    rows_idx = list(product(range(n), repeat=len(legs)))
    cols_idx = list(product(range(n), repeat=len(rest)))
    ridx = {r: i for i, r in enumerate(rows_idx)}
    cidx = {c: j for j, c in enumerate(cols_idx)}
    M = [[Fraction(0)] * len(cols_idx) for _ in range(len(rows_idx))]
    for idx, v in T.items():
        r = tuple(idx[i] for i in legs)
        c = tuple(idx[i] for i in rest)
        M[ridx[r]][cidx[c]] += v
    return M


def cut_list(d):
    """One representative per nontrivial unordered bipartition of [d]."""
    out = []
    for mask in range(1, (1 << d) - 1):
        S = tuple(i for i in range(d) if (mask >> i) & 1)
        C = tuple(i for i in range(d) if not ((mask >> i) & 1))
        if len(S) < len(C) or (len(S) == len(C) and S < C):
            out.append(S)
    return out


def flattening_ranks(T, d, n):
    res = {}
    for S in cut_list(d):
        M = flatten(T, S, d, n)
        res[S] = rank_Q(M)
    return res


# ------------------------------------------------------------------ C7 fitting tensors
N = 7


def cycle_adjacent(a, b):
    return a == b or (a - b) % N in (1, N - 1)


def allowed_tuple(t):
    for i in range(len(t)):
        for j in range(i + 1, len(t)):
            if not cycle_adjacent(t[i], t[j]):
                return False
    return True


def allowed_tuples(d):
    return [t for t in product(range(N), repeat=d) if allowed_tuple(t)]


def tensor_diag(d):
    return {tuple([v] * d): Fraction(1) for v in range(N)}


def tensor_clique(d):
    return {t: Fraction(1) for t in allowed_tuples(d)}


def tensor_clique_cover(d, cover=None):
    """sum over a clique-cover of (sum_{v in C} e_v)^{otimes d}."""
    if cover is None:
        cover = [{0, 1}, {2, 3}, {4, 5}, {6}]
    T = {}
    for C in cover:
        u = {v: Fraction(1) for v in C}
        # tensor power of a vector
        def pow_vec(dd):
            if dd == 0:
                return {(): Fraction(1)}
            prev = pow_vec(dd - 1)
            out = {}
            for k, val in prev.items():
                for v in C:
                    kk = k + (v,)
                    out[kk] = out.get(kk, Fraction(0)) + val
            return out
        for k, val in pow_vec(d).items():
            T[k] = T.get(k, Fraction(0)) + val
    return T


def tensor_edge_sum(d):
    """sum over the 7 edges (e_v + e_{v+1})^{otimes d}."""
    T = {}
    for v in range(N):
        C = [v, (v + 1) % N]
        # vector (e_v+e_{v+1}) tensor power
        cur = {(): Fraction(1)}
        for _ in range(d):
            nxt = {}
            for k, val in cur.items():
                for w in C:
                    kk = k + (w,)
                    nxt[kk] = nxt.get(kk, Fraction(0)) + val
            cur = nxt
        for k, val in cur.items():
            T[k] = T.get(k, Fraction(0)) + val
    return T


def tensor_from_coeffs(d, diag, edge):
    """diag: list of 7 values d_v;  edge: dict (edge_index v, pattern) -> value.

    pattern: tuple of 0/1 of length d with both symbols present, symbol 1
    means vertex v+1, symbol 0 means vertex v.  edge_index v in 0..6."""
    T = {}
    for v in range(N):
        T[tuple([v] * d)] = Fraction(diag[v])
    for v in range(N):
        for pat in edge:
            if 0 in pat and 1 in pat:
                t = tuple((v + p) % N for p in pat)
                T[t] = Fraction(edge[(v, pat)])
    return {k: v for k, v in T.items() if v != 0}


def validate_fitting(T, d):
    bad_diag = 0
    bad_zero = 0
    for v in range(N):
        if T.get(tuple([v] * d), 0) == 0:
            bad_diag += 1
    for idx, val in T.items():
        if val != 0 and not allowed_tuple(idx):
            bad_zero += 1
    return bad_diag == 0 and bad_zero == 0, bad_diag, bad_zero


# ------------------------------------------------------------------ misc
def frac(x):
    return Fraction(x)


def rational_str(x):
    x = Fraction(x)
    if x.denominator == 1:
        return str(x.numerator)
    return "%d/%d" % (x.numerator, x.denominator)
