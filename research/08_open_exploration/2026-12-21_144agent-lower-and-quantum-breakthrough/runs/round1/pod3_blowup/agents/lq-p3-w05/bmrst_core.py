#!/usr/bin/env python3
r"""Core exact arithmetic for BMRST-style subgroup / linear-code / coset-union search.

All arithmetic is exact integer / Decimal arithmetic.  No floats are used for any
record comparison.  The mathematical objects:

  C7^{⊠D}: vertex set Z_7^D; x ~ y iff for every coordinate i the cyclic
  distance min((x_i-y_i) mod 7, 7 - (x_i-y_i) mod 7) <= 1.

  A set I is independent iff for all distinct x,y in I there is a coordinate
  with cyclic distance >= 2.  Equivalently x-y is NOT in {0,1,6}^D \ {0}.

  A subgroup H <= Z_7^D (F_7-linear) is independent iff every nonzero codeword
  has at least one coordinate in {2,3,4,5} = "wide" coordinates.

Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""
from __future__ import annotations

import itertools
from decimal import Decimal, getcontext

getcontext().prec = 80

# Exact certified baseline: B = 32588407547461085 / 10^16 = 3.2588407547461085
BASE_NUM = 32588407547461085
BASE_DEN = 10 ** 16
BASE_DEC = Decimal(BASE_NUM) / Decimal(BASE_DEN)
# Lovasz theta(C7) = 7 cos(pi/7)/(1+cos(pi/7)) (published 16-digit value)
VARTHEX_DEC = Decimal("3.3176672073940954")

BAD = frozenset({0, 1, 6})
WIDE = frozenset({2, 3, 4, 5})

# ---------------------------------------------------------------------------
# Exact baseline comparisons (integers only; no floats)
# ---------------------------------------------------------------------------

def beats_baseline(M: int, d: int) -> bool:
    """Exact integer test  M^{1/d} > B  <=>  M * 10^{16 d} > BASE_NUM^d."""
    return M * (BASE_DEN ** d) > (BASE_NUM ** d)


def baseline_cmp(M: int, d: int) -> int:
    lhs = M * (BASE_DEN ** d)
    rhs = BASE_NUM ** d
    return (lhs > rhs) - (lhs < rhs)


def root_decimal(M: int, d: int) -> Decimal:
    """60-digit Decimal M^{1/d}."""
    return (Decimal(M).ln() / Decimal(d)).exp()


def vs_vartheta(M: int, d: int) -> str:
    r = root_decimal(M, d)
    return "below_vartheta" if r < VARTHEX_DEC else "at_or_above_vartheta"


# ---------------------------------------------------------------------------
# F_7 linear algebra
# ---------------------------------------------------------------------------

def rref(basis):
    """Return (R, pivot_columns) for a row basis over F_7 (rows reduced)."""
    M = [[int(x) % 7 for x in row] for row in basis]
    if not M:
        return [], []
    rows, cols = len(M), len(M[0])
    piv = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        p = None
        for i in range(r, rows):
            if M[i][c] % 7:
                p = i
                break
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = pow(M[r][c], -1, 7)
        M[r] = [(x * inv) % 7 for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(a - f * b) % 7 for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    # drop any zero rows (should not occur for an independent basis)
    R = [row for row in M if any(row)]
    return R, piv


def rank_over_f7(rows):
    return len(rref(rows)[0])


def all_codewords(G):
    """Yield every codeword of the row space of G over F_7 (each exactly once)."""
    k = len(G)
    D = len(G[0]) if k else 0
    rows = [[x % 7 for x in row] for row in G]

    def rec(i, v):
        if i == k:
            yield tuple(v)
            return
        w = v[:]
        row = rows[i]
        for _ in range(7):
            yield from rec(i + 1, w)
            w = [(w[j] + row[j]) % 7 for j in range(D)]

    if k == 0:
        yield tuple([0] * D)
        return
    yield from rec(0, [0] * D)


def codeword_stats(G, D=None):
    """Exact enumeration of all 7^k codewords of the row space of G.

    Returns exact statistics and the first box-intersecting nonzero codeword
    (witness of non-independence) if one exists.
    """
    if D is None:
        D = len(G[0]) if G else 0
    n = 0
    box_bad = []
    min_linf = 99
    min_linf_word = None
    distinct = set()
    for w in all_codewords(G):
        n += 1
        distinct.add(w)
        if all(x == 0 for x in w):
            continue
        linf = max(min(x, 7 - x) for x in w)
        if linf < min_linf:
            min_linf = linf
            min_linf_word = w
        if all(x in BAD for x in w):
            if len(box_bad) < 3:
                box_bad.append(w)
    return {
        "n_words": n,
        "distinct_words": len(distinct),
        "min_linf_nonzero": None if min_linf == 99 else min_linf,
        "min_linf_word": None if min_linf_word is None else list(min_linf_word),
        "nonzero_words_in_box": len(box_bad),
        "first_box_words": [list(w) for w in box_bad],
        "independent": len(box_bad) == 0 and n == 7 ** len(G) and len(distinct) == n,
    }


def cyclic_dist(a, b):
    d = (a - b) % 7
    return min(d, 7 - d)


def check_points_direct(points, d):
    """Direct exact pairwise cyclic Chebyshev check. Returns (ok, first_conflict).

    Complexity O(M^2 d) pure Python; only used for small M (<= ~4000).
    """
    M = len(points)
    for i in range(M):
        a = points[i]
        for j in range(i + 1, M):
            b = points[j]
            near = True
            for c in range(d):
                if cyclic_dist(a[c], b[c]) >= 2:
                    near = False
                    break
            if near:
                return False, (i, j)
    return True, None


def check_points_bitmask(points, d):
    """Exact big-int coordinate-value bitset method (method A of the campaign verifier)."""
    M = len(points)
    if M <= 1:
        return True, None
    nbytes = (M + 7) // 8
    bufs = [[bytearray(nbytes) for _ in range(7)] for _ in range(d)]
    for j, p in enumerate(points):
        bi = j >> 3
        bit = 1 << (j & 7)
        for i in range(d):
            bufs[i][p[i]][bi] |= bit
    masks = [[int.from_bytes(row[v], "little") for v in range(7)] for row in bufs]
    for j, p in enumerate(points):
        cand = None
        for i in range(d):
            v = p[i]
            near = masks[i][(v - 1) % 7] | masks[i][v] | masks[i][(v + 1) % 7]
            cand = near if cand is None else (cand & near)
            if (cand & (cand - 1)) == 0:
                break
        if cand & (cand - 1):
            others = cand ^ (1 << j)
            low = others & -others
            k = low.bit_length() - 1
            return False, (j, k)
    return True, None


# ---------------------------------------------------------------------------
# Explicit BMRST blocks and direct-sum constructions
# ---------------------------------------------------------------------------

# K2: 1-dimensional independent subgroup of Z_7^2, size 7
K2 = [[1, 5]]
# K5: BMRST 3-dimensional independent subgroup of Z_7^5, size 343
# (RREF form found by exact search; rows are the generator matrix)
K5 = [[1, 0, 0, 4, 3],
      [0, 1, 0, 2, 6],
      [0, 0, 1, 2, 1]]

BLOCKS = {2: (K2, 1), 5: (K5, 3)}

# Maximising decompositions for D=4..12 using blocks K5, K2 and an optional
# trailing zero coordinate (embedding preserves independence).
DECOMP = {
    4: [(2, 1), (2, 1)],
    5: [(5, 3)],
    6: [(5, 3), (1, 0)],
    7: [(5, 3), (2, 1)],
    8: [(5, 3), (2, 1), (1, 0)],
    9: [(5, 3), (2, 1), (2, 1)],
    10: [(5, 3), (5, 3)],
    11: [(5, 3), (5, 3), (1, 0)],
    12: [(5, 3), (5, 3), (2, 1)],
}


def direct_sum_matrix(decomp):
    """Block-diagonal generator matrix for a decomposition list of (dim, k)."""
    D = sum(dim for dim, _ in decomp)
    G = []
    col = 0
    for dim, k in decomp:
        if k == 0:
            col += dim
            continue
        block, bk = BLOCKS[dim]
        assert bk == k
        for row in block:
            G.append([0] * col + [x % 7 for x in row] + [0] * (D - col - dim))
        col += dim
    return G, D


def code_for_D(D):
    G, D2 = direct_sum_matrix(DECOMP[D])
    assert D2 == D
    return G


# ---------------------------------------------------------------------------
# Coset-union / quotient machinery
# ---------------------------------------------------------------------------

def quotient_data(G, D):
    """For independent H = rowspace(G) return (R, pivots, free, S).

    The canonical quotient map pi: F_7^D -> F_7^{D-k} is
         pi(x)_f = x_f - sum_i x_{p_i} R[i][f]   for free columns f.
    Its kernel is exactly H.  The quotient Cayley graph has vertex set
    F_7^{D-k} and connection set S = pi(B_D) \\ {0}, where B_D = {0,1,6}^D.
    A set C of cosets is independent in this quotient graph iff the union of
    cosets of H indexed by C is an independent set of Z_7^D (given H itself
    independent).
    """
    R, piv = rref(G)
    k = len(R)
    free = [c for c in range(D) if c not in piv]
    S = set()
    for b in itertools.product((0, 1, 6), repeat=D):
        t = []
        for f in free:
            v = b[f]
            for i, p in enumerate(piv):
                v -= b[p] * R[i][f]
            t.append(v % 7)
        t = tuple(t)
        if any(t):
            S.add(t)
    return R, piv, free, S


def rep_from_quotient(q, R, piv, D):
    """Representative x with pivots 0 and pi(x) = q."""
    x = [0] * D
    free = [c for c in range(D) if c not in piv]
    for f, val in zip(free, q):
        x[f] = val % 7
    return x


def coset_union_points(C, G, D):
    """Materialise the union of cosets rep(q) + H for q in C."""
    R, piv, free, S = quotient_data(G, D)
    Hs = [list(w) for w in all_codewords(G)]
    pts = set()
    for q in C:
        x = rep_from_quotient(q, R, piv, D)
        for h in Hs:
            pts.add(tuple((x[j] + h[j]) % 7 for j in range(D)))
    return sorted(pts)


def mis_heuristic(n, m, S, restarts=60, seed=1, time_budget=None):
    """Randomised greedy + (1,2)-swap local search for independent sets in a
    Cayley graph on F_7^m with connection set S.

    Returns (best_size, best_set_indices).  Heuristic only; any set produced is
    subsequently checked exactly.
    """
    import random
    import time

    t0 = time.time()
    pow7 = [7 ** j for j in range(m)]

    def idx_of(t):
        return sum(t[j] * pow7[j] for j in range(m))

    Senc = [idx_of(s) for s in S]
    # translation table per coordinate for fast add mod 7 is avoided; naive add.
    def translate(i, s):
        t = [(i // pow7[j]) % 7 for j in range(m)]
        for j in range(m):
            t[j] = (t[j] + s[j]) % 7
        return sum(t[j] * pow7[j] for j in range(m))

    # Precompute adjacency lists (only for n <= 5000; for larger use sparse)
    adj = None
    if n <= 5000:
        adj = [[] for _ in range(n)]
        for i in range(n):
            ti = tuple((i // pow7[j]) % 7 for j in range(m))
            for s in S:
                u = idx_of(tuple((ti[j] + s[j]) % 7 for j in range(m)))
                adj[i].append(u)

    rng = random.Random(seed)
    best = 0
    best_set = []

    for _ in range(restarts):
        if time_budget is not None and time.time() - t0 > time_budget:
            break
        order = list(range(n))
        rng.shuffle(order)
        # greedy: maintain forbidden boolean set
        forbidden = set()
        chosen = []
        for v in order:
            if v in forbidden:
                continue
            chosen.append(v)
            if adj is not None:
                for u in adj[v]:
                    forbidden.add(u)
            else:
                t = [(v // pow7[j]) % 7 for j in range(m)]
                for s in S:
                    forbidden.add(idx_of(tuple((t[j] + s[j]) % 7 for j in range(m))))
        # local 1-add improvement over all vertices
        improved = True
        while improved and (time_budget is None or time.time() - t0 <= time_budget):
            improved = False
            for v in range(n):
                if v in chosen:
                    continue
                ok = True
                if adj is not None:
                    for u in adj[v]:
                        if u in chosen:
                            ok = False
                            break
                else:
                    t = [(v // pow7[j]) % 7 for j in range(m)]
                    for s in S:
                        if idx_of(tuple((t[j] + s[j]) % 7 for j in range(m))) in chosen:
                            ok = False
                            break
                if ok:
                    chosen.append(v)
                    improved = True
        if len(chosen) > best:
            best = len(chosen)
            best_set = chosen[:]
    return best, best_set


def decode_indices(C, m):
    pow7 = [7 ** j for j in range(m)]
    return [tuple((i // pow7[j]) % 7 for j in range(m)) for i in C]


def hoffman_bound(n, S, m):
    """Eigenvalue/Hoffman upper bound alpha <= n*(-lmin)/(d-lmin).  Uses numpy FFT."""
    import numpy as np
    arr = np.zeros((7,) * m, dtype=np.float64)
    for s in S:
        arr[s] = 1.0
    lam = np.real(np.fft.fftn(arr))
    deg = len(S)
    lmin = float(lam.min())
    if deg <= 0:
        return n, float(deg), 0.0
    if lmin >= 0:
        return float(n), float(deg), lmin
    return float(n * (-lmin) / (deg - lmin)), float(deg), lmin
