"""Coset-union constructions in C7^d.

For a full-rank linear map M : F7^d -> F7^r (r = codimension, H = ker M has
dimension d-r), let D = { M b : b in {-1,0,1}^d } (mod 7).  A union of cosets
pi^{-1}(S) (S subset F7^r) is independent in C7^d iff
  (i)  the only b in {-1,0,1}^d with M b = 0 is b = 0   (H itself is valid), and
  (ii) for all distinct u,v in S,  u - v not in D \\ {0}.
Then |union| = |S| * 7^{d-r}.
"""
from __future__ import annotations

import itertools
import random

import numpy as np

import w21_common as C


def all_B(d: int):
    return np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int16)


_B_CACHE = {}


def get_B(d: int):
    if d not in _B_CACHE:
        _B_CACHE[d] = all_B(d)
    return _B_CACHE[d]


def rand_matrix(d: int, r: int, rng: np.random.Generator):
    while True:
        M = rng.integers(0, 7, size=(r, d), dtype=np.int16)
        if matrix_rank_mod7(M) == r:
            return M


def matrix_rank_mod7(M):
    A = np.array(M, dtype=np.int64) % 7
    rows, cols = A.shape
    rank = 0
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        rank += 1
        r += 1
        if r == rows:
            break
    return rank


_POW = [7 ** i for i in range(12)]


def encode_vec(vec):
    v = 0
    for x in vec:
        v = v * 7 + int(x)
    return v


def decode_vec(v, r):
    out = [0] * r
    for i in range(r - 1, -1, -1):
        out[i] = v % 7
        v //= 7
    return tuple(out)


def D_of_matrix(M, d):
    """Return (D_nonzero_tuples set, trivial_zero_rep bool, zero_rep_count)."""
    B = get_B(d)  # (3^d, d) with entries -1,0,1
    # M b mod 7
    Db = (B.astype(np.int64) @ M.T.astype(np.int64)) % 7
    # encode rows
    codes = np.zeros(len(B), dtype=np.int64)
    for j in range(Db.shape[1]):
        codes = codes * 7 + Db[:, j]
    uniq, counts = np.unique(codes, return_counts=True)
    zero_code = 0
    zc = int(counts[uniq == zero_code][0]) if np.any(uniq == zero_code) else 0
    D = set()
    for c in uniq:
        if c == 0:
            continue
        D.add(decode_vec(int(c), M.shape[0]))
    return D, (zc == 1), zc


def random_greedy_tuple(D, r, rng, restarts=1, order_hint=None):
    """Randomized greedy independent set in Cayley graph on F7^r with conn D."""
    n = 7 ** r
    vertices = [decode_vec(v, r) for v in range(n)]
    best = []
    for _ in range(restarts):
        order = list(range(n))
        rng.shuffle(order)
        S = []
        for idx in order:
            v = vertices[idx]
            ok = True
            for s in S:
                diff = tuple((v[i] - s[i]) % 7 for i in range(r))
                if diff in D:
                    ok = False
                    break
            if ok:
                S.append(v)
        if len(S) > len(best):
            best = S
    return best


def local_search(D, r, rng, iters=20000, S=None):
    """Tabu-ish add-and-repair independent set local search."""
    n = 7 ** r
    vertices = [decode_vec(v, r) for v in range(n)]
    if S is None:
        S = random_greedy_tuple(D, r, rng, restarts=1)
    Sset = set(S)

    def conflicts_with(v, sset):
        # returns list of s in sset that conflict with v
        out = []
        for s in sset:
            diff = tuple((v[i] - s[i]) % 7 for i in range(r))
            if diff in D:
                out.append(s)
        return out

    best = list(S)
    for it in range(iters):
        v = vertices[rng.integers(0, n)]
        if v in Sset:
            continue
        conf = conflicts_with(v, Sset)
        if len(conf) == 0:
            Sset.add(v)
            if len(Sset) > len(best):
                best = list(Sset)
        elif len(conf) <= 1 or rng.random() < 0.05:
            for c in conf:
                Sset.discard(c)
            Sset.add(v)
            if len(Sset) > len(best):
                best = list(Sset)
        # occasional random restart from best
        if it % 5000 == 4999 and len(Sset) < len(best):
            Sset = set(best)
    return best


def build_adj_bits(D, r):
    """bitset adjacency (including self? no, excludes self) for Cayley graph."""
    n = 7 ** r
    verts = np.array([decode_vec(v, r) for v in range(n)], dtype=np.int16)  # n x r
    adj = [0] * n
    for dvec in D:
        dv = np.array(dvec, dtype=np.int16)
        shifted = (verts + dv) % 7
        codes = np.zeros(n, dtype=np.int64)
        for j in range(r):
            codes = codes * 7 + shifted[:, j]
        for v in range(n):
            adj[v] |= 1 << int(codes[v])
    return adj


def greedy_bits(adj, rng, restarts=20):
    n = len(adj)
    best_mask = 0
    best_cnt = 0
    for _ in range(restarts):
        order = list(range(n))
        rng.shuffle(order)
        sel = 0
        cnt = 0
        for v in order:
            if adj[v] & sel == 0:
                sel |= 1 << v
                cnt += 1
        if cnt > best_cnt:
            best_cnt = cnt
            best_mask = sel
    return best_cnt, best_mask
