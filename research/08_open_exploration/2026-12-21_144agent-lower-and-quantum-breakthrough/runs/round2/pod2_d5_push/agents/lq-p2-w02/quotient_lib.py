#!/usr/bin/env python3
"""Exact k=2 linear-quotient coset search in Z7^5 (F7^5).

For a 2-dim subspace H <= F7^5 (RREF basis rows r1,r2, pivot cols p<q):
  B = {-1,0,1}^5 (mod 7)  (conflict box: all-coordinate cyclic distance <= 1)
  union of cosets J+H is independent in C7^{boxtimes 5} iff
      (i)  H cap B = {0}, and
      (ii) J is independent in Cayley graph on G=F7^5/H ~= F7^3 with
           forbidden differences F = pi(B) \\ {0}, where pi is the projection
           with kernel H (coordinates at the 3 non-pivot columns after RREF reduction).
  |union| = 49 * |J|.
"""
from __future__ import annotations
import itertools
import numpy as np

# group G = F7^3, index = c0*49 + c1*7 + c2
_DIG = np.array([[i // 49, (i // 7) % 7, i % 7] for i in range(343)], dtype=np.int16)
_diff = (_DIG[:, None, :] - _DIG[None, :, :]) % 7
DIFF_TABLE = (_diff[..., 0] * 49 + _diff[..., 1] * 7 + _diff[..., 2]).astype(np.int16)
_add = (_DIG[:, None, :] + _DIG[None, :, :]) % 7
ADD_TABLE = (_add[..., 0] * 49 + _add[..., 1] * 7 + _add[..., 2]).astype(np.int16)

# conflict box B = {-1,0,1}^5 as tuples in F7 (values 0,1,6)
B_VECS = np.array(list(itertools.product((0, 1, 6), repeat=5)), dtype=np.int16)  # (243,5)
B_NONZERO = B_VECS[np.any(B_VECS != 0, axis=1)]  # (242,5)

# all nonzero (a,b) in F7^2
_NZ2 = np.array([(a, b) for a in range(7) for b in range(7) if not (a == 0 and b == 0)], dtype=np.int16)

def free_cols(p, q):
    K = [k for k in range(5) if k != p and k != q]
    f1 = [k for k in K if k > p]
    f2 = [k for k in K if k > q]
    return K, f1, f2

def all_vals(p, q):
    K, f1, f2 = free_cols(p, q)
    nfree = len(f1) + len(f2)
    total = 7 ** nfree
    for code in range(total):
        x = code
        vals = []
        for _ in range(nfree):
            vals.append(x % 7); x //= 7
        yield vals

def build_rows(p, q, vals):
    r1 = np.zeros(5, dtype=np.int16); r2 = np.zeros(5, dtype=np.int16)
    r1[p] = 1; r2[q] = 1
    K, f1, f2 = free_cols(p, q)
    idx = 0
    for k in f1:
        r1[k] = vals[idx]; idx += 1
    for k in f2:
        r2[k] = vals[idx]; idx += 1
    return r1, r2, K

def check_H(r1, r2):
    """H cap B = {0} iff every nonzero h in H has some coordinate cyclic norm >= 2."""
    Hv = (_NZ2 @ np.stack([r1, r2])) % 7
    cyc = np.minimum(Hv, 7 - Hv)
    return bool(np.all(cyc.max(axis=1) >= 2))

def compute_F(r1, r2, K):
    """F = pi(B) \\ {0} as sorted int16 array of group indices."""
    bp = B_VECS[:, None, :][:, 0, 0] if False else None
    return None

def compute_F_full(r1, r2, K, p, q):
    bp = B_VECS[:, p].astype(np.int16)
    bq = B_VECS[:, q].astype(np.int16)
    out = np.empty((243, 3), dtype=np.int16)
    for t, k in enumerate(K):
        out[:, t] = (B_VECS[:, k] - bp * r1[k] - bq * r2[k]) % 7
    idx = out[:, 0] * 49 + out[:, 1] * 7 + out[:, 2]
    pres = np.zeros(343, dtype=bool)
    pres[idx] = True
    pres[0] = False  # exclude 0_H
    return np.nonzero(pres)[0].astype(np.int16)

def greedy(order, F):
    """Random-order greedy MIS on Cayley graph; returns list of selected vertices."""
    blocked = np.zeros(343, dtype=bool)
    sel = []
    dt = DIFF_TABLE
    for v in order:
        if not blocked[v]:
            sel.append(int(v))
            blocked[v] = True
            blocked[dt[v, F]] = True
    return sel

def is_independent(sel, F):
    """Exact check that no distinct a,b in sel differ by an element of F."""
    Fset = set(int(x) for x in F)
    for i in range(len(sel)):
        for j in range(i + 1, len(sel)):
            d = int(DIFF_TABLE[sel[i], sel[j]])
            if d in Fset:
                return False
    return True

def coset_points(sel, r1, r2):
    """Return all 49*|sel| points of union_{c in sel}(c+H) in F7^5."""
    # lift a quotient index to a representative in F7^5: coordinates at the 3
    # non-pivot columns are c0,c1,c2; pivot coords 0. Addition of H then covers all.
    p = int(np.nonzero(r1 == 1)[0][0])  # careful: r1 could have other 1s; better store pivots
    raise RuntimeError("use coset_points_pq")

def coset_points_pq(sel, r1, r2, p, q, K):
    """Explicit points of union_{c in sel}(c+H) in F7^5."""
    pts = []
    Hvec = []
    for a in range(7):
        for b in range(7):
            Hvec.append((a * r1 + b * r2) % 7)
    Hvec = np.array(Hvec, dtype=np.int16)  # (49,5)
    for c in sel:
        digits = _DIG[int(c)].astype(np.int16)  # (3,)
        x = np.zeros(5, dtype=np.int16)
        for t, k in enumerate(K):
            x[k] = digits[t]
        for h in Hvec:
            pts.append(tuple(int(z) for z in ((x + h) % 7)))
    return pts
