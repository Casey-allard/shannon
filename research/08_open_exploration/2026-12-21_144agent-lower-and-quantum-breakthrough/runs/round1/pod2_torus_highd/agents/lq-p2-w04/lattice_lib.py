#!/usr/bin/env python3
"""Exact integer lattice-packing utilities for continuous-torus (R/(7/2)Z)^d packings.

Formulation (from the assignment):
  B integer d x d, M = |det B|, C = adj(B), so B C = M I.
  R = C Z^d mod M = { r in (Z/MZ)^d : B r = 0 mod M }, |R| = M.
  Zero-conflict  <=>  for every nonzero r in R:
        7 * max_i min(r_i, M - r_i) >= 2 M.
  The torus point of r is x = (7/2) * r / M  whose coordinates lie in [0, 7/2).

Only exact integer arithmetic is used for scoring/certification.  Float numpy is used
for discovery only (never for a claimed record).
"""
from __future__ import annotations

import math
from fractions import Fraction

import numpy as np


# ---------------------------------------------------------------- exact integer det
def det_bareiss(A):
    """Exact determinant over Z by fraction-free Bareiss elimination."""
    n = len(A)
    M = [[int(x) for x in row] for row in A]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            sw = -1
            for i in range(k + 1, n):
                if M[i][k] != 0:
                    sw = i
                    break
            if sw < 0:
                return 0
            M[k], M[sw] = M[sw], M[k]
            sign = -sign
        p = M[k][k]
        for i in range(k + 1, n):
            Mik = M[i][k]
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * p - Mik * M[k][j]) // prev
        prev = p
    return sign * M[n - 1][n - 1]


def adjugate_exact(B):
    """Exact adjugate of integer matrix B (list of lists)."""
    n = len(B)
    C = [[0] * n for _ in range(n)]
    for j in range(n):
        for i in range(n):
            minor = [[B[r][c] for c in range(n) if c != j] for r in range(n) if r != i]
            cof = det_bareiss(minor) if n > 1 else 1
            C[i][j] = cof if ((i + j) % 2 == 0) else -cof
    return C


def adjugate_fast(B):
    """Adjugate via float inverse + exact integer check.

    Returns (M, C) with M>0, C integer, B C = M I verified exactly, or None.
    """
    n = len(B)
    Bf = np.array(B, dtype=float)
    try:
        detf = float(np.linalg.det(Bf))
    except Exception:
        return None
    if not np.isfinite(detf) or abs(detf) < 0.5:
        return None
    M = int(round(abs(detf)))
    if M == 0 or abs(abs(detf) - M) > 1e-3:
        # retry with exact det
        M = abs(det_bareiss(B))
        if M == 0:
            return None
    try:
        inv = np.linalg.inv(Bf)
    except Exception:
        return None
    Cf = M * inv
    if not np.all(np.isfinite(Cf)):
        return None
    C = np.rint(Cf).astype(np.int64)
    if np.max(np.abs(Cf - C)) > 1e-2:
        return None
    # exact check B C == +/- M I (sign of det)
    sgn = 1 if detf > 0 else -1
    BC = np.array(B, dtype=np.int64) @ C
    target = sgn * M * np.eye(n, dtype=np.int64)
    if not np.array_equal(BC, target):
        return None
    if sgn < 0:
        C = -C
    return M, C


# ---------------------------------------------------------------- subgroup enumeration
def subgroup_from_adjugate(C, M):
    """Enumerate R = C Z^d mod M as an (M,d) int64 array (first row is zero).

    Exact BFS on tuples; d and M are small (M <= ~22519).
    """
    C = np.asarray(C, dtype=object)
    d = C.shape[0]
    M = int(M)
    gens = []
    for j in range(d):
        g = tuple(int(C[i, j]) % M for i in range(d))
        if any(g):
            gens.append(g)
    zero = (0,) * d
    seen = {zero}
    R = [zero]
    idx = 0
    while idx < len(R):
        v = R[idx]
        idx += 1
        for g in gens:
            w = tuple((v[i] + g[i]) % M for i in range(d))
            if w not in seen:
                seen.add(w)
                R.append(w)
    return np.array(R, dtype=np.int64)


def score_from_R(R, M):
    """Return (min_cyc_integer, ratio_float, ok) exact integer min is exact."""
    R = np.asarray(R, dtype=np.int64)
    nz = np.any(R != 0, axis=1)
    if not np.any(nz):
        return None  # trivial
    A = R[nz]
    cyc = np.minimum(A, M - A)
    mx = cyc.max(axis=1)
    mn = int(mx.min())
    ok = (7 * mn >= 2 * M)
    return mn, 7.0 * mn / M, ok


def evaluate_B(B, need_R=False):
    """Full exact evaluation of integer matrix B. Returns dict or None if singular."""
    B = [[int(x) for x in row] for row in B]
    d = len(B)
    r = adjugate_fast(B)
    if r is None:
        # exact fallback
        det = det_bareiss(B)
        if det == 0:
            return None
        C = adjugate_exact(B) if det > 0 else adjugate_exact(B)
        if det < 0:
            C = [[-x for x in row] for row in C]
        M = abs(det)
    else:
        M, C = r
        C = [[int(x) for x in row] for row in C]
    R = subgroup_from_adjugate(C, M)
    if len(R) != M:
        return {"ok": False, "reason": f"|R|={len(R)} != M={M}", "M": M, "d": d}
    sc = score_from_R(R, M)
    if sc is None:
        return {"ok": False, "reason": "R trivial (M=1)", "M": M, "d": d}
    mn, ratio, ok = sc
    out = {"ok": bool(ok), "M": int(M), "d": d, "min_cyc": int(mn), "ratio": float(ratio),
           "need": "7*min_cyc >= 2*M", "lhs": 7 * mn, "rhs": 2 * M,
           "root_float": float(M) ** (1.0 / d)}
    if need_R:
        out["R"] = R
        out["C"] = C
    return out


def torus_points_from_R(R, M, d):
    """Return exact Fraction coordinates x = (7/2) r / M in [0,7/2)."""
    rows = []
    for r in R:
        row = []
        for i in range(d):
            v = int(r[i]) % M
            # 7*v/(2*M) reduced automatically by Fraction
            row.append(Fraction(7 * v, 2 * M))
        rows.append(row)
    return rows


def verify_R_condition_exact(R, M):
    """Pure python exact recheck of the zero-conflict condition on R."""
    M = int(M)
    R = [tuple(int(x) for x in row) for row in R]
    if len(set(R)) != len(R):
        return False, "duplicates"
    if len(R) != M:
        return False, f"len {len(R)} != M {M}"
    for r in R:
        if r == (0,) * len(r):
            continue
        mx = max(min(x % M, M - (x % M)) for x in r)
        if 7 * mx < 2 * M:
            return False, f"conflict r={r[:4]} max={mx}"
    return True, "ok"


if __name__ == "__main__":
    # tiny self-tests
    for d in (1, 2, 3):
        e = evaluate_B([[3 if i == j else 0 for j in range(d)] for i in range(d)], need_R=True)
        print("3I", d, {k: v for k, v in e.items() if k not in ("R", "C")}, "|R|", len(e["R"]))
    print("det_bareiss test", det_bareiss([[2, 1], [1, 1]]), det_bareiss([[0, 1], [1, 0]]))
    C = adjugate_exact([[2, 1], [1, 1]])
    print("adj", C)
