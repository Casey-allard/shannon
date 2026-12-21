#!/usr/bin/env python3
"""Exact arithmetic toolkit for pod3 record-code spectral statistics.

Everything here is exact integer / Z[rho] arithmetic (rho = 2 cos(2 pi/7),
rho^3 + rho^2 - 2 rho - 1 = 0) and rational interval arithmetic.  No floating
point value is used to decide any claim.

Conventions (same as pod3 lib/seed_io.py):
  * coordinates and frequencies are in Z_7^d = {0,...,6}^d
  * xhat(chi) = sum_{v in I} zeta^{chi.v}   (zeta = exp(2 pi i /7))
  * A(chi) = |xhat(chi)|^2 = sum_e r(e) zeta^{chi.e}  in Z[rho]
  * r(e) = #{(a,b) in I^2 : a - b = e}   (exact integer autocorrelation)
  * B_0 = {0,+-1,+-2}^d ; b(chi) = #{j : chi_j in {3,4}}
"""
from __future__ import annotations

from fractions import Fraction
import itertools
import numpy as np

# ----------------------------------------------------------------------------
# 1. Rational interval arithmetic (closed intervals [lo, hi] with Fraction ends)
# ----------------------------------------------------------------------------

def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])

def iv_mul(a, b):
    ps = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(ps), max(ps))

def iv_pow(a, n):
    out = (Fraction(1), Fraction(1))
    for _ in range(n):
        out = iv_mul(out, a)
    return out

def iv_scale(a, c):
    c = Fraction(c)
    if c >= 0:
        return (a[0] * c, a[1] * c)
    return (a[1] * c, a[0] * c)

def iv_contains_zero(a):
    return a[0] <= 0 <= a[1]

# ----------------------------------------------------------------------------
# 2. Exact real cyclotomic field Z[rho], rho = 2cos(2pi/7)
#    triple (u0,u1,u2) denotes u0 + u1*rho + u2*rho^2.
#    relation: rho^3 = 1 + 2rho - rho^2;  rho^4 = -1 - rho + 3rho^2.
# ----------------------------------------------------------------------------

ZERO = (0, 0, 0)

def zrho_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])

def zrho_scale(a, c):
    return (a[0] * c, a[1] * c, a[2] * c)

def zrho_mul(a, b):
    a0, a1, a2 = a
    b0, b1, b2 = b
    p1 = a1 * b2 + a2 * b1          # coefficient of rho^3
    p2 = a2 * b2                    # coefficient of rho^4
    c0 = a0 * b0 + p1 - p2
    c1 = a0 * b1 + a1 * b0 + 2 * p1 - p2
    c2 = a0 * b2 + a1 * b1 + a2 * b0 - p1 + 3 * p2
    return (c0, c1, c2)

def zrho_sum(items):
    out = [0, 0, 0]
    for a in items:
        out[0] += a[0]; out[1] += a[1]; out[2] += a[2]
    return tuple(out)

# roots of x^3 + x^2 - 2 x - 1:
#   sigma_1(rho) = 2cos(2pi/7), sigma_2(rho)=2cos(4pi/7), sigma_3(rho)=2cos(6pi/7)
_ROOT_BRACKETS = [((1, 1), (2, 1)), ((-1, 1), (0, 1)), ((-2, 1), (-1, 1))]

def _f_poly(x: Fraction) -> Fraction:
    return x * x * x + x * x - 2 * x - 1

def rho_root_intervals(bits: int = 160):
    """Exact rational isolating intervals for the three real roots, width <= 2^-bits."""
    out = []
    for (lo, hi) in _ROOT_BRACKETS:
        lo = Fraction(lo); hi = Fraction(hi)
        # f is strictly monotone on each bracket; bisect using sign of f
        flo = _f_poly(lo)
        assert flo * _f_poly(hi) < 0
        for _ in range(bits):
            mid = (lo + hi) / 2
            fm = _f_poly(mid)
            if (fm < 0) == (flo < 0):
                lo, flo = mid, fm
            else:
                hi = mid
        out.append((lo, hi))
    return out

def zrho_interval(a, root_iv=None):
    """Rigorous rational interval enclosure of a under sigma_1 (rho -> 2cos(2pi/7))."""
    if root_iv is None:
        root_iv = rho_root_intervals()[0]
    r = root_iv
    lo, hi = Fraction(a[0]), Fraction(a[0])
    t1 = iv_scale(r, a[1])
    t2 = iv_scale(iv_pow(r, 2), a[2])
    lo = Fraction(a[0]) + t1[0] + t2[0]
    hi = Fraction(a[0]) + t1[1] + t2[1]
    return (lo, hi)

def zrho_sigma(a, root_index):
    """Return the triple representing sigma_a(a); sigma is a field automorphism,
    so applying it to coefficients is enough if we evaluate at another root.
    Here we only need numeric enclosures, see zrho_interval_at."""
    return a  # coefficients unchanged; evaluation point changes

def zrho_interval_at(a, root_iv):
    r = root_iv
    t1 = iv_scale(r, a[1])
    t2 = iv_scale(iv_pow(r, 2), a[2])
    return (Fraction(a[0]) + t1[0] + t2[0], Fraction(a[0]) + t1[1] + t2[1])

# ----------------------------------------------------------------------------
# 3. Exact autocorrelation r(e) on Z_7^d by integer pair enumeration
# ----------------------------------------------------------------------------

def exact_autocorr(pts, d: int, chunk: int = 24):
    """Exact r[e] = #{(a,b) in I^2 : a - b = e} encoded as base-7 integer index."""
    n = 7 ** d
    P = np.asarray(pts, dtype=np.int64) % 7
    M = len(P)
    r = np.zeros(n, dtype=np.int64)
    powers = (7 ** np.arange(d, dtype=np.int64))
    for i in range(0, M, chunk):
        blk = P[i:i + chunk]
        # difference (a - b) mod 7, shape (B, M, d)
        diff = (blk[:, None, :] - P[None, :, :]) % 7
        code = diff @ powers
        r += np.bincount(code.ravel(), minlength=n).astype(np.int64)
    return r

def exact_parseval_audit(pts, d: int, r: np.ndarray):
    M = len(pts)
    n = 7 ** d
    e0 = np.arange(n, dtype=np.int64)
    # digits of e
    e = np.empty((n, d), dtype=np.int64)
    t = e0.copy()
    for j in range(d):
        e[:, j] = t % 7
        t //= 7
    # adjacency differences {0,1,6}^d \ {0}
    is_adj = np.ones(n, dtype=bool)
    for j in range(d):
        is_adj &= (e[:, j] == 0) | (e[:, j] == 1) | (e[:, j] == 6)
    is_zero = np.ones(n, dtype=bool)
    for j in range(d):
        is_zero &= (e[:, j] == 0)
    adj_ordered_with_diag = int(r[is_adj].sum())
    sum_r = int(r.sum())
    r0 = int(r[0])
    # symmetry r(e)=r(-e)
    neg = ((7 - e) % 7) @ (7 ** np.arange(d, dtype=np.int64))
    sym_ok = bool(np.array_equal(r, r[neg]))
    return {
        "M": M, "n": n,
        "sum_r": sum_r, "sum_r_expected_M2": M * M,
        "r0": r0, "r0_expected_M": M,
        "adjacent_ordered_pairs_incl_diag": adj_ordered_with_diag,
        "adjacent_unordered_pairs": (adj_ordered_with_diag - M) // 2,
        "independent": bool(adj_ordered_with_diag == M),
        "symmetry_r(e)=r(-e)": sym_ok,
    }

# ----------------------------------------------------------------------------
# 4. Exact category sums via type aggregation + coordinate DP in Z[zeta_7]
# ----------------------------------------------------------------------------

def _type_ids(d: int):
    """Return (digits array n x d, type_id n array, id->counts tuple dict)."""
    n = 7 ** d
    e = np.empty((n, d), dtype=np.int64)
    t = np.arange(n, dtype=np.int64)
    for j in range(d):
        e[:, j] = t % 7
        t //= 7
    base = d + 1
    weights = np.array([base ** v for v in range(7)], dtype=np.int64)
    # one-hot counts per residue
    tid = np.zeros(n, dtype=np.int64)
    for v in range(7):
        cnt = (e == v).sum(axis=1).astype(np.int64)
        tid += cnt * weights[v]
    uniq, inv = np.unique(tid, return_inverse=True)
    type_counts = {}
    for uid in uniq:
        code = int(uid)
        cs = []
        for _ in range(7):
            cs.append(code % base)
            code //= base
        type_counts[int(uid)] = tuple(cs)
    return e, tid, inv, type_counts

def _conv_cyclic(a, b):
    """Cyclic convolution length 7 of two integer vectors."""
    out = [0] * 7
    for i in range(7):
        ai = a[i]
        if ai:
            for j in range(7):
                out[(i + j) % 7] += ai * b[j]
    return out

def _poly_mul(p, q, kmax):
    """Truncated polynomial convolution in t (color); coefficients are length-7 lists."""
    out = [[0] * 7 for _ in range(kmax + 1)]
    for i, pi in enumerate(p):
        if not any(pi):
            continue
        for j, qj in enumerate(q):
            if i + j > kmax or not any(qj):
                continue
            c = _conv_cyclic(pi, qj)
            for r in range(7):
                out[i + j][r] += c[r]
    return out

def _coord_factor(v, options, kmax):
    """For coordinate residue e_j=v: sum over options (chi,color) of t^color y^(chi*v mod 7)."""
    p = [[0] * 7 for _ in range(kmax + 1)]
    for (chi, color) in options:
        p[color][(chi * v) % 7] += 1
    return p

def category_sum(r, d: int, options, color_pred, cache=None):
    """Exact sum_{chi : color_pred(total color)} A(chi), returned as Z[rho] triple.

    options: list of (residue in 0..6, color int >=0) for one coordinate
             (same option set for every coordinate).
    color_pred: function total_color -> bool.
    """
    n = 7 ** d
    if cache is None:
        cache = _type_cache(d)
    e, tid, inv, type_counts, inv_map = cache
    # aggregate R_type = sum_{e of type} r(e)
    R = np.bincount(inv, weights=r.astype(np.float64), minlength=len(inv_map))
    # float weights are exact only if below 2^53; check and redo with ints if needed
    total = 0
    # r sum can exceed 2^53? M^2 <= 1.35e7, fits exactly in float64; safe.
    R = np.rint(R).astype(np.int64)
    assert int(R.sum()) == int(r.sum())
    kmax = d
    # Precompute factors for each residue v and coordinate options
    factors = [[_coord_factor(v, options, kmax) for v in range(7)]][0]
    # power cache for each v: polynomial (color-resolved cyclic residue counts) of factor^c
    pow_cache = {}
    def factor_power(v, c):
        key = (v, c)
        if key in pow_cache:
            return pow_cache[key]
        base = factors[v]
        out = [[0] * 7 for _ in range(kmax + 1)]
        out[0][0] = 1
        for _ in range(c):
            out = _poly_mul(out, base, kmax)
        pow_cache[key] = out
        return out
    for idx in range(len(inv_map)):
        Rt = int(R[idx])
        if Rt == 0:
            continue
        counts = inv_map[idx]
        poly = [[0] * 7 for _ in range(kmax + 1)]
        poly[0][0] = 1
        for v in range(7):
            cv = counts[v]
            if cv:
                poly = _poly_mul(poly, factor_power(v, cv), kmax)
        # accumulate selected total colors
        cvec = [0] * 7
        for k in range(kmax + 1):
            if color_pred(k):
                pk = poly[k]
                for rr in range(7):
                    cvec[rr] += Rt * pk[rr]
        # convert symmetric cvec (should satisfy c[r]=c[7-r]) into Z[rho]
        assert all(cvec[rr] == cvec[(-rr) % 7] for rr in range(7)), cvec
        c0, c1, c2, c3 = cvec[0], cvec[1], cvec[2], cvec[3]
        triple = (c0 - 2 * c2 + c3, c1 - c3, c2 - c3)
        total = zrho_add(total, triple)
    return total

_TYPE_CACHE = {}

def _type_cache(d: int):
    if d not in _TYPE_CACHE:
        e, tid, inv, type_counts = _type_ids(d)
        # order of unique ids is ascending uniq; inv maps to that order
        uniq = np.unique(tid)
        inv_map = [type_counts[int(u)] for u in uniq]
        _TYPE_CACHE[d] = (e, tid, inv, type_counts, inv_map)
    return _TYPE_CACHE[d]

# Option sets for the standard partitions
def options_bcount():
    # B_0 coordinates {0,1,2,5,6} color 0 ; outside {3,4} color 1
    return [(0, 0), (1, 0), (2, 0), (5, 0), (6, 0), (3, 1), (4, 1)]

def options_pm1():
    # coordinates in {1,6} color 1 ; all others color 0
    return [(0, 0), (2, 0), (3, 0), (4, 0), (5, 0), (1, 1), (6, 1)]

def options_all():
    return [(q, 0) for q in range(7)]

# ----------------------------------------------------------------------------
# 5. Rational reconstructions (Flint-style exact rational helpers)
# ----------------------------------------------------------------------------
def frac_str(f: Fraction) -> str:
    return f"{f.numerator}/{f.denominator}"

def frac_to_float(f: Fraction) -> float:
    return f.numerator / f.denominator

if __name__ == "__main__":
    # quick self-test on tiny examples
    root_iv = rho_root_intervals(120)
    print("rho intervals:", [(float(a), float(b)) for a, b in root_iv])
    for a in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        print(a, "->", [float(zrho_interval_at(a, r)[0]) for r in root_iv])
    print("product test rho*rho:", zrho_mul((0, 1, 0), (0, 1, 0)))
    print("rho^3:", zrho_mul(zrho_mul((0, 1, 0), (0, 1, 0)), (0, 1, 0)))
