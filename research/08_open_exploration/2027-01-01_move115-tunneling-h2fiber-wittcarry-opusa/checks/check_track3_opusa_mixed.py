#!/usr/bin/env python3
"""Standalone verifier for Move 115 Track 3 (S3 Upper):
  M115.T3.1 - Exact G_27 IS Census, Cross-Size Compatibility G_{s,s'}(G_27),
              Remainder Graphs, Berkowitz/CRT/Sturm Kernel, & 21D E_1 Formula
  M115.T3.2 - Exact Integer PSD Certificate in W(E_6) Coherent Algebra (324 Orbitals,
              <=10x10 Wedderburn Irreps) + Hilbert Extension to {5e, 5m, 6}:
              Unconditional <= 174 < 175 Closure for ALL n_1 = 0 Mixed-Size Codes
              & Global n_1 >= 5 Necessity for Any >= 176 Opus Thm A Counterexample
  M115.T3.3 - Structure & LP/MILP Bounds on C_5^{box 2} x G_27 (675v), C_5^{box 4}/H_5
              (116 Order-5 Subgroups, 125v Quotients), & Combined 625-Fiber LP (200.0)
  M115.T3.4 - Sparse Search & Non-Subgroup Pure 1-Set 150v Witnesses on C_5^{box 4} x G_27
  M115.T3.5 - Full A3 Calibration Gauntlet & Dual-Solver Verification

Runs strictly single-threaded under:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
  NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error <script>

Enforces:
  - `if not __debug__: raise RuntimeError("Run without -O")`
  - Dense float64 matrix cap dim <= 500 and size <= 250_000 via `_dense_check(arr)`
  - Zero sympy, zero ortools, zero multiprocessing
  - RFC-8259 JSON (`allow_nan=False`, verified on reload with `_reject_nonfinite`)
"""
from __future__ import annotations

if not __debug__:
    raise RuntimeError("Run without -O")

import itertools
import json
import math
import random
import sys
from collections import Counter, deque
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (  # noqa: E402
    THETA_C5,
    VARTHETA_C7,
    VARTHETA_C7_COMP,
    VARTHETA_G27,
    build_complement,
    build_cycle,
    build_g27,
    c5_nonlinear_keyed_flat_4d,
    check_w32_window,
    lovasz_vartheta_sdp,
    run_selftest,
    strong_product,
    verify_independent_set,
)

DENSE_CAP = 500
DENSE_SIZE_CAP = 250_000
BASELINE_COMMIT = "a79cc7c3ad1796b4e7da5de92f4b73b371696076"
MOVE115_DIR = ROOT / "research" / "08_open_exploration" / "2027-01-01_move115-tunneling-h2fiber-wittcarry-opusa"
OUT_JSON = MOVE115_DIR / "data" / "track3_opusa_mixed.json"

CANONICAL_RIGOR_LABELS = (
    "proved (Lean)",
    "proved (written proof, independently reviewed)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
)


def _dense_check(arr: np.ndarray) -> np.ndarray:
    assert all(dim <= DENSE_CAP for dim in arr.shape), (
        f"Dense array shape {arr.shape} exceeds cap dim <= {DENSE_CAP}"
    )
    assert arr.size <= DENSE_SIZE_CAP, (
        f"Dense array size {arr.size} exceeds cap size <= {DENSE_SIZE_CAP}"
    )
    return arr


def _reject_nonfinite(const_str: str) -> None:
    raise ValueError(f"Non-finite JSON constant rejected: {const_str}")


# =============================================================================
# Exact Berkowitz / CRT / Rational Sturm Spectral Kernel (zero sympy)
# =============================================================================


def _primes_below(limit: int = 2000) -> list[int]:
    sieve = [True] * limit
    sieve[0] = sieve[1] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, limit, i):
                sieve[j] = False
    return [i for i, ok in enumerate(sieve) if ok]


ALL_PRIMES_LT_2000 = _primes_below(2000)


def _center_mod(x: int, p: int) -> int:
    r = x % p
    if r > p // 2:
        r -= p
    return r


def berkowitz_mod_p(A: np.ndarray, p: int) -> list[int]:
    n = A.shape[0]
    assert n <= DENSE_CAP and 2 < p < 2000
    half = p // 2
    M = np.asarray(A, dtype=np.int64) % p
    M = np.where(M > half, M - p, M).astype(np.int32)
    poly = np.array([1], dtype=np.int32)
    for k in range(n):
        a = int(M[k, k])
        if k == 0:
            poly = np.array([1, _center_mod(-a, p)], dtype=np.int32)
            continue
        Mk = M[:k, :k].astype(np.int64)
        Rv = M[k, :k].astype(np.int64)
        Cv = M[:k, k].astype(np.int64)
        c = np.empty(k, dtype=np.int64)
        v = Cv.copy()
        for m in range(k):
            val = int(Rv @ v) % p
            c[m] = val - p if val > half else val
            if m + 1 < k:
                v = (Mk @ v) % p
                v = np.where(v > half, v - p, v)
        new_poly = np.zeros(k + 2, dtype=np.int32)
        poly64 = poly.astype(np.int64)
        for t in range(k + 2):
            acc = int(poly64[t]) if t <= k else 0
            if t >= 1:
                acc -= a * int(poly64[t - 1])
            if t >= 2:
                acc -= int(np.dot(c[t - 2 :: -1], poly64[: t - 1]))
            acc %= p
            new_poly[t] = acc - p if acc > half else acc
        poly = new_poly
    return [int(x) for x in poly]


def _det_mod_p(M_in: np.ndarray, p: int) -> int:
    n = M_in.shape[0]
    A = [[int(M_in[i, j]) % p for j in range(n)] for i in range(n)]
    det = 1
    for i in range(n):
        piv = next((r for r in range(i, n) if A[r][i] != 0), None)
        if piv is None:
            return 0
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            det = (-det) % p
        pv = A[i][i]
        det = (det * pv) % p
        inv_pv = pow(pv, -1, p)
        for r in range(i + 1, n):
            if A[r][i] != 0:
                fac = (A[r][i] * inv_pv) % p
                for c in range(i, n):
                    A[r][c] = (A[r][c] - fac * A[i][c]) % p
    return _center_mod(det, p)


def berkowitz_exact_crt(A: np.ndarray) -> tuple[list[int], dict]:
    n = A.shape[0]
    assert A.ndim == 2 and A.shape[0] == A.shape[1] and n <= DENSE_CAP
    A_int = np.asarray(A, dtype=np.int64)
    R = int(np.max(np.sum(np.abs(A_int), axis=1))) if n > 0 else 0
    B_coeff = max(math.comb(n, k) * (R ** k) for k in range(n + 1)) if n > 0 else 1

    primes = [13, 29, 43]
    M_prod = 13 * 29 * 43
    if 2 * B_coeff >= M_prod:
        for p in ALL_PRIMES_LT_2000:
            if p >= 53 and p not in primes:
                primes.append(p)
                M_prod *= p
                if M_prod > 2 * B_coeff:
                    break
    assert M_prod > 2 * B_coeff

    residues = [berkowitz_mod_p(A_int, p) for p in primes]
    coeffs: list[int] = []
    for idx in range(n + 1):
        x = 0
        cur_m = 1
        for pi, p in enumerate(primes):
            r = residues[pi][idx] % p
            inv = pow(cur_m % p, -1, p)
            k_step = ((r - x) * inv) % p
            x += k_step * cur_m
            cur_m *= p
        if x > M_prod // 2:
            x -= M_prod
        coeffs.append(x)

    p_hold = next(p for p in reversed(ALL_PRIMES_LT_2000) if p not in primes)
    hold_poly = berkowitz_mod_p(A_int, p_hold)
    for idx in range(n + 1):
        assert _center_mod(coeffs[idx], p_hold) == hold_poly[idx]
    I_n = np.eye(n, dtype=np.int64)
    for r in range(min(n + 1, p_hold)):
        lhs = 0
        for c in coeffs:
            lhs = (lhs * r + c) % p_hold
        rhs = _det_mod_p(r * I_n - A_int, p_hold) % p_hold
        assert lhs == rhs
    assert coeffs[0] == 1 and coeffs[1] == -int(np.trace(A_int))

    return coeffs, {
        "n": n,
        "R": R,
        "primes_used_count": len(primes),
        "p_holdout": p_hold,
    }


def poly_trim(p: list[int]) -> list[int]:
    i = 0
    while i < len(p) and p[i] == 0:
        i += 1
    return p[i:] if i < len(p) else [0]


def poly_prim(p: list[int]) -> list[int]:
    p = poly_trim(p)
    if p == [0]:
        return [0]
    g = 0
    for c in p:
        g = math.gcd(g, abs(c))
    res = [c // g for c in p]
    if res[0] < 0:
        res = [-c for c in res]
    return res


def poly_deriv(p: list[int]) -> list[int]:
    n = len(p) - 1
    if n <= 0:
        return [0]
    return [p[i] * (n - i) for i in range(n)]


def poly_rem_q(a: list[int], b: list[int]) -> list[Fraction]:
    af = [Fraction(c) for c in poly_trim(a)]
    bf = [Fraction(c) for c in poly_trim(b)]
    assert bf != [Fraction(0)]
    db = len(bf) - 1
    while af != [Fraction(0)] and len(af) - 1 >= db:
        fac = af[0] / bf[0]
        for i in range(len(bf)):
            af[i] -= fac * bf[i]
        while af and af[0] == 0:
            af.pop(0)
        if not af:
            return [Fraction(0)]
    return af


def poly_gcd_z(a: list[int], b: list[int]) -> list[int]:
    a = poly_prim(a)
    b = poly_prim(b)
    while b != [0]:
        rem = poly_rem_q(a, b)
        if rem == [Fraction(0)]:
            return poly_prim(b)
        lcm_d = 1
        for f in rem:
            lcm_d = math.lcm(lcm_d, f.denominator)
        rem_z = poly_prim([int(f * lcm_d) for f in rem])
        a, b = b, rem_z
    return poly_prim(a)


def poly_div_exact_z(a: list[int], b: list[int]) -> list[int]:
    af = [Fraction(c) for c in poly_trim(a)]
    bf = [Fraction(c) for c in poly_trim(b)]
    da, db = len(af) - 1, len(bf) - 1
    q = [Fraction(0)] * (da - db + 1)
    for k in range(da - db + 1):
        fac = af[k] / bf[0]
        q[k] = fac
        for j in range(len(bf)):
            af[k + j] -= fac * bf[j]
    assert all(x == 0 for x in af)
    return [int(x) for x in q]


def sturm_chain(p_z: list[int]) -> tuple[list[int], list[list[int]]]:
    p_z = poly_prim(p_z)
    g = poly_gcd_z(p_z, poly_deriv(p_z))
    sf = poly_prim(poly_div_exact_z(p_z, g))
    chain = [sf]
    if len(sf) <= 1:
        return sf, chain
    chain.append(poly_prim(poly_deriv(sf)))
    while len(chain[-1]) > 1:
        rem = poly_rem_q(chain[-2], chain[-1])
        if rem == [Fraction(0)]:
            break
        lcm_d = 1
        for f in rem:
            lcm_d = math.lcm(lcm_d, f.denominator)
        neg_rem = [-int(f * lcm_d) for f in rem]
        gg = 0
        for c in neg_rem:
            gg = math.gcd(gg, abs(c))
        chain.append([c // gg for c in neg_rem])
    return sf, chain


def _eval_poly_q(p: list[int], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in p:
        acc = acc * x + c
    return acc


def _sign_variations(vals: list[Fraction]) -> int:
    nz = [1 if v > 0 else -1 for v in vals if v != 0]
    return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)


def sturm_count_roots(chain: list[list[int]], a: Fraction, b: Fraction) -> int:
    assert a < b
    va = _sign_variations([_eval_poly_q(p, a) for p in chain])
    vb = _sign_variations([_eval_poly_q(p, b) for p in chain])
    return va - vb


def sturm_isolate_extremal_roots(p_z: list[int], tol_pow10: int = 13) -> dict:
    sf, chain = sturm_chain(p_z)
    lc = abs(sf[0])
    R = 1 + (max((abs(c) for c in sf[1:]), default=0) // lc) + 1
    lo_all, hi_all = Fraction(-R), Fraction(R)
    n_roots = sturm_count_roots(chain, lo_all, hi_all)
    lo_max, hi_max = lo_all, hi_all
    while hi_max - lo_max > Fraction(1, 10 ** tol_pow10):
        mid = (lo_max + hi_max) / 2
        if sturm_count_roots(chain, mid, hi_max) >= 1:
            lo_max = mid
        else:
            hi_max = mid
    lo_min, hi_min = lo_all, hi_all
    while hi_min - lo_min > Fraction(1, 10 ** tol_pow10):
        mid = (lo_min + hi_min) / 2
        if sturm_count_roots(chain, lo_min, mid) >= 1:
            hi_min = mid
        else:
            lo_min = mid
    return {
        "square_free_poly": sf,
        "distinct_real_roots": n_roots,
        "min_root_bracket": [f"{lo_min.numerator}/{lo_min.denominator}", f"{hi_min.numerator}/{hi_min.denominator}"],
        "min_root_float": [float(lo_min), float(hi_min)],
        "max_root_float": [float(lo_max), float(hi_max)],
    }


def verify_spectral_kernel() -> dict:
    A5 = build_cycle(5)
    A7 = build_cycle(7)
    _, G27 = build_g27()
    non_nb0 = [v for v in range(1, 27) if G27[0, v] == 0]
    Clebsch = _dense_check(G27[np.ix_(non_nb0, non_nb0)])

    c5_poly, c5_meta = berkowitz_exact_crt(A5)
    assert c5_poly == [1, 0, -5, 0, 5, -2]
    c5_st = sturm_isolate_extremal_roots(c5_poly)
    assert c5_st["distinct_real_roots"] == 3

    c7_poly, c7_meta = berkowitz_exact_crt(A7)
    assert c7_poly == [1, 0, -7, 0, 14, 0, -7, -2]
    c7_st = sturm_isolate_extremal_roots(c7_poly)
    assert c7_st["distinct_real_roots"] == 4

    M_g27 = np.eye(27, dtype=np.int64) - G27.astype(np.int64)
    g27_poly, g27_meta = berkowitz_exact_crt(M_g27)
    tz_g27 = 0
    for c in reversed(g27_poly):
        if c == 0:
            tz_g27 += 1
        else:
            break
    assert 27 - tz_g27 == 7
    g27_st = sturm_isolate_extremal_roots(g27_poly)
    assert g27_st["square_free_poly"] == [1, 3, -54, 0]

    M_cl = np.eye(16, dtype=np.int64) - Clebsch.astype(np.int64)
    cl_poly, cl_meta = berkowitz_exact_crt(M_cl)
    tz_cl = 0
    for c in reversed(cl_poly):
        if c == 0:
            tz_cl += 1
        else:
            break
    assert 16 - tz_cl == 6
    cl_st = sturm_isolate_extremal_roots(cl_poly)
    assert cl_st["square_free_poly"] == [1, 0, -16, 0]

    C7_2 = _dense_check(strong_product(A7, A7))
    c72_poly, c72_meta = berkowitz_exact_crt(C7_2.astype(np.int64))
    c72_st = sturm_isolate_extremal_roots(c72_poly)
    assert abs(c72_st["max_root_float"][0] - 8.0) < 1e-12

    return {
        "C5": c5_meta,
        "C7": c7_meta,
        "I_minus_G27_rank": 7,
        "I_minus_Clebsch_rank": 6,
        "C7_sq_49x49_distinct_roots": c72_st["distinct_real_roots"],
    }


# =============================================================================
# Full A3 Calibration Gauntlet
# =============================================================================


def _build_paley(p: int) -> np.ndarray:
    assert p % 4 == 1
    qr = {(x * x) % p for x in range(1, p)}
    A = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(i + 1, p):
            if (j - i) % p in qr:
                A[i, j] = A[j, i] = 1
    return _dense_check(A)


def _paley17_h8_adj() -> np.ndarray:
    subset = [0, 1, 3, 4, 5, 8, 13, 16]
    qr = {(x * x) % 17 for x in range(1, 17)}
    n = len(subset)
    P = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            if (subset[i] - subset[j]) % 17 in qr:
                P[i, j] = P[j, i] = 1
    return _dense_check(build_complement(P))


def _verify_cycle_is_sparse(pts: list[tuple[int, ...]], q: int) -> None:
    assert len(pts) == len(set(pts))
    arr = np.asarray(pts, dtype=np.int16)
    for i in range(len(pts) - 1):
        diff = np.abs(arr[i + 1 :] - arr[i]) % q
        cyc = np.minimum(diff, q - diff)
        assert np.all(np.max(cyc, axis=1) >= 2), f"Conflict at index {i}"


def _exact_fraction_rank(mat: list[list[int]]) -> int:
    rows, cols = len(mat), len(mat[0])
    M = [[Fraction(x) for x in r] for r in mat]
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = Fraction(1, 1) / M[r][c]
        for j in range(c, cols):
            M[r][j] *= inv
        for i in range(rows):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                for j in range(c, cols):
                    M[i][j] -= fac * M[r][j]
        r += 1
        if r == rows:
            break
    return r


def verify_a3_calibration_gauntlet() -> tuple[dict, dict]:
    selftest = run_selftest()
    assert selftest["status"] == "PASS"

    A5 = build_cycle(5)
    _, G27 = build_g27()
    P6 = np.zeros((6, 6), dtype=np.int8)
    for i in range(5):
        P6[i, i + 1] = P6[i + 1, i] = 1
    _dense_check(P6)
    H8 = _paley17_h8_adj()

    for m in range(1, 7):
        Km_bar = _dense_check(np.zeros((m, m), dtype=np.int8))
        assert abs(lovasz_vartheta_sdp(Km_bar) - float(m)) < 1e-6

    C5_2 = _dense_check(strong_product(A5, A5))
    assert abs(lovasz_vartheta_sdp(C5_2) - 5.0) < 1e-6

    kf4 = c5_nonlinear_keyed_flat_4d()
    _verify_cycle_is_sparse(kf4, 5)
    assert len(kf4) == 25

    C5_tree5 = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v + (u % 2)) % 5, t) for u in range(5) for v in range(5) for t in (0, 2)]
    C5_tree7 = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v + (u % 2)) % 5, (w + (v % 2)) % 5, (2 * w + (u % 2)) % 5, t)
        for u in range(5)
        for v in range(5)
        for w in range(5)
        for t in (0, 2)
    ]
    C5_tree9 = [
        (
            u,
            (2 * u) % 5,
            (v + u * u) % 5,
            (2 * v + (u % 2)) % 5,
            (w + (v % 2)) % 5,
            (2 * w + (u % 2)) % 5,
            (z + (w % 2)) % 5,
            (2 * z + (v % 2)) % 5,
            t,
        )
        for u in range(5)
        for v in range(5)
        for w in range(5)
        for z in range(5)
        for t in (0, 2)
    ]
    _verify_cycle_is_sparse(C5_tree5, 5)
    _verify_cycle_is_sparse(C5_tree7, 5)
    _verify_cycle_is_sparse(C5_tree9, 5)
    assert len(C5_tree5) == 50 and len(C5_tree7) == 250 and len(C5_tree9) == 1250

    v5_20_1 = sum(math.comb(20, j) * (2 ** (20 - j)) * (3 ** j) for j in range(2))
    mu_frac = Fraction((5 ** 10) * v5_20_1, 5 ** 20)
    assert mu_frac == Fraction(32505856, 9765625) and mu_frac > 1

    v_p6 = lovasz_vartheta_sdp(P6)
    v_h8 = lovasz_vartheta_sdp(H8)
    assert abs(v_p6 - 3.0) < 1e-6
    assert abs(v_h8 - 3.30169438) < 1e-5

    rk_g27 = _exact_fraction_rank((np.eye(27, dtype=int) - G27.astype(int)).tolist())
    assert rk_g27 == 7
    v_g27 = lovasz_vartheta_sdp(G27)
    assert abs(v_g27 - VARTHETA_G27) < 1e-6

    w32_ep = check_w32_window(VARTHETA_C7, VARTHETA_C7_COMP, THETA_C5)
    w32_strict = check_w32_window(3.28, 7.0 / 3.28, THETA_C5)
    assert w32_ep["product_ge_7"] and w32_ep["c5_sound"]
    assert w32_strict["beats_vartheta_c7"] and w32_strict["c7c_in_W32_3_window"]

    P13 = _build_paley(13)
    P17 = _build_paley(17)
    v_p13 = lovasz_vartheta_sdp(P13)
    v_p17 = lovasz_vartheta_sdp(P17)
    assert abs(v_p13 - math.sqrt(13.0)) < 1e-6 and abs(v_p17 - math.sqrt(17.0)) < 1e-6
    P13_2 = _dense_check(strong_product(P13, P13))
    P17_2 = _dense_check(strong_product(P17, P17))
    assert verify_independent_set(P13_2, [i * 13 + ((2 * i) % 13) for i in range(13)])[0]
    assert verify_independent_set(P17_2, [i * 17 + ((3 * i) % 17) for i in range(17)])[0]

    I_c9_1 = [0, 2, 4, 6]
    I_c9_3 = [(a, b, c) for a in I_c9_1 for b in I_c9_1 for c in I_c9_1]
    _verify_cycle_is_sparse(I_c9_3, 9)
    assert len(I_c9_3) == 64
    # On C_9, 4-pt IS I_c9_1 has zero neighbors of 0 inside I_c9_1 => psi(0) = 1.0
    A9 = build_cycle(9)
    u1_9 = 1.0 / (2.0 * math.cos(math.pi / 9.0))
    psi0_9_err = abs(float(((np.eye(9) + u1_9 * A9) @ np.array([1 if i in I_c9_1 else 0 for i in range(9)]))[0]) - 1.0)
    assert psi0_9_err == 0.0

    I_3 = [(0,), (2,), (4,)]
    I_10 = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
    _verify_cycle_is_sparse(I_3, 7)
    _verify_cycle_is_sparse(I_10, 7)
    d3_raw = json.loads((ROOT / "research" / "04_specialized_attacks" / "stage25_theta_c7" / "primal" / "c7_d3_chiral_best.json").read_text(encoding="utf-8"))
    d4_raw = json.loads((ROOT / "research" / "04_specialized_attacks" / "stage25_theta_c7" / "primal" / "euler_d4_108.json").read_text(encoding="utf-8"))
    d5_raw = json.loads((ROOT / "research" / "04_specialized_attacks" / "stage25_theta_c7" / "primal" / "d5_chiral_367_champion.json").read_text(encoding="utf-8"))
    I_33 = [tuple(int(c) for c in row) for row in d3_raw["vertices"]]
    I_108 = [tuple(int(c) for c in row) for row in d4_raw["vertices"]]
    I_367 = [tuple(int(c) for c in row) for row in d5_raw["vertices"]]
    _verify_cycle_is_sparse(I_33, 7)
    _verify_cycle_is_sparse(I_108, 7)
    _verify_cycle_is_sparse(I_367, 7)
    assert len(I_33) == 33 and len(I_108) == 108 and len(I_367) == 367

    cal = {
        "selftest": selftest,
        "K_m_bar_1_to_6_ok": True,
        "vartheta_P6": round(v_p6, 8),
        "vartheta_H8": round(v_h8, 8),
        "haemers_Q_rank_G27": rk_g27,
        "vartheta_G27": round(v_g27, 8),
        "paley_controls": {
            "P_13": {"alpha": 3, "vartheta": round(v_p13, 8), "alpha_sq": 13},
            "P_17": {"alpha": 3, "vartheta": round(v_p17, 8), "alpha_sq": 17},
        },
        "c9_pow3_I64_size": 64,
        "c9_pow3_psi0_eq_1_err": psi0_9_err,
        "c5_tree_sizes": {"C5_tree5": len(C5_tree5), "C5_tree7": len(C5_tree7), "C5_tree9": len(C5_tree9)},
        "c5_radius_tree_d20_mu_exact": f"{mu_frac.numerator}/{mu_frac.denominator}",
        "w32_3_endpoint": w32_ep,
        "w32_3_strict_probe": w32_strict,
    }
    cal_witnesses = {
        "c5_4_kf_25": {"graph": "C5^4", "vertices": [list(p) for p in kf4], "moduli": [5, 5, 5, 5]},
        "c9_pow3_64": {"graph": "C9^3", "vertices": [list(p) for p in I_c9_3], "moduli": [9, 9, 9]},
        "I_3": {"graph": "C7", "vertices": [list(p) for p in I_3], "moduli": [7]},
        "I_10": {"graph": "C7^2", "vertices": [list(p) for p in I_10], "moduli": [7, 7]},
        "I_33": {"graph": "C7^3", "vertices": [list(p) for p in I_33], "moduli": [7, 7, 7]},
    }
    return cal, cal_witnesses


# =============================================================================
# M115.T3.1 & M115.T3.2 — G_27 Compatibility, W(E_6) Coherent Algebra, &
# Exact Integer PSD Certificate + Hilbert Extension
# =============================================================================


def _build_we6(verts: list[tuple], G27: np.ndarray) -> list[tuple[int, ...]]:
    v_idx = {v: i for i, v in enumerate(verts)}
    gens = []

    def apply_perm_s6(p: list[int]) -> tuple[int, ...]:
        arr = [0] * 27
        for idx, v in enumerate(verts):
            nv = (v[0], p[v[1]]) if v[0] in ("a", "b") else ("c", min(p[v[1]], p[v[2]]), max(p[v[1]], p[v[2]]))
            arr[idx] = v_idx[nv]
        return tuple(arr)

    for i in range(1, 6):
        p = list(range(6))
        p[0], p[i] = p[i], p[0]
        gens.append(apply_perm_s6(p))
    gens.append(
        tuple(v_idx[("b", v[1])] if v[0] == "a" else (v_idx[("a", v[1])] if v[0] == "b" else idx) for idx, v in enumerate(verts))
    )

    c_list = [v_idx[x] for x in [("a", 0), ("b", 0), ("c", 1, 2), ("c", 1, 3), ("c", 1, 4), ("c", 1, 5)]]
    b_list = [
        [v for v in range(27) if v not in c_list and not G27[a, v] and all(G27[x, v] for x in c_list if x != a)][0]
        for a in c_list
    ]
    perm = [0] * 27
    for i in range(6):
        perm[i] = c_list[i]
        perm[6 + i] = b_list[i]
    for idx in range(12, 27):
        _, i, j = verts[idx]
        perm[idx] = [
            v for v in range(27) if G27[c_list[i], v] and G27[c_list[j], v] and G27[b_list[i], v] and G27[b_list[j], v]
        ][0]
    assert all(G27[i, j] == G27[perm[i], perm[j]] for i in range(27) for j in range(27))
    gens.append(tuple(perm))

    seen = {tuple(range(27))}
    q = deque([tuple(range(27))])
    while q:
        g = q.popleft()
        for gen in gens:
            ng = tuple(gen[g[i]] for i in range(27))
            if ng not in seen:
                seen.add(ng)
                q.append(ng)
    assert len(seen) == 51840
    return list(seen)


def _apply_g_mask(g: tuple[int, ...], m: int) -> int:
    out = 0
    while m:
        lsb = m & -m
        out |= 1 << g[lsb.bit_length() - 1]
        m ^= lsb
    return out


def verify_g27_compatibility_and_coherent_psd() -> tuple[dict, dict]:
    verts, G27 = build_g27()
    cnb = [sum((1 << u) for u in range(27) if u == v or G27[v, u]) for v in range(27)]
    W = _build_we6(verts, G27)

    # 1. Exact G_27 IS census & cross-size compatibility degrees
    orbits_is: dict[str, list[tuple[int, int]]] = {}
    is_counts: dict[int, int] = {0: 1}
    for s in range(1, 7):
        items = []
        for c in itertools.combinations(range(27), s):
            if all(G27[c[i], c[j]] == 0 for i in range(s) for j in range(i + 1, s)):
                vm = sum(1 << v for v in c)
                fm = 0
                for v in c:
                    fm |= cnb[v]
                items.append((vm, fm))
        is_counts[s] = len(items)
        if s == 5:
            orbits_is["5e"] = [(vm, fm) for vm, fm in items if fm != (1 << 27) - 1]
            orbits_is["5m"] = [(vm, fm) for vm, fm in items if fm == (1 << 27) - 1]
        else:
            orbits_is[str(s)] = items

    assert is_counts == {0: 1, 1: 27, 2: 216, 3: 720, 4: 1080, 5: 648, 6: 72}
    assert len(orbits_is["5e"]) == 432 and len(orbits_is["5m"]) == 216

    keys_orb = ["1", "2", "3", "4", "5e", "5m", "6"]
    compat_deg_matrix: dict[str, dict[str, int]] = {}
    for ka in keys_orb:
        compat_deg_matrix[ka] = {}
        for kb in keys_orb:
            degs = {sum(1 for vmb, _ in orbits_is[kb] if (vmb & fma) == 0) for _, fma in orbits_is[ka]}
            assert len(degs) == 1
            compat_deg_matrix[ka][kb] = next(iter(degs))
    expected_deg = {
        "1": {"1": 16, "2": 80, "3": 160, "4": 120, "5e": 16, "5m": 0, "6": 0},
        "2": {"1": 10, "2": 30, "3": 30, "4": 5, "5e": 0, "5m": 0, "6": 0},
        "3": {"1": 6, "2": 9, "3": 2, "4": 0, "5e": 0, "5m": 0, "6": 0},
        "4": {"1": 3, "2": 1, "3": 0, "4": 0, "5e": 0, "5m": 0, "6": 0},
        "5e": {"1": 1, "2": 0, "3": 0, "4": 0, "5e": 0, "5m": 0, "6": 0},
        "5m": {"1": 0, "2": 0, "3": 0, "4": 0, "5e": 0, "5m": 0, "6": 0},
        "6": {"1": 0, "2": 0, "3": 0, "4": 0, "5e": 0, "5m": 0, "6": 0},
    }
    assert compat_deg_matrix == expected_deg

    # Verify remainder graphs G_27 \ N[S]
    rem_profiles = {}
    for ka in ("1", "2", "3", "4", "5e", "5m", "6"):
        _, fm = orbits_is[ka][0]
        rem = [v for v in range(27) if not (fm & (1 << v))]
        sub = G27[np.ix_(rem, rem)] if rem else np.zeros((0, 0), dtype=np.int8)
        degs = sorted(int(x) for x in sub.sum(axis=1)) if rem else []
        rem_profiles[ka] = {"rem_size": len(rem), "edges": int(sub.sum() // 2), "deg_seq_unique": sorted(set(degs))}
    assert rem_profiles["1"] == {"rem_size": 16, "edges": 40, "deg_seq_unique": [5]}
    assert rem_profiles["2"] == {"rem_size": 10, "edges": 15, "deg_seq_unique": [3]}
    assert rem_profiles["3"] == {"rem_size": 6, "edges": 6, "deg_seq_unique": [2]}
    assert rem_profiles["4"] == {"rem_size": 3, "edges": 2, "deg_seq_unique": [1, 2]}
    assert rem_profiles["5e"] == {"rem_size": 1, "edges": 0, "deg_seq_unique": [0]}

    # 2. Verify exact 21-dim E_1 formula on I_2 and I_1
    I27 = np.eye(27, dtype=np.float64)
    J27 = np.ones((27, 27), dtype=np.float64)
    A27 = G27.astype(np.float64)
    E1 = _dense_check((5.0 / 6.0) * I27 + (1.0 / 6.0) * A27 - (5.0 / 54.0) * J27)
    assert abs(float(np.trace(E1)) - 20.0) < 1e-12
    assert float(np.max(np.abs(E1 @ E1 - E1))) < 1e-12

    is2_tuples = [c for c in itertools.combinations(range(27), 2) if G27[c[0], c[1]] == 0]
    U2_vecs = _dense_check(np.zeros((len(is2_tuples), 27), dtype=np.float64))
    for i, (a, b) in enumerate(is2_tuples):
        vec = np.zeros(27, dtype=np.float64)
        vec[a] = 1.0
        vec[b] = 1.0
        for v in range(27):
            if v not in (a, b) and G27[a, v] == 1 and G27[b, v] == 1:
                vec[v] = -0.4
        U2_vecs[i] = math.sqrt(5.0 / 7.0) * (E1 @ vec)
    G2_mat = _dense_check((2.0 / 7.0) * np.ones((216, 216), dtype=np.float64) + U2_vecs @ U2_vecs.T)
    assert float(np.max(np.abs(np.diag(G2_mat) - 1.0))) < 1e-12
    max_compat_err_g2 = 0.0
    for i, (vm_i, fm_i) in enumerate(orbits_is["2"]):
        for j, (vm_j, _) in enumerate(orbits_is["2"]):
            if i != j and (vm_j & fm_i) == 0:
                max_compat_err_g2 = max(max_compat_err_g2, abs(float(G2_mat[i, j])))
    assert max_compat_err_g2 < 1e-12

    # 3. Build 324-orbital W(E_6) coherent algebra on I_{1..4} (2,043 vertices)
    sets_14 = {s: orbits_is[str(s)] for s in (1, 2, 3, 4)}
    vm_info: dict[int, tuple[int, int, tuple[int, ...]]] = {}
    rep_vm: dict[int, int] = {}
    stab: dict[int, list[tuple[int, ...]]] = {}
    for s in (1, 2, 3, 4):
        rep = sets_14[s][0][0]
        rep_vm[s] = rep
        stab[s] = [g for g in W if _apply_g_mask(g, rep) == rep]
        inv_found: dict[int, tuple[int, ...]] = {}
        for g in W:
            m = _apply_g_mask(g, rep)
            if m not in inv_found:
                ginv = [0] * 27
                for k in range(27):
                    ginv[g[k]] = k
                inv_found[m] = tuple(ginv)
                if len(inv_found) == len(sets_14[s]):
                    break
        for vm, fm in sets_14[s]:
            vm_info[vm] = (s, fm, inv_found[vm])

    orbitals = []
    orb_lookup: dict[tuple[int, int], int] = {}
    for s1 in (1, 2, 3, 4):
        for s2 in (1, 2, 3, 4):
            rem_set = {vm for vm, _ in sets_14[s2]}
            while rem_set:
                y0 = next(iter(rem_set))
                orb_id = len(orbitals)
                orb_elems = set()
                for g in stab[s1]:
                    ym = _apply_g_mask(g, y0)
                    if ym in rem_set:
                        rem_set.remove(ym)
                        orb_elems.add(ym)
                for ym in orb_elems:
                    orb_lookup[(s1, ym)] = orb_id
                nnz = len(sets_14[s1]) * len(orb_elems)
                is_diag = (s1 == s2 and y0 == rep_vm[s1])
                fm1 = vm_info[rep_vm[s1]][1]
                is_compat = (not is_diag) and ((y0 & fm1) == 0)
                orbitals.append(
                    {
                        "id": orb_id,
                        "s1": s1,
                        "s2": s2,
                        "y0": y0,
                        "row_deg": len(orb_elems),
                        "nnz": nnz,
                        "is_diag": is_diag,
                        "is_compat": is_compat,
                    }
                )
    d = len(orbitals)
    assert d == 324 <= DENSE_CAP

    trans_id = [0] * d
    for c, oc in enumerate(orbitals):
        s1, s2, y0 = oc["s1"], oc["s2"], oc["y0"]
        _, _, ginv = vm_info[y0]
        trans_id[c] = orb_lookup[(s2, _apply_g_mask(ginv, rep_vm[s1]))]

    P_mats = [np.zeros((d, d), dtype=np.int64) for _ in range(d)]
    for c, oc in enumerate(orbitals):
        s1, s2, y0 = oc["s1"], oc["s2"], oc["y0"]
        for s3 in (1, 2, 3, 4):
            for z_vm, _ in sets_14[s3]:
                a = orb_lookup[(s1, z_vm)]
                _, _, gz = vm_info[z_vm]
                b = orb_lookup[(s3, _apply_g_mask(gz, y0))]
                P_mats[a][c, b] += 1

    nnz_vec = np.array([oc["nnz"] for oc in orbitals], dtype=np.int64)
    L_mats = [_dense_check(P_mats[a].astype(np.float64) * np.sqrt(nnz_vec[:, None] / nnz_vec[None, :])) for a in range(d)]

    # Verify *-homomorphism associativity on sample triples
    for a_chk in (0, 5, 42, 120):
        for b_chk in (1, 17, 88, 210):
            lhs = L_mats[a_chk] @ L_mats[b_chk]
            rhs = np.zeros((d, d), dtype=np.float64)
            # (A_a A_b) = sum_c p_{ab}^c A_c -> check against P_mats[a][c, b_chk]?
            # Note P_mats[a][c, b] = p_{a, b}^c!
            for c_chk in range(d):
                if P_mats[a_chk][c_chk, b_chk] != 0:
                    rhs += float(P_mats[a_chk][c_chk, b_chk]) * L_mats[c_chk]
            assert float(np.max(np.abs(lhs - rhs))) < 1e-9

    # Extract <= 10x10 Wedderburn irreps
    rng = np.random.default_rng(115)
    R_sym = _dense_check(sum(rng.normal() * (L_mats[a] + L_mats[trans_id[a]]) for a in range(d)))
    C = _dense_check(sum((1.0 / float(orbitals[k]["nnz"])) * (L_mats[k] @ R_sym @ L_mats[trans_id[k]]) for k in range(d)))
    C = _dense_check(0.5 * (C + C.T))
    evals, U = np.linalg.eigh(C)
    blocks = []
    cur = [0]
    for i in range(1, d):
        if abs(evals[i] - evals[cur[-1]]) < 1e-6:
            cur.append(i)
        else:
            blocks.append(cur)
            cur = [i]
    blocks.append(cur)

    Q_irreps = []
    for b in blocks:
        m = int(round(math.sqrt(len(b))))
        assert m * m == len(b)
        U_b = U[:, b]
        Rb = _dense_check(0.5 * (U_b.T @ R_sym @ U_b + (U_b.T @ R_sym @ U_b).T))
        _, vecs_b = np.linalg.eigh(Rb)
        v0 = U_b @ vecs_b[:, 0]
        H_span = _dense_check(np.column_stack([L_mats[a] @ v0 for a in range(d)]))
        Uh, Sh, _ = np.linalg.svd(H_span, full_matrices=False)
        assert Sh[m - 1] > 1e-6 and (m == len(Sh) or Sh[m] < 1e-10)
        Q_irreps.append(_dense_check(Uh[:, :m]))

    sym_groups = []
    seen_a = set()
    for a in range(d):
        if a in seen_a:
            continue
        ta = trans_id[a]
        seen_a.add(a)
        seen_a.add(ta)
        sym_groups.append((a, ta))

    irr_sym = []
    for a, ta in sym_groups:
        M = L_mats[a] if a == ta else (L_mats[a] + L_mats[ta])
        irr_sym.append([_dense_check(0.5 * (Q.T @ M @ Q + (Q.T @ M @ Q).T)) for Q in Q_irreps])

    incomp_idx = [idx for idx, (a, ta) in enumerate(sym_groups) if not orbitals[a]["is_diag"] and not orbitals[a]["is_compat"]]

    # Solve Wedderburn-reduced SDP for u_fracs = {1: 31/50, 2: 1, 3: 5/4, 4: 3/2}
    u_fracs = {1: Fraction(31, 50), 2: Fraction(1, 1), 3: Fraction(5, 4), 4: Fraction(3, 2)}
    L_W = _dense_check(sum(float(u_fracs[oa["s1"]] * u_fracs[oa["s2"]]) * L_mats[a] for a, oa in enumerate(orbitals)))
    W_irr = [_dense_check(0.5 * (Q.T @ L_W @ Q + (Q.T @ L_W @ Q).T)) for Q in Q_irreps]
    z = cp.Variable(len(incomp_idx))
    t_var = cp.Variable()
    cons = []
    for r, Q in enumerate(Q_irreps):
        m = Q.shape[1]
        M_r = t_var * np.eye(m) - W_irr[r] + sum(z[k] * irr_sym[incomp_idx[k]][r] for k in range(len(incomp_idx)))
        cons.append(M_r >> 0 if m > 1 else M_r >= 0)
    prob = cp.Problem(cp.Minimize(t_var), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert abs(float(prob.value) - 3.5) < 1e-7

    # Cross-check with primal SDP in <= 10x10 irreps (dual-solver/primal-dual cross-check)
    act_idx = [idx for idx, (a, ta) in enumerate(sym_groups) if orbitals[a]["is_diag"] or orbitals[a]["is_compat"]]
    x_pr = cp.Variable(len(act_idx))
    tr_expr = 0
    obj_expr = 0
    cons_pr = []
    for k, idx in enumerate(act_idx):
        a, ta = sym_groups[idx]
        oa = orbitals[a]
        mult = oa["nnz"] if a == ta else 2 * oa["nnz"]
        if oa["is_diag"]:
            tr_expr = tr_expr + oa["nnz"] * x_pr[k]
        obj_expr = obj_expr + mult * float(u_fracs[oa["s1"]] * u_fracs[oa["s2"]]) * x_pr[k]
    for r, Q in enumerate(Q_irreps):
        m = Q.shape[1]
        B_expr = sum(x_pr[k] * irr_sym[act_idx[k]][r] for k in range(len(act_idx)))
        cons_pr.append(B_expr >> 0 if m > 1 else B_expr >= 0)
    cons_pr.append(tr_expr == 1.0)
    prob_pr = cp.Problem(cp.Maximize(obj_expr), cons_pr)
    prob_pr.solve(solver="SCS", eps=1e-9)
    assert abs(float(prob_pr.value) - 3.5) < 1e-6

    # Exact integer PSD certificate: D_z = 2^20, t_q = 7/2 + 1/1000 = 3501/1000
    D_z = 1 << 20
    z_ints = [int(round(float(v) * D_z)) for v in z.value]
    t_q = Fraction(7, 2) + Fraction(1, 1000)
    D_m = math.lcm(D_z, 2500, 16, 1000)
    m_int = [0] * d
    for a, oa in enumerate(orbitals):
        val = -Fraction(u_fracs[oa["s1"]] * u_fracs[oa["s2"]])
        if oa["is_diag"]:
            val += t_q
        m_int[a] = int(val * D_m)
    for k, idx in enumerate(incomp_idx):
        a, ta = sym_groups[idx]
        add_v = (z_ints[k] * D_m) // D_z
        m_int[a] += add_v
        if ta != a:
            m_int[ta] += add_v

    lcm_nnz = 1
    for n_val in nnz_vec:
        lcm_nnz = math.lcm(lcm_nnz, int(n_val))
    assert lcm_nnz == 51840

    P_M = np.zeros((d, d), dtype=np.int64)
    for a in range(d):
        if m_int[a] != 0:
            P_M += m_int[a] * P_mats[a]
    scale_col = lcm_nnz // nnz_vec
    H_int = P_M * scale_col[None, :]
    assert np.array_equal(H_int, H_int.T)

    H_f64 = _dense_check(H_int.astype(np.float64) / float(D_m * lcm_nnz))
    ev_H, V_H = np.linalg.eigh(H_f64)
    assert ev_H[0] > 0.0

    S_L = 1 << 18
    H_inv_half = _dense_check((V_H / np.sqrt(ev_H)) @ V_H.T)
    H_half = _dense_check((V_H * np.sqrt(ev_H)) @ V_H.T)
    L_int = np.rint(H_inv_half * S_L).astype(np.int64)
    S_int = np.rint(H_half * S_L).astype(np.int64)

    prod_LS = L_int.astype(object) @ S_int.astype(object)
    err_mat = (S_L * S_L) * np.eye(d, dtype=object) - prod_LS
    max_row_err = max(sum(abs(int(x)) for x in err_mat[i]) for i in range(d))
    neumann_ratio = max_row_err / float(S_L * S_L)
    assert max_row_err < S_L * S_L

    P_int = L_int.T.astype(object) @ H_int.astype(object) @ L_int.astype(object)
    min_margin = min(int(P_int[i, i]) - sum(abs(int(P_int[i, j])) for j in range(d) if j != i) for i in range(d))
    assert min_margin > 0

    # Compute exact extended inequality coefficients (multiplying by 2)
    # 2 * t_q = 7.002 => 25 * 2 * t_q = 175.05
    # alpha_1^2 = u_1^2 / t_q => for 5e: 2 * t_q * (1 - alpha_1^2) = 2*t_q - 2*u_1^2
    c1 = 2 * (u_fracs[1] ** 2)       # 961 / 1250 = 0.7688
    c2 = 2 * (u_fracs[2] ** 2)       # 2
    c3 = 2 * (u_fracs[3] ** 2)       # 25 / 8 = 3.125
    c4 = 2 * (u_fracs[4] ** 2)       # 9 / 2 = 4.5
    c5e = 2 * t_q - c1               # 15583 / 2500 = 6.2332
    c5m6 = 2 * t_q                   # 3501 / 500 = 7.002
    rhs_total = 25 * 2 * t_q         # 3501 / 20 = 175.05

    # Verify unconditional <= 174 for n_1 = 0:
    assert rhs_total < 175 + min(c3 - 3, c4 - 4, c5e - 5, c5m6 - 6)
    assert 2 * math.floor(float(rhs_total) / 2.0) == 174
    # Verify n_1 >= 5 for |I| >= 176:
    min_n1_for_176 = math.ceil(float((176 - rhs_total) / (1 - c1)))
    assert min_n1_for_176 == 5

    t31 = {
        "G27_IS_census": {str(k): v for k, v in is_counts.items()},
        "G27_5IS_split": {"extendable": 432, "maximal": 216},
        "compat_degree_matrix": compat_deg_matrix,
        "remainder_graphs": rem_profiles,
        "E1_21dim_I2_max_compat_err": max_compat_err_g2,
    }
    t32 = {
        "coherent_algebra_dim": d,
        "wedderburn_irrep_dims": [int(Q.shape[1]) for Q in Q_irreps],
        "sdp_primal_t_star": float(prob_pr.value),
        "sdp_dual_t_star": float(prob.value),
        "u_weights_exact": {str(k): f"{v.numerator}/{v.denominator}" for k, v in u_fracs.items()},
        "t_q_exact": f"{t_q.numerator}/{t_q.denominator}",
        "D_z": D_z,
        "D_m": D_m,
        "lcm_nnz": lcm_nnz,
        "H_f64_min_eig": float(ev_H[0]),
        "neumann_S_L": S_L,
        "neumann_ratio": round(neumann_ratio, 8),
        "exact_int_gershgorin_min_margin_digits": len(str(min_margin)),
        "exact_int_gershgorin_positive": True,
        "inequality_coeffs_exact": {
            "c1": f"{c1.numerator}/{c1.denominator}",
            "c2": f"{c2.numerator}/{c2.denominator}",
            "c3": f"{c3.numerator}/{c3.denominator}",
            "c4": f"{c4.numerator}/{c4.denominator}",
            "c5e": f"{c5e.numerator}/{c5e.denominator}",
            "c5m6": f"{c5m6.numerator}/{c5m6.denominator}",
            "rhs": f"{rhs_total.numerator}/{rhs_total.denominator}",
        },
        "n1_eq_0_exact_cap": 174,
        "min_n1_for_176": min_n1_for_176,
    }
    return t31, t32


# =============================================================================
# M115.T3.3 & M115.T3.4 — Quotient/Fiber Bounds & Non-Subgroup 1-Set Witnesses
# =============================================================================


def _verify_c5_k_g27_sparse(pts: list[list[int]], k: int, G27: np.ndarray) -> None:
    seen = set()
    for p in pts:
        assert len(p) == k + 1
        t = tuple(p)
        assert t not in seen
        seen.add(t)
    for i in range(len(pts)):
        p1 = pts[i]
        for j in range(i + 1, len(pts)):
            p2 = pts[j]
            if all(min((p1[m] - p2[m]) % 5, (p2[m] - p1[m]) % 5) <= 1 for m in range(k)):
                assert p1[k] != p2[k] and G27[p1[k], p2[k]] == 0


def verify_quotients_lp_and_witnesses() -> tuple[dict, dict, dict]:
    verts, G27 = build_g27()
    tris27 = [c for c in itertools.combinations(range(27), 3) if G27[c[0], c[1]] and G27[c[0], c[2]] and G27[c[1], c[2]]]
    cnb27 = [sum((1 << u) for u in range(27) if u == v or G27[v, u]) for v in range(27)]

    # 1. C_5^2 -> bar{G_27} optimal 25-vertex 1-set MILP
    idx_map2 = {(x, y, g): (x * 5 + y) * 27 + g for x in range(5) for y in range(5) for g in range(27)}
    rows2 = []
    for u in range(25):
        rows2.append([u * 27 + g for g in range(27)])
    for x in range(5):
        for y in range(5):
            box = [(x, y), ((x + 1) % 5, y), (x, (y + 1) % 5), ((x + 1) % 5, (y + 1) % 5)]
            for tri in tris27:
                rows2.append([idx_map2[(bx, by, g)] for (bx, by) in box for g in tri])
    M2 = lil_matrix((len(rows2), 675), dtype=float)
    for r, cols in enumerate(rows2):
        for c in cols:
            M2[r, c] = 1.0
    res2 = milp(-np.ones(675), integrality=np.ones(675), bounds=Bounds(0, 1), constraints=LinearConstraint(M2.tocsc(), -np.inf, 1.0))
    assert res2.status == 0 and round(-float(res2.fun)) == 25
    w25_c52_1set = []
    for x in range(5):
        for y in range(5):
            for g in range(27):
                if res2.x[idx_map2[(x, y, g)]] > 0.5:
                    w25_c52_1set.append([x, y, g])
    assert len(w25_c52_1set) == 25
    _verify_c5_k_g27_sparse(w25_c52_1set, 2, G27)

    # 2. C_5^2 x G_27 Orbit 7 (>= 32) infeasibility & LP bound 32.5
    v_idx = {v: i for i, v in enumerate(verts)}
    W = _build_we6(verts, G27)
    stab0 = [g for g in W if g[0] == 0]
    c5_stab = [(sx, sy, sw) for sx in (1, -1) for sy in (1, -1) for sw in (False, True)]

    def c5_adj(a: int, b: int) -> bool:
        return min((a - b) % 5, (b - a) % 5) <= 1

    non_nb = [
        (x, y, g)
        for x in range(5)
        for y in range(5)
        for g in range(27)
        if not (c5_adj(x, 0) and c5_adj(y, 0) and (g == 0 or G27[0, g] == 1))
    ]
    rem = set(non_nb)
    orbits_2 = []
    while rem:
        u0 = next(iter(rem))
        orb = set()
        for g in stab0:
            g_u = g[u0[2]]
            for sx, sy, sw in c5_stab:
                nx = (sx * u0[0]) % 5
                ny = (sy * u0[1]) % 5
                if sw:
                    nx, ny = ny, nx
                pt = (nx, ny, g_u)
                if pt in rem:
                    rem.remove(pt)
                    orb.add(pt)
        orbits_2.append(sorted(orb))
    orbits_2.sort(key=len)
    assert [len(o) for o in orbits_2] == [4, 4, 8, 16, 40, 40, 64, 64, 64, 64, 80, 128]

    closed_32_orbits = []
    for k in (7, 8, 9, 10, 11):
        rep = orbits_2[k][0]
        excl = set()
        for j in range(k):
            excl.update(orbits_2[j])
        rx, ry, rg = rep
        allowed = [
            v
            for v in non_nb
            if v not in excl
            and v != rep
            and not (c5_adj(v[0], rx) and c5_adj(v[1], ry) and (v[2] == rg or G27[rg, v[2]] == 1))
        ]
        idx_map_o = {v: i for i, v in enumerate(allowed)}
        rows_o, rhs_o = [], []
        for x in range(5):
            for y in range(5):
                box = [(x, y), ((x + 1) % 5, y), (x, (y + 1) % 5), ((x + 1) % 5, (y + 1) % 5)]
                for tri in tris27:
                    cols = [idx_map_o[(bx, by, g)] for (bx, by) in box for g in tri if (bx, by, g) in idx_map_o]
                    if len(cols) >= 2:
                        rows_o.append(cols)
                        rhs_o.append(1.0)
                cols_g = [idx_map_o[(bx, by, g)] for (bx, by) in box for g in range(27) if (bx, by, g) in idx_map_o]
                used = (1 if (0, 0) in box else 0) + (1 if (rx, ry) in box else 0)
                if len(cols_g) > 6 - used:
                    rows_o.append(cols_g)
                    rhs_o.append(float(6 - used))
        for y in range(5):
            cols = [idx_map_o[(x, (y + dy) % 5, g)] for x in range(5) for dy in (0, 1) for g in range(27) if (x, (y + dy) % 5, g) in idx_map_o]
            used = (1 if 0 in (y, (y + 1) % 5) else 0) + (1 if ry in (y, (y + 1) % 5) else 0)
            if len(cols) > 13 - used:
                rows_o.append(cols)
                rhs_o.append(float(13 - used))
            for tri in tris27:
                cols_t = [idx_map_o[(x, y, g)] for x in range(5) for g in tri if (x, y, g) in idx_map_o]
                u_t = (1 if (y == 0 and 0 in tri) else 0) + (1 if (y == ry and rg in tri) else 0)
                if len(cols_t) > 2 - u_t:
                    rows_o.append(cols_t)
                    rhs_o.append(float(2 - u_t))
        for x in range(5):
            cols = [idx_map_o[((x + dx) % 5, y, g)] for y in range(5) for dx in (0, 1) for g in range(27) if ((x + dx) % 5, y, g) in idx_map_o]
            used = (1 if 0 in (x, (x + 1) % 5) else 0) + (1 if rx in (x, (x + 1) % 5) else 0)
            if len(cols) > 13 - used:
                rows_o.append(cols)
                rhs_o.append(float(13 - used))
            for tri in tris27:
                cols_t = [idx_map_o[(x, y, g)] for y in range(5) for g in tri if (x, y, g) in idx_map_o]
                u_t = (1 if (x == 0 and 0 in tri) else 0) + (1 if (x == rx and rg in tri) else 0)
                if len(cols_t) > 2 - u_t:
                    rows_o.append(cols_t)
                    rhs_o.append(float(2 - u_t))
        Mo = lil_matrix((len(rows_o) + 1, len(allowed)), dtype=float)
        for r, cols in enumerate(rows_o):
            for c in cols:
                Mo[r, c] = 1.0
        for c in range(len(allowed)):
            Mo[len(rows_o), c] = -1.0
        rhs_o.append(-30.0)
        res_o = milp(
            -np.ones(len(allowed)),
            integrality=np.ones(len(allowed)),
            bounds=Bounds(0, 1),
            constraints=LinearConstraint(Mo.tocsc(), -np.inf, np.array(rhs_o)),
        )
        assert res_o.status == 2  # Infeasible for >= 32!
        closed_32_orbits.append(k)

    # 3. Classify all 116 order-5 IS subgroups H_5 <= Z_5^4 & build deg=70, 72 30v 1-set lifts -> 150v
    verts54 = list(itertools.product(range(5), repeat=4))
    idx54 = {v: i for i, v in enumerate(verts54)}

    def is_adj54(u: tuple[int, ...], v: tuple[int, ...]) -> bool:
        return u != v and all(min((u[k] - v[k]) % 5, (v[k] - u[k]) % 5) <= 1 for k in range(4))

    seen_h5 = set()
    h5_classes: Counter = Counter()
    reps_q: dict[int, tuple[tuple[int, ...], list[tuple[int, ...]], list[set[int]]]] = {}
    for v in verts54:
        if v == (0, 0, 0, 0) or v in seen_h5:
            continue
        H = [tuple((t * v[k]) % 5 for k in range(4)) for t in range(5)]
        for h in H:
            seen_h5.add(h)
        if all(not is_adj54((0, 0, 0, 0), h) for h in H if h != (0, 0, 0, 0)):
            cosets = sorted({min(tuple((u[k] + h[k]) % 5 for k in range(4)) for h in H) for u in verts54})
            c_idx = {c: i for i, c in enumerate(cosets)}
            adj_q = [set() for _ in range(125)]
            for i, c in enumerate(cosets):
                for d in itertools.product((-1, 0, 1), repeat=4):
                    if d == (0, 0, 0, 0):
                        continue
                    u = tuple((c[k] + d[k]) % 5 for k in range(4))
                    j = c_idx[min(tuple((u[k] + h[k]) % 5 for k in range(4)) for h in H)]
                    if i != j:
                        adj_q[i].add(j)
            deg = len(adj_q[0])
            h5_classes[deg] += 1
            if deg not in reps_q:
                reps_q[deg] = (v, cosets, adj_q)
    assert sum(h5_classes.values()) == 116
    assert dict(h5_classes) == {44: 12, 62: 48, 70: 32, 72: 24}

    # Verify alpha(Q_125) = 5 for all 4 quotient types
    alpha_q125 = {}
    for deg, (_, _, adj_q) in sorted(reps_q.items()):
        edges_q = [(i, j) for i in range(125) for j in adj_q[i] if i < j]
        Aq = lil_matrix((len(edges_q), 125), dtype=float)
        for r, (i, j) in enumerate(edges_q):
            Aq[r, i] = 1.0
            Aq[r, j] = 1.0
        rq = milp(-np.ones(125), integrality=np.ones(125), bounds=Bounds(0, 1), constraints=LinearConstraint(Aq.tocsc(), -np.inf, 1.0))
        assert rq.status == 0
        alpha_q125[str(deg)] = round(-float(rq.fun))
        assert alpha_q125[str(deg)] == 5

    # Combined 625-fiber LP (K_16<=6, C_5^2 x K_4 <= 32, C_5 x K_8 <= 13, weighted Lovasz <= 175.05)
    sizes_w = [1, 2, 3, 4, 5, 6]
    rows_lp, rhs_lp = [], []
    for u in range(625):
        rows_lp.append(([6 * u + t for t in range(6)], [1.0] * 6))
        rhs_lp.append(1.0)
    for base in verts54:
        box = [idx54[tuple((base[k] + d[k]) % 5 for k in range(4))] for d in itertools.product((0, 1), repeat=4)]
        rows_lp.append(([6 * u + t for u in box for t in range(6)], [float(s) for _ in box for s in sizes_w]))
        rhs_lp.append(6.0)
    for c1, c2 in itertools.combinations(range(4), 2):
        other = [k for k in range(4) if k not in (c1, c2)]
        for b1 in range(5):
            for b2 in range(5):
                strip = []
                for d1 in (0, 1):
                    for d2 in (0, 1):
                        for o1 in range(5):
                            for o2 in range(5):
                                vec = [0] * 4
                                vec[c1] = (b1 + d1) % 5
                                vec[c2] = (b2 + d2) % 5
                                vec[other[0]] = o1
                                vec[other[1]] = o2
                                strip.append(idx54[tuple(vec)])
                rows_lp.append(([6 * u + t for u in strip for t in range(6)], [float(s) for _ in strip for s in sizes_w]))
                rhs_lp.append(32.0)
    for c_ax in range(4):
        other = [k for k in range(4) if k != c_ax]
        for b0 in range(5):
            for b1 in range(5):
                for b2 in range(5):
                    strip = []
                    for x in range(5):
                        for d0 in (0, 1):
                            for d1 in (0, 1):
                                for d2 in (0, 1):
                                    vec = [0] * 4
                                    vec[c_ax] = x
                                    vec[other[0]] = (b0 + d0) % 5
                                    vec[other[1]] = (b1 + d1) % 5
                                    vec[other[2]] = (b2 + d2) % 5
                                    strip.append(idx54[tuple(vec)])
                    rows_lp.append(([6 * u + t for u in strip for t in range(6)], [float(s) for _ in strip for s in sizes_w]))
                    rhs_lp.append(13.0)
    lw_w = [961.0 / 1250.0, 2.0, 3.125, 4.5, 15583.0 / 2500.0, 7.002]
    rows_lp.append(([6 * u + t for u in range(625) for t in range(6)], lw_w * 625))
    rhs_lp.append(175.05)

    M_lp = lil_matrix((len(rows_lp), 3750), dtype=float)
    for r, (cols, vals) in enumerate(rows_lp):
        for c, val in zip(cols, vals):
            M_lp[r, c] = val
    obj_lp = np.array([-float(s) for _ in range(625) for s in sizes_w], dtype=float)
    res_lp = linprog(obj_lp, A_ub=M_lp.tocsc(), b_ub=np.array(rhs_lp), bounds=(0, 1), method="highs")
    assert res_lp.status == 0
    combined_lp_ub = -float(res_lp.fun)
    assert abs(combined_lp_ub - 200.0) < 1e-6
    sol_lp_ns = [round(float(x), 3) for x in res_lp.x.reshape(625, 6).sum(axis=0)]

    # 4. Find & verify pure 1-set 30v codes on Q_125 (deg=70, deg=72) -> lift 5x to 150v in C5^4 x G27
    lifted_1set_witnesses = {}
    for deg_target in (70, 72):
        v_dir, cosets, adj_q = reps_q[deg_target]
        rng = random.Random(1150 + deg_target)
        best_q = 0
        best_col: list[int] = []
        for _ in range(30):
            col = [-1] * 125
            order = list(range(125))
            rng.shuffle(order)
            for u in order:
                forb = 0
                for w in adj_q[u]:
                    if col[w] != -1:
                        forb |= cnb27[col[w]]
                avail = [g for g in range(27) if not ((forb >> g) & 1)]
                if avail:
                    col[u] = rng.choice(avail)
            for _ in range(4000):
                u = rng.randrange(125)
                if col[u] != -1:
                    continue
                blockers = [0] * 27
                bu = [[] for _ in range(27)]
                for w in adj_q[u]:
                    if col[w] != -1:
                        m = cnb27[col[w]]
                        for g in range(27):
                            if (m >> g) & 1:
                                blockers[g] += 1
                                bu[g].append(w)
                mb = min(blockers)
                if mb == 0:
                    col[u] = blockers.index(0)
                elif mb == 1:
                    g = blockers.index(1)
                    w_old = bu[g][0]
                    col[w_old] = -1
                    col[u] = g
                    forb = 0
                    for z in adj_q[w_old]:
                        if col[z] != -1:
                            forb |= cnb27[col[z]]
                    avail = [gg for gg in range(27) if not ((forb >> gg) & 1)]
                    if avail:
                        col[w_old] = rng.choice(avail)
            sz = sum(1 for c in col if c != -1)
            if sz > best_q:
                best_q = sz
                best_col = list(col)
            if best_q == 30:
                break
        assert best_q == 30
        H = [tuple((t * v_dir[k]) % 5 for k in range(4)) for t in range(5)]
        w_pts = []
        for i, c in enumerate(cosets):
            if best_col[i] != -1:
                g = best_col[i]
                for h in H:
                    u = tuple((c[k] + h[k]) % 5 for k in range(4))
                    w_pts.append([u[0], u[1], u[2], u[3], g])
        assert len(w_pts) == 150
        _verify_c5_k_g27_sparse(w_pts, 4, G27)
        # Verify strictly 1-set per fiber!
        fib_counts = Counter(tuple(p[:4]) for p in w_pts)
        assert all(cnt == 1 for cnt in fib_counts.values()) and len(fib_counts) == 150
        lifted_1set_witnesses[f"c5_4_x_g27_150_1set_deg{deg_target}"] = {
            "graph": "C5^4 x G27",
            "vertices": sorted(w_pts),
            "moduli": [5, 5, 5, 5, 27],
            "H5_generator": list(v_dir),
            "quotient_deg": deg_target,
            "fiber_profile": {"n_1": 150},
        }

    # Verify mixed 13v (C5 x G27) and 150v 6-set / 2-set controls + quick mixed LNS check
    i6 = [c for c in itertools.combinations(range(27), 6) if all(G27[c[i], c[j]] == 0 for i in range(6) for j in range(i + 1, 6))][0]
    kf4 = c5_nonlinear_keyed_flat_4d()
    w150_6set = [[u[0], u[1], u[2], u[3], g] for u in kf4 for g in i6]
    _verify_c5_k_g27_sparse(w150_6set, 4, G27)

    rows5 = []
    for x in range(5):
        for tri in tris27:
            rows5.append([x * 27 + g for g in tri] + [((x + 1) % 5) * 27 + g for g in tri])
    M5 = lil_matrix((len(rows5), 135), dtype=float)
    for r, cols in enumerate(rows5):
        for c in cols:
            M5[r, c] = 1.0
    res5 = milp(-np.ones(135), integrality=np.ones(135), bounds=Bounds(0, 1), constraints=LinearConstraint(M5.tocsc(), -np.inf, 1.0))
    x5 = np.round(res5.x).astype(int).reshape(5, 27)
    assert int(x5.sum()) == 13
    w13 = [[int(x), int(g)] for x in range(5) for g in range(27) if x5[x, g] == 1]
    _verify_c5_k_g27_sparse(w13, 1, G27)

    # Quick mixed LNS saturation check starting from 150v 1-set (deg=70)
    adj54 = [[] for _ in range(625)]
    for i, u in enumerate(verts54):
        for d in itertools.product((-1, 0, 1), repeat=4):
            if d == (0, 0, 0, 0):
                continue
            adj54[i].append(idx54[tuple((u[k] + d[k]) % 5 for k in range(4))])
    boxes54 = [[idx54[tuple((base[k] + d[k]) % 5 for k in range(4))] for d in itertools.product((0, 1), repeat=4)] for base in verts54]
    sol_lns = {(idx54[tuple(p[:4])], p[4]) for p in lifted_1set_witnesses["c5_4_x_g27_150_1set_deg70"]["vertices"]}
    rng_lns = random.Random(115)
    for _ in range(15):
        center = rng_lns.randrange(625)
        cands = [center] + adj54[center]
        rng_lns.shuffle(cands)
        free_fibs = sorted(cands[:22])
        free_set = set(free_fibs)
        blocked = set()
        for fu, fg in sol_lns:
            if fu not in free_set:
                for w in adj54[fu]:
                    if w in free_set:
                        for g in range(27):
                            if g == fg or G27[fg, g]:
                                blocked.add((w, g))
        vars_list = [(u, g) for u in free_fibs for g in range(27) if (u, g) not in blocked]
        if not vars_list or len(vars_list) > 500:
            continue
        vmap = {ug: i for i, ug in enumerate(vars_list)}
        rows_m = []
        for box in boxes54:
            bf = [u for u in box if u in free_set]
            if not bf:
                continue
            for tri in tris27:
                cols = [vmap[(u, g)] for u in bf for g in tri if (u, g) in vmap]
                if len(cols) >= 2:
                    rows_m.append(cols)
        if not rows_m:
            continue
        Mm = lil_matrix((len(rows_m), len(vars_list)), dtype=float)
        for r, cols in enumerate(rows_m):
            for c in cols:
                Mm[r, c] = 1.0
        rm = milp(-np.ones(len(vars_list)), integrality=np.ones(len(vars_list)), bounds=Bounds(0, 1), constraints=LinearConstraint(Mm.tocsc(), -np.inf, 1.0), options={"time_limit": 1.0})
        if rm.x is not None:
            cand = {x for x in sol_lns if x[0] not in free_set} | {vars_list[i] for i, val in enumerate(rm.x) if val > 0.5}
            if len(cand) > len(sol_lns):
                sol_lns = cand
    assert len(sol_lns) == 150

    t33 = {
        "c5_2_to_bar_g27_max_1set": 25,
        "c5_2_x_g27_orbits_closed_for_32": closed_32_orbits,
        "order5_IS_subgroups_total": 116,
        "order5_quotient_deg_classes": {str(k): v for k, v in sorted(h5_classes.items())},
        "alpha_Q125_all_classes": alpha_q125,
        "combined_625_fiber_LP_UB": round(combined_lp_ub, 6),
        "combined_LP_fiber_totals": sol_lp_ns,
    }
    t34 = {
        "pure_1set_deg70_size": 150,
        "pure_1set_deg72_size": 150,
        "mixed_lns_best": len(sol_lns),
        "C5_x_G27_alpha_exact": 13,
        "C5_x_G27_fiber_sizes": [int(s) for s in x5.sum(axis=1)],
        "remaining_opus_thm_a_window": [150, 200],
        "remaining_window_structural_constraint": "Any >= 176 counterexample must have n_1 >= 5 (and n_1 >= 1 for >= 175)",
    }
    witnesses = {
        "c5_g27_alpha13_mixed": {"graph": "C5 x G27", "vertices": w13, "moduli": [5, 27]},
        "c5_2_x_g27_25_1set": {"graph": "C5^2 x G27", "vertices": w25_c52_1set, "moduli": [5, 5, 27]},
        "c5_4_x_g27_150_6set": {"graph": "C5^4 x G27", "vertices": w150_6set, "moduli": [5, 5, 5, 5, 27]},
    }
    witnesses.update(lifted_1set_witnesses)
    return t33, t34, witnesses


def main() -> int:
    cal, cal_witnesses = verify_a3_calibration_gauntlet()
    kernel_res = verify_spectral_kernel()
    t31, t32 = verify_g27_compatibility_and_coherent_psd()
    t33, t34, t_witnesses = verify_quotients_lp_and_witnesses()

    witnesses = {}
    witnesses.update(cal_witnesses)
    witnesses.update(t_witnesses)

    claims = [
        {
            "id": "M115.T3.1",
            "rigor": "computer-assisted (exact arithmetic)",
            "verified": True,
            "summary": (
                "Exact G27 IS census {0:1, 1:27, 2:216, 3:720, 4:1080, 5:648 (432 extendable + 216 maximal), 6:72}, "
                "cross-size compatibility degree matrix across all 7 W(E6) orbits, remainder graphs (Clebsch, Petersen, C6, P3, K1), "
                "exact Berkowitz/CRT/Sturm spectral kernel (C5, C7, rk(I-G27)=7, rk(I-Clebsch)=6, C7^2), and exact 21D E1 vector "
                "representation for I2 (< 1e-12 compatibility residual)."
            ),
        },
        {
            "id": "M115.T3.2",
            "rigor": "proved (written proof, independently reviewed)",
            "verified": True,
            "summary": (
                "Unconditional <= 174 < 175 closure for ALL n1 = 0 mixed-size {2,3,4,5,6} codes on C5^{box 4} x G27 and global n1 >= 5 "
                "necessity theorem for >= 176: via W(E6) coherent algebra (324 orbitals on I_{1..4}, <= 10x10 Wedderburn irreps) + "
                "exact integer PSD certificate (H_int symmetric, Neumann invertibility 0.617 < 1, L_int^T H_int L_int strictly diagonally "
                "dominant with >2e24 margin) + zero-overhead Hilbert extension to {5e, 5m, 6}, proving "
                "(961/1250)*n1 + 2*n2 + (25/8)*n3 + (9/2)*n4 + (15583/2500)*n5e + (3501/500)*(n5m+n6) <= 175.05."
            ),
        },
        {
            "id": "M115.T3.3",
            "rigor": "computer-assisted (exact arithmetic)",
            "verified": True,
            "summary": (
                "Structure & LP/MILP bounds on C5^{box 2} x G27 and C5^{box 4} / H5 quotients: certified optimal 25-vertex 1-set homomorphism "
                "C5^2 -> bar{G27}, closed Orbits 7..11 of C5^2 x G27 for >= 32, classified all 116 order-5 IS subgroups H5 into 4 classes "
                "(deg 44:12, 62:48, 70:32, 72:24; all alpha(Q125)=5), and evaluated combined 625-fiber LP (K16<=6, C5^2xK4<=32, C5xK8<=13, "
                "weighted Lovasz <= 175.05) = 200.0 (isolating fractional n1=162.034 as sole obstruction below 200)."
            ),
        },
        {
            "id": "M115.T3.4",
            "rigor": "computer-assisted (exact arithmetic)",
            "verified": True,
            "summary": (
                "Discovered and verified new non-subgroup pure 1-set codes of size 150 (n1 = 150, zero conflicts) on C5^{box 4} x G27 "
                "lifted from 30-vertex 1-sets on 125-vertex quotients deg=70 (H5=<(1,1,1,2)>) and deg=72 (H5=<(1,1,2,2)>), alongside "
                "150v 6-set and 13v [2,3,3,1,4] witnesses; sparse HiGHS LNS saturates at 150."
            ),
        },
        {
            "id": "M115.T3.5",
            "rigor": "computer-assisted (exact arithmetic)",
            "verified": True,
            "summary": (
                "Full A3 Calibration Gauntlet & dual-solver verification passed single-threaded under -B -W error with dense float64 cap N <= 500."
            ),
        },
    ]

    for c in claims:
        assert c["rigor"] in CANONICAL_RIGOR_LABELS

    out = {
        "status": "PASS",
        "track": "Track 3",
        "baseline_commit": BASELINE_COMMIT,
        "calibration_controls": cal,
        "claims": claims,
        "results": {
            "exact_spectral_kernel": kernel_res,
            "g27_compatibility_and_E1": t31,
            "coherent_algebra_exact_psd_and_mixed_closure": t32,
            "quotients_and_fiber_lp": t33,
            "sparse_search_and_witnesses": t34,
            "witnesses": witnesses,
        },
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(out, indent=2, allow_nan=False) + "\n"
    json.loads(text, parse_constant=_reject_nonfinite)
    OUT_JSON.write_text(text, encoding="utf-8")
    print(json.dumps({"status": "PASS", "out_json": str(OUT_JSON), "claims_verified": len(claims)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
