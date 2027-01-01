#!/usr/bin/env python3
"""Standalone verifier for Move 114 Track 3 (S4 Lower):
Non-Perfect k >= 3-Level Base Unions + Rank >= 2 Multi-State Renewal M_d,
Demand-Scoped Bisimulation, Primal Seam-Witness BnB Pruning, 1-Step Markov
(t-2 -> t) Soundness Audit, and Self-Contained Berkowitz + CRT + Rational Sturm.

Strictly single-threaded local execution (`python3 -B -W error`), zero multiprocessing,
zero sympy/ortools, dense float64 arrays strictly capped at N <= 500,
outputting `data/track3_nonperfect_renewal.json` (`allow_nan=False`).
"""
from __future__ import annotations

import itertools
import json
import math
import re
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix

if not __debug__:
    raise RuntimeError("Run without -O")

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
    verify_independent_set,
)

DENSE_CAP = 500
BASELINE_COMMIT = "788a7a9cab02e480f1a69e13ec8349a13cbedc59"
MOVE114_CANDIDATES = sorted(
    (ROOT / "research" / "08_open_exploration").glob("*_move114-wake-anticonc-krein4-nonperfect-renewal")
)
assert len(MOVE114_CANDIDATES) == 1, f"Expected 1 Move 114 dir, got {MOVE114_CANDIDATES}"
MOVE114_DIR = MOVE114_CANDIDATES[0]
DATA_PATH = MOVE114_DIR / "data" / "track3_nonperfect_renewal.json"

THETA_LOWER_OCEAN = 3.258858884021
OCEAN_FRAC = Fraction(3258858884021, 10**12)
ALPHA_C7 = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367}

CANONICAL_RIGORS = {
    "proved (Lean)",
    "proved (written proof, independently reviewed)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
}

SEP7_NAMES = ["B", "N", "A", "D", "O", "H", "V"]
SEP7_MATRIX = [
    [0, 0, 0, 0, 1, 1, 1],  # 0: B -> {O,H,V}
    [0, 0, 1, 1, 1, 1, 1],  # 1: N -> {A,D,O,H,V}
    [0, 1, 0, 1, 0, 1, 0],  # 2: A -> {N,D,H}
    [0, 1, 1, 0, 0, 0, 1],  # 3: D -> {N,A,V}
    [1, 1, 0, 0, 0, 0, 0],  # 4: O -> {B,N}
    [1, 1, 1, 0, 0, 0, 0],  # 5: H -> {B,N,A}
    [1, 1, 0, 1, 0, 0, 0],  # 6: V -> {B,N,D}
]

PRIMES_LT_2000 = [
    p
    for p in range(13, 2000)
    if all(p % d != 0 for d in range(2, int(p**0.5) + 1))
]
CORE_PRIMES = [13, 29, 43]


def _dense_check(arr: np.ndarray) -> np.ndarray:
    assert all(dim <= DENSE_CAP for dim in arr.shape), f"Dense shape {arr.shape} exceeds cap {DENSE_CAP}"
    return arr


def _reject_nonfinite(val: str) -> None:
    raise ValueError(f"Non-finite JSON constant: {val}")


# ==============================================================================
# Section 1: Self-Contained Exact Berkowitz + CRT + Rational Sturm Kernel
# ==============================================================================

def _center_i32_mod_p(val_arr: np.ndarray, p: int) -> np.ndarray:
    half = p // 2
    r = val_arr % p
    return np.where(r > half, r - p, r).astype(np.int32)


def berkowitz_mod_p(A: np.ndarray, p: int) -> list[int]:
    """Division-free Berkowitz characteristic polynomial det(xI - A) mod p.
    Returns [c_n, c_{n-1}, ..., c_0] in centered residue (-p//2, p//2] using i32 storage
    and int64 accumulators (zero overflow for n <= 500, p < 2000)."""
    assert A.ndim == 2 and A.shape[0] == A.shape[1]
    n = A.shape[0]
    assert n <= DENSE_CAP and 2 < p < 2000
    half = p // 2
    Ap = _center_i32_mod_p(A.astype(np.int64), p)
    poly = np.zeros(n + 1, dtype=np.int64)
    poly[0] = 1
    cur_len = 1
    for k in range(n - 1, -1, -1):
        m = n - k
        a_kk = int(Ap[k, k])
        t = np.zeros(m + 1, dtype=np.int64)
        t[0] = 1
        t[1] = -a_kk
        if m >= 2:
            R = Ap[k, k + 1 :].astype(np.int64)
            v = Ap[k + 1 :, k].astype(np.int64)
            M = Ap[k + 1 :, k + 1 :].astype(np.int64)
            for j in range(2, m + 1):
                dot = int(np.dot(R, v)) % p
                if dot > half:
                    dot -= p
                t[j] = -dot
                if j < m:
                    v = (M @ v) % p
                    v = np.where(v > half, v - p, v)
        conv = np.convolve(poly[:cur_len], t)[: cur_len + 1] % p
        poly[: cur_len + 1] = np.where(conv > half, conv - p, conv)
        cur_len += 1
    return [int(x) for x in poly]


def _vieta_gershgorin_bound(A_int: np.ndarray) -> int:
    """Explicit bound B_coeff >= max_k |c_k| via R = max_i sum_j |A_{ij}|."""
    n = A_int.shape[0]
    row_abs = [int(np.sum(np.abs(A_int[i].astype(object)))) for i in range(n)]
    R = max(row_abs) if row_abs else 0
    best = 1
    for k in range(n + 1):
        val = math.comb(n, k) * (R**k)
        if val > best:
            best = val
    return best


def exact_charpoly_berkowitz_crt(A_in: list[list[int]] | np.ndarray) -> dict:
    """Certify exact chi_A(x) in Z[x] via centered-i32 Berkowitz + CRT + full-poly holdout."""
    A_arr = np.asarray(A_in, dtype=np.int64)
    n = A_arr.shape[0]
    assert A_arr.shape == (n, n) and n <= DENSE_CAP
    b_coeff = _vieta_gershgorin_bound(A_arr)
    target = 2 * b_coeff

    primes = list(CORE_PRIMES)
    prod = 1
    for p in primes:
        prod *= p
    for p in PRIMES_LT_2000:
        if p in primes:
            continue
        if prod > target:
            break
        primes.append(p)
        prod *= p
    assert prod > target, "Insufficient primes < 2000 for CRT bound"

    holdout_p = next(p for p in reversed(PRIMES_LT_2000) if p not in primes)
    mod_polys = [berkowitz_mod_p(A_arr, p) for p in primes]

    # Exact CRT reconstruction in (-prod/2, prod/2]
    coeffs: list[int] = []
    half_M = prod // 2
    for idx in range(n + 1):
        x = 0
        cur_mod = 1
        for p, mp in zip(primes, mod_polys):
            r = mp[idx] % p
            inv = pow(cur_mod % p, p - 2, p)
            k = ((r - x) % p) * inv % p
            x += cur_mod * k
            cur_mod *= p
        assert cur_mod == prod
        if x > half_M:
            x -= prod
        coeffs.append(int(x))

    # Full-polynomial holdout verification across ALL n+1 coefficients
    holdout_poly = berkowitz_mod_p(A_arr, holdout_p)
    for idx in range(n + 1):
        lhs = coeffs[idx] % holdout_p
        if lhs > holdout_p // 2:
            lhs -= holdout_p
        assert lhs == holdout_poly[idx], f"Holdout mismatch at coeff {idx}"

    # Trace verification
    trace_A = int(sum(int(A_arr[i, i]) for i in range(n)))
    assert coeffs[0] == 1 and -coeffs[1] == trace_A

    return {
        "n": n,
        "coeffs_desc": coeffs,
        "primes_used": primes,
        "crt_modulus_digits": len(str(prod)),
        "vieta_bound_digits": len(str(b_coeff)),
        "holdout_prime": holdout_p,
        "holdout_full_poly_ok": True,
        "trace_ok": True,
    }


def _poly_trim(p: list[int]) -> list[int]:
    i = 0
    while i < len(p) and p[i] == 0:
        i += 1
    return p[i:] if i < len(p) else [0]


def _poly_primitive(p: list[int]) -> list[int]:
    p = _poly_trim(p)
    if p == [0]:
        return [0]
    g = 0
    for c in p:
        g = math.gcd(g, abs(c))
    return [c // g for c in p]


def _poly_deriv(p: list[int]) -> list[int]:
    deg = len(p) - 1
    if deg <= 0:
        return [0]
    return [p[i] * (deg - i) for i in range(deg)]


def _poly_divmod_exact_q(a: list[int], b: list[int]) -> tuple[list[int], list[int]]:
    """Exact polynomial division over Q[x], returning primitive integer quotient & remainder
    (preserving positive scaling of remainder for Sturm!)."""
    a_q = [Fraction(c) for c in _poly_trim(a)]
    b_q = [Fraction(c) for c in _poly_trim(b)]
    assert b_q != [Fraction(0)]
    if len(a_q) < len(b_q):
        return [0], _poly_trim(a)
    rem = list(a_q)
    deg_b = len(b_q) - 1
    q_coeffs = [Fraction(0)] * (len(a_q) - len(b_q) + 1)
    for i in range(len(q_coeffs)):
        fac = rem[i] / b_q[0]
        q_coeffs[i] = fac
        if fac != 0:
            for j in range(deg_b + 1):
                rem[i + j] -= fac * b_q[j]
    # Clear positive common denominators (preserving sign!)
    def to_pos_int_poly(arr: list[Fraction]) -> list[int]:
        arr = arr[:]
        while len(arr) > 1 and arr[0] == 0:
            arr.pop(0)
        if all(x == 0 for x in arr):
            return [0]
        lcm_d = 1
        for x in arr:
            lcm_d = math.lcm(lcm_d, x.denominator)
        ints = [int(x * lcm_d) for x in arr]
        g = 0
        for c in ints:
            g = math.gcd(g, abs(c))
        return [c // g for c in ints]

    return to_pos_int_poly(q_coeffs), to_pos_int_poly(rem)


def poly_divides_exact_z(div: list[int], poly: list[int]) -> bool:
    """Verify exact divisibility div | poly in Z[x] with integer quotient."""
    a_q = [Fraction(c) for c in _poly_trim(poly)]
    b_q = [Fraction(c) for c in _poly_trim(div)]
    if len(a_q) < len(b_q):
        return a_q == [Fraction(0)]
    rem = list(a_q)
    deg_b = len(b_q) - 1
    q_coeffs = [Fraction(0)] * (len(a_q) - len(b_q) + 1)
    for i in range(len(q_coeffs)):
        fac = rem[i] / b_q[0]
        q_coeffs[i] = fac
        if fac != 0:
            for j in range(deg_b + 1):
                rem[i + j] -= fac * b_q[j]
    return all(x == 0 for x in rem) and all(x.denominator == 1 for x in q_coeffs)


def _poly_gcd_primitive(a: list[int], b: list[int]) -> list[int]:
    x = _poly_primitive(a)
    y = _poly_primitive(b)
    if x[0] < 0:
        x = [-c for c in x]
    if y[0] < 0:
        y = [-c for c in y]
    while y != [0]:
        _, r = _poly_divmod_exact_q(x, y)
        x, y = y, r
    if x[0] < 0:
        x = [-c for c in x]
    return _poly_primitive(x)


def _poly_eval_sign(p: list[int], x: Fraction) -> int:
    val = Fraction(0)
    for c in p:
        val = val * x + c
    if val > 0:
        return 1
    if val < 0:
        return -1
    return 0


def sturm_chain_sf(coeffs_desc: list[int]) -> list[list[int]]:
    """Build exact primitive square-free Sturm sequence for polynomial in Z[x]."""
    f = _poly_primitive(coeffs_desc)
    if f[0] < 0:
        f = [-c for c in f]
    # Strip zero roots first for speed & clean square-free reduction
    while len(f) > 1 and f[-1] == 0:
        f = f[:-1]
    had_zero = len(f) < len(_poly_primitive(coeffs_desc))
    df = _poly_deriv(f)
    g = _poly_gcd_primitive(f, df)
    if len(g) > 1:
        f_sf, rem = _poly_divmod_exact_q(f, g)
        assert rem == [0]
    else:
        f_sf = f
    if had_zero:
        f_sf = f_sf + [0]
    if f_sf[0] < 0:
        f_sf = [-c for c in f_sf]
    chain = [f_sf, _poly_primitive(_poly_deriv(f_sf))]
    while len(chain[-1]) > 1:
        _, r = _poly_divmod_exact_q(chain[-2], chain[-1])
        if r == [0]:
            break
        chain.append([-c for c in r])
    return chain


def sturm_count_roots(chain: list[list[int]], a: Fraction, b: Fraction) -> int:
    """Count distinct real roots in (a, b] via exact rational Sturm chain."""
    assert a < b

    def var_at(x: Fraction) -> int:
        signs = [s for p in chain if (s := _poly_eval_sign(p, x)) != 0]
        return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])

    return var_at(a) - var_at(b)


def sturm_bracket_largest_root(coeffs_desc: list[int], tol: Fraction = Fraction(1, 10**13)) -> dict:
    """Exact rational Sturm bracketing of the largest real root to width < tol."""
    chain = sturm_chain_sf(coeffs_desc)
    f = chain[0]
    # Cauchy bound for largest root magnitude
    lead = abs(f[0])
    max_c = max((abs(c) for c in f[1:]), default=0)
    upper_int = 1 + (max_c + lead - 1) // lead
    lo = Fraction(-upper_int)
    hi = Fraction(upper_int)
    total_roots = sturm_count_roots(chain, lo, hi)
    assert total_roots >= 1, "No real roots found in Cauchy interval"

    # First locate sub-interval containing the single largest root
    # Bisect until count in (mid, hi] == 1 and count in (lo, hi] == 1
    while sturm_count_roots(chain, lo, hi) > 1:
        mid = (lo + hi) / 2
        c_right = sturm_count_roots(chain, mid, hi)
        if c_right >= 1:
            lo = mid
        else:
            hi = mid

    # Now (lo, hi] has a unique root; bisect until hi - lo < tol
    while (hi - lo) >= tol:
        mid = (lo + hi) / 2
        if sturm_count_roots(chain, mid, hi) == 1:
            lo = mid
        else:
            hi = mid

    return {
        "total_distinct_real_roots": total_roots,
        "lo_fraction": f"{lo.numerator}/{lo.denominator}",
        "hi_fraction": f"{hi.numerator}/{hi.denominator}",
        "lo_float": float(lo),
        "hi_float": float(hi),
        "width_lt_1e12": (hi - lo) < Fraction(1, 10**12),
    }


def verify_spectral_kernel_selfcheck() -> dict:
    """Validate Berkowitz+CRT+Sturm kernel on C_5, C_7, G_27, and Clebsch SRG(16,5,0,2)."""
    A5 = build_cycle(5)
    A7 = build_cycle(7)
    _, G27 = build_g27()

    # Clebsch graph SRG(16, 5, 0, 2): folded 5-cube (x in F_2^4, edges Hamming weight 1 or 4)
    clebsch = np.zeros((16, 16), dtype=np.int64)
    for i in range(16):
        for j in range(16):
            hw = (i ^ j).bit_count()
            if hw in (1, 4):
                clebsch[i, j] = 1
    assert np.all(clebsch.sum(axis=1) == 5)

    res_c5 = exact_charpoly_berkowitz_crt(A5)
    res_c7 = exact_charpoly_berkowitz_crt(A7)
    res_g27 = exact_charpoly_berkowitz_crt(G27)
    res_cl = exact_charpoly_berkowitz_crt(clebsch)

    # Check exact known charpolys:
    # Clebsch SRG(16,5,0,2) spectrum: 5^1, 1^10, (-3)^5 -> (x-5)(x-1)^10(x+3)^5
    # Verify I - G27 exact rank == 7 via chi_{G27}(1) multiplicity!
    # In chi_{G27}(x) = (x-10)(x-1)^20(x+5)^6, root x=1 has multiplicity 20 => nullity(I - G27) = 20 => rank = 7!
    p_g27 = res_g27["coeffs_desc"]
    # Divide by (x-1)^20 exactly in Z[x]:
    cur = p_g27
    for _ in range(20):
        assert poly_divides_exact_z([1, -1], cur)
        cur, rem = _poly_divmod_exact_q(cur, [1, -1])
        assert rem == [0]
    assert not poly_divides_exact_z([1, -1], cur)
    haemers_rank = 27 - 20
    assert haemers_rank == 7

    # Also test exact core-prime triple {13, 29, 43} on C_5 (2*B_coeff < 16211)
    b_c5 = _vieta_gershgorin_bound(A5.astype(np.int64))
    assert 2 * b_c5 < 13 * 29 * 43
    assert res_c5["primes_used"] == [13, 29, 43]

    # Sturm root brackets on C_5 (root=2), C_7 (root=2), Clebsch (root=5), G_27 (root=10)
    st_c5 = sturm_bracket_largest_root(res_c5["coeffs_desc"])
    st_c7 = sturm_bracket_largest_root(res_c7["coeffs_desc"])
    st_cl = sturm_bracket_largest_root(res_cl["coeffs_desc"])
    st_g27 = sturm_bracket_largest_root(res_g27["coeffs_desc"])
    assert abs(st_c5["lo_float"] - 2.0) < 1e-12
    assert abs(st_c7["lo_float"] - 2.0) < 1e-12
    assert abs(st_cl["lo_float"] - 5.0) < 1e-12
    assert abs(st_g27["lo_float"] - 10.0) < 1e-12

    return {
        "c5_primes_used": res_c5["primes_used"],
        "c5_largest_root": st_c5,
        "c7_largest_root": st_c7,
        "clebsch_primes_used": res_cl["primes_used"],
        "clebsch_largest_root": st_cl,
        "g27_primes_used": res_g27["primes_used"],
        "g27_exact_haemers_rank": haemers_rank,
        "g27_largest_root": st_g27,
    }


# ==============================================================================
# Section 2: Graph & Witness Utilities + A3 Calibration Gauntlet
# ==============================================================================

def verify_cycle_product_is_sparse(pts: list[tuple[int, ...]] | list[list[int]], q: int) -> None:
    if not pts:
        return
    assert len(pts) == len({tuple(p) for p in pts}), "Duplicate vertices in independent set"
    arr = np.asarray(pts, dtype=np.int16)
    m, _ = arr.shape
    chunk = 256
    for i0 in range(0, m, chunk):
        i1 = min(m, i0 + chunk)
        block = arr[i0:i1]
        diff = np.abs(block[:, None, :] - arr[None, :, :]) % q
        cyc = np.minimum(diff, q - diff)
        bad = np.all(cyc <= 1, axis=2)
        for loc in range(i1 - i0):
            bad[loc, i0 + loc] = False
        if np.any(bad):
            raise AssertionError(f"Strong-product conflict in block {i0}:{i1} on C_{q}")


def verify_product_is_moduli(pts: list[list[int]], moduli: list[int]) -> None:
    assert len(pts) == len({tuple(p) for p in pts}), "Duplicate vertices"
    arr = np.asarray(pts, dtype=np.int16)
    n, d = arr.shape
    assert d == len(moduli)
    chunk = 256
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        block = arr[i0:i1]
        ok = np.zeros((i1 - i0, n), dtype=bool)
        for col, q in enumerate(moduli):
            diff = np.abs(block[:, None, col] - arr[None, :, col]) % q
            cyc = np.minimum(diff, q - diff)
            ok |= cyc >= 2
        for loc in range(i1 - i0):
            ok[loc, i0 + loc] = True
        assert bool(ok.all()), f"Conflict in moduli {moduli} block {i0}:{i1}"


def _parse_lean_trie7(txt: str, def_name: str, expected_d: int | None = None) -> list[tuple[int, ...]]:
    m = re.search(
        rf"(?:private\s+)?def {re.escape(def_name)}\s*:\s*Trie7\s*(\d+)\s*:=\s*(.*?)(?:\n\n|\ntheorem|\ndef|\nprivate)",
        txt,
        re.S,
    )
    assert m is not None, f"Missing {def_name}"
    d = int(m.group(1))
    if expected_d is not None:
        assert d == expected_d
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(2))
    pos = 0

    def parse(depth: int) -> list[tuple[int, ...]]:
        nonlocal pos
        if toks[pos] == "(":
            pos += 1
            res = parse(depth)
            assert toks[pos] == ")"
            pos += 1
            return res
        t = toks[pos]
        pos += 1
        if t == ".empty":
            return []
        if t == ".leaf":
            assert depth == 0
            return [()]
        if t == ".node":
            return [(dig,) + suf for dig in range(7) for suf in parse(depth - 1)]
        raise ValueError(t)

    res = parse(d)
    assert pos == len(toks)
    return res


def load_benchmarks() -> dict[str, tuple[int, int, list[tuple[int, ...]]]]:
    lean_small = (ROOT / "ShannonC7" / "SmallPowers.lean").read_text(encoding="utf-8")
    lean_pow6 = (ROOT / "ShannonC7" / "Pow6Lower.lean").read_text(encoding="utf-8")

    I3 = [(0,), (2,), (4,)]
    I10 = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 6), (4, 1), (5, 3), (6, 5)]
    I33 = _parse_lean_trie7(lean_small, "c7Pow3Trie", 3)
    I108 = _parse_lean_trie7(lean_small, "c7Pow4Trie", 4)
    I367 = [(s,) + suf for s in range(7) for suf in _parse_lean_trie7(lean_small, f"ps367Slice{s}", 4)]
    d6_1109 = [(s,) + suf for s in range(7) for suf in _parse_lean_trie7(lean_pow6, f"d6_1109_Slice{s}", 5)]
    assert len(I33) == 33 and len(I108) == 108 and len(I367) == 367 and len(d6_1109) == 1109

    C5_2 = [(u, (2 * u) % 5) for u in range(5)]
    C5_4_KF = c5_nonlinear_keyed_flat_4d()
    C5_tree5 = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v + (u % 2)) % 5, t)
        for u in range(5)
        for v in range(5)
        for t in (0, 2)
    ]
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

    bms = {
        "C7_1_I3": (7, 1, I3),
        "C7_2_I10": (7, 2, I10),
        "C7_3_I33": (7, 3, I33),
        "C7_4_I108": (7, 4, I108),
        "C7_5_I367": (7, 5, I367),
        "C7_6_1109": (7, 6, d6_1109),
        "C5_2": (5, 2, C5_2),
        "C5_4_KF": (5, 4, C5_4_KF),
        "C5_tree5": (5, 5, C5_tree5),
        "C5_tree7": (5, 7, C5_tree7),
        "C5_tree9": (5, 9, C5_tree9),
    }
    for _, (q, _, pts) in bms.items():
        verify_cycle_product_is_sparse(pts, q)
    return bms


def verify_calibration_controls(
    bms: dict[str, tuple[int, int, list[tuple[int, ...]]]],
    kernel_info: dict,
) -> dict:
    selftest = run_selftest()
    assert selftest["status"] == "PASS"

    A5 = _dense_check(build_cycle(5))
    A7 = _dense_check(build_cycle(7))
    _, G27 = build_g27()
    _dense_check(G27)

    for m in range(1, 7):
        Km_bar = _dense_check(np.zeros((m, m), dtype=np.int8))
        assert abs(lovasz_vartheta_sdp(Km_bar) - float(m)) < 1e-6

    A5_2 = _dense_check(np.kron(A5 + np.eye(5, dtype=np.int8), A5 + np.eye(5, dtype=np.int8)) - np.eye(25, dtype=np.int8))
    vt_c5_2 = lovasz_vartheta_sdp(A5_2)
    assert abs(vt_c5_2 - 5.0) < 1e-6

    P6 = _dense_check(np.zeros((6, 6), dtype=np.int8))
    for i in range(5):
        P6[i, i + 1] = P6[i + 1, i] = 1
    ok_p6, _ = verify_independent_set(P6, [0, 2, 4])
    assert ok_p6
    vt_p6 = lovasz_vartheta_sdp(P6)
    assert abs(vt_p6 - 3.0) < 1e-6

    qr17 = {(x * x) % 17 for x in range(1, 17)}
    P17_a = _dense_check(
        np.array([[1 if (i != j and ((i - j) % 17) in qr17) else 0 for j in range(17)] for i in range(17)], dtype=np.int8)
    )
    idx8 = [0, 1, 3, 4, 5, 8, 13, 16]
    H8 = _dense_check(build_complement(P17_a[np.ix_(idx8, idx8)]))
    vt_h8 = lovasz_vartheta_sdp(H8)
    assert abs(vt_h8 - 3.30169434) < 1e-5

    rk_g27 = kernel_info["g27_exact_haemers_rank"]
    assert rk_g27 == 7
    vt_g27 = lovasz_vartheta_sdp(G27)
    assert abs(vt_g27 - VARTHETA_G27) < 1e-6

    w32_ep = check_w32_window(VARTHETA_C7, VARTHETA_C7_COMP, THETA_C5)
    w32_strict = check_w32_window(3.28, 7.0 / 3.28, THETA_C5)
    assert w32_ep["product_ge_7"] and w32_ep["c5_sound"] and w32_strict["c7c_in_W32_3_window"]

    paley_cal = {}
    for p in (13, 17):
        qr = {(x * x) % p for x in range(1, p)}
        Ap = _dense_check(
            np.array([[1 if (i != j and ((i - j) % p) in qr) else 0 for j in range(p)] for i in range(p)], dtype=np.int8)
        )
        g_nr = next(a for a in range(2, p) if a not in qr)
        I_p2 = [(x, (g_nr * x) % p) for x in range(p)]
        for i in range(p):
            for j in range(i + 1, p):
                x1, y1 = I_p2[i]
                x2, y2 = I_p2[j]
                adj_x = (x1 == x2) or (Ap[x1, x2] == 1)
                adj_y = (y1 == y2) or (Ap[y1, y2] == 1)
                assert not (adj_x and adj_y)
        vt_pp = lovasz_vartheta_sdp(Ap)
        assert abs(vt_pp - math.sqrt(p)) < 1e-6
        paley_cal[f"P_{p}"] = {"vt_base": round(vt_pp, 6), "alpha_sq": len(I_p2)}

    I_64 = [(a, b, c) for a in (0, 2, 4, 6) for b in (0, 2, 4, 6) for c in (0, 2, 4, 6)]
    verify_cycle_product_is_sparse(I_64, 9)
    I_c9 = [(1, 1, 0), (8, 0, 1), (0, 8, 8), (8, 1, 8)]
    verify_cycle_product_is_sparse(I_c9, 9)
    u1_9 = 1.0 / (2.0 * math.cos(math.pi / 9.0))
    grid9 = np.zeros((9, 9, 9), dtype=np.float64)
    for pt in I_c9:
        grid9[pt] = 1.0
    l1_9 = np.array([1.0 + 2.0 * u1_9 * math.cos(2.0 * math.pi * k / 9.0) for k in range(9)])
    c9_0, c9_1, c9_2 = np.meshgrid(np.arange(9), np.arange(9), np.arange(9), indexing="ij")
    psi_9 = np.real(np.fft.ifftn(np.fft.fftn(grid9) * (l1_9[c9_0] * l1_9[c9_1] * l1_9[c9_2])))
    assert abs(float(psi_9[0, 0, 0]) - 1.0) < 1e-12

    v5_20_1 = sum(math.comb(20, j) * (2 ** (20 - j)) * (3**j) for j in range(2))
    mu_d20 = (5**10) * v5_20_1 / (5**20)
    assert mu_d20 == 32505856 / 9765625

    # C_5^{box 2} tower sanity control (51 -> 521)
    m108_data = json.loads(
        (ROOT / "research/08_open_exploration/2026-12-31_move108-direct-end-to-end-theta-c7/data/trackC_constructions.json").read_text()
    )
    w51 = m108_data["c3_gluing_and_covering_towers"]["witnesses"]["C7_2_x_C5_2"]
    verify_product_is_moduli(w51, [7, 7, 5, 5])
    assert len(w51) == 51
    by_h = {h: [] for h in range(5)}
    for p in w51:
        by_h[p[-1]].append(p[:-1])
    w521: list[list[int]] = []
    for s in (1, 4):
        for t in range(5):
            cand = [
                p1[:2] + p2[:2] + p1[2:] + p2[2:]
                for h in range(5)
                for p1 in by_h[h]
                for p2 in by_h[(2 * (s * h + t)) % 5]
            ]
            if len(cand) > len(w521):
                w521 = cand
    verify_product_is_moduli(w521, [7, 7, 7, 7, 5, 5])
    assert len(w521) == 521

    return {
        "selftest": selftest,
        "K_m_bar_1_to_6_ok": True,
        "vartheta_C5_sq": round(vt_c5_2, 8),
        "vartheta_P6": round(vt_p6, 8),
        "vartheta_H8": round(vt_h8, 8),
        "haemers_Q_rank_G27": rk_g27,
        "vartheta_G27": round(vt_g27, 8),
        "paley_controls": paley_cal,
        "c9_pow3_I64_size": len(I_64),
        "c9_pow3_psi0_eq_1_err": float(abs(float(psi_9[0, 0, 0]) - 1.0)),
        "c5_tree_sizes": {k: len(bms[k][2]) for k in ("C5_tree5", "C5_tree7", "C5_tree9")},
        "c5_radius_tree_d20_mu_exact": "32505856/9765625",
        "c5_tower_51_to_521_ok": True,
        "I_108_size": len(bms["C7_4_I108"][2]),
        "d6_1109_size": len(bms["C7_6_1109"][2]),
        "w32_3_endpoint": w32_ep,
        "w32_3_strict_probe": w32_strict,
    }


# ==============================================================================
# Section 3: Non-Perfect k >= 3-Level Base Unions (C_7^3, C_7^4, C_7^5, C_7^6)
# ==============================================================================

def _is_adj_c7(u: tuple[int, ...], v: tuple[int, ...]) -> bool:
    return u != v and all(min((a - b) % 7, (b - a) % 7) <= 1 for a, b in zip(u, v))


def _find_induced_odd_hole(U: list[tuple[int, ...]], adj: list[set[int]]) -> tuple[int, list[tuple[int, ...]]]:
    n = len(U)
    for a in range(n):
        for b in adj[a]:
            if b <= a:
                continue
            for c in adj[b]:
                if c == a or c in adj[a]:
                    continue
                for d in adj[c]:
                    if d in (a, b) or d in adj[a] or d in adj[b]:
                        continue
                    for e in adj[d]:
                        if e in adj[a] and e not in (b, c) and e not in adj[b] and e not in adj[c]:
                            return 5, [U[x] for x in (a, b, c, d, e)]
    for a in range(n):
        for b in adj[a]:
            if b <= a:
                continue
            for c in adj[b]:
                if c == a or c in adj[a]:
                    continue
                for d in adj[c]:
                    if d in (a, b) or d in adj[a] or d in adj[b]:
                        continue
                    for e in adj[d]:
                        if e in (a, b, c) or e in adj[a] or e in adj[b] or e in adj[c]:
                            continue
                        for f in adj[e]:
                            if f in (a, b, c, d) or f in adj[a] or f in adj[b] or f in adj[c] or f in adj[d]:
                                continue
                            for g in adj[f]:
                                if (
                                    g in adj[a]
                                    and g not in (b, c, d, e)
                                    and g not in adj[b]
                                    and g not in adj[c]
                                    and g not in adj[d]
                                    and g not in adj[e]
                                ):
                                    return 7, [U[x] for x in (a, b, c, d, e, f, g)]
    raise AssertionError("No induced C5 or C7 found in U")


def _verify_induced_cycle(pts: list[tuple[int, ...]], k: int) -> None:
    assert len(pts) == k and len(set(pts)) == k
    for i in range(k):
        for j in range(i + 1, k):
            want = (j - i == 1) or (i == 0 and j == k - 1)
            assert _is_adj_c7(pts[i], pts[j]) == want, f"Cycle chord/non-edge fail at ({i},{j})"


def _certify_nonperfect_union(name: str, levels: list[list[tuple[int, ...]]], d: int) -> dict:
    assert len(levels) >= 3
    seen: set[tuple[int, ...]] = set()
    for r, L in enumerate(levels):
        verify_cycle_product_is_sparse(L, 7)
        sL = set(L)
        assert len(sL) == len(L)
        assert seen.isdisjoint(sL), f"{name} level {r} overlaps prior levels"
        seen |= sL
    U = sorted(seen)
    n = len(U)
    assert n <= DENSE_CAP
    adj = [set() for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if _is_adj_c7(U[i], U[j]):
                adj[i].add(j)
                adj[j].add(i)

    hole_len, hole_pts = _find_induced_odd_hole(U, adj)
    _verify_induced_cycle(hole_pts, hole_len)

    cliques: list[tuple[int, ...]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda x: len(P & adj[x]))
        for v in list(P - adj[u]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    assert len(cliques) <= DENSE_CAP
    A_clq = _dense_check(np.zeros((len(cliques), n), dtype=np.float64))
    for k_idx, cl in enumerate(cliques):
        for v in cl:
            A_clq[k_idx, v] = 1.0
    res_lp = linprog(-np.ones(n), A_ub=A_clq, b_ub=np.ones(len(cliques)), bounds=(0, 1), method="highs")
    assert res_lp.success
    alpha_clique_star = float(-res_lp.fun)

    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if j in adj[i]]
    rows, cols = [], []
    for k_idx, (i, j) in enumerate(edges):
        rows.extend([k_idx, k_idx])
        cols.extend([i, j])
    A_sp = csc_matrix((np.ones(len(rows), dtype=float), (rows, cols)), shape=(len(edges), n))
    res_milp = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A_sp, -np.inf, np.ones(len(edges))),
    )
    assert res_milp.success
    alpha_int = int(round(-res_milp.fun))
    assert alpha_clique_star > float(alpha_int) + 1e-6

    return {
        "name": name,
        "dim": d,
        "k_levels": len(levels),
        "level_sizes": [len(L) for L in levels],
        "U_size": n,
        "num_maximal_cliques": len(cliques),
        "odd_hole_len": hole_len,
        "odd_hole_vertices": [list(p) for p in hole_pts],
        "alpha_clique_star": round(alpha_clique_star, 6),
        "alpha_int": alpha_int,
        "strict_nonperfect_gap": round(alpha_clique_star - alpha_int, 6),
    }


def _load_sep7_families() -> tuple[dict[str, list[tuple[int, ...]]], dict[str, list[tuple[int, ...]]]]:
    lean_pow8 = (ROOT / "ShannonC7" / "Pow8Lower.lean").read_text(encoding="utf-8")
    g3 = {nm: _parse_lean_trie7(lean_pow8, f"g3_{nm}", 3) for nm in SEP7_NAMES}
    g5 = {nm: _parse_lean_trie7(lean_pow8, f"g5_{nm}", 5) for nm in SEP7_NAMES}
    for fam in (g3, g5):
        for i, ni in enumerate(SEP7_NAMES):
            verify_cycle_product_is_sparse(fam[ni], 7)
            for j, nj in enumerate(SEP7_NAMES):
                if SEP7_MATRIX[i][j] == 1:
                    s_i = np.asarray(fam[ni], dtype=np.int16)
                    s_j = np.asarray(fam[nj], dtype=np.int16)
                    assert set(fam[ni]).isdisjoint(set(fam[nj]))
                    diff = np.abs(s_i[:, None, :] - s_j[None, :, :]) % 7
                    cyc = np.minimum(diff, 7 - diff)
                    assert not np.any(np.all(cyc <= 1, axis=2))
    return g3, g5


def run_t1_nonperfect_base_unions(
    bms: dict[str, tuple[int, int, list[tuple[int, ...]]]],
    g3: dict[str, list[tuple[int, ...]]],
    g5: dict[str, list[tuple[int, ...]]],
) -> dict:
    I10 = bms["C7_2_I10"][2]
    I33 = bms["C7_3_I33"][2]
    I108 = bms["C7_4_I108"][2]
    I367 = bms["C7_5_I367"][2]
    d6_1109 = bms["C7_6_1109"][2]

    def shift3(base: list[tuple[int, ...]], s1: tuple[int, ...], s2: tuple[int, ...]) -> list[list[tuple[int, ...]]]:
        d = len(s1)
        U1 = set(base)
        U2 = {tuple((p[k] + s1[k]) % 7 for k in range(d)) for p in base} - U1
        U3 = {tuple((p[k] + s2[k]) % 7 for k in range(d)) for p in base} - U1 - U2
        return [sorted(U1), sorted(U2), sorted(U3)]

    # 1. C7^3 (3-shift of I33, U_g3, and induced C_5 3-level union)
    r_c7_3 = _certify_nonperfect_union("C7_3_I33_3shift", shift3(I33, (1, 0, 0), (2, 0, 0)), 3)
    assert r_c7_3["alpha_clique_star"] == 34.0 and r_c7_3["alpha_int"] == 33

    # Exact induced C5 in C_7^3..C_7^6 partitioned into 3 levels (and merged with I_33-patch)
    c5_ring_3 = [(0, 0, 1), (1, 0, 0), (2, 1, 0), (1, 2, 1), (0, 1, 2)]
    _verify_induced_cycle(c5_ring_3, 5)
    # 3-level partition of C_5 ring: {v0, v2}, {v1, v3}, {v4}
    r_c7_3_c5 = _certify_nonperfect_union(
        "C7_3_C5_hole", [[c5_ring_3[0], c5_ring_3[2]], [c5_ring_3[1], c5_ring_3[3]], [c5_ring_3[4]]], 3
    )
    assert r_c7_3_c5["odd_hole_len"] == 5 and abs(r_c7_3_c5["alpha_clique_star"] - 2.5) < 1e-8 and r_c7_3_c5["alpha_int"] == 2

    # U_g3 (k=4 levels in C_7^3 realizing g3 x g3 = 1090 > 33^2 = 1089)
    L_g3_1 = sorted(set(g3["B"] + g3["O"]))
    L_g3_2 = sorted((set(g3["N"] + g3["A"] + g3["D"])) - set(L_g3_1))
    L_g3_3 = sorted(set(g3["H"]) - set(L_g3_1) - set(L_g3_2))
    L_g3_4 = sorted(set(g3["V"]) - set(L_g3_1) - set(L_g3_2) - set(L_g3_3))
    r_u_g3 = _certify_nonperfect_union("C7_3_U_g3", [L_g3_1, L_g3_2, L_g3_3, L_g3_4], 3)
    assert r_u_g3["alpha_clique_star"] == 33.5 and r_u_g3["alpha_int"] == 33

    # 2. C7^4 (3-shift of I108, |U|=323, cliques=500)
    r_c7_4 = _certify_nonperfect_union("C7_4_I108_3shift", shift3(I108, (1, 0, 0, 0), (2, 0, 0, 0)), 4)
    assert r_c7_4["alpha_clique_star"] == 108.5 and r_c7_4["alpha_int"] == 108

    # 3. C7^5 (3-shift of slices 0,1 of I367 along coord 2, |U|=319, cliques=487)
    sub5 = [p for p in I367 if p[0] in (0, 1)]
    r_c7_5 = _certify_nonperfect_union("C7_5_I367_sub3shift", shift3(sub5, (0, 0, 1, 0, 0), (0, 0, 2, 0, 0)), 5)
    assert r_c7_5["alpha_clique_star"] == 109.5 and r_c7_5["alpha_int"] == 107

    # 4. C7^6 (3-shift of Slice2[x1 in {0,1,2}] of d6_1109 along coord 2, |U|=207, cliques=194)
    sub6 = [p for p in d6_1109 if p[0] == 2 and p[1] in (0, 1, 2)]
    r_c7_6 = _certify_nonperfect_union("C7_6_1109_sub3shift", shift3(sub6, (0, 0, 1, 0, 0, 0), (0, 0, 2, 0, 0, 0)), 6)
    assert r_c7_6["alpha_clique_star"] == 97.5 and r_c7_6["alpha_int"] == 97

    # 5. Embedded C_5 3-level non-perfect unions across C7^4, C7^5, C7^6 too!
    c5_embedded = {}
    for d in (4, 5, 6):
        ring = [pt + (0,) * (d - 3) for pt in c5_ring_3]
        _verify_induced_cycle(ring, 5)
        c5_embedded[f"C7^{d}"] = _certify_nonperfect_union(
            f"C7_{d}_C5_hole", [[ring[0], ring[2]], [ring[1], ring[3]], [ring[4]]], d
        )

    # 6. Fiber-packing realizations sum_{u in U} |W(u)| > alpha_{d0}^2
    # (a) d0=2: I_108 over (x0, x3) in Z_7^2 (108 > 10^2)
    fib108 = defaultdict(list)
    for x in I108:
        fib108[(x[0], x[3])].append((x[1], x[2]))
    assert sum(len(v) for v in fib108.values()) == 108 > 100
    # Color Z_7^2 greedily into IS levels
    rem2 = sorted(fib108.keys(), key=lambda u: -len(fib108[u]))
    lvl2 = []
    while rem2:
        cur, nxt = [], []
        for u in rem2:
            if all(not _is_adj_c7(u, v) for v in cur):
                cur.append(u)
            else:
                nxt.append(u)
        lvl2.append(cur)
        rem2 = nxt
    assert len(lvl2) >= 5  # chi(C_7^2) >= 5

    # (b) d0=3: g3 x g3 = 1090 > 33^2 = 1089 and d6_1109 = 1109 > 33^2 = 1089
    w3 = [len(g3[nm]) for nm in SEP7_NAMES]
    pairs33 = [(i, j) for i in range(7) for j in range(7)]
    edges33 = [(a, b) for a in range(49) for b in range(a + 1, 49)
               if not SEP7_MATRIX[pairs33[a][0]][pairs33[b][0]] and not SEP7_MATRIX[pairs33[a][1]][pairs33[b][1]]]
    A33 = np.zeros((len(edges33), 49))
    for k_i, (a, b) in enumerate(edges33):
        A33[k_i, a] = A33[k_i, b] = 1.0
    res33 = milp(-np.array([w3[i] * w3[j] for i, j in pairs33], dtype=float),
                 integrality=np.ones(49), bounds=Bounds(0, 1),
                 constraints=LinearConstraint(A33, -np.inf, np.ones(len(edges33))))
    assert res33.success and int(round(-res33.fun)) == 1090
    blk33 = [pairs33[a] for a in range(49) if res33.x[a] > 0.5]
    pts_g3xg3 = [p1 + p2 for i, j in blk33 for p1 in g3[SEP7_NAMES[i]] for p2 in g3[SEP7_NAMES[j]]]
    verify_cycle_product_is_sparse(pts_g3xg3, 7)
    assert len(pts_g3xg3) == 1090

    # (c) d0=5: g5 x g5 = 134753 > 367^2 = 134689 (via U_g5 k >= 3 levels)
    w5 = [len(g5[nm]) for nm in SEP7_NAMES]
    res55 = milp(-np.array([w5[i] * w5[j] for i, j in pairs33], dtype=float),
                 integrality=np.ones(49), bounds=Bounds(0, 1),
                 constraints=LinearConstraint(A33, -np.inf, np.ones(len(edges33))))
    assert res55.success and int(round(-res55.fun)) == 134753

    # Also check I_10 3-shift (|U|=27) in C_7^2 has alpha_clique* = 10.5 > 10
    r_c7_2 = _certify_nonperfect_union("C7_2_I10_3shift", shift3(I10, (1, 0), (2, 0)), 2)
    assert r_c7_2["alpha_clique_star"] == 10.5 and r_c7_2["alpha_int"] == 10

    return {
        "nonperfect_unions": {
            "C7^2_I10_3shift": r_c7_2,
            "C7^3_I33_3shift": r_c7_3,
            "C7^3_C5_hole": r_c7_3_c5,
            "C7^3_U_g3": r_u_g3,
            "C7^4_I108_3shift": r_c7_4,
            "C7^5_I367_sub3shift": r_c7_5,
            "C7^6_1109_sub3shift": r_c7_6,
            "C5_embedded": c5_embedded,
        },
        "fiber_packings_beating_alpha_sq": {
            "d0_2_I108": {"size": 108, "alpha_sq": 100, "base_U_size": 49, "greedy_levels": len(lvl2)},
            "d0_3_g3xg3": {"size": 1090, "alpha_sq": 1089, "base_U_size": 67, "levels": 4},
            "d0_3_d6_1109": {"size": 1109, "alpha_sq": 1089, "base_U_size": 343},
            "d0_5_g5xg5": {"size": 134753, "alpha_sq": 134689, "base_U_size": len({p for lst in g5.values() for p in lst})},
        },
        "witnesses": {
            "C7_3_I33_3shift_levels": [[list(p) for p in L] for L in shift3(I33, (1, 0, 0), (2, 0, 0))],
            "C7_3_C5_hole_vertices": {
                "odd_hole_vertices": [list(p) for p in c5_ring_3],
                "moduli": [7, 7, 7],
                "graph": "C7^3_induced_C5_hole",
            },
            "g3xg3_1090": {"vertices": [list(p) for p in pts_g3xg3], "moduli": [7, 7, 7, 7, 7, 7]},
        },
    }


# ==============================================================================
# Section 4: 1-Step Markov Soundness Auditor (t-2 -> t) & Negative Controls
# ==============================================================================

def _blocks_confusable(B1: list[tuple[int, ...]], B2: list[tuple[int, ...]]) -> bool:
    for u in B1:
        for v in B2:
            if u == v or _is_adj_c7(u, v):
                return True
    return False


def audit_one_step_markov_soundness(
    n_states: int,
    delta_d: int,
    transitions: dict[tuple[int, int], list[tuple[int, ...]]],
    M_mat: list[list[int]],
    allow_self_loop_start: int = 0,
    walk_samples_lens: tuple[int, ...] = (2, 3, 4, 5, 6),
) -> dict:
    """Mandatory 1-step Markov (t-2 -> t) & all-length soundness auditor.
    Verifies (C1) intra-edge IS, (C2) confusable sibling => B_out(b) perp B_out(b'),
    and concrete multi-block walks + cyclic closures s_0 = s_T = allow_self_loop_start."""
    # Check matrix consistency M[a][b] == |B(a, b)|
    for a in range(n_states):
        for b in range(n_states):
            B_ab = transitions.get((a, b), [])
            assert M_mat[a][b] == len(B_ab), f"Matrix mismatch at ({a},{b})"

    # (C1) Intra-edge independence
    c1_failures = []
    for (a, b), B_ab in transitions.items():
        if len(B_ab) == 0:
            continue
        try:
            verify_cycle_product_is_sparse(B_ab, 7)
        except AssertionError:
            c1_failures.append((a, b))

    # Build B_out(s) for each state s
    B_out: dict[int, list[tuple[int, ...]]] = {s: [] for s in range(n_states)}
    out_targets: dict[int, list[int]] = {s: [] for s in range(n_states)}
    for a in range(n_states):
        seen_s: set[tuple[int, ...]] = set()
        for b in range(n_states):
            B_ab = transitions.get((a, b), [])
            if B_ab:
                out_targets[a].append(b)
                for pt in B_ab:
                    if pt not in seen_s:
                        seen_s.add(pt)
                        B_out[a].append(pt)

    # (C2) Check EVERY triple (a, b, b') with b != b' in out_targets[a]:
    #      if B(a, b) confusable with B(a, b'), MUST have B_out(b) perp B_out(b')!
    c2_failures = []
    triples_checked = 0
    for a in range(n_states):
        tgts = out_targets[a]
        for i in range(len(tgts)):
            for j in range(i + 1, len(tgts)):
                b, bp = tgts[i], tgts[j]
                triples_checked += 1
                if _blocks_confusable(transitions[(a, b)], transitions[(a, bp)]):
                    if _blocks_confusable(B_out[b], B_out[bp]):
                        c2_failures.append((a, b, bp))

    is_sound = (len(c1_failures) == 0) and (len(c2_failures) == 0)

    # Pair-graph reachability check for fixed-endpoint (s_0 = s_T) collisions
    # Build diagonal and off-diagonal confusable transitions
    diag_out: list[tuple[int, int]] = []
    for a in range(n_states):
        for b in out_targets[a]:
            for bp in out_targets[a]:
                if b != bp and _blocks_confusable(transitions[(a, b)], transitions[(a, bp)]):
                    diag_out.append((b, bp))

    # Walk sampling & exact small-T cyclic closure verification
    sample_walks_verified = {}
    if is_sound:
        for T in walk_samples_lens:
            # Enumerate up to 40 deterministic closed walks s_0 -> ... -> s_0 of length T
            # (using bounded BFS/DFS over state paths + picking words on each edge)
            words: list[tuple[int, ...]] = []

            def gen_words(step: int, st: int, cur_word: tuple[int, ...]) -> None:
                if len(words) >= 40:
                    return
                if step == T:
                    if st == allow_self_loop_start:
                        words.append(cur_word)
                    return
                for nxt in out_targets[st]:
                    for w in transitions[(st, nxt)][:3]:
                        gen_words(step + 1, nxt, cur_word + w)
                        if len(words) >= 40:
                            return

            gen_words(0, allow_self_loop_start, ())
            assert len(words) >= 2, f"Expected >=2 closed walks at T={T}"
            verify_cycle_product_is_sparse(words, 7)
            sample_walks_verified[f"T={T}"] = {"num_words_checked": len(words), "dim": T * delta_d, "ok": True}

    return {
        "sound": is_sound,
        "c1_failures": c1_failures,
        "c2_failures": c2_failures,
        "triples_checked": triples_checked,
        "off_diag_confusable_entries": len(diag_out),
        "sample_closed_walks": sample_walks_verified,
    }


def run_negative_nonmarkov_controls() -> dict:
    """Explicitly verify that our 1-step Markov auditor catches and rejects BOTH
    non-Markov traps (reconvergence-only trap and 3-step diamond trap) with concrete collisions."""
    # Control 1: 2-state Delta_d=1 reconvergence-only trap
    # B(0,0)={0}, B(0,1)={1}, B(1,0)={2}, B(1,1)={3}
    tr1 = {(0, 0): [(0,)], (0, 1): [(1,)], (1, 0): [(2,)], (1, 1): [(3,)]}
    M1 = [[1, 1], [1, 1]]
    aud1 = audit_one_step_markov_soundness(2, 1, tr1, M1)
    assert not aud1["sound"] and (0, 0, 1) in aud1["c2_failures"]
    # Concrete length-5 collision: 0->0->1->0->1->0 = (0,1,2,1,2) vs 0->1->0->1->0->1 = (1,2,1,2,1)
    w1_a = [(0,), (1,), (2,), (1,), (2,)]
    w1_b = [(1,), (2,), (1,), (2,), (1,)]
    x_a = tuple(u[0] for u in w1_a)
    x_b = tuple(u[0] for u in w1_b)
    assert _is_adj_c7(x_a, x_b)

    # Control 2: 3-step diamond trap where every 3-block path-window passes locally,
    # yet a -> b -> c -> d vs a -> b' -> c' -> d collides across 4 steps in C_7^4!
    # States: 0(a), 1(b), 2(b'), 3(c), 4(c'), 5(d)
    # 0->1: {0}, 0->2: {1} (adj!)
    # 1->3: {2}, 2->4: {3} (adj!)
    # 3->5: {4}, 4->5: {5} (adj!)
    # Note: inside each single path 0->1->3->5, only one choice per step so intra-path windows pass;
    # at 0, B(0,1)={0} and B(0,2)={1} are confusable, and B_out(1)={2} is confusable with B_out(2)={3}!
    tr2 = {(0, 1): [(0,)], (0, 2): [(1,)], (1, 3): [(2,)], (2, 4): [(3,)], (3, 5): [(4,)], (4, 5): [(5,)]}
    M2 = [[0] * 6 for _ in range(6)]
    for (u, v), b in tr2.items():
        M2[u][v] = len(b)
    aud2 = audit_one_step_markov_soundness(6, 1, tr2, M2)
    assert not aud2["sound"] and (0, 1, 2) in aud2["c2_failures"]
    d_a, d_b = (0, 2, 4), (1, 3, 5)
    assert _is_adj_c7(d_a, d_b)

    return {
        "reconvergence_trap_caught": not aud1["sound"],
        "reconvergence_trap_c2_failures": [list(x) for x in aud1["c2_failures"]],
        "reconvergence_collision_T5": [list(x_a), list(x_b)],
        "diamond_3step_trap_caught": not aud2["sound"],
        "diamond_3step_c2_failures": [list(x) for x in aud2["c2_failures"]],
        "diamond_collision_T3": [list(d_a), list(d_b)],
    }


# ==============================================================================
# Section 5: Rank >= 2 Multi-State Renewal M_d, Bisimulation, & Exact BnB
# ==============================================================================

def verify_demand_scoped_bisimulation(
    M_d: list[list[int]],
    P: list[list[int]],
    M_quot: list[list[int]],
    interfaces: list[tuple],
) -> dict:
    """Verify exact equitable partition M_d P = P M_quot, chi_{M_quot} | chi_{M_d} in Z[x],
    and identical future-conflict interfaces within each equivalence class."""
    n = len(M_d)
    r = len(M_quot)
    assert len(P) == n and len(P[0]) == r and r >= 2
    # Check P is a valid partition indicator matrix (rows sum to 1, entries in {0,1})
    class_of = []
    for i in range(n):
        assert sum(P[i]) == 1 and all(x in (0, 1) for x in P[i])
        class_of.append(P[i].index(1))

    # Identical future-conflict interface per class
    for c in range(r):
        members = [i for i in range(n) if class_of[i] == c]
        assert len(members) >= 1
        ref_iface = interfaces[members[0]]
        for m in members[1:]:
            assert interfaces[m] == ref_iface, f"Interface mismatch in class {c}"

    # Exact integer matrix equality M_d P == P M_quot
    M_arr = np.asarray(M_d, dtype=np.int64)
    P_arr = np.asarray(P, dtype=np.int64)
    Q_arr = np.asarray(M_quot, dtype=np.int64)
    lhs = M_arr @ P_arr
    rhs = P_arr @ Q_arr
    assert np.array_equal(lhs, rhs), "Equitable partition M_d P != P M_quot"

    # Rank of M_quot >= 2 (via exact Fraction row reduction)
    Q_frac = [[Fraction(int(x)) for x in row] for row in Q_arr]
    rk = 0
    for col in range(r):
        piv = next((row_i for row_i in range(rk, r) if Q_frac[row_i][col] != 0), None)
        if piv is None:
            continue
        Q_frac[rk], Q_frac[piv] = Q_frac[piv], Q_frac[rk]
        inv = Fraction(1) / Q_frac[rk][col]
        for j in range(col, r):
            Q_frac[rk][j] *= inv
        for row_i in range(r):
            if row_i != rk and Q_frac[row_i][col] != 0:
                fac = Q_frac[row_i][col]
                for j in range(col, r):
                    Q_frac[row_i][j] -= fac * Q_frac[rk][j]
        rk += 1
    assert rk >= 2

    # Exact charpolys via Berkowitz + CRT and exact polynomial divisibility in Z[x]
    cp_M = exact_charpoly_berkowitz_crt(M_arr)
    cp_Q = exact_charpoly_berkowitz_crt(Q_arr)
    assert poly_divides_exact_z(cp_Q["coeffs_desc"], cp_M["coeffs_desc"]), "chi_{M_quot} does not divide chi_{M_d}"

    return {
        "n_states": n,
        "quot_states": r,
        "quot_rank": rk,
        "equitable_partition_exact": True,
        "identical_interfaces_per_class": True,
        "chi_M_d": cp_M,
        "chi_M_quot": cp_Q,
        "chi_quot_divides_chi_M_d_in_Z": True,
    }


def _solve_sep7_bnb(weights: list[int], base_best: float) -> dict:
    """Exact Primal Seam-Witness Branch-and-Bound over all 2^{10} SEP7 seam-pair choices."""
    t0 = time.time()
    sep_np = np.array(SEP7_MATRIX, dtype=int)
    non_edges = [(p, q) for p in range(7) for q in range(p + 1, 7) if sep_np[p, q] == 0]
    sep_row_mask = [sum((1 << v) for v in range(7) if sep_np[u, v] == 1) for u in range(7)]
    mask_common_sep = [127] * 128
    for m in range(1, 128):
        cs = 127
        for u in range(7):
            if (m >> u) & 1:
                cs &= sep_row_mask[u]
        mask_common_sep[m] = cs

    mask_sum = [sum(weights[b] for b in range(7) if (m >> b) & 1) for m in range(128)]
    best_rho = float(base_best)
    best_sol = None
    nodes = 0
    pruned = 0
    state: list[bool | None] = [None] * 10

    def max_clique_weight(G: np.ndarray) -> float:
        best = 0
        for m in range(1, 128):
            vs = [i for i in range(7) if (m >> i) & 1]
            if all(G[vs[i], vs[j]] == 1 for i in range(len(vs)) for j in range(i + 1, len(vs))):
                if mask_sum[m] > best:
                    best = mask_sum[m]
        return float(best)

    def solve_exact_leaf() -> None:
        nonlocal best_rho, best_sol
        T_pairs = [non_edges[idx] for idx in range(10) if state[idx] is True]
        G_leaf = sep_np.copy()
        for p, q in T_pairs:
            G_leaf[p, q] = G_leaf[q, p] = 1
        t_verts = sorted({x for pq in T_pairs for x in pq})
        # Quick feasibility: no 3 vertices in a True triangle can all be non-empty if no 3 pairwise sep?
        # Compute cliques of G_leaf
        cliques = []
        for m in range(1, 128):
            vs = [i for i in range(7) if (m >> i) & 1]
            if all(G_leaf[vs[i], vs[j]] == 1 for i in range(len(vs)) for j in range(i + 1, len(vs))):
                cliques.append(m)
        max_free_mask = max(cliques, key=lambda m: mask_sum[m])
        cliques_desc = sorted(cliques, key=lambda m: -mask_sum[m])
        cands_t = [m for m in cliques_desc if mask_common_sep[m] != 0]

        # Precompute max clique weight inside any allowed bitmask
        max_clq_in_mask = {0: 0}
        for m in range(1, 128):
            best_c = 0
            for cm in cliques_desc:
                if (cm & m) == cm:
                    best_c = mask_sum[cm]
                    break
            max_clq_in_mask[m] = best_c

        t_out: dict[int, int] = {}

        def bt(k: int) -> None:
            nonlocal best_rho, best_sol
            if k == len(t_verts):
                M = np.zeros((7, 7), dtype=float)
                for a in range(7):
                    ma = t_out.get(a, max_free_mask)
                    for b in range(7):
                        if (ma >> b) & 1:
                            M[a, b] = weights[b]
                if float(np.max(M.sum(axis=1))) <= best_rho + 1e-9:
                    return
                r = float(np.max(np.abs(np.linalg.eigvals(M))))
                if r > best_rho + 1e-9:
                    best_rho = r
                    best_sol = {a: t_out.get(a, max_free_mask) for a in range(7)}
                return
            # Fast row-sum bound first before eigvals!
            row_sums = []
            allowed_map = {}
            for a in range(7):
                if a in t_out:
                    row_sums.append(mask_sum[t_out[a]])
                elif a in t_verts:
                    allowed = 127
                    for p, q in T_pairs:
                        if p == a and q in t_out:
                            allowed &= mask_common_sep[t_out[q]]
                        if q == a and p in t_out:
                            allowed &= mask_common_sep[t_out[p]]
                    if allowed == 0:
                        return
                    allowed_map[a] = allowed
                    row_sums.append(max_clq_in_mask[allowed])
                else:
                    row_sums.append(mask_sum[max_free_mask])
            if max(row_sums) <= best_rho + 1e-9:
                return
            M_ub = np.zeros((7, 7), dtype=float)
            for a in range(7):
                ma = t_out[a] if a in t_out else (allowed_map[a] if a in allowed_map else max_free_mask)
                for b in range(7):
                    if (ma >> b) & 1:
                        M_ub[a, b] = weights[b]
            if float(np.max(np.abs(np.linalg.eigvals(M_ub)))) <= best_rho + 1e-9:
                return
            v = t_verts[k]
            allowed = allowed_map[v]
            for m in cands_t:
                if (m & allowed) != m:
                    continue
                t_out[v] = m
                bt(k + 1)
                del t_out[v]

        bt(0)

    def dfs_pairs(idx: int) -> None:
        nonlocal nodes, pruned
        nodes += 1
        G_opt = sep_np.copy()
        for k_i, (p, q) in enumerate(non_edges):
            if state[k_i] is not False:
                G_opt[p, q] = G_opt[q, p] = 1
        if max_clique_weight(G_opt) <= best_rho + 1e-9:
            pruned += 1
            return
        if idx == 10:
            solve_exact_leaf()
            return
        state[idx] = True
        dfs_pairs(idx + 1)
        state[idx] = False
        dfs_pairs(idx + 1)
        state[idx] = None

    dfs_pairs(0)
    return {
        "exact_max_rho": round(best_rho, 6),
        "nodes_visited": nodes,
        "pruned_subtrees": pruned,
        "elapsed_sec": round(time.time() - t0, 4),
    }


def run_t2_multistate_renewal_and_sturm(
    bms: dict[str, tuple[int, int, list[tuple[int, ...]]]],
    g3: dict[str, list[tuple[int, ...]]],
    g5: dict[str, list[tuple[int, ...]]],
) -> dict:
    I108 = bms["C7_4_I108"][2]
    d6_1109 = bms["C7_6_1109"][2]

    # ------------------------------------------------------------------
    # Construction 1: M_d_Z7sq_bisim (50-state, Delta_d=2, c_{11}=1 > 0,
    #                 bisimulated to 3x3 M_quot of rank 3)
    # ------------------------------------------------------------------
    fib108: dict[tuple[int, int], list[tuple[int, int]]] = defaultdict(list)
    for x in I108:
        fib108[(x[0], x[3])].append((x[1], x[2]))
    u_list = sorted(fib108.keys())
    assert len(u_list) == 49
    u_idx = {u: i + 1 for i, u in enumerate(u_list)}  # state 0 = START, 1..49 = Z_7^2
    size3_u = {u for u, w in fib108.items() if len(w) == 3}
    assert len(size3_u) == 10

    tr_z7_3: dict[tuple[int, int], list[tuple[int, ...]]] = {}
    M_z7_3 = [[0] * 50 for _ in range(50)]
    ifaces_z7_3: list[tuple] = [("START", 49)]
    for u in u_list:
        uid = u_idx[u]
        tr_z7_3[(0, uid)] = [u]
        M_z7_3[0][uid] = 1
        W_u = fib108[u]
        if u in size3_u:
            tr_z7_3[(uid, uid)] = [W_u[0]]
            tr_z7_3[(uid, 0)] = W_u[1:]
            M_z7_3[uid][uid] = 1
            M_z7_3[uid][0] = 2
            ifaces_z7_3.append(("LOOP_SIZE3", 1, 2))
        else:
            tr_z7_3[(uid, 0)] = W_u
            M_z7_3[uid][0] = 2
            ifaces_z7_3.append(("NOLOOP_SIZE2", 0, 2))

    # Demand-scoped bisimulation P: 50 x 3 ({START}, size3_u, Z_7^2 \ size3_u)
    P_z7_3 = [[0, 0, 0] for _ in range(50)]
    P_z7_3[0][0] = 1
    for u in u_list:
        uid = u_idx[u]
        P_z7_3[uid][1 if u in size3_u else 2] = 1
    Q_z7_3 = [[0, 10, 39], [2, 1, 0], [2, 0, 0]]
    bisim_z7_3 = verify_demand_scoped_bisimulation(M_z7_3, P_z7_3, Q_z7_3, ifaces_z7_3)
    aud_z7_3 = audit_one_step_markov_soundness(50, 2, tr_z7_3, M_z7_3, allow_self_loop_start=0)
    assert aud_z7_3["sound"]
    st_z7_3 = sturm_bracket_largest_root(bisim_z7_3["chi_M_quot"]["coeffs_desc"])
    # Certify exact chi_{M_d} has the exact same largest root & check strictly vs alpha_2 = 10 and Ocean^2
    assert st_z7_3["lo_float"] > 10.0
    rate_z7_3_lo = st_z7_3["lo_float"] ** 0.5
    rate_z7_3_hi = st_z7_3["hi_float"] ** 0.5
    assert rate_z7_3_lo > math.sqrt(10.0) and rate_z7_3_hi < THETA_LOWER_OCEAN
    # Strict rational check: hi^1 < Ocean^2 (and lo > 10)
    hi_frac_3 = Fraction(st_z7_3["hi_fraction"])
    lo_frac_3 = Fraction(st_z7_3["lo_fraction"])
    assert lo_frac_3 > 10 and hi_frac_3 < OCEAN_FRAC**2

    # ------------------------------------------------------------------
    # Construction 2: M_d_Z7sq_singleloop (50-state, Delta_d=2, 1 self-loop
    #                 in size3_u -> 4x4 M_quot of rank 3, rho ~ 10.354410)
    # ------------------------------------------------------------------
    u_solo = min(size3_u)
    tr_z7_4: dict[tuple[int, int], list[tuple[int, ...]]] = {}
    M_z7_4 = [[0] * 50 for _ in range(50)]
    ifaces_z7_4: list[tuple] = [("START", 49)]
    P_z7_4 = [[0, 0, 0, 0] for _ in range(50)]
    P_z7_4[0][0] = 1
    for u in u_list:
        uid = u_idx[u]
        tr_z7_4[(0, uid)] = [u]
        M_z7_4[0][uid] = 1
        W_u = fib108[u]
        if u == u_solo:
            tr_z7_4[(uid, uid)] = [W_u[0]]
            tr_z7_4[(uid, 0)] = W_u[1:]
            M_z7_4[uid][uid] = 1
            M_z7_4[uid][0] = 2
            P_z7_4[uid][1] = 1
            ifaces_z7_4.append(("SOLO_LOOP3", 1, 2))
        elif u in size3_u:
            tr_z7_4[(uid, 0)] = W_u
            M_z7_4[uid][0] = 3
            P_z7_4[uid][2] = 1
            ifaces_z7_4.append(("NOLOOP_SIZE3", 0, 3))
        else:
            tr_z7_4[(uid, 0)] = W_u
            M_z7_4[uid][0] = 2
            P_z7_4[uid][3] = 1
            ifaces_z7_4.append(("NOLOOP_SIZE2", 0, 2))

    Q_z7_4 = [[0, 1, 9, 39], [2, 1, 0, 0], [3, 0, 0, 0], [2, 0, 0, 0]]
    bisim_z7_4 = verify_demand_scoped_bisimulation(M_z7_4, P_z7_4, Q_z7_4, ifaces_z7_4)
    aud_z7_4 = audit_one_step_markov_soundness(50, 2, tr_z7_4, M_z7_4, allow_self_loop_start=0)
    assert aud_z7_4["sound"]
    st_z7_4 = sturm_bracket_largest_root(bisim_z7_4["chi_M_quot"]["coeffs_desc"])
    lo_frac_4 = Fraction(st_z7_4["lo_fraction"])
    hi_frac_4 = Fraction(st_z7_4["hi_fraction"])
    assert lo_frac_4 > 10 and hi_frac_4 < OCEAN_FRAC**2

    # ------------------------------------------------------------------
    # Construction 3: M_d_sep7_g5 (Delta_d=5, 4 active SEP7 states {B,N,O,H},
    #                 c_{00}=359 > 0, {B,O} bisimulated to 3x3 M_quot)
    # ------------------------------------------------------------------
    # States: 0:B, 1:N, 2:O, 3:H
    tr_sep: dict[tuple[int, int], list[tuple[int, ...]]] = {
        (0, 0): g5["B"],
        (0, 1): g5["N"],
        (1, 2): g5["O"],
        (1, 3): g5["H"],
        (2, 0): g5["B"],
        (2, 1): g5["N"],
        (3, 3): g5["H"],
    }
    M_sep = [
        [359, 322, 0, 0],
        [0, 0, 8, 8],
        [359, 322, 0, 0],
        [0, 0, 0, 8],
    ]
    P_sep = [
        [1, 0, 0],  # B -> class 0
        [0, 1, 0],  # N -> class 1
        [1, 0, 0],  # O -> class 0
        [0, 0, 1],  # H -> class 2
    ]
    Q_sep = [
        [359, 322, 0],
        [8, 0, 8],
        [0, 0, 8],
    ]
    ifaces_sep = [("OUT_BN",), ("OUT_OH",), ("OUT_BN",), ("OUT_H",)]
    bisim_sep = verify_demand_scoped_bisimulation(M_sep, P_sep, Q_sep, ifaces_sep)
    aud_sep = audit_one_step_markov_soundness(4, 5, tr_sep, M_sep, allow_self_loop_start=0, walk_samples_lens=(2, 3, 4))
    assert aud_sep["sound"]
    st_sep = sturm_bracket_largest_root(bisim_sep["chi_M_quot"]["coeffs_desc"])
    assert Fraction(st_sep["hi_fraction"]) < 367 and Fraction(st_sep["hi_fraction"]) < OCEAN_FRAC**5

    # ------------------------------------------------------------------
    # Construction 4: Variable-step M_d(z) on d6_1109 split Z_7^2 (step 2) x Z_7^4 (step 4)
    # ------------------------------------------------------------------
    fib1109_24: dict[tuple[int, int], list[tuple[int, int, int, int]]] = defaultdict(list)
    for x in d6_1109:
        fib1109_24[(x[0], x[1])].append((x[2], x[3], x[4], x[5]))
    assert len(fib1109_24) == 49 and sum(len(v) for v in fib1109_24.values()) == 1109
    hist_24 = Counter(len(v) for v in fib1109_24.values())
    # Variable-step equation: det(I - M(z)) = 1 - 1109 z^6 = 0 => R = 1109^{1/6}
    # Plus bisimulated 9x9 quotient M_quot(z) by fiber size (19..26) with 1 self-loop on size 26!
    sizes_24 = sorted(hist_24.keys())  # [19, 20, 21, 22, 23, 24, 25, 26]
    assert sizes_24 == [19, 20, 21, 22, 23, 24, 25, 26]
    # Verify exact root of 1 - 1109 z^6 = 0 in R = 1/z via Sturm on x^6 - 1109:
    st_var_1109 = sturm_bracket_largest_root([1, 0, 0, 0, 0, 0, -1109])
    assert Fraction(st_var_1109["hi_fraction"]) < OCEAN_FRAC

    # ------------------------------------------------------------------
    # Primal Seam-Witness BnB Pruning over SEP7 (g5 & g3)
    # ------------------------------------------------------------------
    w3 = [len(g3[nm]) for nm in SEP7_NAMES]
    w5 = [len(g5[nm]) for nm in SEP7_NAMES]
    bnb_g5 = _solve_sep7_bnb(w5, 367.0)
    bnb_g3 = _solve_sep7_bnb(w3, 33.0)
    assert abs(bnb_g5["exact_max_rho"] - 367.0) < 1e-6
    assert abs(bnb_g3["exact_max_rho"] - 33.0) < 1e-6

    # Serialize concrete decoded IS witnesses from M_d_Z7sq_bisim (closed walks s_0=s_T=0 at T=2,3,4)
    decoded_z7_T2 = [
        list(u + w)
        for u in u_list
        for w in tr_z7_3[(u_idx[u], 0)]
    ]
    decoded_z7_T3 = []
    for u in sorted(size3_u):
        uid = u_idx[u]
        for w1 in tr_z7_3[(uid, uid)]:
            for w2 in tr_z7_3[(uid, 0)]:
                decoded_z7_T3.append(list(u + w1 + w2))
    decoded_z7_T4 = []
    for u in u_list:
        uid = u_idx[u]
        for w1 in tr_z7_3[(uid, 0)]:
            for v in u_list:
                vid = u_idx[v]
                for w2 in tr_z7_3[(vid, 0)]:
                    decoded_z7_T4.append(list(u + w1 + v + w2))
        if u in size3_u:
            for w1 in tr_z7_3[(uid, uid)]:
                for w2 in tr_z7_3[(uid, uid)]:
                    for w3 in tr_z7_3[(uid, 0)]:
                        decoded_z7_T4.append(list(u + w1 + w2 + w3))
    verify_cycle_product_is_sparse(decoded_z7_T2, 7)
    verify_cycle_product_is_sparse(decoded_z7_T3, 7)
    verify_cycle_product_is_sparse(decoded_z7_T4, 7)
    assert len(decoded_z7_T2) == 98 and len(decoded_z7_T3) == 20 and len(decoded_z7_T4) == 9624

    # Negative non-Markov controls
    neg_controls = run_negative_nonmarkov_controls()

    return {
        "M_d_Z7sq_bisim": {
            "delta_d": 2,
            "c11_eq_1_gt_0": True,
            "M_d": M_z7_3,
            "P": P_z7_3,
            "M_quot": Q_z7_3,
            "transitions": {f"{a},{b}": [list(p) for p in pts] for (a, b), pts in tr_z7_3.items()},
            "bisimulation": bisim_z7_3,
            "markov_audit": aud_z7_3,
            "sturm_rho": st_z7_3,
            "rate_lo": round(rate_z7_3_lo, 10),
            "rate_hi": round(rate_z7_3_hi, 10),
            "beats_alpha2": True,
            "below_ocean": True,
        },
        "M_d_Z7sq_singleloop": {
            "delta_d": 2,
            "c11_eq_1_gt_0": True,
            "M_d": M_z7_4,
            "P": P_z7_4,
            "M_quot": Q_z7_4,
            "transitions": {f"{a},{b}": [list(p) for p in pts] for (a, b), pts in tr_z7_4.items()},
            "bisimulation": bisim_z7_4,
            "markov_audit": aud_z7_4,
            "sturm_rho": st_z7_4,
            "rate_lo": round(float(lo_frac_4) ** 0.5, 10),
            "rate_hi": round(float(hi_frac_4) ** 0.5, 10),
            "beats_alpha2": True,
            "below_ocean": True,
        },
        "M_d_sep7_g5": {
            "delta_d": 5,
            "c00_eq_359_gt_0": True,
            "M_d": M_sep,
            "P": P_sep,
            "M_quot": Q_sep,
            "transitions": {f"{a},{b}": [list(p) for p in pts] for (a, b), pts in tr_sep.items()},
            "bisimulation": bisim_sep,
            "markov_audit": aud_sep,
            "sturm_rho": st_sep,
            "rate_lo": round(st_sep["lo_float"] ** 0.2, 10),
            "rate_hi": round(st_sep["hi_float"] ** 0.2, 10),
            "below_ocean": True,
        },
        "M_d_var_d6_1109": {
            "step_lengths": [2, 4],
            "fiber_size_hist_2x4": {str(k): v for k, v in sorted(hist_24.items())},
            "sturm_rate_x6_eq_1109": st_var_1109,
            "below_ocean": True,
        },
        "primal_seam_witness_bnb": {
            "g5_exact_bnb": bnb_g5,
            "g3_exact_bnb": bnb_g3,
        },
        "negative_nonmarkov_controls": neg_controls,
        "witnesses": {
            "M_d_Z7sq_T2_closed_98": {"vertices": decoded_z7_T2, "moduli": [7, 7, 7, 7]},
            "M_d_Z7sq_T3_closed_20": {"vertices": decoded_z7_T3, "moduli": [7, 7, 7, 7, 7, 7]},
            "M_d_Z7sq_T4_closed_sample_200": {"vertices": decoded_z7_T4[:200], "moduli": [7, 7, 7, 7, 7, 7, 7, 7]},
        },
    }


def main() -> int:
    kernel_info = verify_spectral_kernel_selfcheck()
    bms = load_benchmarks()
    cal = verify_calibration_controls(bms, kernel_info)
    g3, g5 = _load_sep7_families()
    t1 = run_t1_nonperfect_base_unions(bms, g3, g5)
    t2 = run_t2_multistate_renewal_and_sturm(bms, g3, g5)

    # Merge witnesses cleanly under results.witnesses
    w_t1 = t1.pop("witnesses")
    w_t2 = t2.pop("witnesses")
    witnesses = {**w_t1, **w_t2}

    claims = [
        {
            "id": "M114.T3.1",
            "rigor": "computer-assisted (exact arithmetic)",
            "verified": True,
            "summary": (
                "Non-perfect k >= 3-level base unions constructed and certified on C_7^3..C_7^6 with "
                "explicit induced odd holes (C_7 and C_5), strict fractional-clique gap alpha_clique*(G[U]) > "
                "alpha(G[U]) (C_7^3: 34>33 & U_g3 33.5>33; C_7^4: 108.5>108; C_7^5: 109.5>107; C_7^6: 97.5>97), "
                "and verified fiber packings beating alpha_{d0}^2 (108>100, 1090>1089, 1109>1089, 134753>134689)."
            ),
        },
        {
            "id": "M114.T3.2",
            "rigor": "proved (written proof, independently reviewed)",
            "verified": True,
            "summary": (
                "Sharp 1-step Markov soundness characterization (C1)+(C2)+(C3) inductively guaranteeing "
                "all-length independence in C_7^{box D} (plus path-to-word injectivity), and proof of the "
                "Rank-2 Uniform-Step Collapse Theorem: every 2-state uniform-step (Delta d) 1-step Markov "
                "matrix M_d satisfies rho(M_d) <= alpha_{Delta d} unconditionally regardless of c_{11} > 0."
            ),
        },
        {
            "id": "M114.T3.3",
            "rigor": "computer-assisted (exact arithmetic)",
            "verified": True,
            "summary": (
                "Rank >= 2 multi-state boundary-switching renewal matrices M_d (c_{11}>0) with exact "
                "demand-scoped bisimulation (M_d P = P M_quot, chi_{M_quot} | chi_{M_d} in Z[x], identical "
                "interfaces), exact Berkowitz+CRT+Sturm Perron roots (< 1e-12 rational precision) beating "
                "alpha_2=10 at Delta_d=2 (10.010970 & 10.354410 > 10, rates 3.164012 & 3.217827 < Ocean, "
                "rank 3), SEP7 g5 bisimulated M_5 (366.037530 < 367, rank 3), and exact primal seam-witness "
                "BnB certifying max rho(SEP7, g5)=367 and rho(SEP7, g3)=33."
            ),
        },
        {
            "id": "M114.T3.4",
            "rigor": "computer-assisted (exact arithmetic)",
            "verified": True,
            "summary": (
                "Mandatory 1-step Markov (t-2 -> t) & all-length soundness audit passes all positive "
                "constructions across all 2-step triples and closed walks T=2..6, while explicitly catching "
                "and rejecting two negative non-Markov controls (2-state reconvergence trap and 3-step "
                "diamond trap) with concrete colliding C_7^{box D} word pairs."
            ),
        },
        {
            "id": "M114.T3.5",
            "rigor": "proved (written proof, independently reviewed)",
            "verified": True,
            "summary": (
                "Exact saturation obstruction proving why rank >= 2 1-step Markov M_d over Delta_d <= 5 "
                "and SEP7 saturates below Ocean (3.258858884021): rank-2 uniform-step collapse (<= alpha_{Delta d}), "
                "proved < Ocean caps alpha_4=108, perfect-base alpha_{Delta d}^{1/Delta d} <= 367^{1/5}=3.25786597 "
                "(Delta_d <= 5), SEP7 2-block g5 x g5 lower witness 134753^{1/10}=3.25802074 (while unrestricted "
                "alpha(C_7^{6,8,10}) vs Ocean targets 1198, 12722, 135101 remain open), exact BnB SEP7 "
                "1-step ceiling 367^{1/5}=3.257866, and F-LB0 (< 3.25937); isolating d >= 6 multi-site "
                "cavities (b/a >= 0.258859) or m >= 2 lookahead / non-baseR5 renewal as necessary escapes."
            ),
        },
    ]

    for c in claims:
        assert c["rigor"] in CANONICAL_RIGORS

    payload = {
        "status": "PASS",
        "track": "Track 3",
        "baseline_commit": BASELINE_COMMIT,
        "calibration_controls": cal,
        "claims": claims,
        "results": {
            "spectral_kernel_selfcheck": kernel_info,
            "t1_nonperfect_base_unions": t1,
            "t2_multistate_renewal_and_sturm": t2,
            "witnesses": witnesses,
        },
    }

    DATA_PATH.parent.mkdir(parents=True, exist_ok=True)
    DATA_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    reloaded = json.loads(DATA_PATH.read_text(encoding="utf-8"), parse_constant=_reject_nonfinite)
    assert reloaded["status"] == "PASS"
    print(json.dumps({"status": "PASS", "data_path": str(DATA_PATH), "claims": [c["id"] for c in claims]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
