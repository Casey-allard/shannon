#!/usr/bin/env python3
"""p1d-w2 exact statistical-mechanics / cluster-expansion computations for Theta(C7).

Everything here is deterministic and uses exact integer / rational arithmetic,
except clearly labelled high-precision decimal root displays (obtained by exact
dyadic rational bisection) and a double-precision numpy cross-check.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --json-out output.json
"""
from __future__ import annotations

import argparse
import decimal
import itertools
import json
import math
import sys
import time
from decimal import Decimal
from fractions import Fraction

import numpy as np

decimal.getcontext().prec = 100

# Exact theta(C7) as a Python float (only used for display/comparisons where
# the gaps are O(0.1), far above double precision).
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)

# The exact degree-33 independence polynomial of C7^3, imported from the
# archived Stage-37 exact computation
# research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_2_c7_cubed_exact_poly.txt
# and p2_2_c7_cubed_leeyang_60dps.json. It is independently re-verified here
# (positive integer coefficients, sum, exact Sturm real-rootedness, exact
# root isolation). Its coefficients are NOT recomputed from scratch: the
# 343-vertex orbit-DP is prior art.
C7_CUBE_COEFFS = [
    1, 343, 54194, 5242755, 348220117, 16880100846, 619856860637,
    17668550780020, 397503873157755, 7140822108045010, 103256341530094228,
    1208379682299040097, 11483594994343870993, 88773153129311774886,
    558372685389224484142, 2854511602039191207134,
    11831994054832421721251, 39614620765198802830969,
    106563544761813093156944, 228672260406117299357404,
    387782820912045100186295, 513311461932082272803694,
    521800860241935956354575, 398468637720276058898802,
    221684372042404031005427, 85936490235418958609621,
    21672251546911747738978, 3173782108774193843129,
    222541012226159570580, 6664108832773132300, 73566356027385872,
    211899257833144, 119617597736, 16672544,
]

# The archived C7^2 coefficients (from PROBLEM_ANATOMY_PHYSICS.md), used only
# as a cross-check of our independent exact transfer-matrix computation.
C7_SQ_ARCHIVE_COEFFS = [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980]

C7_COEFFS = [1, 7, 14, 7]


# ---------------------------------------------------------------------------
# Basic exact polynomial utilities (ascending coefficients, Python ints)
# ---------------------------------------------------------------------------
def trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def primitive_pos(p):
    """Divide by positive content; do NOT change the leading sign."""
    p = trim(p)
    g = 0
    for c in p:
        g = math.gcd(g, abs(c))
    if g > 1:
        p = [c // g for c in p]
    return p


def derivative(p):
    return trim([i * p[i] for i in range(1, len(p))] or [0])


def prem_sturm(A, B):
    """Primitive pseudo-remainder; returns a positive multiple of -rem(A,B).

    Uses prem = lc(B)^(degA-degB+1) * A mod B, then divides by a positive
    content so signs are preserved exactly.
    """
    A = trim(A)
    B = trim(B)
    if len(A) < len(B):
        return [0]
    lB = B[-1]
    delta = (len(A) - 1) - (len(B) - 1)
    R = list(A)
    for i in range(delta, -1, -1):
        R = trim(R)
        if len(R) - 1 < len(B) - 1 + i:
            continue
        lR = R[-1]
        new = [lB * c for c in R]
        for j, c in enumerate(B):
            new[j + i] -= lR * c
        new = trim(new)
        R = new if new else [0]
    # prem = lB^(delta+1) * A mod B.  true rem = prem / lB^(delta+1).
    sign = 1 if (lB > 0 or (delta + 1) % 2 == 0) else -1
    # next Sturm polynomial is -rem = -prem * sign / |lB|^(delta+1)
    R = [-sign * c for c in R]
    return primitive_pos(R)


def sturm_chain(p):
    p = primitive_pos(p)
    chain = [p, primitive_pos(derivative(p))]
    while chain[-1] != [0]:
        nxt = prem_sturm(chain[-2], chain[-1])
        if nxt == [0]:
            break
        chain.append(nxt)
    return chain


def poly_sign_at(p, x: Fraction) -> int:
    """Exact sign of p(x) for a rational x (fast integer path for dyadic x)."""
    if x == 0:
        for c in p:
            if c != 0:
                return 1 if c > 0 else -1
        return 0
    a, b = x.numerator, x.denominator
    if b >= 1 and (b & (b - 1)) == 0:
        val = p[-1]
        bk = 1
        for i in range(len(p) - 2, -1, -1):
            bk *= b
            val = val * a + p[i] * bk
        return 1 if val > 0 else (-1 if val < 0 else 0)
    val = Fraction(p[-1])
    for c in reversed(p[:-1]):
        val = val * x + c
    return 1 if val > 0 else (-1 if val < 0 else 0)


def variations(signs):
    signs = [s for s in signs if s != 0]
    return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])


def V_at(chain, x: Fraction) -> int:
    return variations([poly_sign_at(p, x) for p in chain])


def V_inf(chain) -> int:
    return variations([1 if p[-1] > 0 else -1 for p in chain])


def eval_poly_exact(p, x):
    val = Fraction(p[-1])
    for c in reversed(p[:-1]):
        val = val * x + c
    return val


def isolate_positive_roots(q, Pbits=190):
    """Exact Sturm isolation + dyadic bisection for all positive simple roots of q.

    Returns list of dicts (lo, hi as Fractions, width, decimal midpoint,
    plus a 45-decimal-place string).
    """
    q = trim(q)
    assert q[-1] != 0
    chain = sturm_chain(q)
    # Squarefree iff the last non-zero Sturm polynomial is a non-zero constant.
    squarefree = len(chain[-1]) == 1 and chain[-1][0] != 0
    n_pos = V_at(chain, Fraction(0)) - V_inf(chain)
    B = 2 + max(abs(q[k]) // abs(q[-1]) for k in range(len(q) - 1))
    stack = [(Fraction(0), Fraction(B), n_pos)]
    intervals = []
    while stack:
        lo, hi, c = stack.pop()
        if c <= 0:
            continue
        mid = (lo + hi) / 2
        # Choose a split point that is not an exact rational root (generic;
        # if it is, halve again towards hi).
        while eval_poly_exact(q, mid) == 0:
            mid = (mid + hi) / 2
        cL = V_at(chain, lo) - V_at(chain, mid)
        cR = V_at(chain, mid) - V_at(chain, hi)
        assert cL + cR == c, (lo, hi, c, cL, cR)
        if cL == 1 and cR == 0:
            intervals.append((lo, mid))
        elif cL == 0 and cR == 1:
            intervals.append((mid, hi))
        else:
            if cR:
                stack.append((mid, hi, cR))
            if cL:
                stack.append((lo, mid, cL))
    # Refine each isolating interval by sign bisection to width < 2^-Pbits.
    out = []
    target = Fraction(1, 1 << Pbits)
    for (lo, hi) in sorted(intervals):
        slo = poly_sign_at(q, lo)
        shi = poly_sign_at(q, hi)
        assert slo != 0 and shi != 0 and slo * shi < 0
        while hi - lo > target:
            mid = (lo + hi) / 2
            sm = poly_sign_at(q, mid)
            if sm == 0:
                lo = hi = mid
                break
            if sm == slo:
                lo = mid
            else:
                hi = mid
        mid = (lo + hi) / 2
        dm = Decimal(mid.numerator) / Decimal(mid.denominator)
        width = hi - lo
        out.append(
            {
                "lo": lo,
                "hi": hi,
                "width": width,
                "decimal": dm,
                "decimal_45": f"{dm:.45f}",
            }
        )
    return {
        "squarefree": squarefree,
        "n_positive_roots_of_Z(-x)": n_pos,
        "cauchy_B": B,
        "chain_length": len(chain),
        "max_chain_leading_bits": max(abs(p[-1]).bit_length() for p in chain),
        "roots": out,
    }


# ---------------------------------------------------------------------------
# Exact transfer matrix for I(C7 boxtimes C7; z)
# ---------------------------------------------------------------------------
def c7_independent_masks():
    masks = []
    for m in range(1 << 7):
        ok = True
        for i in range(7):
            if (m >> i) & 1 and (m >> ((i + 1) % 7)) & 1:
                ok = False
                break
        if ok:
            masks.append(m)
    return masks


def c7sq_transfer_polynomial():
    masks = c7_independent_masks()
    assert len(masks) == 29
    pop = [m.bit_count() for m in masks]

    def compat(a, b):
        for i in range(7):
            if (a >> i) & 1:
                for j in range(7):
                    if (b >> j) & 1:
                        d = (i - j) % 7
                        if d in (0, 1, 6):
                            return False
        return True

    n = len(masks)
    W = [[compat(masks[i], masks[j]) for j in range(n)] for i in range(n)]
    in_nbr = [[i for i in range(n) if W[i][j]] for j in range(n)]
    # Maximum independent set in C7 has size 3, so along seven cyclic slices
    # the degree is at most 7*3 = 21.  No other truncation is used.
    maxdeg = 21
    total = [0] * (maxdeg + 1)
    for s0 in range(n):
        dp = [[0] * (maxdeg + 1) for _ in range(n)]
        d0 = pop[s0]
        dp[s0][d0] = 1
        for step in range(6):
            ndp = [[0] * (maxdeg + 1) for _ in range(n)]
            for T in range(n):
                sh = pop[T]
                row = ndp[T]
                for S in in_nbr[T]:
                    src = dp[S]
                    for k in range(maxdeg + 1 - sh):
                        v = src[k]
                        if v:
                            row[k + sh] += v
            dp = ndp
        # close the 7-cycle: require last slice compatible with s0
        for S in in_nbr[s0]:
            src = dp[S]
            for k in range(maxdeg + 1):
                total[k] += src[k]
    return trim(total)


# ---------------------------------------------------------------------------
# Exact Mayer / cluster coefficients [z^m] log Z(z)  (rational)
# ---------------------------------------------------------------------------
def log_series_coeffs(i_coeffs, M):
    """c_n = [z^n] log(sum i_k z^k) for n=1..M, as exact Fractions."""
    i = list(i_coeffs)
    c = [Fraction(0)] * (M + 1)
    for n in range(1, M + 1):
        in_ = Fraction(i[n]) if n < len(i) else Fraction(0)
        tot = Fraction(0)
        for k in range(1, n):
            ik = i[n - k] if n - k < len(i) else 0
            if ik:
                tot += k * c[k] * ik
        c[n] = in_ - tot / n
    return c


def frac_str(f: Fraction) -> str:
    if f.denominator == 1:
        return str(f.numerator)
    return f"{f.numerator}/{f.denominator}"


# ---------------------------------------------------------------------------
# m=4 exact hom_clos(F -> C7) enumeration over all connected labelled graphs
# ---------------------------------------------------------------------------
def hom_clos_count(n, edges):
    """Number of maps f: [n]->Z7 with f(v)-f(u) in {0,1,6} mod 7 for every edge."""
    allowed = [[False] * 7 for _ in range(7)]
    for a in range(7):
        for d in (-1, 0, 1):
            allowed[a][(a + d) % 7] = True
    # precompute allowed neighbour lists
    nbr = [[b for b in range(7) if allowed[a][b]] for a in range(7)]
    cnt = 0
    for f in itertools.product(range(7), repeat=n):
        ok = True
        for (u, v) in edges:
            if not allowed[f[u]][f[v]]:
                ok = False
                break
        if ok:
            cnt += 1
    return cnt


def connected_labelled_graphs(n):
    verts = list(range(n))
    all_edges = [(u, v) for u in verts for v in verts if u < v]
    E = len(all_edges)
    out = []
    for mask in range(1 << E):
        edges = [all_edges[k] for k in range(E) if (mask >> k) & 1]
        # connectivity by BFS
        adj = {v: [] for v in verts}
        for (u, v) in edges:
            adj[u].append(v)
            adj[v].append(u)
        seen = {0}
        stack = [0]
        while stack:
            u = stack.pop()
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        if len(seen) == n:
            out.append(edges)
    return out


# ---------------------------------------------------------------------------
# Exact Newton-degree-test vacuity
# ---------------------------------------------------------------------------
def newton_vacuity(i_coeffs):
    """For real-rooted positive-coefficient degree d polynomial i(z), test whether
    the Newton necessary conditions for a candidate degree A >= d can ever fail.

    b_k(A)=i_k/C(A,k); Newton requires b_k^2 >= b_{k-1} b_{k+1} for k=1..d-1.
    This is equivalent to
        R_k := i_k^2/(i_{k-1} i_{k+1}) >= (A-k+1)(k+1)/(k(A-k)).
    For each k let T_k = R_k * k/(k+1).  If T_k>1, the inequality holds exactly
    for all integers A >= k + 1/(T_k-1).
    """
    i = list(i_coeffs)
    d = len(i) - 1
    R = {}
    thresholds = []
    T_le_1 = []
    for k in range(1, d):
        Rk = Fraction(i[k] * i[k], i[k - 1] * i[k + 1])
        R[k] = Rk
        Tk = Rk * Fraction(k, k + 1)
        if Tk <= 1:
            T_le_1.append(k)
            thresholds.append(None)
        else:
            thr = Fraction(k) + Fraction(1) / (Tk - 1)
            thresholds.append(thr)
    if T_le_1:
        return {
            "always_fails_at_k": T_le_1,
            "note": "Newton necessary condition fails for every A at these k",
        }
    max_thr = max(thresholds)
    A_min = max(d, math.ceil(max_thr))
    # Exact verification of the finite range A = d .. A_min-1.
    failures = []
    checks = 0
    for A in range(d, A_min):
        for k in range(1, d):
            lhs = i[k] * i[k] * (A - k) * k
            rhs = i[k - 1] * i[k + 1] * (A - k + 1) * (k + 1)
            checks += 1
            if lhs < rhs:
                failures.append((A, k))
    return {
        "degree": d,
        "R_k": {str(k): frac_str(R[k]) for k in R},
        "T_le_1": T_le_1,
        "max_exact_threshold_as_rational": frac_str(max_thr),
        "A_min_all_A_ge_pass_by_proof": A_min,
        "finite_range_checked": [d, A_min - 1],
        "exact_checks_in_finite_range": checks,
        "failures_in_finite_range": failures,
        "conclusion": (
            "No integer A >= degree satisfies b_k^2 < b_{k-1}b_{k+1} at any k; "
            "the Newton/real-rootedness degree test excludes no candidate degree."
            if not failures
            else "failures found"
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--json-out", default="output.json")
    args = parser.parse_args()
    t0 = time.time()
    out = {
        "agent": "p1d-w2",
        "pod": "pod1_transplant",
        "subteam": "statistical_mechanics",
        "python": sys.version,
        "numpy": np.__version__,
        "mpmath_installed": False,
        "sympy_installed": False,
        "theta_C7_float": THETA,
        "vartheta_C7_complement": 7.0 / THETA,
        "sqrt5": SQRT5,
        "polynomials": {},
        "sturm_and_roots": {},
        "mayer": {},
        "thermodynamics": {},
        "newton_degree_tests": {},
        "leeyang_radius": {},
        "checks": {},
    }

    # --- 1. exact polynomials -------------------------------------------------
    p1 = C7_COEFFS
    p3 = C7_CUBE_COEFFS
    p2 = c7sq_transfer_polynomial()
    assert [int(c) for c in p2[: len(C7_SQ_ARCHIVE_COEFFS)]] == C7_SQ_ARCHIVE_COEFFS
    assert all(c == 0 for c in p2[len(C7_SQ_ARCHIVE_COEFFS):])
    p2 = p2[: len(C7_SQ_ARCHIVE_COEFFS)]
    # elementary independent-set-count sanity checks (all-d formulas)
    for d, p in ((1, p1), (2, p2), (3, p3)):
        assert p[0] == 1
        assert p[1] == 7 ** d
        assert p[2] == 7 ** d * (7 ** d - 3 ** d) // 2
        assert p[-1] > 0 and all(c > 0 for c in p)
    out["polynomials"] = {
        "C7": {"coeffs": p1, "degree": len(p1) - 1, "source": "exact (1+7z+14z^2+7z^3)"},
        "C7_sq": {
            "coeffs": p2,
            "degree": len(p2) - 1,
            "source": "own exact transfer matrix over the 29 independent 7-subsets of C7, 7 cyclic slices, no truncation beyond the structural maximum 7*3=21; degrees >10 vanish identically",
            "matches_archived_coefficients": True,
            "Z_at_1": sum(p2),
        },
        "C7_cube": {
            "coeffs": p3,
            "degree": len(p3) - 1,
            "source": "imported prior-art exact polynomial from Stage 37 (p2_2_c7_cubed_exact_poly.txt); independently re-verified here by exact Sturm analysis, sum, positivity and root isolation",
            "Z_at_1": sum(p3),
            "archived_Z_at_1": 2544256835855451311632423,
            "Z_at_1_matches_archive": sum(p3) == 2544256835855451311632423,
        },
    }
    out["polynomials"]["C7_sq"]["Z_at_1"] = sum(p2)

    # --- 2. exact Sturm real-rootedness + exact root isolation ----------------
    for name, p in (("C7", p1), ("C7_sq", p2), ("C7_cube", p3)):
        t = time.time()
        # Q(x)=Z(-x) has positive roots x_k; Z's roots are -x_k.
        q = [(c if k % 2 == 0 else -c) for k, c in enumerate(p)]
        res = isolate_positive_roots(q, Pbits=190)
        roots = res.pop("roots")
        # second method: numpy double roots (highest coefficient first)
        nr = np.roots(np.array(list(reversed(p)), dtype=float))
        max_imag = float(np.max(np.abs(nr.imag)))
        # residuals of numpy roots in the monic-ish polynomial p(-x) or p directly
        # evaluate p(z) by Horner in float (ascending coeffs -> reversed Horner)
        max_abs_p = 0.0
        for z in nr:
            val = 0j
            for c in reversed(p):
                val = val * z + c
            max_abs_p = max(max_abs_p, abs(val))
        # sorted real values ascending (most negative first)
        nr_sorted = sorted([complex(z).real for z in nr])
        # roots x_k are ascending; z_k=-x_k is then descending.  Reverse to
        # get the negative roots ascending for display/comparison.
        roots_z_asc = list(reversed(roots))
        dec_vals_asc = [-r["decimal"] for r in roots_z_asc]
        diffs = []
        for a, b in zip(dec_vals_asc, nr_sorted):
            diffs.append(abs(float(a) - b))
        # root magnitudes (positive x_k) sorted asc
        mags = [r["decimal"] for r in roots]
        # gap structure: ratios > 4.0 delimit bands
        ratio_info = []
        band_sizes = [1]
        for k in range(1, len(mags)):
            ratio = mags[k] / mags[k - 1]
            ratio_info.append({"k": k, "ratio": f"{ratio:.9f}"})
            if ratio > Decimal(4):
                band_sizes.append(1)
            else:
                band_sizes[-1] += 1
        entry = {
            "sturm_squarefree": res["squarefree"],
            "sturm_positive_roots_of_Z(-x)": res["n_positive_roots_of_Z(-x)"],
            "degree": len(p) - 1,
            "all_roots_real_negative": res["n_positive_roots_of_Z(-x)"] == len(p) - 1 and res["squarefree"],
            "sturm_chain_length": res["chain_length"],
            "sturm_cauchy_box_B_bits": res["cauchy_B"].bit_length(),
            "sturm_max_chain_leading_coeff_bits": res["max_chain_leading_bits"],
            "isolating_interval_width_bits": "2^-190",
            "roots_negative_high_precision_45dp_ascending": [
                "-" + r["decimal_45"] for r in roots_z_asc
            ],
            "root_magnitudes_45dp_ascending": [r["decimal_45"] for r in roots],
            "min_modulus": f"{min(mags):.45f}",
            "max_modulus": f"{max(mags):.45f}",
            "min_modulus_float": float(min(mags)),
            "max_modulus_float": float(max(mags)),
            "perp_gap_ratios_over_4": [ri for ri in ratio_info if float(ri["ratio"]) > 4.0],
            "band_sizes_by_gap_over_4_in_magnitude_order": band_sizes,
            "numpy_second_method": {
                "max_imag_abs": max_imag,
                "n_complex_above_1e-9": int(np.sum(np.abs(nr.imag) > 1e-9)),
                "max_abs_p_at_numpy_root": max_abs_p,
                "max_abs_difference_exact_vs_numpy_sorted": max(diffs) if diffs else 0.0,
            },
            "runtime_seconds": time.time() - t,
        }
        out["sturm_and_roots"][name] = entry
        # archive cross-check for C7^3 60-digit roots
        if name == "C7_cube":
            with open(
                "research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_2_c7_cubed_leeyang_60dps.json",
                encoding="utf-8",
            ) as f:
                arch = json.load(f)
            # roots (positive x_k) are ascending; z=-x is descending.  The
            # archived JSON list is already stored in that descending order
            # (first -0.0212..., last -4632.70...).
            stored = [Decimal(x[0]) for x in arch["roots_60dps"]]
            assert all(stored[i] >= stored[i + 1] for i in range(len(stored) - 1))
            # all stored roots should lie inside our exact isolating intervals
            inside = 0
            max_abs_diff = Decimal(0)
            max_rel_diff = Decimal(0)
            for r, s in zip(roots, stored):
                loD = Decimal(r["lo"].numerator) / Decimal(r["lo"].denominator)
                hiD = Decimal(r["hi"].numerator) / Decimal(r["hi"].denominator)
                xs = -s  # archived root z=-x, compare positive x to our x-interval
                mid = (loD + hiD) / 2
                d = abs(mid - xs)
                # archived roots carry 60 significant digits, so their absolute
                # rounding error scales with |x|; accept relative error < 1e-56.
                rel = d / max(Decimal(1), abs(xs))
                if d <= max(hiD - loD, Decimal("1e-56") * max(Decimal(1), abs(xs))):
                    inside += 1
                if d > max_abs_diff:
                    max_abs_diff = d
                if rel > max_rel_diff:
                    max_rel_diff = rel
            entry["archive_60digit_roots"] = {
                "n": len(stored),
                "n_agree_with_exact_roots_within_60sig_rounding": inside,
                "max_abs_difference_to_interval_midpoint": str(max_abs_diff),
                "max_relative_difference_to_interval_midpoint": str(max_rel_diff),
                "archived_R_min": arch["R_min"],
                "archived_R_max": arch["R_max"],
                "archived_max_rel_residual_100dps": arch["max_rel_residual_100dps"],
            }
        # band structure for d=2: read off 9 gas + 1 satellite; d=3: 27+3+3
        if name == "C7_sq":
            entry["band_reading"] = "9 gas roots + 1 satellite (largest), gap ratio 78.3327/1.75215"
        if name == "C7_cube":
            entry["band_reading"] = (
                "27 gas roots + 3 mid satellite roots (gap 6.1448x) + 3 ultra-high "
                "satellite roots (gap 4.7056x); the ultra-high tier itself splits 1+2 "
                "across an internal ratio 6.9444x"
            )

    # --- 3. Mayer / cluster coefficients --------------------------------------
    mayer = {"definition": "c_m(d) = [z^m] log Z(C7^d; z), exact rationals", "tables": {}}
    for d, p in ((1, p1), (2, p2), (3, p3)):
        deg = len(p) - 1
        c = log_series_coeffs(p, 140)
        # exact closed-form checks m=1,2,3
        checks = {}
        c1_formula = Fraction(7 ** d)
        c2_formula = Fraction(-(21 ** d), 2)
        c3_formula = Fraction(3 * 63 ** d - 49 ** d, 6)
        checks["m=1: 7^d"] = (c[1] == c1_formula)
        checks["m=2: -21^d/2"] = (c[2] == c2_formula)
        checks["m=3: (3*63^d-49^d)/6"] = (c[3] == c3_formula)
        # growth of |c_n|^(1/n) toward 1/R_min
        growth = []
        Rmin = Decimal(out["sturm_and_roots"]["C7" if d == 1 else ("C7_sq" if d == 2 else "C7_cube")]["min_modulus"])
        invR = (Decimal(1) / Rmin)
        for n in (1, 2, 3, 5, 10, 20, 40, 80, 120, 140):
            f = abs(c[n])
            if f == 0:
                val = 0.0
            else:
                val = float((Decimal(f.numerator) / Decimal(f.denominator)).ln() / Decimal(n))
                val = math.exp(val)
            growth.append({"n": n, "abs_c_n_pow_1_over_n": val})
        mayer["tables"][f"d={d}"] = {
            "degree": deg,
            "closed_form_checks_m1_m2_m3": checks,
            "c_m_exact_strings_m1_to_12": {str(n): frac_str(c[n]) for n in range(1, 13)},
            "c_m_exact_strings_all_1_to_degree": {str(n): frac_str(c[n]) for n in range(1, deg + 1)},
            "growth_abs_c_n_pow_1_over_n": growth,
            "one_over_R_min": str(invR)[:30],
        }
    # m=4 graph enumeration
    t = time.time()
    conn4 = connected_labelled_graphs(4)
    assert len(conn4) == 38
    hom_counts = {}
    for edges in conn4:
        h = hom_clos_count(4, edges)
        key = (len(edges), h)
        hom_counts[key] = hom_counts.get(key, 0) + 1
    c4_checks = {}
    for d, p in ((1, p1), (2, p2), (3, p3)):
        c = log_series_coeffs(p, 4)
        total = Fraction(0)
        for edges in conn4:
            h = hom_clos_count(4, edges)
            sign = -1 if len(edges) % 2 else 1
            total += Fraction(sign * (h ** d), 24)
        c4_checks[f"d={d}"] = {
            "exact_from_log": frac_str(c[4]),
            "from_38_connected_labelled_graphs": frac_str(total),
            "match": c[4] == total,
        }
    mayer["m=4_graph_enumeration"] = {
        "n_connected_labelled_graphs_on_4_vertices": len(conn4),
        "hom_clos_multiset_(edges,hom,multiplicity)": [
            {"edges": k[0], "hom": k[1], "multiplicity": v} for k, v in sorted(hom_counts.items())
        ],
        "formula": "c_4(d) = (1/24) sum_{F connected labelled on 4 verts} (-1)^{|E(F)|} hom_clos(F->C7)^d",
        "checks": c4_checks,
        "runtime_seconds": time.time() - t,
    }
    out["mayer"] = mayer

    # --- 4. thermodynamics / hard-core pressure -------------------------------
    alpha = {1: 3, 2: 10, 3: 33}
    thermo = {
        "alpha_d": {str(d): alpha[d] for d in (1, 2, 3)},
        "alpha_d_pow_1_over_d": {str(d): alpha[d] ** (1.0 / d) for d in (1, 2, 3)},
        "theta_C7": THETA,
        "vartheta_C7_complement": 7.0 / THETA,
        "fixed_lambda": {},
    }
    lam_list = [1, 2, 3, 5, 10, 100, 1000]
    for lam in lam_list:
        row = {}
        for d, p in ((1, p1), (2, p2), (3, p3)):
            Z = 0
            for c in reversed(p):
                Z = Z * lam + c
            lnZ = Decimal(Z).ln()
            root_lnZ = (lnZ.ln() / Decimal(d)).exp()  # (ln Z)^(1/d)
            per_dim = lnZ / Decimal(d)  # (1/d) ln Z
            if lam == 1:
                annealed = None
                annealed_root = None
                ratio = None
            else:
                annealed = lnZ / Decimal(lam).ln()
                annealed_root = (annealed.ln() / Decimal(d)).exp()
                ratio = annealed / Decimal(alpha[d])
            row[f"d={d}"] = {
                "Z_d_lambda_exact": str(Z),
                "ln_Z": str(lnZ)[:40],
                "(1/d)_ln_Z": str(per_dim)[:40],
                "(ln_Z)^(1/d)": str(root_lnZ)[:40],
                "annealed_B_d_lambda": None if annealed is None else str(annealed)[:40],
                "annealed_B_d_lambda^(1/d)": None if annealed_root is None else str(annealed_root)[:40],
                "annealed_B_over_alpha_d": None if ratio is None else str(ratio)[:40],
            }
        thermo["fixed_lambda"][f"lambda={lam}"] = row
    thermo["asymptotic_identities"] = {
        "identity_1": "(ln Z_d(lambda))^(1/d) -> Theta(C7) for every fixed lambda>0.",
        "identity_2": "(ln Z_d(lambda)/ln lambda)^(1/d) -> Theta(C7) for every fixed lambda>1, i.e. the annealed hard-core bound is asymptotically exact in the d-th-root exponent and cannot certify Theta<theta.",
        "divergence": "(1/d) ln Z_d(lambda) -> +infinity for every fixed lambda>0 (F19-C1): no finite-activity Gibbs pressure per dimension exists; only double-log / max-plus limits survive.",
        "sandwich": "(1+lambda)^{alpha_d} <= Z_d(lambda) <= (#independent sets)(1+lambda)^{alpha_d} <= (alpha_d+1) C(7^d, alpha_d) (1+lambda)^{alpha_d}; hence ln Z_d = O(d * alpha_d) and both (ln Z_d)^{1/d} and (ln Z_d/ln lambda)^{1/d} tend to Theta(C7) for fixed lambda>0 (lambda>1 resp.).",
    }
    out["thermodynamics"] = thermo

    # --- 5. exact Newton degree-test vacuity ----------------------------------
    for d, p in ((1, p1), (2, p2), (3, p3)):
        out["newton_degree_tests"][f"d={d}"] = newton_vacuity(p)

    # --- 6. Lee-Yang radius ledger --------------------------------------------
    lr = {"definition": "R_d = min_j |z_j|, the Taylor/Mayer radius of log Z_d at 0", "entries": {}}
    for d, name in ((1, "C7"), (2, "C7_sq"), (3, "C7_cube")):
        e = out["sturm_and_roots"][name]
        Rmin = Decimal(e["min_modulus"])
        Rmax = Decimal(e["max_modulus"])
        p = {"C7": p1, "C7_sq": p2, "C7_cube": p3}[name]
        ek_min_ratio = min(Fraction(p[k], p[k + 1]) for k in range(len(p) - 1))
        lr["entries"][f"d={d}"] = {
            "R_min": e["min_modulus"],
            "R_max": e["max_modulus"],
            "R_min_pow_1_over_d": str((Rmin.ln() / Decimal(d)).exp())[:25],
            "R_max_pow_1_over_d": str((Rmax.ln() / Decimal(d)).exp())[:25],
            "1_over_R_min_pow_1_over_d": str((-Rmin.ln() / Decimal(d)).exp())[:25],
            "Enestrom_Kakeya_min_ratio_a_k_over_a_kplus1": frac_str(ek_min_ratio),
            "Enestrom_Kakeya_min_ratio_float": float(ek_min_ratio),
            "Enestrom_Kakeya_equals_1_over_7_to_d": ek_min_ratio == Fraction(1, 7 ** d),
            "gap_ratios_over_4": e["perp_gap_ratios_over_4"],
            "band_sizes": e["band_sizes_by_gap_over_4_in_magnitude_order"],
        }
    lr["all_d_statements"] = {
        "EK_lower_bound": "For every d>=1, min_k a_k/a_{k+1} <= a_0/a_1 = 1/7^d, so the Enestrom-Kakeya zero-free disk is never larger than |z| < 7^{-d}; it shrinks to 0 exponentially.",
        "conditional_real_rooted_upper": "If all roots of Z_d are real and negative, the reciprocal roots w_k=1/x_k satisfy sum w_k = i_1 = 7^d and sum w_k^2 = i_1^2 - 2 i_2 = 21^d, hence max w_k >= (sum w^2)/(sum w) = 3^d and R_d <= 3^{-d}.",
        "verified_real_rooted_d": [1, 2, 3],
        "sage": "No all-d certificate of real-rootedness is known; Heilmann-Lieb (claw-free) does not apply for d>=2 because {-1,+1}^d is a 2^d-claw in the neighbourhood of 0.",
    }
    out["leeyang_radius"] = lr

    # --- 7. checks -------------------------------------------------------------
    out["checks"] = {
        "C7_sq_exact_transfer_matches_archive": out["polynomials"]["C7_sq"]["matches_archived_coefficients"],
        "C7_cube_sum_matches_archive": out["polynomials"]["C7_cube"]["Z_at_1_matches_archive"],
        "all_three_all_real_negative": all(
            out["sturm_and_roots"][n]["all_roots_real_negative"] for n in ("C7", "C7_sq", "C7_cube")
        ),
        "numpy_second_method_no_complex_above_1e-9": all(
            out["sturm_and_roots"][n]["numpy_second_method"]["n_complex_above_1e-9"] == 0
            for n in ("C7", "C7_sq", "C7_cube")
        ),
        "mayer_m1_m2_m3_match_closed_forms_d1_d2_d3": all(
            all(v for v in out["mayer"]["tables"][f"d={d}"]["closed_form_checks_m1_m2_m3"].values())
            for d in (1, 2, 3)
        ),
        "mayer_c4_matches_graph_enumeration_d1_d2_d3": all(
            v["match"] for v in out["mayer"]["m=4_graph_enumeration"]["checks"].values()
        ),
        "newton_degree_test_no_failure_all_A_ge_degree": all(
            out["newton_degree_tests"][f"d={d}"]["failures_in_finite_range"] == []
            for d in (1, 2, 3)
        ),
        "archive_60digit_roots_all_agree_with_own_exact_roots": out["sturm_and_roots"]["C7_cube"]["archive_60digit_roots"]["n_agree_with_exact_roots_within_60sig_rounding"] == 33,
    }
    out["runtime_seconds"] = time.time() - t0
    out["verdict"] = {
        "status": "killed (no candidate)",
        "summary": (
            "Exact independence polynomials of C7, C7^2, C7^3 are all real negative-rooted; "
            "Mayer coefficients have exact multiplicative all-d closed forms for m<=4; "
            "the zero-free/Mayer radius shrinks (EK <= 7^-d; exact R_d: 0.2630, 0.07315, 0.02121); "
            "the Newton/real-rootedness degree test excludes no degree A>=alpha_d; "
            "the annealed hard-core bound and (ln Z_d)^(1/d) both converge to Theta(C7) itself, "
            "so no all-d bound below vartheta(C7) is produced. No surviving candidate; no gate run."
        ),
    }
    with open(args.json_out, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=False)
        f.write("\n")
    # concise stdout summary (deterministic values only)
    print("p1d-w2 exact statistical-mechanics computation")
    print("theta(C7) =", THETA, " sqrt5 =", SQRT5)
    for n in ("C7", "C7_sq", "C7_cube"):
        e = out["sturm_and_roots"][n]
        print(
            n,
            "deg", e["degree"],
            "real_negative", e["all_roots_real_negative"],
            "R_min", e["min_modulus"][:24],
            "R_max", e["max_modulus"][:24],
            "numpy_max_imag", e["numpy_second_method"]["max_imag_abs"],
        )
    for d in (1, 2, 3):
        print("newton d=%d:" % d, out["newton_degree_tests"][f"d={d}"]["conclusion"],
              "A_min", out["newton_degree_tests"][f"d={d}"]["A_min_all_A_ge_pass_by_proof"],
              "finite_checks", out["newton_degree_tests"][f"d={d}"]["exact_checks_in_finite_range"])
    for name, val in out["checks"].items():
        print("CHECK", name, val)
    print("runtime_seconds", round(out["runtime_seconds"], 3))
    print("wrote", args.json_out)


if __name__ == "__main__":
    main()
