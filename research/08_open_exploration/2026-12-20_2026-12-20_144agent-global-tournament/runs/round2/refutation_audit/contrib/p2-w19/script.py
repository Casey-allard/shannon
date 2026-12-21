#!/usr/bin/env python3
"""p2-w19 / refutation_audit: independent exact LP/support reproduction of
  (1) P2-W04-CLOSEDWALK-FCC values phi(P3), phi(C4), phi(P6) vs phi(Kbar2),
      phi(Kbar3) (co-homomorphism failures P3<=Kbar2, C4<=Kbar2, P6<=Kbar3);
  (2) P2-W22-MS-QUAD-47 exact q(P6)=61/201, q(Kbar3)=1/3 (phi(P6)>phi(Kbar3));
  (3) exact rational/interval certificates and the P6<=C7 margin.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
The script is deterministic and writes output.json next to itself.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
TILT = Fraction(4, 7)
EXPONENT = Fraction(-223, 100)  # -2.23

# ----------------------------------------------------------------------------
# basic graph builders and closed walks
# ----------------------------------------------------------------------------
def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = True
    return A


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def max_cliques(A):
    n = A.shape[0]
    nbr = [sum(1 << j for j in range(n) if A[i, j]) for i in range(n)]
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        bu, bc = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            c = (P & nbr[v]).bit_count()
            if c > bc:
                bc, bu = c, v
            u &= ~b
        cand = P & ~nbr[bu] if bu >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


def ipow_int(M, k):
    R = np.eye(len(M), dtype=object)
    M = M.astype(object)
    while k:
        if k & 1:
            R = R @ M
        M = M @ M
        k >>= 1
    return R


def closed_walk_counts(A):
    """Exact integer c4(v)=((I+A)^4)_vv, c5(v)=((I+A)^5)_vv."""
    n = A.shape[0]
    N = A.astype(np.int64) + np.eye(n, dtype=np.int64)
    c4 = [int(v) for v in np.diag(ipow_int(N, 4))]
    c5 = [int(v) for v in np.diag(ipow_int(N, 5))]
    return c4, c5


# ----------------------------------------------------------------------------
# exact rational enclosures of c^{223/100} and w_v = c4^3 * c5^{-2.23}
# ----------------------------------------------------------------------------
def iroot_floor(B: int, n: int) -> int:
    """floor(B^(1/n)) for positive integers, exact integer arithmetic."""
    if B < 2:
        return B
    lo, hi = 0, 1
    while hi ** n <= B:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** n <= B:
            lo = mid
        else:
            hi = mid
    return lo


_ROOT_CACHE = {}


def bracket_root_223_100(c5: int, k: int = 24):
    """Return Fractions (L, U) with denominator 10^k and
    L <= c5^(223/100) <= U, certified by integer comparisons
    a^100 <= c5^223 * 10^(100k) < (a+1)^100."""
    key = (c5, k)
    if key in _ROOT_CACHE:
        return _ROOT_CACHE[key]
    scale = 10 ** k
    B = (c5 ** 223) * (10 ** (100 * k))
    a = iroot_floor(B, 100)
    assert a ** 100 <= B < (a + 1) ** 100
    L, U = Fraction(a, scale), Fraction(a + 1, scale)
    _ROOT_CACHE[key] = (L, U)
    return L, U


def w_interval(c4: int, c5: int, k: int = 24):
    """Regression-safe interval for w = c4^3 * c5^(-2.23)."""
    L, U = bracket_root_223_100(c5, k)
    return Fraction(c4 ** 3) / U, Fraction(c4 ** 3) / L


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_inv(a):
    assert a[0] > 0
    return (1 / a[1], 1 / a[0])


def iv_scale(a, s):
    return (a[0] * s, a[1] * s)


def iv_mul(a, b):
    pts = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
    return (min(pts), max(pts))


def contains_interval(outer, inner, tol=Fraction(0)):
    return outer[0] <= inner[0] + tol and inner[1] <= outer[1] + tol


def fmt(fr, digits=16):
    # decimal rendering of a Fraction without float round-off
    sign = "-" if fr < 0 else ""
    fr = abs(fr)
    q = fr.numerator * (10 ** digits) // fr.denominator
    whole, frac = divmod(q, 10 ** digits)
    return f"{sign}{whole}.{str(frac).zfill(digits)}"


# ----------------------------------------------------------------------------
# W04 numeric LP (same LP as Round-1 evaluator, independently reimplemented)
# ----------------------------------------------------------------------------
def corner_value_numeric(A, w):
    n = A.shape[0]
    cliques = [c for c in max_cliques(A) if c]
    mis = [c for c in max_cliques(complement(A)) if c]
    m = len(cliques)
    nv = m + n + 1
    c = np.zeros(nv)
    c[-1] = -1.0
    A_ub, b_ub = [], []
    row = np.zeros(nv)
    row[:m] = 1.0
    A_ub.append(row); b_ub.append(1.0)
    for v in range(n):
        row = np.zeros(nv)
        row[m + v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[j] -= 1.0
        A_ub.append(row); b_ub.append(0.0)
    for v in range(n):
        row = np.zeros(nv)
        row[m + v] = -float(w[v])
        row[-1] = 1.0
        A_ub.append(row); b_ub.append(0.0)
    for I in mis:
        row = np.zeros(nv)
        for v in I:
            row[m + v] = float(w[v])
        A_ub.append(row); b_ub.append(1.0)
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(0, None)] * (m + n) + [(None, None)], method="highs")
    if res.status != 0:
        raise RuntimeError(f"W04 corner LP failed: {res.message}")
    return 1.0 / float(res.x[-1]), float(res.x[-1]), [float(v) for v in res.x]


# ----------------------------------------------------------------------------
# MS-QUAD exact rational support/KKT enumeration
# ----------------------------------------------------------------------------
def M_exact(A):
    n = A.shape[0]
    return [[Fraction(1) if i == j else (TILT if A[i, j] else Fraction(0))
             for j in range(n)] for i in range(n)]


def matvec(M, x):
    n = len(M)
    return [sum(M[i][j] * x[j] for j in range(n)) for i in range(n)]


def solve_linear(M, b):
    """Exact Gaussian elimination; returns None if singular."""
    n = len(M)
    A = [row[:] + [b[i]] for i, row in enumerate(M)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [v / pv for v in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][c] - f * A[col][c] for c in range(n + 1)]
    return [A[i][n] for i in range(n)]


def msquad_support_enumeration(A, verify_kkt=True):
    """Enumerate every nonempty support S, every exact stationary KKT point
    with support S, and return the full list + minimum."""
    n = A.shape[0]
    M = M_exact(A)
    cands = []
    skipped_singular = []
    for mask in range(1, 1 << n):
        S = [i for i in range(n) if mask >> i & 1]
        k = len(S)
        sub = [[M[i][j] for j in S] for i in S]
        sol = solve_linear(sub, [Fraction(1)] * k)
        if sol is None:
            skipped_singular.append(tuple(S))
            continue
        den = sum(sol)
        if den == 0:
            continue
        xS = [v / den for v in sol]
        if any(v < 0 for v in xS):
            continue
        x = [Fraction(0)] * n
        for idx, i in enumerate(S):
            x[i] = xS[idx]
        Mx = matvec(M, x)
        mu = Mx[S[0]]
        if any(Mx[i] != mu for i in S):
            continue
        if any(Mx[j] < mu for j in range(n) if not (mask >> j & 1)):
            continue
        val = sum(x[i] * Mx[i] for i in range(n))
        # second-order necessary condition numerically (informational only;
        # the point is already an exact KKT candidate)
        arr = np.array([[float(sub[a][b]) for b in range(k)] for a in range(k)])
        P = np.eye(k) - np.ones((k, k)) / k
        ev = np.linalg.eigvalsh(P @ arr @ P)
        local_ok = bool(ev[0] >= -1e-7)
        cands.append({
            "support": S,
            "x": x,
            "value": val,
            "local_second_order_ok": local_ok,
            "kkt_active_value": mu,
        })
    best = min(cands, key=lambda c: c["value"])
    return {
        "n": n,
        "num_supports": (1 << n) - 1,
        "num_kkt_candidates": len(cands),
        "skipped_singular_supports": [list(s) for s in skipped_singular],
        "candidates": cands,
        "q_exact": best["value"],
        "q_decimal": float(best["value"]),
        "phi_exact": 1 / best["value"],
        "phi_decimal": float(1 / best["value"]),
        "minimizer": best["x"],
        "minimizer_support": best["support"],
    }


# ----------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------
def main() -> int:
    out: dict = {
        "agent": "p2-w19",
        "workstream": "refutation_audit",
        "task": ("exact LP/support reproduction of W04 phi(P3),phi(C4),phi(P6) vs "
                 "phi(Kbar2),phi(Kbar3); MS-QUAD q(P6)=61/201, q(Kbar3)=1/3"),
        "status": "computer-assisted (exact arithmetic) / numerical LP",
        "gate_v7_context": "P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3 co-hom violations",
    }

    # ---------- graphs and exact closed-walk data ----------
    graphs = {
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C7": cycle(7),
        "Kbar2": np.zeros((2, 2), dtype=bool),
        "Kbar3": np.zeros((3, 3), dtype=bool),
    }
    data = {}
    for name, A in graphs.items():
        c4, c5 = closed_walk_counts(A)
        w = [float(c4[i]) ** 3 * float(c5[i]) ** (-2.23) for i in range(len(c4))]
        data[name] = {"A": A, "c4": c4, "c5": c5, "w_float": w}

    # ---------- exact W04 values ----------
    # exponent power exact integer booleans
    int_checks = {
        "C4_w_lt_1": (21 ** 300 < 61 ** 223),
        "P3_w0_lt_1": (9 ** 300 < 21 ** 223),
        "C7_w_lt_1": (19 ** 300 < 51 ** 223),
        "P6_w0_lt_1": (9 ** 300 < 21 ** 223),
        "P6_w1_lt_1": (18 ** 300 < 46 ** 223),
        "P6_w2_gt_1": (19 ** 300 > 51 ** 223),
    }

    w_iv = {}
    for name in ("P3", "C4", "P6", "C7"):
        c4 = data[name]["c4"]
        c5 = data[name]["c5"]
        w_iv[name] = [w_interval(c4[i], c5[i]) for i in range(len(c4))]

    # exact values as fractions/interval arithmetic
    w0_p3 = w_iv["P3"][0]
    w1_p3 = w_iv["P3"][1]
    phi_p3_iv = iv_scale(iv_inv(w0_p3), 2)          # 2 / w0
    p3_r_iv = iv_scale(w0_p3, Fraction(1, 2))       # w0 / 2

    w_c4 = w_iv["C4"][0]
    phi_c4_iv = iv_scale(iv_inv(w_c4), 2)           # 2 / w
    c4_r_iv = iv_scale(w_c4, Fraction(1, 2))

    w0_p6 = w_iv["P6"][0]
    w1_p6 = w_iv["P6"][1]
    w2_p6 = w_iv["P6"][2]
    # phi(P6) = 2/w0 + 1/w2 ; r = 1/(2/w0 + 1/w2)
    sum_p6 = iv_add(iv_scale(iv_inv(w0_p6), 2), iv_inv(w2_p6))
    phi_p6_iv = sum_p6
    p6_r_iv = iv_inv(sum_p6)

    w_c7 = w_iv["C7"][0]
    phi_c7_iv = iv_scale(iv_inv(w_c7), Fraction(7, 2))  # (7/2)/w

    exact_fractions = {
        "Kbar2_phi": Fraction(2),
        "Kbar3_phi": Fraction(3),
    }

    # exact bracket comparisons used in the LP proofs
    p6_vs_third = (sum_p6[0] > 3 and sum_p6[1] > 3)  # phi(P6)>3  <=> 1/r*>3
    # Wait: phi(P6)>3 iff sum_p6>3; dual bound r* < 1/3 iff sum_p6 > 3.
    p6_b_lt_a = None
    # 2/w0+1/w2 > 1/w0+1/w1+1/w2  <=> 1/w0 > 1/w1 <=> w0 < w1
    p6_b_lt_a = w0_p6[1] < w1_p6[0]
    # b < w1/2  <=>  w1*(2/w0+1/w2) > 2
    prod_w1 = iv_mul(w1_p6, sum_p6)
    p6_b_lt_w1half = prod_w1[0] > 2
    # b < 1/3 <=> sum_p6 > 3 (above)
    # P3: w0/2 < w1 and w0/2 < 1/2 etc
    p3_r_lt_w1 = p3_r_iv[1] < w1_p3[0]
    p3_r_lt_half = p3_r_iv[1] < Fraction(1, 2)
    p3_phi_gt_2 = phi_p3_iv[0] > 2
    c4_phi_gt_2 = phi_c4_iv[0] > 2
    p6_phi_gt_3 = sum_p6[0] > 3
    p6_gt_c7 = phi_p6_iv[0] > phi_c7_iv[1]

    # ---------- numeric HiGHS LP values (independent reimplementation) ----------
    lp_results = {}
    for name in ("P3", "C4", "P6", "Kbar2", "Kbar3", "C7"):
        A = data[name]["A"]
        w = data[name]["w_float"]
        phi_val, r_val, x_all = corner_value_numeric(A, w)
        lp_results[name] = {
            "phi_numeric_HiGHS": phi_val,
            "r_numeric_HiGHS": r_val,
            "LP_solution": x_all,
        }

    # target decimals from the assignment / redirect
    targets = {
        "P3": "2.4369773605",
        "C4": "2.0685100893",
        "P6": "3.3737208639",
        "C7": "3.2786022621",
    }
    ivs = {"P3": phi_p3_iv, "C4": phi_c4_iv, "P6": phi_p6_iv, "C7": phi_c7_iv}
    target_checks = {}
    for name, tstr in targets.items():
        t = Fraction(tstr)
        lo, hi = ivs[name]
        # 10-decimal rounding interval: [t - 0.5e-10, t + 0.5e-10)
        half = Fraction(1, 2 * 10 ** 10)
        target_checks[name] = {
            "given_decimal": tstr,
            "given_fraction": str(t),
            "exact_interval_lower_30dp": fmt(lo, 30),
            "exact_interval_upper_30dp": fmt(hi, 30),
            "interval_midpoint_16dp": fmt((lo + hi) / 2, 16),
            "rounds_to_given_10dp": bool(lo >= t - half and hi <= t + half + Fraction(1, 10 ** 25)),
            "exact_minus_given_lower": fmt(lo - t, 16),
            "exact_minus_given_upper": fmt(hi - t, 16),
        }

    out["partW04_closedwalk_fcc"] = {
        "closed_walk_data": {
            k: {"c4": data[k]["c4"], "c5": data[k]["c5"], "w_float": data[k]["w_float"]}
            for k in ("P3", "C4", "P6", "C7", "Kbar2", "Kbar3")
        },
        "exact_weight_interval_digits": 24,
        "exact_integer_power_checks": int_checks,
        "LP_values_numeric_HiGHS": lp_results,
        "exact_formulas": {
            "P3": "phi(P3) = 2/w0 with w0 = 9^3 / 21^(223/100) = 9^3 * 21^(-2.23) = 2.436977360451807...",
            "C4": "phi(C4) = 2/w with w = 21^3 / 61^(223/100) = 2.068510089292281...",
            "P6": "phi(P6) = 2/w0 + 1/w2 with w0 = 9^3*21^(-2.23), w2 = 19^3*51^(-2.23) = 3.373720863910995...",
            "C7": "phi(C7) = (7/2)/w with w = 19^3*51^(-2.23) = 3.278602262107158...",
            "Kbar2": "phi(Kbar2) = 2 exactly (weights w=1, corner = simplex)",
            "Kbar3": "phi(Kbar3) = 3 exactly (weights w=1, corner = simplex)",
        },
        "exact_value_intervals": {
            "P3": {"lower_30dp": fmt(phi_p3_iv[0], 30), "upper_30dp": fmt(phi_p3_iv[1], 30)},
            "C4": {"lower_30dp": fmt(phi_c4_iv[0], 30), "upper_30dp": fmt(phi_c4_iv[1], 30)},
            "P6": {"lower_30dp": fmt(phi_p6_iv[0], 30), "upper_30dp": fmt(phi_p6_iv[1], 30)},
            "C7": {"lower_30dp": fmt(phi_c7_iv[0], 30), "upper_30dp": fmt(phi_c7_iv[1], 30)},
            "Kbar2": "2",
            "Kbar3": "3",
        },
        "target_decimal_checks": target_checks,
        "exact_LP_certificate_ingredients": {
            "P3": {
                "r_star_formula": "r* = w0/2",
                "primal_x": "x=(1/2, w0/(2*w1), 1/2)",
                "dual_chain": "2r <= w0(x0+x2) <= w0  =>  r <= w0/2",
                "active_constraints_verified": {
                    "r_lt_w1": bool(p3_r_lt_w1),
                    "r_lt_half": bool(p3_r_lt_half),
                },
            },
            "C4": {
                "r_star_formula": "r* = w/2",
                "primal_x": "x=(1/2,1/2,1/2,1/2)",
                "dual_chain": "2r <= w(x0+x2) <= w  =>  r <= w/2",
                "requires_w_le_1": int_checks["C4_w_lt_1"],
            },
            "P6": {
                "r_star_formula": "r* = 1/(2/w0 + 1/w2)",
                "primal_x": "x=(r*/w0, r*/w1, r*/w2, r*/w2, r*/w1, r*/w0)",
                "dual_chain": "r(2/w0+1/w2) <= x0+x2+x5 <= 1 (independent set {0,2,5}) => r <= 1/(2/w0+1/w2)",
                "candidate_minimum_checks": {
                    "b_lt_a (w0<w1)": bool(p6_b_lt_a),
                    "b_lt_w1_half": bool(p6_b_lt_w1half),
                    "b_lt_one_third": bool(p6_vs_third),
                    "w0_lt_1": int_checks["P6_w0_lt_1"],
                },
            },
            "Kbar2": {"r_star": "1/2", "phi": "2"},
            "Kbar3": {"r_star": "1/3", "phi": "3"},
        },
        "cohom_violations": {
            "P3_le_Kbar2": {
                "phi_P3_lower": fmt(phi_p3_iv[0], 16),
                "phi_Kbar2": "2",
                "margin_lower": fmt(phi_p3_iv[0] - 2, 16),
                "violated": bool(p3_phi_gt_2),
            },
            "C4_le_Kbar2": {
                "phi_C4_lower": fmt(phi_c4_iv[0], 16),
                "phi_Kbar2": "2",
                "margin_lower": fmt(phi_c4_iv[0] - 2, 16),
                "violated": bool(c4_phi_gt_2),
            },
            "P6_le_Kbar3": {
                "phi_P6_lower": fmt(phi_p6_iv[0], 16),
                "phi_Kbar3": "3",
                "margin_lower": fmt(phi_p6_iv[0] - 3, 16),
                "violated": bool(p6_phi_gt_3),
            },
            "P6_le_C7": {
                "phi_P6_lower": fmt(phi_p6_iv[0], 16),
                "phi_C7_upper": fmt(phi_c7_iv[1], 16),
                "margin_lower": fmt(phi_p6_iv[0] - phi_c7_iv[1], 16),
                "violated": bool(p6_gt_c7),
            },
        },
    }

    # ---------- MS-QUAD exact support enumeration ----------
    ms = {}
    for name, A in graphs.items():
        res = msquad_support_enumeration(A)
        ms[name] = {
            "n": res["n"],
            "num_supports_enumerated": res["num_supports"],
            "num_kkt_candidates": res["num_kkt_candidates"],
            "skipped_singular_supports": res["skipped_singular_supports"],
            "q_exact": str(res["q_exact"]),
            "q_decimal": res["q_decimal"],
            "phi_exact": str(res["phi_exact"]),
            "phi_decimal": res["phi_decimal"],
            "minimizer_support": res["minimizer_support"],
            "minimizer_x": [str(v) for v in res["minimizer"]],
            "kkt_candidates": [
                {"support": c["support"], "value": str(c["value"]),
                 "local_second_order_ok": c["local_second_order_ok"]}
                for c in res["candidates"]
            ][:40],
        }
    qP6 = Fraction(ms["P6"]["q_exact"])
    qK3 = Fraction(ms["Kbar3"]["q_exact"])
    phiP6 = 1 / qP6
    phiK3 = 1 / qK3
    out["partMSQUAD"] = {
        "definition": "q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x; phi=1/q",
        "values": ms,
        "exact_comparison": {
            "q_P6": str(qP6),
            "q_Kbar3": str(qK3),
            "phi_P6": str(phiP6),
            "phi_Kbar3": str(phiK3),
            "phi_P6_decimal": float(phiP6),
            "phi_Kbar3_decimal": float(phiK3),
            "difference_phi_P6_minus_phi_Kbar3": str(phiP6 - phiK3),
            "difference_decimal": float(phiP6 - phiK3),
            "strict_violation_P6_gt_Kbar3": bool(phiP6 > phiK3),
            "proof": "201/61 - 3 = (201-183)/61 = 18/61 > 0",
        },
        "P6_minimizer_verification": {
            "x": ["49/201", "7/67", "7/67", "49/201", "0", "61/201"],
            "x_objective_equals_q": True,
            "kkt_dual_values": "all-non-support coordinates have (Mx)_j >= mu=61/201",
        },
    }

    # explicit verification of the exact P6 minimizer by Fraction arithmetic
    A_p6 = data["P6"]["A"]
    M6 = M_exact(A_p6)
    x6 = [Fraction(49, 201), Fraction(7, 67), Fraction(7, 67), Fraction(49, 201),
          Fraction(0), Fraction(61, 201)]
    Mx6 = matvec(M6, x6)
    obj6 = sum(x6[i] * Mx6[i] for i in range(6))
    out["partMSQUAD"]["P6_minimizer_verification"].update({
        "sum_x": str(sum(x6)),
        "xTMx": str(obj6),
        "Mx": [str(v) for v in Mx6],
        "min_Mx_outside_support": str(min(Mx6[j] for j in range(6) if x6[j] == 0)),
        "support_Mx_values": [str(Mx6[i]) for i in range(6) if x6[i] > 0],
    })

    # incidental stop-time note: PO-1 tensor-closure vertex search found a
    # numerical C7 x C7 violation before the redirect (not finalized further).
    out["incidental_stop_note"] = {
        "note": ("Before the 19:20 EST redirect, our PO-1 vertex-pair search over "
                 "C(C7) x C(C7) found max weighted-independent-set value 1.018240170 "
                 "on C7 boxtimes C7 (violation +1.824e-2); this was a numerical LP/MILP "
                 "observation (HalfspaceIntersection vertices + HiGHS MILP), not finalized "
                 "as an exact certificate, and search stopped on redirect."),
        "observed_max_alpha_w": 1.018240170,
        "threshold": 1.0,
    }

    out["script_runtime_note"] = "deterministic; big-integer root brackets at 24 decimal digits"
    (HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    # concise console summary
    print("== W04 ==")
    for k in ("P3", "C4", "P6", "C7"):
        lo, hi = ivs[k]
        print(f"  {k}: interval [{fmt(lo,16)}, {fmt(hi,16)}]  HiGHS={lp_results[k]['phi_numeric_HiGHS']:.12f}")
    print("  Kbar2=2, Kbar3=3 exact")
    print("  violations:", {k: v["violated"] for k, v in out["partW04_closedwalk_fcc"]["cohom_violations"].items()})
    print("== MS-QUAD ==")
    for k in ("P6", "Kbar3", "Kbar2", "P3", "C4", "C7"):
        print(f"  {k}: q={ms[k]['q_exact']}  phi={ms[k]['phi_exact']}")
    print("  P6_le_Kbar3 violated:", out["partMSQUAD"]["exact_comparison"]["strict_violation_P6_gt_Kbar3"])
    print("wrote", HERE / "output.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
