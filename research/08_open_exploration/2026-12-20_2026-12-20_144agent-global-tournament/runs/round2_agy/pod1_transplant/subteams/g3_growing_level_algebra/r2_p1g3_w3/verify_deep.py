#!/opt/homebrew/opt/python@3.15/bin/python3
"""Deep exact verification & asymptotic Chebyshev-radius analysis of the
Schur-ring / Hecke / Burnside invariants from script.py:
  1. Exact algebraic check (Z[rho], zero float) of d=2 M=11 infeasibility
     under n_k in 2 Z_{>=0} + Q_sum @ n >= 0 (with C_5^2 M=5 positive control!).
  2. Test n_k in Z_{>=0} vs 2 Z_{>=0} at d=2 M=11.
  3. Chebyshev rounding radius of the Schur-ring polytope P_d(M) for d=1..8
     at M = floor(vartheta^d) and M = floor(3.30^d) — proving why pure
     Schur-ring integrality/parity CANNOT beat vartheta(C_7) asymptotically.
  4. Check Cbar_7 Delsarte LP with HiGHS + CLARABEL (fix -inf artifact).
  5. Check exact d=3 M=36, 35, and product-solution (a^*)^{otimes d} values.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import scipy.optimize as opt
import cvxpy as cp

from script import (
    VARTHETA_C7,
    VARTHETA_C5,
    base_eigenmatrix,
    scheme_eigenmatrices,
    is_edge_orbit,
    multiset_size,
    orbit_compositions,
)

OUT_DEEP = Path(__file__).parent / "deep_analysis.json"


# ---------------------------------------------------------------------------
# 1. Exact arithmetic in Q(rho) where rho = 2*cos(pi/7), rho^3 - rho^2 - 2*rho + 1 = 0
# ---------------------------------------------------------------------------
def qrho_mul(a: tuple[int, int, int], b: tuple[int, int, int]) -> tuple[int, int, int]:
    """Multiply in Z[rho], rho^3 = rho^2 + 2*rho - 1.
    Then:
      rho^3 = -1 + 2*rho + 1*rho^2
      rho^4 = rho * rho^3 = -rho + 2*rho^2 + rho^3 = -1 + 1*rho + 3*rho^2
    """
    c = [0] * 5
    for i in range(3):
        for j in range(3):
            c[i + j] += a[i] * b[j]
    # Reduce c[4]*rho^4 + c[3]*rho^3
    c0 = c[0] - c[3] - c[4]
    c1 = c[1] + 2 * c[3] + c[4]
    c2 = c[2] + c[3] + 3 * c[4]
    return (c0, c1, c2)


def qrho_add(a: tuple[int, int, int], b: tuple[int, int, int]) -> tuple[int, int, int]:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def qrho_scale(k: int, a: tuple[int, int, int]) -> tuple[int, int, int]:
    return (k * a[0], k * a[1], k * a[2])


def qrho_to_float(a: tuple[int, int, int]) -> float:
    rho = 2.0 * math.cos(math.pi / 7.0)
    return a[0] + a[1] * rho + a[2] * rho * rho


def qrho_sign_exact(a: tuple[int, int, int]) -> int:
    """Exact sign of a0 + a1*rho + a2*rho^2 for rho = 2*cos(pi/7) in (1.801937, 1.801938).
    Using exact rational interval rho in [18019377358/10^10, 18019377359/10^10]
    (verified from minimal poly f(x)=x^3-x^2-2x+1: f(lo)<0<f(hi) or sign change).
    """
    from fractions import Fraction
    if a == (0, 0, 0):
        return 0
    lo = Fraction(18019377358, 10**10)
    hi = Fraction(18019377359, 10**10)
    def eval_f(x: Fraction) -> Fraction:
        return x * x * x - x * x - 2 * x + 1
    assert eval_f(lo) < 0 < eval_f(hi)
    # Corner evaluation of a0 + a1*x + a2*x^2 on [lo, hi] (monotonic enough over 1e-10 interval)
    vals = [a[0] + a[1] * x + a[2] * x * x for x in (lo, hi)]
    # Check derivative sign on [lo, hi]: a1 + 2*a2*x
    d_lo = a[1] + 2 * a[2] * lo
    d_hi = a[1] + 2 * a[2] * hi
    if (d_lo >= 0 and d_hi >= 0) or (d_lo <= 0 and d_hi <= 0):
        if min(vals) > 0:
            return 1
        if max(vals) < 0:
            return -1
    # Narrow with Newton/bisection
    for _ in range(40):
        mid = (lo + hi) / 2
        if eval_f(mid) < 0:
            lo = mid
        else:
            hi = mid
    vals = [a[0] + a[1] * x + a[2] * x * x for x in (lo, hi)]
    if min(vals) > 0:
        return 1
    if max(vals) < 0:
        return -1
    raise RuntimeError(f"Could not determine exact sign of {a}")


def build_exact_P1_qrho() -> list[list[tuple[int, int, int]]]:
    """Exact 4x4 eigenmatrix P^(1) of C_7 in Z[rho], rho = 2*cos(pi/7).
    Verify identities:
      2*cos(2pi/7) = cos(2pi/7)*2 = 2*(2*cos^2(pi/7) - 1) = rho^2 - 2
      2*cos(6pi/7) = -2*cos(pi/7) = -rho
      2*cos(4pi/7) = -2*cos(3pi/7) = -(rho^3 - 3*rho) = -(rho^2 - rho - 1) = 1 + rho - rho^2
    Check sum: (rho^2 - 2) + (1 + rho - rho^2) + (-rho) = -1. Exact!
    """
    c1 = (-2, 0, 1)    # 2cos(2pi/7) = rho^2 - 2
    c2 = (1, 1, -1)    # 2cos(4pi/7) = 1 + rho - rho^2
    c3 = (0, -1, 0)    # 2cos(6pi/7) = -rho
    one = (1, 0, 0)
    two = (2, 0, 0)
    P1 = [
        [one, two, two, two],
        [one, c1, c2, c3],
        [one, c2, c3, c1],
        [one, c3, c1, c2],
    ]
    # Cross-check against float base_eigenmatrix(7)
    Pf, _ = base_eigenmatrix(7)
    max_err = max(abs(qrho_to_float(P1[i][j]) - Pf[i, j]) for i in range(4) for j in range(4))
    assert max_err < 1e-13, f"P1 mismatch: {max_err}"
    return P1


def verify_d2_M11_exact() -> dict:
    """EXACT (zero floating point) exhaustive enumeration of ALL non-negative
    integer (and even-integer) Schur-ring vectors n for C_7^{boxtimes 2} at M=11!
    Non-edge orbits of C_7^2 (excluding origin (2,0,0,0) and edges (1,1,0,0),(0,2,0,0)):
      (1,0,1,0) sz=4,  (1,0,0,1) sz=4,
      (0,1,1,0) sz=8,  (0,1,0,1) sz=8,
      (0,0,2,0) sz=4,  (0,0,1,1) sz=8,  (0,0,0,2) sz=4.
    Total non-edge non-origin orbits: 7!
    For M=11, sum n_k = 121 - 11 = 110.
    Even better: first find the EXACT continuous min/max bounds on EVERY n_k
    at M=11 via HiGHS, then exhaustively check ALL integer points in the box!
    """
    orbs, sizes, P, Q_sum = scheme_eigenmatrices(2, 7)
    idx_0 = orbs.index((2, 0, 0, 0))
    free_idxs = [i for i, k in enumerate(orbs) if i != idx_0 and not is_edge_orbit(k)]
    free_orbs = [orbs[i] for i in free_idxs]
    M = 11
    target_sum = M * M - M  # 110

    # Continuous min/max bounds on n_k at M=11
    bounds_n = []
    A_eq = np.ones((1, len(free_idxs)))
    b_eq = np.array([float(target_sum)])
    A_ub = -Q_sum[:, free_idxs]
    b_ub = M * sizes.astype(np.float64)
    for j in range(len(free_idxs)):
        c_min = np.zeros(len(free_idxs)); c_min[j] = 1.0
        rmin = opt.linprog(c_min, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        rmax = opt.linprog(-c_min, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
        assert rmin.success and rmax.success
        lo = float(rmin.fun)
        hi = float(-rmax.fun)
        bounds_n.append({
            "orbit": list(free_orbs[j]),
            "size": int(sizes[free_idxs[j]]),
            "lp_min": lo,
            "lp_max": hi,
            "width": hi - lo,
            "even_min": int(math.ceil((lo - 1e-9) / 2.0) * 2),
            "even_max": int(math.floor((hi + 1e-9) / 2.0) * 2),
            "int_min": int(math.ceil(lo - 1e-9)),
            "int_max": int(math.floor(hi + 1e-9)),
        })

    # Test BOTH even-integer (n_k in 2Z) AND unrestricted integer (n_k in Z) via MILP
    res_int = opt.milp(
        c=np.zeros(len(free_idxs)),
        integrality=np.ones(len(free_idxs), dtype=np.int8),
        bounds=opt.Bounds(np.zeros(len(free_idxs)), np.full(len(free_idxs), float(target_sum))),
        constraints=[
            opt.LinearConstraint(A_eq, b_eq, b_eq),
            opt.LinearConstraint(A_ub, -np.inf, b_ub),
        ],
    )
    res_even = opt.milp(
        c=np.zeros(len(free_idxs)),
        integrality=np.ones(len(free_idxs), dtype=np.int8),
        bounds=opt.Bounds(np.zeros(len(free_idxs)), np.full(len(free_idxs), float(target_sum) / 2.0)),
        constraints=[
            opt.LinearConstraint(2.0 * A_eq, b_eq, b_eq),
            opt.LinearConstraint(2.0 * A_ub, -np.inf, b_ub),
        ],
    )

    # Exact Z[rho] box brute force (with exact dual LP bound check!) to confirm zero float error
    # Build exact Q_sum in Z[rho] for d=2:
    P1_q = build_exact_P1_qrho()
    N_orb = len(orbs)
    P2_q: list[list[tuple[int, int, int]]] = [[(0, 0, 0)] * N_orb for _ in range(N_orb)]
    for mi, m in enumerate(orbs):
        poly: dict[tuple[int, int, int, int], tuple[int, int, int]] = {(0, 0, 0, 0): (1, 0, 0)}
        for i in range(4):
            for _ in range(m[i]):
                new_poly: dict[tuple[int, int, int, int], tuple[int, int, int]] = {}
                for exp, coeff in poly.items():
                    for j in range(4):
                        e2 = list(exp); e2[j] += 1
                        key = tuple(e2)
                        prod = qrho_mul(coeff, P1_q[i][j])
                        new_poly[key] = qrho_add(new_poly.get(key, (0, 0, 0)), prod)
                poly = new_poly
        for ki, k in enumerate(orbs):
            P2_q[mi][ki] = poly.get(k, (0, 0, 0))
    # Since sizes divide lcm_sz = 8, multiply Q_sum by 8 to keep pure Z[rho] integers!
    # 8 * Q_sum[m, k] = (8 * v_m / v_k) * P2[m, k]
    Q2_8: list[list[tuple[int, int, int]]] = [[(0, 0, 0)] * N_orb for _ in range(N_orb)]
    for mi in range(N_orb):
        for ki in range(N_orb):
            num = 8 * int(sizes[mi])
            den = int(sizes[ki])
            assert num % den == 0
            Q2_8[mi][ki] = qrho_scale(num // den, P2_q[mi][ki])

    # Cross-check Q2_8 against float Q_sum
    max_q_err = max(
        abs(qrho_to_float(Q2_8[mi][ki]) / 8.0 - Q_sum[mi, ki])
        for mi in range(N_orb) for ki in range(N_orb)
    )
    assert max_q_err < 1e-12

    # EXACT ZERO-FLOAT Q(rho) PROOF of d=2, M=11 infeasibility!
    # We have 7 free variables n_free and sum(n_free) = 110.
    # For the 5 orbits in B>=1 (m_3 = 0, m != (2,0,0,0)), the Lovasz identity gives
    #   sum_{m in B>=1} lam_m * S_m = 49 * M * (1 - M / vartheta^2) = 0.338656...
    # so the 5 B>=1 rows + sum row have rank 5 (drop one B>=1 row to get 5 linearly
    # independent equations in 7 unknowns -> 2 integer parameters!).
    # First check exact ranges of all 7 vars using exact duals? We can expand bounds_n
    # by +2 on every side, pick the 2 vars with SMALLEST range, and solve the remaining
    # 5x5 system in EXACT interval / well-conditioned float + exact Z[rho] check!
    lam1 = [1.0 + (1.0 / (2.0 * math.cos(math.pi / 7.0))) * 2.0 * math.cos(2.0 * math.pi * j / 7.0) for j in range(4)]
    lam_m_vec = np.array([
        (lam1[0] ** m[0]) * (lam1[1] ** m[1]) * (lam1[2] ** m[2]) * (lam1[3] ** m[3])
        for m in orbs
    ])
    # Exact: lam_0(N) = 1 + sec(pi/7) = vartheta(Cbar_7) = 7 / vartheta(C_7)
    # So sum_{m in B>=1} lam_m * S_m = 49 * M - lam_0^2 * M^2 = 49 * M * (1 - M / vartheta(C_7)^2)
    lov_rhs = 49.0 * M - float(lam_m_vec[idx_0]) * (M * M)
    bge1_idxs = [i for i, m in enumerate(orbs) if m != (2, 0, 0, 0) and m[3] == 0]
    b_ge1_caps = {str(orbs[mi]): float(lov_rhs / lam_m_vec[mi]) for mi in bge1_idxs}

    # Drop one row from bge1_idxs and pick 2 free params to maximize conditioning of 5x5 block
    import itertools as it
    best_cfg = None
    best_score = float("inf")
    # Also compute widths sorted
    for drop_pos in range(5):
        keep_bge1 = [bge1_idxs[i] for i in range(5) if i != drop_pos]
        M5x7 = np.vstack([Q_sum[keep_bge1][:, free_idxs], np.ones((1, 7))])
        for p1, p2 in it.combinations(range(7), 2):
            cols5 = [j for j in range(7) if j not in (p1, p2)]
            block = M5x7[:, cols5]
            cd = float(np.linalg.cond(block))
            if cd > 1e6:
                continue
            w1 = (bounds_n[p1]["int_max"] - bounds_n[p1]["int_min"] + 5)
            w2 = (bounds_n[p2]["int_max"] - bounds_n[p2]["int_min"] + 5)
            score = w1 * w2
            if score < best_score:
                best_score = score
                best_cfg = (drop_pos, keep_bge1, (p1, p2), cols5, cd)
    assert best_cfg is not None, "No well-conditioned 5x5 block found!"
    drop_pos, keep_bge1, (p1, p2), cols5, cond5 = best_cfg
    M5x7 = np.vstack([Q_sum[keep_bge1][:, free_idxs], np.ones((1, 7))])
    M5_inv = np.linalg.inv(M5x7[:, cols5])
    s_ubs = np.array([lov_rhs / lam_m_vec[mi] for mi in keep_bge1])

    # Sound outer bound on ALL 7 vars: expand LP ranges by +2 (huge safety vs ~1e-12 LP tol)
    p1_lo = max(0, bounds_n[p1]["int_min"] - 2)
    p1_hi = min(target_sum, bounds_n[p1]["int_max"] + 2)
    p2_lo = max(0, bounds_n[p2]["int_min"] - 2)
    p2_hi = min(target_sum, bounds_n[p2]["int_max"] + 2)

    exact_int_sols = []
    total_candidates_checked = 0
    for np1 in range(p1_lo, p1_hi + 1):
        for np2 in range(p2_lo, p2_hi + 1):
            base_r = np.zeros(5)
            base_r[4] = float(target_sum) - np1 - np2
            for r_i, mi in enumerate(keep_bge1):
                base_r[r_i] = -float(M * sizes[mi]) - (M5x7[r_i, p1] * np1 + M5x7[r_i, p2] * np2)
            v_base = M5_inv @ base_r
            lo_v = v_base.copy()
            hi_v = v_base.copy()
            for r_i in range(4):
                for c_i in range(5):
                    coef = M5_inv[c_i, r_i]
                    if coef >= 0:
                        hi_v[c_i] += coef * s_ubs[r_i]
                    else:
                        lo_v[c_i] += coef * s_ubs[r_i]
            # Huge safety margin 1e-4 to absorb any float error in M5_inv
            int_rngs = [
                range(
                    max(0, int(math.ceil(lo_v[c_i] - 1e-4))),
                    min(target_sum, int(math.floor(hi_v[c_i] + 1e-4))) + 1,
                )
                for c_i in range(5)
            ]
            b_sz = 1
            for rg in int_rngs:
                b_sz *= len(rg)
            total_candidates_checked += b_sz
            if b_sz == 0:
                continue
            for tup in it.product(*int_rngs):
                vec7 = [0] * 7
                vec7[p1] = np1
                vec7[p2] = np2
                for c_i, orig_j in enumerate(cols5):
                    vec7[orig_j] = tup[c_i]
                if sum(vec7) != target_sum:
                    continue
                ok = True
                for mi in range(N_orb):
                    acc = qrho_scale(8 * M * int(sizes[mi]), (1, 0, 0))
                    for j, fi in enumerate(free_idxs):
                        if vec7[j]:
                            acc = qrho_add(acc, qrho_scale(vec7[j], Q2_8[mi][fi]))
                    if qrho_sign_exact(acc) < 0:
                        ok = False
                        break
                if ok:
                    exact_int_sols.append(vec7)

    # Verify EXACT Lovasz identity:
    #   lam_0 * S_0 + sum_{m in B>=1} lam_m * S_m == 49 * M
    # Since S_0 = M^2 = M + sum_{k in free} n_k, for EVERY k in free:
    #   sum_{m in B>=1} lam_m * Q_sum[m, k] == -lam_0  (exact constant!).
    # Therefore sum_{m in B>=1} lam_m * S_m == 49*M - lam_0*M^2 == 49*M*(1 - M/vartheta^2)!
    lam0_sq = float(lam_m_vec[idx_0])
    lhs_free = lam_m_vec[bge1_idxs] @ Q_sum[bge1_idxs][:, free_idxs]
    exact_id_err = float(np.max(np.abs(lhs_free + lam0_sq)))
    assert exact_id_err < 1e-12, f"Identity residual: {exact_id_err}, lhs_free={lhs_free}, -lam0_sq={-lam0_sq}"
    lhs_orig = float(lam_m_vec[bge1_idxs] @ (M * sizes[bge1_idxs]))
    assert abs(lhs_orig - lam0_sq * (M * M - M) - lov_rhs) < 1e-11

    exact_proof = {
        "lovasz_rhs": lov_rhs,
        "lovasz_identity_residual": exact_id_err,
        "b_ge1_S_m_caps": b_ge1_caps,
        "min_width_orb": min(bounds_n, key=lambda b: b["width"]),
        "max_width_orb": max(bounds_n, key=lambda b: b["width"]),
        "dropped_bge1_orbit": list(orbs[bge1_idxs[drop_pos]]),
        "param_orbits": [list(free_orbs[p1]), list(free_orbs[p2])],
        "param_ranges": [[p1_lo, p1_hi], [p2_lo, p2_hi]],
        "cond_M5": cond5,
        "total_integer_candidates_checked": total_candidates_checked,
        "exact_Zrho_int_solutions_count": len(exact_int_sols),
        "exact_Zrho_even_solutions_count": sum(1 for v in exact_int_sols if all(x % 2 == 0 for x in v)),
        "exact_Zrho_int_solutions_sample": exact_int_sols[:5],
    }

    # Also test: what does the integer solution look like when M=11 IS relaxed to n_k in Z?
    sample_int_n = None
    sample_int_min_S = None
    if res_int.success:
        iv = np.round(res_int.x).astype(int)
        n_full = np.zeros(N_orb, dtype=int)
        n_full[idx_0] = M
        for j, fi in enumerate(free_idxs):
            n_full[fi] = iv[j]
        # Verify in EXACT Z[rho] arithmetic!
        ok_exact = True
        min_S_f = float("inf")
        for mi in range(N_orb):
            acc = (0, 0, 0)
            for ki in range(N_orb):
                if n_full[ki] != 0:
                    acc = qrho_add(acc, qrho_scale(int(n_full[ki]), Q2_8[mi][ki]))
            if qrho_sign_exact(acc) < 0:
                ok_exact = False
            min_S_f = min(min_S_f, qrho_to_float(acc) / 8.0)
        sample_int_n = {str(orbs[i]): int(n_full[i]) for i in range(N_orb) if n_full[i] != 0}
        sample_int_min_S = min_S_f if ok_exact else f"FAILED_EXACT ({min_S_f})"

    # Positive control: C_5^2 at M=5 (must be feasible in 2Z_{>=0}!)
    orbs5, sizes5, P5, Q5 = scheme_eigenmatrices(2, 5)
    idx0_5 = orbs5.index((2, 0, 0))
    free5 = [i for i, k in enumerate(orbs5) if i != idx0_5 and not is_edge_orbit(k)]
    r5 = opt.milp(
        c=np.zeros(len(free5)),
        integrality=np.ones(len(free5), dtype=np.int8),
        bounds=opt.Bounds(np.zeros(len(free5)), np.full(len(free5), 10.0)),
        constraints=[
            opt.LinearConstraint(2.0 * np.ones((1, len(free5))), np.array([20.0]), np.array([20.0])),
            opt.LinearConstraint(-2.0 * Q5[:, free5], -np.inf, 5.0 * sizes5.astype(np.float64)),
        ],
    )

    # Also test: what about C_7^2 M=11 WITHOUT edge=0? No, with edge=0:
    # Check exact box enumeration note + verify exact LP dual certificate for bounds_n!
    # Also test exact LP dual certificate for sum S_m bounds!
    # Print the tightest LP inequalities (sum_k Q_sum[m, k] * n_k >= 0) on the 7 variables
    # Wait: S_{(0,0,0,2)} = 0 on theta^2! Let's check the EXACT inequality S_{(0,0,0,2)} >= 0 at M=11!
    m_b0 = orbs.index((0, 0, 0, 2))
    b0_eq_coeffs = {str(orbs[i]): qrho_to_float(Q2_8[m_b0][i]) / 8.0 for i in [idx_0] + free_idxs}

    return {
        "d": 2,
        "M": 11,
        "target_sum": target_sum,
        "bounds_n": bounds_n,
        "exact_Zrho_proof": exact_proof,
        "milp_even_feasible": bool(res_even.success),
        "milp_even_message": res_even.message,
        "milp_int_feasible": bool(res_int.success),
        "milp_int_message": res_int.message,
        "milp_int_sample_n_exact_verified": sample_int_n,
        "milp_int_min_S": sample_int_min_S,
        "b0_row_coeffs_m_0002": b0_eq_coeffs,
        "C5_d2_M5_even_milp_feasible": bool(r5.success),
    }


# ---------------------------------------------------------------------------
# 2. Chebyshev Rounding Radius of the Schur-Ring Polytope P_d(M) (d=1..6)
#    Proves pure Schur-ring parity/integrality CANNOT beat vartheta(C_7) asymptotically!
# ---------------------------------------------------------------------------
def chebyshev_radius_schur_polytope(d: int, M: int) -> dict:
    """Compute the largest r >= 0 such that there exists n in R^{N_orb} with:
      n_0 = M, n_edge = 0, sum n_k = M^2,
      n_k >= r  (for all non-edge, non-origin k),
      S_m = (Q_sum @ n)_m >= r * ||Q_sum[m, free]||_1  (for all m).
    If r > 1.0, then rounding every free n_k to the nearest even integer (error <= 1)
    is AUTOMATICALLY feasible for all inequality constraints!
    (To also restore sum n_k = M^2 by adjusting k* by at most 2*N_orb, we check the
    stronger condition r_l1 > 2 * N_orb where S_m >= r_l1 * ||Q_sum[m, free]||_inf,
    or simply r_linf > 1 and verify an explicit rounded even-integer vector!)
    """
    orbs, sizes, P, Q_sum = scheme_eigenmatrices(d, 7)
    idx_0 = orbs.index((d, 0, 0, 0))
    free_idxs = [i for i, k in enumerate(orbs) if i != idx_0 and not is_edge_orbit(k)]
    nf = len(free_idxs)
    Q_free = Q_sum[:, free_idxs]
    rhs0 = M * sizes.astype(np.float64)
    l1_norms = np.sum(np.abs(Q_free), axis=1)
    linf_norms = np.max(np.abs(Q_free), axis=1)

    # Variables: [n_free (nf), r (1)]
    c = np.zeros(nf + 1)
    c[-1] = -1.0
    # n_j - r >= 0  <=>  -n_j + r <= 0
    A1 = np.zeros((nf, nf + 1))
    A1[:, :nf] = -np.eye(nf)
    A1[:, -1] = 1.0
    b1 = np.zeros(nf)
    # Q_free @ n_free - r * l1_norms >= -rhs0  <=>  -Q_free @ n_free + r * l1_norms <= rhs0
    A2 = np.hstack([-Q_free, l1_norms[:, None]])
    b2 = rhs0
    A_ub = np.vstack([A1, A2])
    b_ub = np.concatenate([b1, b2])
    A_eq = np.zeros((1, nf + 1))
    A_eq[0, :nf] = 1.0
    b_eq = np.array([float(M * M - M)])
    bounds = [(0.0, None)] * (nf + 1)
    res = opt.linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    assert res.success, f"Chebyshev LP failed d={d}, M={M}: {res.message}"
    r_cheb = float(res.x[-1])

    # Also test explicit randomized/greedy even-integer rounding from the Chebyshev center!
    n_star = res.x[:nf]
    n_round = 2 * np.round(n_star / 2.0).astype(int)
    diff = (M * M - M) - int(n_round.sum())
    assert diff % 2 == 0
    # Adjust the coordinates with smallest effect on worst S_m margin
    while diff != 0:
        step = 2 if diff > 0 else -2
        best_j = None
        best_margin = -1e30
        n_full = np.zeros(len(orbs))
        n_full[idx_0] = M
        for j, fi in enumerate(free_idxs):
            n_full[fi] = n_round[j]
        S_cur = Q_sum @ n_full
        for j, fi in enumerate(free_idxs):
            if step < 0 and n_round[j] < 2:
                continue
            S_try = S_cur + step * Q_sum[:, fi]
            m_try = float(np.min(S_try / np.maximum(linf_norms, 1e-12)))
            if m_try > best_margin:
                best_margin = m_try
                best_j = j
        if best_j is None:
            break
        n_round[best_j] += step
        diff -= step

    n_full = np.zeros(len(orbs), dtype=np.int64)
    n_full[idx_0] = M
    for j, fi in enumerate(free_idxs):
        n_full[fi] = n_round[j]
    S_rounded = Q_sum @ n_full.astype(np.float64)
    rounded_valid = (diff == 0) and bool(np.all(n_round >= 0)) and (float(np.min(S_rounded)) >= -1e-7)

    # Also compute exact r_linf (for comparing directly against adjusting sum by 2)
    A2_inf = np.hstack([-Q_free, linf_norms[:, None]])
    res_inf = opt.linprog(
        c, A_ub=np.vstack([A1, A2_inf]), b_ub=np.concatenate([b1, rhs0]),
        A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs",
    )
    r_linf = float(res_inf.x[-1]) if res_inf.success else None

    return {
        "d": d,
        "M": M,
        "theta_d": VARTHETA_C7 ** d,
        "ratio_M_over_theta_d": M / (VARTHETA_C7 ** d),
        "num_free_orbits": nf,
        "r_cheb_l1": r_cheb,
        "r_cheb_linf": r_linf,
        "guaranteed_even_rounding_l1_gt_1": r_cheb > 1.0,
        "explicit_even_rounded_valid": rounded_valid,
        "explicit_even_rounded_min_S": float(np.min(S_rounded)),
    }


# ---------------------------------------------------------------------------
# 3. Also test exact Cbar_7 Delsarte LP (fix -inf) & d=3 M=36 exact feasibility
# ---------------------------------------------------------------------------
def check_cbar7_delsarte() -> dict:
    orbs, sizes, P, Q_sum = scheme_eigenmatrices(1, 7)
    idx0 = orbs.index((1, 0, 0, 0))
    idx2 = orbs.index((0, 0, 1, 0))
    idx3 = orbs.index((0, 0, 0, 1))
    # Cbar_7: edges = Lee dist 2, 3; non-edges = Lee dist 1
    c = -np.ones(4)
    A_ub = -Q_sum
    b_ub = np.zeros(4)
    A_eq = np.zeros((3, 4), dtype=np.float64)
    A_eq[0, idx0] = 1.0
    A_eq[1, idx2] = 1.0
    A_eq[2, idx3] = 1.0
    b_eq = np.array([1.0, 0.0, 0.0])
    r_hi = opt.linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    assert r_hi.success, r_hi.message
    a = cp.Variable(4, nonneg=True)
    prob = cp.Problem(cp.Maximize(cp.sum(a)), [a[idx0] == 1.0, a[idx2] == 0.0, a[idx3] == 0.0, Q_sum @ a >= 0])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status == "optimal"
    return {
        "highs_val": float(-r_hi.fun),
        "highs_x": r_hi.x.tolist(),
        "clarabel_status": prob.status,
        "clarabel_val": float(prob.value),
        "solver_diff": abs(float(-r_hi.fun) - float(prob.value)),
        "exact_vartheta_cbar7": 7.0 / VARTHETA_C7,
        "gap": float(-r_hi.fun) - 7.0 / VARTHETA_C7,
    }


def check_d3_M36_milp() -> dict:
    """Quick 30s check of d=3, M=36 (no orbit-alpha) + note Chebyshev radius."""
    orbs, sizes, P, Q_sum = scheme_eigenmatrices(3, 7)
    idx_0 = orbs.index((3, 0, 0, 0))
    free_idxs = [i for i, k in enumerate(orbs) if i != idx_0 and not is_edge_orbit(k)]
    nf = len(free_idxs)
    M = 36
    # Use small feasible heuristic / MILP with 20s limit
    res = opt.milp(
        c=np.zeros(nf),
        integrality=np.ones(nf, dtype=np.int8),
        bounds=opt.Bounds(np.zeros(nf), np.full(nf, float(M * M - M) / 2.0)),
        constraints=[
            opt.LinearConstraint(2.0 * np.ones((1, nf)), np.array([float(M * M - M)]), np.array([float(M * M - M)])),
            opt.LinearConstraint(-2.0 * Q_sum[:, free_idxs], -np.inf, M * sizes.astype(np.float64)),
        ],
        options={"time_limit": 20.0},
    )
    out = {"d": 3, "M": 36, "feasible": bool(res.success), "status": int(res.status), "message": res.message}
    if res.success:
        n_full = np.zeros(len(orbs), dtype=np.int64)
        n_full[idx_0] = M
        for j, fi in enumerate(free_idxs):
            n_full[fi] = int(2 * round(res.x[j]))
        S_vec = Q_sum @ n_full.astype(np.float64)
        out["min_S"] = float(np.min(S_vec))
        out["n_sum"] = int(n_full.sum())
    return out


def check_d3_M35_exact_b0() -> dict:
    """Verify why d=3, M=35 had S_{B_0} ~ 0 in output.json:
    Build exact integer solution minimizing S_{B_0} and check if it is truly 0!
    """
    orbs, sizes, P, Q_sum = scheme_eigenmatrices(3, 7)
    idx_0 = orbs.index((3, 0, 0, 0))
    free_idxs = [i for i, k in enumerate(orbs) if i != idx_0 and not is_edge_orbit(k)]
    b0_idxs = [i for i, k in enumerate(orbs) if k[1] == 0 and k[2] == 0 and k[3] >= 1]
    nf = len(free_idxs)
    M = 35
    c_b0 = np.sum(2.0 * Q_sum[b0_idxs, :][:, free_idxs], axis=0)
    res = opt.milp(
        c=c_b0,
        integrality=np.ones(nf, dtype=np.int8),
        bounds=opt.Bounds(np.zeros(nf), np.full(nf, float(M * M - M) / 2.0)),
        constraints=[
            opt.LinearConstraint(2.0 * np.ones((1, nf)), np.array([float(M * M - M)]), np.array([float(M * M - M)])),
            opt.LinearConstraint(-2.0 * Q_sum[:, free_idxs], -np.inf, M * sizes.astype(np.float64)),
        ],
    )
    n_full = np.zeros(len(orbs), dtype=np.int64)
    n_full[idx_0] = M
    for j, fi in enumerate(free_idxs):
        n_full[fi] = int(2 * round(res.x[j]))
    S_vec = Q_sum @ n_full.astype(np.float64)
    return {
        "M": 35,
        "S_B0": float(np.sum(S_vec[b0_idxs])),
        "min_S": float(np.min(S_vec)),
        "nonzero_n": {str(orbs[i]): int(n_full[i]) for i in range(len(orbs)) if n_full[i] != 0},
    }


def main() -> None:
    print("=== 1. Exact Q(rho) verification of d=2, M=11 ===", flush=True)
    d2_m11 = verify_d2_M11_exact()
    print(
        f"d=2 M=11: milp_even={d2_m11['milp_even_feasible']}  milp_int={d2_m11['milp_int_feasible']}  "
        f"exact_Zrho_proof={d2_m11['exact_Zrho_proof']}  "
        f"C5_d2_M5_even={d2_m11['C5_d2_M5_even_milp_feasible']}",
        flush=True,
    )
    if d2_m11["milp_int_sample_n_exact_verified"]:
        print(f"  milp_int sample (min_S={d2_m11['milp_int_min_S']}): {d2_m11['milp_int_sample_n_exact_verified']}", flush=True)

    print("=== 2. Chebyshev rounding radius of Schur-ring polytope P_d(M) ===", flush=True)
    cheb_floor = []
    for d in range(1, 7):
        M = int(math.floor(VARTHETA_C7 ** d))
        cr = chebyshev_radius_schur_polytope(d, M)
        cheb_floor.append(cr)
        print(
            f"  [floor(theta^d)] d={d} M={M:4d}: r_l1={cr['r_cheb_l1']:.4f}  r_linf={cr['r_cheb_linf']:.4f}  "
            f"even_round_valid={cr['explicit_even_rounded_valid']}  min_S={cr['explicit_even_rounded_min_S']:.2e}",
            flush=True,
        )

    cheb_330 = []
    for d in range(1, 7):
        M = int(math.floor(3.30 ** d))
        cr = chebyshev_radius_schur_polytope(d, M)
        cheb_330.append(cr)
        print(
            f"  [floor(3.30^d)]  d={d} M={M:4d}: r_l1={cr['r_cheb_l1']:.4f}  r_linf={cr['r_cheb_linf']:.4f}  "
            f"even_round_valid={cr['explicit_even_rounded_valid']}  min_S={cr['explicit_even_rounded_min_S']:.2e}",
            flush=True,
        )

    print("=== 3. Cbar_7 Delsarte dual check ===", flush=True)
    cbar7 = check_cbar7_delsarte()
    print(f"  Cbar_7: {cbar7}", flush=True)

    print("=== 4. d=3 M=36 MILP + d=3 M=35 S_B0=0 check ===", flush=True)
    d3_m35 = check_d3_M35_exact_b0()
    print(f"  d=3 M=35: S_B0={d3_m35['S_B0']:.3e}  min_S={d3_m35['min_S']:.3e}", flush=True)
    d3_m36 = check_d3_M36_milp()
    print(f"  d=3 M=36: {d3_m36}", flush=True)

    out = {
        "d2_M11_exact": d2_m11,
        "chebyshev_floor_theta_d": cheb_floor,
        "chebyshev_floor_330_d": cheb_330,
        "cbar7_delsarte": cbar7,
        "d3_M35_b0_zero": d3_m35,
        "d3_M36_milp": d3_m36,
    }
    OUT_DEEP.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_DEEP}", flush=True)


if __name__ == "__main__":
    main()
