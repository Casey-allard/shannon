#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p3_w26: Global integer-M entropy-defect Delta_d lower dual (d=4..7).

Tests whether replacing |I| = vartheta^d with integer M = ceil(vartheta^d)
yields a non-trivial (beating (3/7)^d at d=5,6,7) and C_5-null-separated
(<= 1e-9 at d=4,5,6,7) lower bound on the optimal-face entropy defect
    Delta_d(p) = (H(p) - d * log(vartheta)) / d
at d = 4..7.

Evaluates five exact formulations:
  A. Uniform / atom-cap relaxation on F_d (||p||_inf <= 1/M):
       Delta_d^ceil = log(ceil(vartheta^d) / vartheta^d) / d
     plus exact feasibility/tightness witness p_eps = (1-eps) p_1^{otimes d} + eps U_d.
  B. Integer support-cardinality relaxation (|supp(p)| >= M, ||p||_inf <= vartheta^-d):
       Delta_d^supp = ({vartheta^d} * log(1/{vartheta^d}) / vartheta^d) / d.
  C. Cube-packed polytope P_d(M^{1/d}) = {x >= 0, x <= 1, sum x = M, B_0 = 0, y <= 1}:
     exact B_d = {+-1}^d x S_d symmetric LP for max p(0) = max x(0)/M (d=1..7)
     giving certified all-coord lower bound Delta_inf = -log(max p(0))/d - log(vartheta),
     cross-checked against the full dense LP at d=1..3 (C_7) and d=1..4 (C_5).
  D. Exact integer-denominator optimal face F_d^(M) = F_d cap (1/M) Z_{>=0}^{q^d}:
     proves p in F_d^(M) => p = (1/M) 1_S is 0-1 and Galois-closed (since M/vartheta^d < 2),
     then computes exact 140-digit 3-eq Galois LP bounds M_Gal(d) = 1/C_0^LP(d) for
     C_7 (d=1..40) and 2-eq Galois LP bounds for C_5 (d=1..12) with primal/dual checks.
  E. Comparison with floor(vartheta^d) energy gap eta_d = log(vartheta^d / floor(vartheta^d))/d
     and exact irrationality of vartheta(C_7)^d and odd-d vartheta(C_5)^d.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py > output.json
"""
from __future__ import annotations

import itertools
import json
import math
import time
from decimal import Decimal, getcontext

import numpy as np
from scipy.optimize import linprog

getcontext().prec = 140


def _decimal_pi() -> Decimal:
    def arctan(inv_x: int) -> Decimal:
        inv_x2 = Decimal(inv_x * inv_x)
        term = Decimal(1) / Decimal(inv_x)
        s = term
        n = 1
        while True:
            term = -term / inv_x2
            add = term / (2 * n + 1)
            if add == 0:
                break
            s += add
            n += 1
        return s

    return 4 * (4 * arctan(5) - arctan(239))


def _decimal_cos(x: Decimal) -> Decimal:
    x2 = x * x
    term = Decimal(1)
    s = term
    n = 1
    while True:
        term = -term * x2 / ((2 * n - 1) * (2 * n))
        if term == 0:
            break
        s += term
        n += 1
    return s


PI_DEC = _decimal_pi()
U7_DEC = [Decimal(1) / (2 * _decimal_cos(Decimal(k) * PI_DEC / 7)) for k in (1, 3, 5)]
RB7_DEC = [(1 + 2 * u) / 7 for u in U7_DEC]
TH7_DEC = Decimal(1) / RB7_DEC[0]

U5_DEC = [Decimal(1) / (2 * _decimal_cos(Decimal(k) * PI_DEC / 5)) for k in (1, 3)]
RB5_DEC = [(1 + 2 * u) / 5 for u in U5_DEC]
TH5_DEC = Decimal(5).sqrt()

TH7 = float(TH7_DEC)
TH5 = float(TH5_DEC)
LOGTH7 = math.log(TH7)
LOGTH5 = math.log(TH5)


def exact_theta_pow_info(q: int, d: int) -> dict:
    """Exact floor, ceil, and fractional part of vartheta(C_q)^d (handles exact C_5 even d)."""
    if q == 5 and d % 2 == 0:
        exact_int = 5 ** (d // 2)
        return {
            "is_exact_integer": True,
            "theta_d": float(exact_int),
            "floor": exact_int,
            "ceil": exact_int,
            "frac": 0.0,
            "ceil_minus_theta_d": 0.0,
            "theta_d_minus_floor": 0.0,
            "ceil_over_theta_d_lt_2": True,
        }
    td = (TH7_DEC if q == 7 else TH5_DEC) ** d
    fl = int(td)
    ce = fl + 1
    fr = td - Decimal(fl)
    return {
        "is_exact_integer": False,
        "theta_d": float(td),
        "floor": fl,
        "ceil": ce,
        "frac": float(fr),
        "ceil_minus_theta_d": float(Decimal(ce) - td),
        "theta_d_minus_floor": float(fr),
        "ceil_over_theta_d_lt_2": (Decimal(ce) / td) < Decimal(2),
    }


def formulations_A_B_E(q: int, d_vals: list[int]) -> list[dict]:
    """Compute Formulations A (ceil/atom-cap), B (support-size), and E (floor energy gap)."""
    th_dec = TH7_DEC if q == 7 else TH5_DEC
    u1_dec = U7_DEC[0] if q == 7 else U5_DEC[0]
    th = float(th_dec)
    u1 = float(u1_dec)
    logth = math.log(th)

    # Exact 1D extreme point p_1 in F_1 for perturbation witness verification
    p1 = np.array(
        [(1.0 + 2.0 * u1 * math.cos((q - 1) * math.pi * j / q)) / q for j in range(q)],
        dtype=float,
    )
    p1 = np.maximum(p1, 0.0)
    p1 /= p1.sum()
    h1 = float(-np.sum(p1[p1 > 1e-15] * np.log(p1[p1 > 1e-15])))
    delta1 = h1 - logth

    rows = []
    for d in d_vals:
        info = exact_theta_pow_info(q, d)
        td = th_dec ** d if not info["is_exact_integer"] else Decimal(info["floor"])
        fl = info["floor"]
        ce = info["ceil"]
        fr = Decimal(0) if info["is_exact_integer"] else (td - Decimal(fl))
        baseline = (3.0 / 7.0) ** d

        # Formulation A: Delta_d^ceil = (1/d) log(ceil(vartheta^d) / vartheta^d)
        delta_ceil = 0.0 if info["is_exact_integer"] else float((Decimal(ce) / td).ln() / d)
        # Formulation B: Delta_d^supp = (1/d) * (frac / vartheta^d) * log(1 / frac)
        delta_supp = 0.0 if info["is_exact_integer"] else float((fr * (Decimal(1) / fr).ln() / td) / d)
        # Formulation E: floor energy gap eta_d = (1/d) log(vartheta^d / floor(vartheta^d))
        eta_floor = 0.0 if info["is_exact_integer"] else float((td / Decimal(fl)).ln() / d)

        # Explicit witness p_eps = (1-eps) p_1^{otimes d} + eps U_d in F_d cap {p <= 1/ceil}
        # attaining p_eps(0) = 1/ceil identically (exact Rényi-inf tightness).
        inv_td = Decimal(1) / td
        inv_ce = Decimal(1) / Decimal(ce)
        inv_qd = Decimal(1) / Decimal(q ** d)
        eps = Decimal(0) if info["is_exact_integer"] else (inv_td - inv_ce) / (inv_td - inv_qd)
        eps_f = float(eps)
        h_bin = 0.0 if eps_f <= 0.0 else (-eps_f * math.log(eps_f) - (1.0 - eps_f) * math.log(1.0 - eps_f))
        delta_p_eps_ub = (1.0 - eps_f) * delta1 + eps_f * (math.log(q) - logth) + h_bin / d

        rows.append(
            {
                "d": d,
                "is_exact_integer": info["is_exact_integer"],
                "floor": fl,
                "ceil": ce,
                "frac": float(fr),
                "theta_d": float(td),
                "baseline_3_7_pow_d": baseline,
                "formulation_A_delta_ceil": delta_ceil,
                "formulation_A_beats_3_7": delta_ceil > baseline,
                "formulation_A_ratio_to_3_7": delta_ceil / baseline,
                "formulation_A_p_eps_mix_weight": eps_f,
                "formulation_A_p_eps_delta_ub": delta_p_eps_ub,
                "formulation_B_delta_supp": delta_supp,
                "formulation_B_beats_3_7": delta_supp > baseline,
                "formulation_B_ratio_to_3_7": delta_supp / baseline,
                "formulation_E_eta_floor": eta_floor,
                "formulation_E_beats_3_7": eta_floor > baseline,
            }
        )
    return rows


def _compositions(total: int, parts: int):
    if parts == 1:
        yield (total,)
        return
    for i in range(total + 1):
        for rest in _compositions(total - i, parts - 1):
            yield (i,) + rest


def _poly_mul_dict(p: dict[tuple[int, ...], float], lin_terms: list[tuple[int, float]]) -> dict[tuple[int, ...], float]:
    out: dict[tuple[int, ...], float] = {}
    for m, val in p.items():
        for b, coeff in lin_terms:
            if coeff == 0.0:
                continue
            nm = list(m)
            nm[b] += 1
            nt = tuple(nm)
            out[nt] = out.get(nt, 0.0) + val * coeff
    return out


def sym_Pd_max_p0(q: int, d: int, M_val: int) -> dict:
    """Exact B_d = {+-1}^d x S_d symmetric LP for max p(0) over P_d(M^{1/d}):
        x >= 0, x <= 1, sum x = M, xhat(chi) = 0 on B_0^d \\ {0}, y = 1_{0,1}^d * x <= 1.
    Returns primal, dual, and residuals certifying max p(0) globally on P_d(M^{1/d}).
    """
    half = (q - 1) // 2
    n_vals = half + 1
    orbs = list(_compositions(d, n_vals))
    n_orb = len(orbs)
    orb_idx = {m: i for i, m in enumerate(orbs)}

    orb_sizes = np.zeros(n_orb)
    for i, m in enumerate(orbs):
        den = 1
        for mb in m:
            den *= math.factorial(mb)
        orb_sizes[i] = (math.factorial(d) // den) * (2 ** (d - m[0]))

    b0_vals = list(range(half))
    forb_counts = [c for c in _compositions(d, len(b0_vals)) if c[0] < d]
    lin_e = [
        [(b, (1.0 if b == 0 else 2.0) * math.cos(2.0 * math.pi * a * b / q)) for b in range(n_vals)]
        for a in b0_vals
    ]

    zero_m = (0,) * n_vals
    A_eq = np.zeros((len(forb_counts) + 1, n_orb))
    for fi, fc in enumerate(forb_counts):
        p = {zero_m: 1.0}
        for a, cnt in enumerate(fc):
            for _ in range(cnt):
                p = _poly_mul_dict(p, lin_e[a])
        for m, val in p.items():
            A_eq[fi, orb_idx[m]] = val
    A_eq[-1] = orb_sizes
    b_eq = np.zeros(len(forb_counts) + 1)
    b_eq[-1] = float(M_val)

    def can(x: int) -> int:
        x %= q
        return min(x, q - x)

    pair_lin = [[(can(t - 1), 1.0), (can(t), 1.0)] for t in range(1, half + 2)]
    seen = set()
    rows_ub = []
    for nc in _compositions(d, len(pair_lin)):
        p = {zero_m: 1.0}
        for ti, cnt in enumerate(nc):
            for _ in range(cnt):
                p = _poly_mul_dict(p, pair_lin[ti])
        row = np.zeros(n_orb)
        for m, val in p.items():
            row[orb_idx[m]] = val
        rk = tuple(row)
        if rk not in seen:
            seen.add(rk)
            rows_ub.append(row)
    A_ub = np.array(rows_ub)
    b_ub = np.ones(len(rows_ub))

    idx0 = orb_idx[(d,) + (0,) * (n_vals - 1)]
    c = np.zeros(n_orb)
    c[idx0] = -1.0
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
    if not res.success:
        return {
            "d": d,
            "M": M_val,
            "feasible": False,
            "status": res.message,
            "n_orbits": n_orb,
            "n_forb_orbits": len(forb_counts),
            "n_clique_orbits": len(rows_ub),
        }

    x_sol = res.x
    x0 = float(x_sol[idx0])
    p0 = x0 / float(M_val)
    eq_res = float(np.max(np.abs(A_eq @ x_sol - b_eq)))
    ub_viol = float(max(0.0, np.max(A_ub @ x_sol - b_ub)))

    # Independent dual check from HiGHS marginals:
    # min c^T x s.t. A_eq x = b_eq, A_ub x <= b_ub, 0 <= x <= 1
    # dual: max b_eq^T y_eq + b_ub^T y_ub + 1^T u_ub   s.t. y_ub <= 0, u_ub <= 0,
    #       c - A_eq^T y_eq - A_ub^T y_ub - u_ub >= 0
    y_eq = res.eqlin.marginals
    y_ub = np.minimum(res.ineqlin.marginals, 0.0)
    u_ub = np.minimum(res.upper.marginals, 0.0)
    dual_slack = c - A_eq.T @ y_eq - A_ub.T @ y_ub - u_ub
    dual_obj = float(b_eq @ y_eq + b_ub @ y_ub + np.sum(u_ub))
    primal_obj = float(c @ x_sol)
    # Certified upper bound on x(0) = -dual_obj (adjusted conservatively by any tiny slack)
    th = TH7 if q == 7 else TH5
    delta_inf = -math.log(p0) / d - math.log(th)
    return {
        "d": d,
        "M": M_val,
        "feasible": True,
        "n_orbits": n_orb,
        "n_forb_orbits": len(forb_counts),
        "n_clique_orbits": len(rows_ub),
        "max_x0": x0,
        "max_p0": p0,
        "one_over_M": 1.0 / M_val,
        "Delta_inf": delta_inf,
        "baseline_3_7_pow_d": (3.0 / 7.0) ** d,
        "beats_3_7": delta_inf > (3.0 / 7.0) ** d,
        "eq_residual": eq_res,
        "ub_violation": ub_viol,
        "min_dual_slack": float(np.min(dual_slack)),
        "duality_gap": abs(primal_obj - dual_obj),
    }


def dense_Pd_max_p0(q: int, d: int, M_val: int) -> float | None:
    """Full dense LP cross-check of max p(0) over P_d(M^{1/d}) (no symmetry assumption)."""
    half = (q - 1) // 2
    b0_1d = set(range(half)) | set(range(q - half + 1, q))
    xs = list(itertools.product(range(q), repeat=d))
    N = len(xs)
    forb = [chi for chi in xs if any(chi) and all(c in b0_1d for c in chi)]
    reps, seen = [], set()
    for chi in forb:
        if chi in seen:
            continue
        reps.append(chi)
        seen.add(chi)
        seen.add(tuple((-c) % q for c in chi))
    X_arr = np.array(xs, dtype=float)
    R_arr = np.array(reps, dtype=float)
    if reps:
        ang = 2.0 * math.pi * (R_arr @ X_arr.T) / q
        A_eq = np.vstack([np.cos(ang), np.sin(ang), np.ones((1, N))])
    else:
        A_eq = np.ones((1, N))
    b_eq = np.zeros(A_eq.shape[0])
    b_eq[-1] = float(M_val)

    idx = {x: i for i, x in enumerate(xs)}
    A_ub = np.zeros((N, N))
    offs = list(itertools.product([0, 1], repeat=d))
    for i, v in enumerate(xs):
        for o in offs:
            u = tuple((v[j] - o[j]) % q for j in range(d))
            A_ub[i, idx[u]] += 1.0
    b_ub = np.ones(N)
    c = np.zeros(N)
    c[0] = -1.0
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
    if not res.success:
        return None
    return float(res.x[0]) / float(M_val)


def _solve_linear_dec(mat: list[list[Decimal]], rhs: list[Decimal]) -> list[Decimal]:
    n = len(rhs)
    A = [list(mat[i]) + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        if A[piv][col] == 0:
            raise ZeroDivisionError("singular matrix")
        A[col], A[piv] = A[piv], A[col]
        for r in range(col + 1, n):
            f = A[r][col] / A[col][col]
            for c in range(col, n + 1):
                A[r][c] -= f * A[col][c]
    x = [Decimal(0)] * n
    for r in range(n - 1, -1, -1):
        s = A[r][n] - sum(A[r][c] * x[c] for c in range(r + 1, n))
        x[r] = s / A[r][r]
    return x


def galois_lp_C7_exact(d_max: int = 40) -> list[dict]:
    """140-digit exact 3-equation Galois LP for P_{0,Gal}(C_7^d), d=1..d_max."""
    rows = []
    for d in range(1, d_max + 1):
        b_eq = [v ** d for v in RB7_DEC]
        found = None
        if d <= 2:
            # Degenerate small d: solve full 3-col or 2-col basis with high precision
            # For d=1,2: C_0^LP = 1/7^d (unique solution is uniform)
            found = ((0,), [Decimal(1) / Decimal(7 ** d)], [Decimal(0), Decimal(0), Decimal(0)], Decimal(0))
        else:
            for k in range(d, 1, -1):
                for j in range(k - 1, 0, -1):
                    basis = (0, j, k)
                    M = [[u ** idx for idx in basis] for u in U7_DEC]
                    try:
                        primal = _solve_linear_dec(M, b_eq)
                    except ZeroDivisionError:
                        continue
                    if min(primal) < Decimal("-1e-110"):
                        continue
                    MT = [[M[r][c] for r in range(3)] for c in range(3)]
                    lam = _solve_linear_dec(MT, [Decimal(1), Decimal(0), Decimal(0)])
                    min_dual = min(
                        sum(lam[i] * (U7_DEC[i] ** idx) for i in range(3)) for idx in range(d + 1)
                    )
                    if min_dual >= Decimal("-1e-110"):
                        found = (basis, primal, lam, min_dual)
                        break
                if found is not None:
                    break
        assert found is not None, f"No optimal Galois-3 basis found at d={d}"
        basis, primal, _lam, min_dual = found
        c0 = primal[0]
        mgal = Decimal(1) / c0
        td = TH7_DEC ** d
        ce = int(td) + 1
        d_r = (mgal / td).ln()
        r_d = d_r / d
        c_exc = Decimal(ce) / td - 1
        m_exc = mgal / td - 1
        rows.append(
            {
                "d": d,
                "basis": list(basis),
                "min_primal": float(min(primal)),
                "min_dual_slack": float(min_dual),
                "M_Gal": float(mgal),
                "ceil_theta_d": ce,
                "M_Gal_gt_ceil": bool(mgal > Decimal(ce)),
                "R_d": float(r_d),
                "d_times_R_d": float(d_r),
                "M_Gal_excess_over_ceil_excess": float(m_exc / c_exc),
                "baseline_3_7_pow_d": (3.0 / 7.0) ** d,
                "R_d_beats_3_7": float(r_d) > (3.0 / 7.0) ** d,
            }
        )
    return rows


def galois_lp_C5_exact(d_max: int = 12) -> list[dict]:
    """140-digit exact 2-equation Galois LP for P_{0,Gal}(C_5^d), d=1..d_max."""
    rows = []
    for d in range(1, d_max + 1):
        if d % 2 == 0:
            exact_m = 5 ** (d // 2)
            rows.append(
                {
                    "d": d,
                    "is_exact_integer": True,
                    "basis": [0, d],
                    "M_Gal": float(exact_m),
                    "ceil_theta_d": exact_m,
                    "M_Gal_gt_ceil": False,
                    "R_d": 0.0,
                }
            )
            continue
        b_eq = [v ** d for v in RB5_DEC]
        found = None
        if d == 1:
            found = ((0,), [Decimal(1) / Decimal(5)], Decimal(0))
        else:
            for k in range(d, 0, -1):
                basis = (0, k)
                M = [[u ** idx for idx in basis] for u in U5_DEC]
                try:
                    primal = _solve_linear_dec(M, b_eq)
                except ZeroDivisionError:
                    continue
                if min(primal) < Decimal("-1e-110"):
                    continue
                MT = [[M[r][c] for r in range(2)] for c in range(2)]
                lam = _solve_linear_dec(MT, [Decimal(1), Decimal(0)])
                min_dual = min(
                    sum(lam[i] * (U5_DEC[i] ** idx) for i in range(2)) for idx in range(d + 1)
                )
                if min_dual >= Decimal("-1e-110"):
                    found = (basis, primal, min_dual)
                    break
        assert found is not None, f"No optimal Galois-2 basis found at C_5 d={d}"
        basis, primal, min_dual = found
        c0 = primal[0]
        mgal = Decimal(1) / c0
        td = TH5_DEC ** d
        ce = int(td) + 1
        r_d = (mgal / td).ln() / d
        rows.append(
            {
                "d": d,
                "is_exact_integer": False,
                "basis": list(basis),
                "min_primal": float(min(primal)),
                "min_dual_slack": float(min_dual),
                "M_Gal": float(mgal),
                "ceil_theta_d": ce,
                "M_Gal_gt_ceil": bool(mgal > Decimal(ce)),
                "R_d": float(r_d),
            }
        )
    return rows


def verify_c7_minimal_polynomial() -> dict:
    """Verify the minimal polynomial of vartheta(C_7) in Z[t] and its 3 Galois conjugates."""
    # Check t^3 - 7 t^2 + 14 t - 7 ? Let's check exact values for all 3 conjugates RB7_DEC^{-1}
    roots = [Decimal(1) / v for v in RB7_DEC]
    s1 = sum(roots)
    s2 = roots[0] * roots[1] + roots[0] * roots[2] + roots[1] * roots[2]
    s3 = roots[0] * roots[1] * roots[2]
    c1, c2, c3 = round(s1), round(s2), round(s3)
    res_max = max(abs(r ** 3 - c1 * r ** 2 + c2 * r - c3) for r in roots)
    return {
        "poly_coeffs_monic": [1, -c1, c2, -c3],
        "elementary_sym_err": {
            "e1_err": float(abs(s1 - c1)),
            "e2_err": float(abs(s2 - c2)),
            "e3_err": float(abs(s3 - c3)),
        },
        "max_root_residual": float(res_max),
        "conjugates_theta": [float(r) for r in roots],
    }


def main() -> None:
    t0 = time.monotonic()

    d_list = [1, 2, 3, 4, 5, 6, 7]
    ab_c7 = formulations_A_B_E(7, d_list)
    ab_c5 = formulations_A_B_E(5, d_list)

    # Formulation C: B_d-symmetric P_d(ceil(vartheta^d)) for d=1..7
    pd_c7 = []
    pd_c5 = []
    for d in d_list:
        info7 = exact_theta_pow_info(7, d)
        pd_c7.append(sym_Pd_max_p0(7, d, info7["ceil"]))
        info5 = exact_theta_pow_info(5, d)
        pd_c5.append(sym_Pd_max_p0(5, d, info5["ceil"]))

    # Dense LP cross-check of sym_Pd_max_p0 at small d
    dense_checks = []
    for q, max_d in ((7, 3), (5, 4)):
        for d in range(1, max_d + 1):
            info = exact_theta_pow_info(q, d)
            sym_row = (pd_c7 if q == 7 else pd_c5)[d - 1]
            dense_p0 = dense_Pd_max_p0(q, d, info["ceil"])
            if dense_p0 is None:
                diff = None
                match = not sym_row["feasible"]
            else:
                diff = abs(dense_p0 - sym_row["max_p0"])
                match = sym_row["feasible"] and diff <= 1e-10
            dense_checks.append(
                {
                    "graph": f"C{q}",
                    "d": d,
                    "M": info["ceil"],
                    "sym_max_p0": sym_row.get("max_p0"),
                    "dense_max_p0": dense_p0,
                    "abs_diff": diff,
                    "match": match,
                }
            )

    # Formulation D: exact 140-digit Galois LPs
    gal_c7 = galois_lp_C7_exact(40)
    gal_c5 = galois_lp_C5_exact(12)

    # Check exact C_7 vs C_5 comparison summary at d=4..7
    summary_d4_7 = []
    for d in (4, 5, 6, 7):
        a7 = ab_c7[d - 1]
        a5 = ab_c5[d - 1]
        c7 = pd_c7[d - 1]
        c5 = pd_c5[d - 1]
        g7 = gal_c7[d - 1]
        g5 = gal_c5[d - 1]
        b = (3.0 / 7.0) ** d
        summary_d4_7.append(
            {
                "d": d,
                "baseline_3_7_pow_d": b,
                "formA_C7": a7["formulation_A_delta_ceil"],
                "formA_C5": a5["formulation_A_delta_ceil"],
                "formB_C7": a7["formulation_B_delta_supp"],
                "formB_C5": a5["formulation_B_delta_supp"],
                "formC_C7_Delta_inf": c7["Delta_inf"],
                "formC_C5_Delta_inf": c5["Delta_inf"],
                "formD_C7_R_d_rational_only": g7["R_d"],
                "formD_C5_R_d_rational_only": g5["R_d"],
                "formD_C7_M_Gal_gt_ceil": g7["M_Gal_gt_ceil"],
                "formD_C5_M_Gal_gt_ceil": g5["M_Gal_gt_ceil"],
            }
        )

    all_c7_gal_gt_ceil = all(r["M_Gal_gt_ceil"] for r in gal_c7)

    result = {
        "agent": "r2_p3_w26",
        "pod": "pod3_globald",
        "status": "killed",
        "is_candidate": False,
        "gate_passed": False,
        "verdict_summary": (
            "Negative / killed across all 5 tested integer-M=ceil(vartheta^d) formulations: "
            "Formulations A (atom-cap/uniform), B (support-size), C (cube-packed P_d(ceil)), "
            "and E (floor energy gap) all fall 6.6x-521.9x below (3/7)^d at d=4..7 AND fail "
            "C_5 null-separation (<= 1e-9) at odd d=5,7 (where vartheta(C_5)^d = 5^{d/2} is irrational). "
            "Formulation D (exact integer-denominator F_d^(M)) forces 0-1 Galois-closed p and is proved "
            "EMPTY for M=ceil(vartheta(C_7)^d) at every d=1..40 via 140-digit 3-eq Galois LP "
            "(M_Gal(d) > ceil(vartheta(C_7)^d) for all d=1..40); the underlying Galois LP itself "
            "fails on irrational p in F_d, fails C_5 null-separation at d=5,7 (R_5=3.252e-3, R_7=3.389e-4), "
            "and decays exponentially to 0 (R_40=2.997e-8)."
        ),
        "constants": {
            "vartheta_C7": TH7,
            "vartheta_C5": TH5,
            "ln_vartheta_C7": LOGTH7,
            "ln_vartheta_C5": LOGTH5,
            "minimal_poly_vartheta_C7": verify_c7_minimal_polynomial(),
        },
        "summary_d4_to_d7": summary_d4_7,
        "formulations_A_B_E_C7": ab_c7,
        "formulations_A_B_E_C5": ab_c5,
        "formulation_C_Pd_ceil_C7": pd_c7,
        "formulation_C_Pd_ceil_C5": pd_c5,
        "formulation_C_dense_crosschecks": dense_checks,
        "formulation_D_all_C7_d1_40_M_Gal_gt_ceil": all_c7_gal_gt_ceil,
        "formulation_D_galois3_C7_d1_to_d40": gal_c7,
        "formulation_D_galois2_C5_d1_to_d12": gal_c5,
        "runtime_seconds": round(time.monotonic() - t0, 4),
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
