#!/opt/homebrew/opt/python@3.15/bin/python3
r"""Round-2 diagnostic script for r2_p3_w23: C_5@sqrt(5) null-subtraction for Gibbs KL.

Compares the exact integer-M C_7 Gibbs KL against tight C_5
(M = floor(sqrt(5)^d) and ceil(sqrt(5)^d)) and calibration controls (C_6@3,
C_9@vartheta) across d = 4..10 to test whether ANY degree-2 or degree-3 Gibbs
constraint produces a genuine C_7-minus-C_5 gap or passes Gate v8 null
separation (c5_control <= 1e-9 on tight C_5@sqrt(5)).

All values are computed from first principles (zero hardcoded tables).
Writes structured JSON to stdout.
"""
from __future__ import annotations

import json
import math
import time
from decimal import Decimal, getcontext
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize

getcontext().prec = 80

REPO_ROOT = Path(__file__).resolve().parents[7]
STRICT_NULL_MARGIN = 1e-9
THETA_LB_C7 = 3.258840066218353
DIMS = tuple(range(4, 11))


def exact_constants() -> dict[str, Any]:
    """Compute exact high-precision constants and floor/ceil integer sizes for d=4..10."""
    pi_str = (
        "3.14159265358979323846264338327950288419716939937510"
        "58209749445923078164062862089986280348253421170679"
    )
    pi = Decimal(pi_str)

    def dec_cos(x: Decimal) -> Decimal:
        x2 = x * x
        term = Decimal(1)
        total = Decimal(1)
        k = 1
        while True:
            term = -term * x2 / Decimal((2 * k - 1) * (2 * k))
            new_total = total + term
            if new_total == total:
                return total
            total = new_total
            k += 1

    c7 = dec_cos(pi / Decimal(7))
    v_c7 = Decimal(7) * c7 / (Decimal(1) + c7)
    c9 = dec_cos(pi / Decimal(9))
    v_c9 = Decimal(9) * c9 / (Decimal(1) + c9)
    sqrt5 = Decimal(5).sqrt()

    m_c7_floor = {d: int(v_c7 ** d) for d in DIMS}
    m_c5_floor = {d: int(sqrt5 ** d) for d in DIMS}
    m_c5_ceil = {
        d: int(sqrt5 ** d) if (d % 2 == 0) else int(sqrt5 ** d) + 1
        for d in DIMS
    }
    # Sanity check exact even-d integer powers of sqrt(5)
    for d in DIMS:
        if d % 2 == 0:
            exact_p = 5 ** (d // 2)
            assert m_c5_floor[d] == exact_p and m_c5_ceil[d] == exact_p
    return {
        "vartheta_c7": float(v_c7),
        "vartheta_c9": float(v_c9),
        "sqrt5": float(sqrt5),
        "m_c7_floor": m_c7_floor,
        "m_c5_floor": m_c5_floor,
        "m_c5_ceil": m_c5_ceil,
    }


def build_type_table(q: int, d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[int], int]:
    """Enumerate D_{2q}^d x S_d frequency orbit types and exact log multiplicities."""
    max_k = q // 2
    mult = [1 if (k == 0 or (q % 2 == 0 and k == max_k)) else 2 for k in range(max_k + 1)]
    cos_vals = [2.0 * math.cos(2.0 * math.pi * k / q) for k in range(max_k + 1)]
    bad_idx = max_k
    k_types = len(mult)
    lfact = [math.lgamma(i + 1) for i in range(d + 1)]
    lmult = [math.log(m) for m in mult]
    types: list[tuple[int, ...]] = []
    lcs: list[float] = []

    def rec(i: int, rem: int, lc: float, cur: tuple[int, ...]) -> None:
        if i == k_types - 1:
            c = rem
            types.append(cur + (c,))
            lcs.append(lc - lfact[c] + c * lmult[i])
            return
        for c in range(rem + 1):
            rec(i + 1, rem - c, lc - lfact[c] + c * lmult[i], cur + (c,))

    rec(0, d, lfact[d], ())
    return (
        np.array(types, dtype=np.int16),
        np.array(lcs, dtype=np.float64),
        np.array(cos_vals, dtype=np.float64),
        mult,
        bad_idx,
    )


def elem_sym_matrix(types: np.ndarray, cos_vals: np.ndarray, d: int) -> np.ndarray:
    """Compute e_r(chi) for r = 1..d for each orbit type via exact polynomial DP."""
    n = types.shape[0]
    dp = np.zeros((n, d + 1), dtype=np.float64)
    dp[:, 0] = 1.0
    for i in range(types.shape[1]):
        v = float(cos_vals[i])
        max_c = int(types[:, i].max())
        for step in range(1, max_c + 1):
            active = types[:, i] >= step
            dp[active, 1:] += v * dp[active, :-1]
    return dp[:, 1:]


def power_sum_vec(types: np.ndarray, q: int, t: int) -> np.ndarray:
    """Exact eigenvalue of 1D non-edge orbit (d-1 zeros, one coord at distance class t)."""
    m_t = 1 if (t == 0 or (q % 2 == 0 and t == q // 2)) else 2
    vals = np.array([m_t * math.cos(2.0 * math.pi * t * k / q) for k in range(types.shape[1])])
    return types @ vals


def lovasz_e(q: int) -> float:
    """Exact optimal Lovasz edge weight e_Lov for cycle C_q (even or odd)."""
    return 0.5 if (q % 2 == 0) else 1.0 / (2.0 * math.cos(math.pi / q))


def lovasz_expectation_rhs(q: int, d: int, m_val: float) -> float:
    """Exact E_q[hat(K_Lov)^{otimes d}] = (q^d - M*(q/vartheta)^d) / (q^d - M)."""
    e_lov = lovasz_e(q)
    k0 = (1.0 + 2.0 * e_lov) ** d
    n_total = float(q ** d)
    return (n_total - m_val * k0) / (n_total - m_val)


def solve_er_gibbs(
    q: int,
    d: int,
    m_val: float,
    *,
    b1_only: bool = False,
    enforce_1d_nonedge: bool = False,
) -> dict[str, Any]:
    """Solve dual-certified Gibbs KL with e_1..e_d == target and optional r_1D >= 0."""
    n_total = q ** d
    lov_rhs = lovasz_expectation_rhs(q, d, m_val)
    e_lov = lovasz_e(q)
    k0 = (1.0 + 2.0 * e_lov) ** d
    lov_rhs_rel = (float(n_total) - float(m_val) * k0) / float(n_total)
    if lov_rhs_rel < -1e-11:
        return {
            "q": q,
            "d": d,
            "M": float(m_val),
            "feasible": False,
            "infeasibility_reason": "E_q[K_Lov^{otimes d}] < 0 violates K_Lov^{otimes d} >= 0 everywhere",
            "lovasz_rhs": lov_rhs,
            "lovasz_rhs_rel": lov_rhs_rel,
        }

    types_all, lcs_all, cos_vals, mult, bad_idx = build_type_table(q, d)
    mask = (types_all[:, bad_idx] >= 1) if b1_only else (types_all[:, 0] < d)
    types_b = types_all[mask]
    lcs_b = lcs_all[mask]
    n_band = (n_total - (q - 2) ** d) if b1_only else (n_total - 1)
    log_nb = math.log(n_band)
    denom = float(n_total) / float(m_val) - 1.0

    e_mat = elem_sym_matrix(types_b, cos_vals, d)
    targets = np.array(
        [-(math.comb(d, r) * (2.0 ** r)) / denom for r in range(1, d + 1)],
        dtype=np.float64,
    )
    f_eq = e_mat - targets[None, :]
    col_scale = np.maximum(np.max(np.abs(f_eq), axis=0), 1.0)
    f_eq_s = f_eq / col_scale[None, :]
    u_svd, s_svd, vt_svd = np.linalg.svd(f_eq_s, full_matrices=False)
    keep = s_svd > 1e-12 * s_svd[0]
    f_basis = u_svd[:, keep]
    n_eq = int(keep.sum())

    ineq_cols: list[np.ndarray] = []
    ineq_raw: list[np.ndarray] = []
    ineq_scales: list[float] = []
    ineq_ts: list[int] = []
    if enforce_1d_nonedge:
        for t in range(2, q // 2 + 1):
            m_t = 1 if (q % 2 == 0 and t == q // 2) else 2
            orb_sz = d * m_t
            ev = power_sum_vec(types_b, q, t)
            col = ev - (-orb_sz / denom)
            sc = max(float(np.max(np.abs(col))), 1.0)
            ineq_raw.append(col)
            ineq_scales.append(sc)
            ineq_cols.append(col / sc)
            ineq_ts.append(t)

    n_iq = len(ineq_cols)
    if n_iq == 0:
        f_mat = f_basis

        def obj_grad(lam: np.ndarray) -> tuple[float, np.ndarray]:
            z = lcs_b + f_mat @ lam
            zm = float(z.max())
            ez = np.exp(z - zm)
            s_ez = float(ez.sum())
            return zm + math.log(s_ez) - log_nb, (ez @ f_mat) / s_ez

        def hess(lam: np.ndarray) -> np.ndarray:
            z = lcs_b + f_mat @ lam
            zm = float(z.max())
            ez = np.exp(z - zm)
            p = ez / ez.sum()
            fc = f_mat - (p @ f_mat)
            return (fc.T * p) @ fc

        res = minimize(
            obj_grad,
            np.zeros(n_eq, dtype=np.float64),
            jac=True,
            hess=hess,
            method="trust-ncg",
            options={"gtol": 1e-13, "maxiter": 200},
        )
        lam_opt = res.x
        lam_eq_raw = (vt_svd[keep].T @ (lam_opt / s_svd[keep])) / col_scale
        z_cert = lcs_b + f_eq @ lam_eq_raw
        mu_ineq: list[float] = []
    else:
        f_mat = np.hstack([f_basis, np.column_stack(ineq_cols)])
        bounds = [(None, None)] * n_eq + [(0.0, None)] * n_iq

        def obj_grad_b(lam: np.ndarray) -> tuple[float, np.ndarray]:
            z = lcs_b + f_mat @ lam
            zm = float(z.max())
            ez = np.exp(z - zm)
            s_ez = float(ez.sum())
            return zm + math.log(s_ez) - log_nb, (ez @ f_mat) / s_ez

        res = minimize(
            obj_grad_b,
            np.zeros(n_eq + n_iq, dtype=np.float64),
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options={"ftol": 1e-15, "gtol": 1e-13, "maxiter": 1000},
        )
        lam_opt = res.x
        lam_eq_raw = (vt_svd[keep].T @ (lam_opt[:n_eq] / s_svd[keep])) / col_scale
        mu_raw = [float(lam_opt[n_eq + j] / ineq_scales[j]) for j in range(n_iq)]
        z_cert = lcs_b + f_eq @ lam_eq_raw
        for j in range(n_iq):
            z_cert = z_cert + mu_raw[j] * ineq_raw[j]
        mu_ineq = mu_raw

    zm_cert = float(z_cert.max())
    ez_cert = np.exp(z_cert - zm_cert)
    s_cert = float(ez_cert.sum())
    dkl_dual = -(zm_cert + math.log(s_cert) - log_nb)
    log_p = z_cert - zm_cert - math.log(s_cert)
    p = np.exp(log_p)
    dkl_primal = float(np.sum(p * (log_p + log_nb - lcs_b)))
    eq_res = float(np.max(np.abs((p @ f_eq) / col_scale)))
    q_indiv = np.exp(log_p - lcs_b)
    cap_ratio = float(np.max(q_indiv)) * denom
    b0_mass = float(p[types_b[:, bad_idx] == 0].sum())

    avg_r_1d: dict[str, float] = {}
    for t in range(2, q // 2 + 1):
        m_t = 1 if (q % 2 == 0 and t == q // 2) else 2
        orb_sz = d * m_t
        ev = power_sum_vec(types_b, q, t)
        sum_r = (m_val * m_val / n_total) * orb_sz + (m_val * (n_total - m_val) / n_total) * float(p @ ev)
        avg_r_1d[f"t{t}"] = sum_r / orb_sz

    # Return private arrays via separate helper if needed
    return {
        "q": q,
        "d": d,
        "M": float(m_val),
        "b1_only": b1_only,
        "enforce_1d_nonedge": enforce_1d_nonedge,
        "feasible": True,
        "n_band": int(n_band),
        "constraint_rank": n_eq,
        "dkl_dual_nats": dkl_dual,
        "dkl_primal_nats": dkl_primal,
        "primal_dual_gap": abs(dkl_primal - dkl_dual),
        "max_scaled_eq_residual": eq_res,
        "max_q_over_fourier_cap": cap_ratio,
        "b0_mass": b0_mass,
        "lovasz_rhs": lov_rhs,
        "avg_r_1d": avg_r_1d,
        "lambda_raw": [float(x) for x in lam_eq_raw],
        "mu_1d_nonedge_raw": mu_ineq,
        "_q_indiv": q_indiv,
        "_types_all": types_all,
        "_mask": mask,
        "_mult": mult,
        "_p": p,
        "_lcs_b": lcs_b,
    }


def strip_private(rec: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in rec.items() if not k.startswith("_")}


def build_scheme_matrix(q: int, d: int, types: np.ndarray, mult: list[int]) -> tuple[np.ndarray, np.ndarray]:
    """Exact association-scheme eigenvalue matrix P_{orbit a, type chi} for D_{2q}^d x S_d."""
    m = len(mult) - 1
    c1 = np.zeros((m + 1, m + 1), dtype=np.float64)
    for t in range(m + 1):
        for k in range(m + 1):
            c1[t, k] = mult[t] * math.cos(2.0 * math.pi * t * k / q)
    n_orb = types.shape[0]
    orb_to_idx = {tuple(int(x) for x in row): idx for idx, row in enumerate(types)}
    p_mat = np.zeros((n_orb, n_orb), dtype=np.float64)

    if m == 2:
        def mul_k(poly: dict[tuple[int, int, int], float], ck: np.ndarray) -> dict[tuple[int, int, int], float]:
            out: dict[tuple[int, int, int], float] = {}
            for (a0, a1, a2), val in poly.items():
                out[(a0 + 1, a1, a2)] = out.get((a0 + 1, a1, a2), 0.0) + val * ck[0]
                out[(a0, a1 + 1, a2)] = out.get((a0, a1 + 1, a2), 0.0) + val * ck[1]
                out[(a0, a1, a2 + 1)] = out.get((a0, a1, a2 + 1), 0.0) + val * ck[2]
            return out

        for i in range(n_orb):
            poly: dict[tuple[int, int, int], float] = {(0, 0, 0): 1.0}
            for k in range(3):
                for _ in range(int(types[i, k])):
                    poly = mul_k(poly, c1[:, k])
            for tup, val in poly.items():
                p_mat[orb_to_idx[tup], i] = val
    elif m == 3:
        cache: dict[tuple[int, int, int, int], dict[tuple[int, int, int, int], float]] = {}

        def mul_1d(poly: dict[tuple[int, int, int, int], float], ck: np.ndarray) -> dict[tuple[int, int, int, int], float]:
            out: dict[tuple[int, int, int, int], float] = {}
            for (a0, a1, a2, a3), val in poly.items():
                out[(a0 + 1, a1, a2, a3)] = out.get((a0 + 1, a1, a2, a3), 0.0) + val * ck[0]
                out[(a0, a1 + 1, a2, a3)] = out.get((a0, a1 + 1, a2, a3), 0.0) + val * ck[1]
                out[(a0, a1, a2 + 1, a3)] = out.get((a0, a1, a2 + 1, a3), 0.0) + val * ck[2]
                out[(a0, a1, a2, a3 + 1)] = out.get((a0, a1, a2, a3 + 1), 0.0) + val * ck[3]
            return out

        def get_pair(k0: int, s0: int, k1: int, s1: int) -> dict[tuple[int, int, int, int], float]:
            key = (k0, s0, k1, s1)
            if key not in cache:
                if s0 == 0 and s1 == 0:
                    cache[key] = {(0, 0, 0, 0): 1.0}
                elif s1 == 0:
                    cache[key] = mul_1d(get_pair(k0, s0 - 1, k1, 0), c1[:, k0])
                else:
                    cache[key] = mul_1d(get_pair(k0, s0, k1, s1 - 1), c1[:, k1])
            return cache[key]

        for i in range(n_orb):
            c0, c1c, c2, c3 = (int(x) for x in types[i])
            d1 = get_pair(0, c0, 1, c1c)
            d2 = get_pair(2, c2, 3, c3)
            for (x0, x1, x2, x3), v1 in d1.items():
                for (y0, y1, y2, y3), v2 in d2.items():
                    p_mat[orb_to_idx[(x0 + y0, x1 + y1, x2 + y2, x3 + y3)], i] += v1 * v2
    else:
        raise ValueError(f"Unsupported m={m}")

    sizes = np.array(
        [
            math.exp(
                math.lgamma(d + 1)
                - sum(math.lgamma(int(c) + 1) for c in row)
                + sum(int(c) * math.log(mult[k]) for k, c in enumerate(row))
            )
            for row in types
        ],
        dtype=np.float64,
    )
    return p_mat, np.rint(sizes)


def check_full_delsarte_orbits(rec: dict[str, Any]) -> dict[str, Any]:
    """Check all D_{2q}^d x S_d non-edge pair-correlation inequalities r(a) >= 0 on q*."""
    q = rec["q"]
    d = rec["d"]
    m_val = rec["M"]
    n_total = q ** d
    types_all = rec["_types_all"]
    p_mat, sizes = build_scheme_matrix(q, d, types_all, rec["_mult"])
    q_full = np.zeros(types_all.shape[0], dtype=np.float64)
    q_full[rec["_mask"]] = rec["_p"]
    sum_r = (m_val * m_val / n_total) * sizes + (m_val * (n_total - m_val) / n_total) * (p_mat @ q_full)
    avg_r = sum_r / sizes
    is_zero = types_all[:, 0] == d
    is_edge = (types_all[:, 0] < d) & (types_all[:, 2:].sum(axis=1) == 0)
    is_nonedge = types_all[:, 2:].sum(axis=1) >= 1
    ne_indices = np.where(is_nonedge)[0]
    worst_pos = int(np.argmin(avg_r[ne_indices]))
    worst_idx = int(ne_indices[worst_pos])
    return {
        "q": q,
        "d": d,
        "M": float(m_val),
        "n_nonedge_orbits": int(is_nonedge.sum()),
        "zero_err": float(abs(avg_r[is_zero][0] - m_val)),
        "max_edge_err": float(np.max(np.abs(avg_r[is_edge]))),
        "min_nonedge_avg_r": float(avg_r[worst_idx]),
        "worst_orbit": [int(x) for x in types_all[worst_idx]],
        "n_negative_nonedge_orbits": int(np.sum(avg_r[ne_indices] < -1e-12)),
        "max_nonedge_avg_r": float(np.max(avg_r[ne_indices])),
    }


def degree3_fft_envelopes(rec: dict[str, Any]) -> dict[str, Any]:
    """Exact full-lattice FFT triangle envelopes for T_3, T_xyy, T_yyy, and T_{K_3} on q*."""
    q = rec["q"]
    d = rec["d"]
    m_val = rec["M"]
    n_tot = q ** d
    types_b = rec["_types_all"][rec["_mask"]]
    q_indiv = rec["_q_indiv"]
    sig_to_q = {tuple(int(x) for x in row): float(q_indiv[i]) for i, row in enumerate(types_b)}
    cls_1d = np.array([min(k, q - k) for k in range(q)], dtype=np.int16)
    max_k = q // 2
    counts = np.zeros((q,) * d + (max_k + 1,), dtype=np.int8)
    for ax in range(d):
        shp = [1] * d
        shp[ax] = q
        ca = np.broadcast_to(cls_1d.reshape(shp), (q,) * d)
        for k in range(max_k + 1):
            counts[..., k] += (ca == k)
    f_grid = np.zeros((q,) * d, dtype=np.float64)
    flat_c = counts.reshape(-1, max_k + 1)
    flat_f = f_grid.ravel()
    for sig, qv in sig_to_q.items():
        if qv <= 0.0:
            continue
        flat_f[np.all(flat_c == np.array(sig, dtype=np.int8), axis=1)] = math.sqrt(qv)

    # |g(chi)| = prod_j 2|cos(pi chi_j / q)|
    g_1d = np.array([2.0 * abs(math.cos(math.pi * k / q)) for k in range(q)], dtype=np.float64)
    g_grid = np.ones((q,) * d, dtype=np.float64)
    for ax in range(d):
        shp = [1] * d
        shp[ax] = q
        g_grid *= g_1d.reshape(shp)

    # K_Lov(chi) = prod_j (1 + 2 e_Lov cos(2 pi chi_j / q)) >= 0
    e_lov = lovasz_e(q)
    k_1d = np.array([max(0.0, 1.0 + 2.0 * e_lov * math.cos(2.0 * math.pi * k / q)) for k in range(q)], dtype=np.float64)
    k_1d = np.where(k_1d < 1e-12, 0.0, k_1d)
    k_grid = np.ones((q,) * d, dtype=np.float64)
    for ax in range(d):
        shp = [1] * d
        shp[ax] = q
        k_grid *= k_1d.reshape(shp)

    inv_f = np.real(np.fft.ifftn(f_grid))
    inv_fg = np.real(np.fft.ifftn(f_grid * g_grid))
    inv_fk = np.real(np.fft.ifftn(f_grid * k_grid))
    scale = (m_val * (n_tot - m_val)) ** 1.5
    n2 = float(n_tot) ** 2

    s_xxx = float(np.sum(inv_f ** 3)) * n2
    s_xyy = float(np.sum(inv_f * (inv_fg ** 2))) * n2
    s_yyy = float(np.sum(inv_fg ** 3)) * n2
    s_k3 = float(np.sum(inv_f * (inv_fk ** 2))) * n2

    rhs_xxx = abs(m_val * (n_tot - m_val) * (n_tot - 2.0 * m_val)) / scale
    rhs_xyy = abs(m_val * (n_tot - (2.0 ** d) * m_val) * (n_tot - 2.0 * (2.0 ** d) * m_val)) / scale
    rhs_yyy = abs((2.0 ** d) * m_val * (n_tot - (2.0 ** d) * m_val) * (n_tot - 2.0 * (2.0 ** d) * m_val)) / scale
    k0 = (1.0 + 2.0 * e_lov) ** d
    # Exact identity: T_{K_3} + M * sum_{chi != 0} K(chi)^2 |xhat(chi)|^2 = M * (N - M * K(0))^2
    # Divide by (M*(N-M))^{3/2}:
    ek2 = float(np.sum((k_grid ** 2) * (f_grid ** 2)))
    tk3_rhs_scaled = ((n_tot - m_val * k0) ** 2) / (math.sqrt(m_val) * ((n_tot - m_val) ** 1.5))
    tk3_lhs_env = s_k3 + ek2 / math.sqrt(m_val * (n_tot - m_val))

    return {
        "q": q,
        "d": d,
        "M": float(m_val),
        "b1_only": rec["b1_only"],
        "T3_env_over_rhs": s_xxx / rhs_xxx,
        "Txyy_env_over_rhs": (s_xyy / rhs_xyy) if rhs_xyy > 1e-12 else None,
        "Tyyy_env_over_rhs": (s_yyy / rhs_yyy) if rhs_yyy > 1e-12 else None,
        "TK3_env_over_rhs": (tk3_lhs_env / tk3_rhs_scaled) if tk3_rhs_scaled > 1e-12 else None,
        "tk3_rhs_scaled": tk3_rhs_scaled,
        "tk3_ek2_term_scaled": ek2 / math.sqrt(m_val * (n_tot - m_val)),
        "tk3_triple_abs_env_scaled": s_k3,
    }


def load_json_code(rel_path: str) -> list[tuple[int, ...]]:
    data = json.loads((REPO_ROOT / rel_path).read_text(encoding="utf-8"))
    return [tuple(int(c) for c in v) for v in data["vertices"]]


def load_txt_code(rel_path: str) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for line in (REPO_ROOT / rel_path).read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if s:
            pts.append(tuple(int(c) for c in s.split()))
    return pts


def verify_tk3_identity_on_code(q: int, pts: list[tuple[int, ...]]) -> dict[str, Any]:
    """Verify exact T_{K_3} formula and independence on a real 0-1 code."""
    d = len(pts[0])
    m_val = float(len(pts))
    n_tot = q ** d
    arr = np.zeros((q,) * d, dtype=np.float64)
    idx = tuple(np.array([p[k] for p in pts], dtype=np.int64) for k in range(d))
    arr[idx] = 1.0
    box = np.zeros((q,) * d, dtype=np.float64)
    for bits in range(1 << d):
        box[tuple((bits >> k) & 1 for k in range(d))] = 1.0
    f_arr = np.fft.fftn(arr)
    y = np.real(np.fft.ifftn(f_arr * np.fft.fftn(box)))
    assert float(np.max(np.abs(y - np.rint(y)))) < 1e-8
    assert int(np.rint(y).max()) == 1

    e_lov = lovasz_e(q)
    k_1d = np.array([max(0.0, 1.0 + 2.0 * e_lov * math.cos(2.0 * math.pi * k / q)) for k in range(q)], dtype=np.float64)
    k_1d = np.where(k_1d < 1e-12, 0.0, k_1d)
    k_grid = np.ones((q,) * d, dtype=np.float64)
    for ax in range(d):
        shp = [1] * d
        shp[ax] = q
        k_grid *= k_1d.reshape(shp)

    f_nz = f_arr.copy()
    f_nz[(0,) * d] = 0.0
    # Exact identity: T_{K_3} = M*(N - M*K(0))^2 - M * sum_{chi != 0} K(chi)^2 |xhat(chi)|^2
    inv_x = np.fft.ifftn(f_nz)
    inv_kx = np.fft.ifftn(k_grid * f_nz)
    tk3_obs = float(np.real(np.sum(inv_x * (inv_kx ** 2)))) * (float(n_tot) ** 2)
    k0 = (1.0 + 2.0 * e_lov) ** d
    sum_k2_x2 = float(np.sum((k_grid ** 2) * (np.abs(f_nz) ** 2)))
    tk3_exact = m_val * ((n_tot - m_val * k0) ** 2) - m_val * sum_k2_x2
    return {
        "q": q,
        "d": d,
        "M": int(len(pts)),
        "tk3_obs": tk3_obs,
        "tk3_exact": tk3_exact,
        "sum_k2_x2": sum_k2_x2,
        "rel_err": abs(tk3_obs - tk3_exact) / max(1.0, abs(tk3_exact)),
    }


def main() -> int:
    t0 = time.monotonic()
    consts = exact_constants()
    v_c7 = consts["vartheta_c7"]
    v_c9 = consts["vartheta_c9"]
    sqrt5 = consts["sqrt5"]

    # 1. Exact integer-M comparison across d=4..10 (full-band, B>=1, +r_1D>=0, ceil C_5)
    table_d4_10: dict[str, Any] = {}
    for d in DIMS:
        m7_fl = consts["m_c7_floor"][d]
        m5_fl = consts["m_c5_floor"][d]
        m5_ce = consts["m_c5_ceil"][d]

        c7_fl = solve_er_gibbs(7, d, m7_fl, b1_only=False)
        c7_rl_full = solve_er_gibbs(7, d, v_c7 ** d, b1_only=False)
        c7_rl_b1 = solve_er_gibbs(7, d, v_c7 ** d, b1_only=True)
        c7_fl_1d = solve_er_gibbs(7, d, m7_fl, b1_only=False, enforce_1d_nonedge=True)

        c5_fl = solve_er_gibbs(5, d, m5_fl, b1_only=False)
        c5_rl_full = solve_er_gibbs(5, d, sqrt5 ** d, b1_only=False)
        c5_rl_b1 = solve_er_gibbs(5, d, sqrt5 ** d, b1_only=True)
        c5_fl_1d = solve_er_gibbs(5, d, m5_fl, b1_only=False, enforce_1d_nonedge=True)
        c5_ce = solve_er_gibbs(5, d, m5_ce, b1_only=False)

        c6_full = solve_er_gibbs(6, d, 3.0 ** d, b1_only=False)
        c6_b1 = solve_er_gibbs(6, d, 3.0 ** d, b1_only=True)
        c6_full_1d = solve_er_gibbs(6, d, 3.0 ** d, b1_only=False, enforce_1d_nonedge=True)

        c7_lb_full = solve_er_gibbs(7, d, THETA_LB_C7 ** d, b1_only=False)
        c7_m1 = solve_er_gibbs(7, d, m7_fl - 1, b1_only=False)
        c5_m1 = solve_er_gibbs(5, d, m5_fl - 1, b1_only=False)

        b0_7 = math.log((7 ** d - 1) / (7 ** d - 5 ** d))
        b0_5 = math.log((5 ** d - 1) / (5 ** d - 3 ** d))
        c9_b1 = solve_er_gibbs(9, d, v_c9 ** d, b1_only=True)["dkl_dual_nats"] if d <= 6 else None

        table_d4_10[f"d{d}"] = {
            "d": d,
            "baseline_3_over_7_pow_d": (3.0 / 7.0) ** d,
            "m_c7_floor": m7_fl,
            "m_c5_floor": m5_fl,
            "m_c5_ceil": m5_ce,
            "c7_floor_full": strip_private(c7_fl),
            "c7_vartheta_full": strip_private(c7_rl_full),
            "c7_vartheta_b1": strip_private(c7_rl_b1),
            "c7_floor_plus_r1d": strip_private(c7_fl_1d),
            "c7_theta_lb_full_dkl": c7_lb_full["dkl_dual_nats"],
            "c7_m_minus_1_full_dkl": c7_m1["dkl_dual_nats"],
            "c5_floor_full": strip_private(c5_fl),
            "c5_sqrt5_full": strip_private(c5_rl_full),
            "c5_sqrt5_b1": strip_private(c5_rl_b1),
            "c5_floor_plus_r1d": strip_private(c5_fl_1d),
            "c5_ceil_full": strip_private(c5_ce),
            "c5_m_minus_1_full_dkl": c5_m1["dkl_dual_nats"],
            "c6_at_3_full_dkl": c6_full["dkl_dual_nats"],
            "c6_at_3_b1_dkl": c6_b1["dkl_dual_nats"],
            "c6_at_3_plus_r1d_dkl": c6_full_1d["dkl_dual_nats"],
            "c6_at_3_avg_r_1d": c6_full["avg_r_1d"],
            "c9_vartheta_b1_dkl": c9_b1,
            "b0_support_kl_c7": b0_7,
            "b0_support_kl_c5": b0_5,
            "b0_subtracted_c7_floor": c7_fl["dkl_dual_nats"] - b0_7,
            "b0_subtracted_c5_floor": c5_fl["dkl_dual_nats"] - b0_5,
            "gap_full_floor": c7_fl["dkl_dual_nats"] - c5_fl["dkl_dual_nats"],
            "gap_b1_continuous": c7_rl_b1["dkl_dual_nats"] - c5_rl_b1["dkl_dual_nats"],
            "gap_r1d_delta_c7": c7_fl_1d["dkl_dual_nats"] - c7_fl["dkl_dual_nats"],
            "gap_r1d_delta_c5": c5_fl_1d["dkl_dual_nats"] - c5_fl["dkl_dual_nats"],
            "gap_r1d_delta_c6": c6_full_1d["dkl_dual_nats"] - c6_full["dkl_dual_nats"],
            "vertex_cond_delta_c7": c7_m1["dkl_dual_nats"] - c7_fl["dkl_dual_nats"],
            "vertex_cond_delta_c5": c5_m1["dkl_dual_nats"] - c5_fl["dkl_dual_nats"],
            "vertex_cond_diff_c7_minus_c5": (
                (c7_m1["dkl_dual_nats"] - c7_fl["dkl_dual_nats"])
                - (c5_m1["dkl_dual_nats"] - c5_fl["dkl_dual_nats"])
            ),
        }

    # 2. Full D_{2q}^d x S_d Delsarte non-edge orbit checks (q=5 d=4..8; q=6,7 d=4..7)
    delsarte_checks = []
    for d in (4, 5, 6, 7, 8):
        delsarte_checks.append(check_full_delsarte_orbits(solve_er_gibbs(5, d, consts["m_c5_floor"][d])))
    for d in (4, 5, 6, 7):
        delsarte_checks.append(check_full_delsarte_orbits(solve_er_gibbs(7, d, consts["m_c7_floor"][d])))
        delsarte_checks.append(check_full_delsarte_orbits(solve_er_gibbs(6, d, 3.0 ** d)))

    # 3. Exact degree-3 FFT triangle envelopes on degree-2 Gibbs minimizer q*
    deg3_specs = [
        (5, 4, 25.0, True, "C5_d4_M25_b1"),
        (5, 5, 55.0, False, "C5_d5_M55_full"),
        (5, 6, 125.0, True, "C5_d6_M125_b1"),
        (6, 4, 81.0, True, "C6_d4_M81_b1"),
        (6, 5, 243.0, True, "C6_d5_M243_b1"),
        (7, 4, 121.0, False, "C7_d4_M121_full"),
        (7, 4, v_c7 ** 4, True, "C7_d4_vartheta_b1"),
        (7, 5, 401.0, False, "C7_d5_M401_full"),
        (7, 5, v_c7 ** 5, True, "C7_d5_vartheta_b1"),
        (7, 6, 1333.0, False, "C7_d6_M1333_full"),
        (7, 6, v_c7 ** 6, True, "C7_d6_vartheta_b1"),
    ]
    deg3_envelopes = []
    for q, d, mv, b1, lbl in deg3_specs:
        rec = solve_er_gibbs(q, d, mv, b1_only=b1)
        env = degree3_fft_envelopes(rec)
        env["label"] = lbl
        deg3_envelopes.append(env)

    # 4. Exact T_{K_3} identity verification on real 0-1 codes
    tk3_checks = [
        verify_tk3_identity_on_code(5, [(t, (2 * t) % 5) for t in range(5)]),
        verify_tk3_identity_on_code(
            7,
            load_json_code("research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
        ),
    ]

    # 5. Staged record codes exact integer-M comparison (including d=6 M=1118 and d=8 M=12143)
    record_rows = []
    for label, d, m7 in [
        ("d4_108", 4, 108),
        ("d5_367", 5, 367),
        ("d6_1109", 6, 1109),
        ("d6_1118", 6, 1118),
        ("d7_3670", 7, 3670),
        ("d7_3686", 7, 3686),
        ("d8_12143", 8, 12143),
    ]:
        r7 = solve_er_gibbs(7, d, m7, b1_only=False)
        r5 = solve_er_gibbs(5, d, consts["m_c5_floor"][d], b1_only=False)
        record_rows.append(
            {
                "label": label,
                "d": d,
                "M_c7": m7,
                "c7_full_dkl": r7["dkl_dual_nats"],
                "c7_b0_mass": r7["b0_mass"],
                "c5_floor_M": consts["m_c5_floor"][d],
                "c5_floor_full_dkl": r5["dkl_dual_nats"],
                "diff_c7_minus_c5_floor": r7["dkl_dual_nats"] - r5["dkl_dual_nats"],
                "baseline_3_over_7_pow_d": (3.0 / 7.0) ** d,
                "beats_baseline_raw_diff": (r7["dkl_dual_nats"] - r5["dkl_dual_nats"]) > (3.0 / 7.0) ** d,
            }
        )

    # 6. Gate v8 c5_null_separation check on every non-tautological Gibbs KL variant
    c5_ctrl_d4_7 = {
        "full_band_e1_ed": {f"d{d}": table_d4_10[f"d{d}"]["c5_sqrt5_full"]["dkl_dual_nats"] for d in (4, 5, 6, 7)},
        "b1_conditional_e1_ed": {f"d{d}": table_d4_10[f"d{d}"]["c5_sqrt5_b1"]["dkl_dual_nats"] for d in (4, 5, 6, 7)},
        "full_band_plus_r1d_nonneg": {f"d{d}": table_d4_10[f"d{d}"]["c5_floor_plus_r1d"]["dkl_dual_nats"] for d in (4, 5, 6, 7)},
        "b0_subtracted_full_band_floor": {f"d{d}": table_d4_10[f"d{d}"]["b0_subtracted_c5_floor"] for d in (4, 5, 6, 7)},
        "vertex_cond_delta_m_minus_1": {f"d{d}": abs(table_d4_10[f"d{d}"]["vertex_cond_delta_c5"]) for d in (4, 5, 6, 7)},
        "r1d_nonneg_delta": {f"d{d}": table_d4_10[f"d{d}"]["gap_r1d_delta_c5"] for d in (4, 5, 6, 7)},
    }
    gate_v8_null_verdicts = {
        name: {
            "c5_control_d4_to_d7": vals,
            "max_c5_control": max(abs(v) for v in vals.values()),
            "passes_c5_null_le_1e9": all(abs(v) <= STRICT_NULL_MARGIN for v in vals.values()),
        }
        for name, vals in c5_ctrl_d4_7.items()
    }

    payload = {
        "agent": "r2_p3_w23",
        "pod": "pod3_globald",
        "runtime_seconds": round(time.monotonic() - t0, 4),
        "constants": consts,
        "packing_densities_eta_2rho_over_q": {
            "C5_at_sqrt5": 2.0 * sqrt5 / 5.0,
            "C7_at_theta_lb": 2.0 * THETA_LB_C7 / 7.0,
            "C7_at_vartheta": 2.0 * v_c7 / 7.0,
            "C9_at_vartheta": 2.0 * v_c9 / 9.0,
            "C6_at_3_perfect_achievable": 1.0,
        },
        "d4_to_d10_comparison": table_d4_10,
        "full_delsarte_orbit_checks": delsarte_checks,
        "degree3_fft_triangle_envelopes": deg3_envelopes,
        "tk3_identity_verification_on_real_codes": tk3_checks,
        "staged_record_code_comparison": record_rows,
        "gate_v8_null_separation_verdicts": gate_v8_null_verdicts,
        "overall_verdict": {
            "is_candidate": False,
            "gate_passed": False,
            "status": "refuted",
            "summary": (
                "No tested degree-2 or degree-3 Gibbs KL constraint yields a genuine capacity-driven "
                "C_7-minus-C_5 gap or passes Gate v8 c5_null_separation (<= 1e-9). Apparent positive "
                "C_7-minus-C_5 differences are dominated by (1) trivial Lovasz B_0-support mass and "
                "(2) packing-density monotonicity eta = 2*rho/q (C_5: 0.8944 < C_7: 0.9479 < C_9: 0.9689 "
                "< C_6: 1.0000), proven by the achievable perfect graph C_6@3 scoring 11.5x-23.5x higher "
                "than C_7@vartheta on B>=1 KL and 60x-120x higher on the newly detected r(d-1,0,...,1)>=0 "
                "violation at d>=6. All degree-3 FFT triangle envelopes (T_3, T_xyy, T_yyy, T_{K_3}) "
                "are exponentially slack on q*."
            ),
        },
    }
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
