#!/usr/bin/env python3
"""r2_p3_w24: Integer-M optimal-face B_0-free/K_Lov + e_r + physical x>=0 Gibbs audit.

Tests adding physical-space nonnegative density constraints and entropy-cap couplings
to the integer-M Gibbs dual at d=4..7 (explicitly excluding T4-SHEARER-TC-1118 and
single-vertex P_3^d local Lovasz fields):
  1. Full-band (no irrational |I|=vartheta^d assumption) e_1..e_d + Lovasz K_d baseline
     at integer M in {floor(vartheta^d), floor(3.30^d), staged record M}.
  2. Physical-space autocorrelation nonnegativity a(v) >= 0 (all non-edge orbits t)
     and scaling delta_a = D_KL(e_r + a>=0) - D_KL(e_r) through d=12 (C_7) and d=18 (C_5).
  3. 2^d-clique packing y_0(u) <= 1, y-autocorrelation cap a_y(v) <= 2^d M, pointwise
     Fourier cap q(chi) <= 1/(q^d/M - 1), physical cap p_0(v) <= 1, subcube-alpha
     cuts (k=1,2,3), and w-Parseval algebraic redundancy check.
  4. Mirror physical-space Gibbs dual D_KL(r || u_{V_ne}) under PSD >= 0 (+ cliques),
     plus joint physical-spectral coupling gap at d=4..7.
  5. Direct all-7^d-coordinate (zero orbit compression) verification of the dual
     certificate (lambda_raw, mu_raw) at d=4..7 on C_7 @ floor(vartheta^d).
  6. Empirical physical p_0 = a(v)/M audit on staged record codes and C_5^4 keyed-flat.

Honest verdict: NOT a Gate-v8 Species-1 candidate (is_candidate=false).
  - Full(e_r + a>=0) and its non-Lovasz excess both fail C_5 @ sqrt(5) null-separation.
  - Pure delta_a vanishes on C_5 through d=14, but is 0 at d=4,5 and below (3/7)^d at
    d=6,7 on C_7; moreover C_5 experiences the exact same sign flip at d=15.
  - Every other 2-point physical/clique/cap/subcube constraint is slack at d=4..7.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize

REPO_ROOT = Path(__file__).resolve().parents[7]
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)


def build_scheme(q: int, d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build exact D_{2q}^d x S_d orbit types, log sizes, sizes, and character table Phi."""
    mult = [1, 2, 2, 2] if q == 7 else [1, 2, 2]
    k = len(mult)
    cos_tab = np.array(
        [[math.cos(2.0 * math.pi * a * b / q) for b in range(k)] for a in range(k)],
        dtype=np.float64,
    )
    lfact = [math.lgamma(i + 1) for i in range(d + 1)]
    lmult = [math.log(m) for m in mult]

    types: list[tuple[int, ...]] = []
    lcs: list[float] = []

    def rec(i: int, rem: int, lc: float, cur: tuple[int, ...]) -> None:
        if i == k - 1:
            types.append(cur + (rem,))
            lcs.append(lc - lfact[rem] + rem * lmult[i])
            return
        for c in range(rem + 1):
            rec(i + 1, rem - c, lc - lfact[c] + c * lmult[i], cur + (c,))

    rec(0, d, lfact[d], ())
    types_arr = np.array(types, dtype=np.int16)
    lcs_arr = np.array(lcs, dtype=np.float64)
    n_types = len(types)
    type_idx = {t: idx for idx, t in enumerate(types)}
    sizes = np.array(
        [
            math.factorial(d)
            // math.prod(math.factorial(c) for c in t)
            * math.prod(mult[a] ** c for a, c in enumerate(t))
            for t in types
        ],
        dtype=np.float64,
    )
    assert int(sizes.sum()) == q ** d

    all_monos: list[tuple[int, ...]] = []
    mono_to_idx: dict[tuple[int, ...], int] = {}
    deg_slices: list[tuple[int, int]] = []
    for m in range(d + 1):
        start = len(all_monos)

        def rm(i: int, rem: int, cur: tuple[int, ...]) -> None:
            if i == k - 1:
                t = cur + (rem,)
                mono_to_idx[t] = len(all_monos)
                all_monos.append(t)
                return
            for c in range(rem + 1):
                rm(i + 1, rem - c, cur + (c,))

        rm(0, m, ())
        deg_slices.append((start, len(all_monos)))

    step_maps: dict[tuple[int, int], np.ndarray] = {}
    for m in range(d):
        s0, s1 = deg_slices[m]
        t0, t1 = deg_slices[m + 1]
        for a in range(k):
            mat = np.zeros((t1 - t0, s1 - s0), dtype=np.float64)
            for j in range(s0, s1):
                mono = all_monos[j]
                for b in range(k):
                    nm = list(mono)
                    nm[b] += 1
                    mat[mono_to_idx[tuple(nm)] - t0, j - s0] += mult[b] * cos_tab[a, b]
            step_maps[(m, a)] = mat

    phi_sum = np.zeros((n_types, n_types), dtype=np.float64)

    def dfs(a: int, m: int, vec: np.ndarray, cur: tuple[int, ...]) -> None:
        if a == k - 1:
            sa = d - m
            v = vec
            for step in range(sa):
                v = step_maps[(m + step, a)] @ v
            phi_sum[:, type_idx[cur + (sa,)]] = v
            return
        max_sa = d - m
        v = vec
        for sa in range(max_sa + 1):
            dfs(a + 1, m + sa, v, cur + (sa,))
            if sa < max_sa:
                v = step_maps[(m + sa, a)] @ v

    dfs(0, 0, np.array([1.0], dtype=np.float64), ())
    phi = phi_sum / sizes[:, None]

    # Exact symmetry and orthogonality verification for manageable d
    if d <= 8:
        err_sym = float(np.max(np.abs(phi - phi.T)))
        gram = (phi * sizes[None, :]) @ phi.T
        err_orth = float(np.max(np.abs(gram - np.diag((q ** d) / sizes))))
        assert err_sym < 1e-11, f"Phi symmetry error {err_sym}"
        assert err_orth < 1e-8, f"Phi orthogonality error {err_orth}"
    return types_arr, lcs_arr, sizes, phi


def build_clique_matrix(q: int, d: int, types: np.ndarray) -> tuple[list[tuple[int, ...]], np.ndarray]:
    """Exact count matrix C[cube_orbit, vertex_type] for 2^d-cliques u + {0,1}^d."""
    k = 4 if q == 7 else 3
    pair_classes = [(0, 1), (1, 2), (2, 3), (3, 3)] if q == 7 else [(0, 1), (1, 2), (2, 2)]
    kp = len(pair_classes)
    type_idx = {tuple(int(x) for x in t): i for i, t in enumerate(types)}
    cube_types: list[tuple[int, ...]] = []

    def r3(i: int, rem: int, cur: tuple[int, ...]) -> None:
        if i == kp - 1:
            cube_types.append(cur + (rem,))
            return
        for c in range(rem + 1):
            r3(i + 1, rem - c, cur + (c,))

    r3(0, d, ())
    mat = np.zeros((len(cube_types), len(types)), dtype=np.float64)
    for ci, ct in enumerate(cube_types):
        poly: dict[tuple[int, ...], float] = {(0,) * k: 1.0}
        for p, cp in enumerate(ct):
            a, b = pair_classes[p]
            for _ in range(cp):
                np_d: dict[tuple[int, ...], float] = {}
                for mono, coeff in poly.items():
                    m1 = list(mono)
                    m1[a] += 1
                    t1 = tuple(m1)
                    np_d[t1] = np_d.get(t1, 0.0) + coeff
                    m2 = list(mono)
                    m2[b] += 1
                    t2 = tuple(m2)
                    np_d[t2] = np_d.get(t2, 0.0) + coeff
                poly = np_d
        for mono, coeff in poly.items():
            mat[ci, type_idx[mono]] = coeff
    assert np.allclose(mat.sum(axis=1), 2 ** d)
    return cube_types, mat


def max_subcube_sum(p0_by_type: np.ndarray, types: np.ndarray, q: int, k_sub: int) -> float:
    """Maximum sum of symmetric p0 over any k_sub-dimensional subcube u + Z_q^{k_sub} x {0}^{d-k_sub}."""
    mult = [1, 2, 2, 2] if q == 7 else [1, 2, 2]
    m = len(mult)
    d = int(types[0].sum())
    type_idx = {tuple(int(x) for x in t): i for i, t in enumerate(types)}
    pre_list: list[tuple[tuple[int, ...], float]] = []

    def rp(i: int, rem: int, cur: tuple[int, ...]) -> None:
        if i == m - 1:
            t = cur + (rem,)
            sz = float(
                math.factorial(k_sub)
                // math.prod(math.factorial(c) for c in t)
                * math.prod(mult[a] ** c for a, c in enumerate(t))
            )
            pre_list.append((t, sz))
            return
        for c in range(rem + 1):
            rp(i + 1, rem - c, cur + (c,))

    rp(0, k_sub, ())
    suf_list: list[tuple[int, ...]] = []

    def rs(i: int, rem: int, cur: tuple[int, ...]) -> None:
        if i == m - 1:
            suf_list.append(cur + (rem,))
            return
        for c in range(rem + 1):
            rs(i + 1, rem - c, cur + (c,))

    rs(0, d - k_sub, ())
    best = -1.0
    for suf in suf_list:
        tot = 0.0
        for pre, sz in pre_list:
            tot += sz * float(p0_by_type[type_idx[tuple(suf[a] + pre[a] for a in range(m))]])
        if tot > best:
            best = tot
    return best


def solve_gibbs(
    lcs: np.ndarray,
    log_n: float,
    f_eq: np.ndarray | None,
    f_ineq: np.ndarray | None = None,
) -> dict[str, Any]:
    """Minimize D_KL(p || u) s.t. E_p[f_eq] = 0 and E_p[f_ineq] >= 0 via exact dual."""
    has_eq = f_eq is not None and f_eq.shape[1] > 0
    if has_eq:
        assert f_eq is not None
        col_eq = np.maximum(np.max(np.abs(f_eq), axis=0), 1.0)
        fe = f_eq / col_eq[None, :]
        u, s, vt = np.linalg.svd(fe, full_matrices=False)
        keep = s > 1e-12 * s[0] if len(s) and s[0] > 0 else np.zeros(len(s), dtype=bool)
        b_eq = u[:, keep]
        r_eq = int(b_eq.shape[1])
    else:
        col_eq = np.zeros(0)
        s = np.zeros(0)
        vt = np.zeros((0, 0))
        keep = np.zeros(0, dtype=bool)
        b_eq = np.zeros((len(lcs), 0), dtype=np.float64)
        r_eq = 0

    has_in = f_ineq is not None and f_ineq.shape[1] > 0
    if has_in:
        assert f_ineq is not None
        col_in = np.maximum(np.max(np.abs(f_ineq), axis=0), 1.0)
        fi = f_ineq / col_in[None, :]
        f_all = np.hstack([b_eq, fi]) if r_eq > 0 else fi
        bounds = [(None, None)] * r_eq + [(0.0, None)] * fi.shape[1]
    else:
        col_in = np.zeros(0)
        f_all = b_eq
        bounds = [(None, None)] * r_eq

    def obj_grad(x: np.ndarray) -> tuple[float, np.ndarray]:
        z = lcs + f_all @ x
        zm = float(z.max())
        ez = np.exp(z - zm)
        sz = float(ez.sum())
        return zm + math.log(sz) - log_n, (ez @ f_all) / sz

    if has_in:
        res = minimize(
            obj_grad,
            np.zeros(f_all.shape[1], dtype=np.float64),
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options={"ftol": 1e-15, "gtol": 1e-12, "maxiter": 8000},
        )
    else:
        def hess(x: np.ndarray) -> np.ndarray:
            z = lcs + f_all @ x
            z -= z.max()
            p = np.exp(z)
            p /= p.sum()
            fc = f_all - p @ f_all
            return (fc.T * p) @ fc

        res = minimize(
            obj_grad,
            np.zeros(f_all.shape[1], dtype=np.float64),
            jac=True,
            hess=hess,
            method="trust-ncg",
            options={"gtol": 1e-13, "maxiter": 300},
        )

    lam_raw = (vt[keep].T @ (res.x[:r_eq] / s[keep])) / col_eq if r_eq > 0 else np.zeros(0)
    mu_raw = (res.x[r_eq:] / col_in) if has_in else np.zeros(0)
    z = lcs + (f_eq @ lam_raw if r_eq > 0 else 0.0) + (f_ineq @ mu_raw if has_in else 0.0)
    zm = float(z.max())
    ez = np.exp(z - zm)
    sz = float(ez.sum())
    p = ez / sz
    dkl_dual = -(zm + math.log(sz) - log_n)
    dkl_primal = float(np.sum(p * (np.log(np.maximum(p, 1e-300)) + log_n - lcs)))
    min_in = float((p @ f_ineq).min()) if has_in else float("nan")
    n_act = int(np.sum(mu_raw > 1e-9)) if has_in else 0
    return {
        "dkl": dkl_dual,
        "gap": abs(dkl_primal - dkl_dual),
        "p": p,
        "lam": lam_raw,
        "mu": mu_raw,
        "min_in": min_in,
        "n_act": n_act,
    }


def dkl_lov_only(q: int, d: int, m_val: float, rho_th: float, types: np.ndarray, lcs: np.ndarray) -> float:
    e_lov = 1.0 / (2.0 * math.cos(math.pi / q))
    s_mask = types[:, 0] < d
    k1 = np.array([1.0 + 2.0 * e_lov * math.cos(2.0 * math.pi * a / q) for a in range(types.shape[1])])
    k1[np.abs(k1) < 1e-12] = 0.0
    kd = np.prod(k1[None, :] ** types[s_mask], axis=1)
    n_tot = q ** d
    kbar = (n_tot / m_val - (q / rho_th) ** d) / (n_tot / m_val - 1.0)
    if kbar <= 1e-15:
        good = q - 2
        return math.log((n_tot - 1.0) / (n_tot - good ** d))
    return float(solve_gibbs(lcs[s_mask], math.log(n_tot - 1), (kd - kbar)[:, None])["dkl"])


def verify_dual_all_coords(
    q: int,
    d: int,
    m_val: float,
    types: np.ndarray,
    lam_raw: np.ndarray,
    mu_raw: np.ndarray,
    edge_types: np.ndarray,
    ne_types: np.ndarray,
    active_ne_idx: np.ndarray,
) -> dict[str, Any]:
    """Verify dual certificate directly over ALL q^d - 1 nonzero coordinates (no orbit compression)."""
    n_tot = q ** d
    denom = n_tot / m_val - 1.0
    # Enumerate all q^d frequency vectors in Z_q^d \ {0}
    grid = np.indices((q,) * d, dtype=np.int8).reshape(d, -1).T  # (q^d, d)
    freqs = grid[1:]  # exclude 0
    # Cosine table cos(2pi * chi_j * v_j / q)
    cos_vals = np.cos(2.0 * math.pi * np.arange(q, dtype=np.float64) / q)

    def orbit_avg_feature(t_vec: np.ndarray) -> np.ndarray:
        # Exact orbit average of cos(2pi chi . v / q) over all v of type t_vec
        # Via symmetry in coordinates: average over unique signed patterns of coord classes
        # Fast exact computation using elementary symmetric / multinomial matching on abs(chi_j)!
        abs_f = np.minimum(freqs, q - freqs)
        k = q // 2 + 1
        counts = np.zeros((freqs.shape[0], k), dtype=np.int16)
        for a in range(k):
            counts[:, a] = np.sum(abs_f == a, axis=1)
        # Map counts to precomputed exact orbit values via lookup dictionary
        t_idx = int(np.where(np.all(types == t_vec[None, :], axis=1))[0][0])
        # Build lookup using direct enumeration of single representative v of type t_vec
        # and averaging over all permutations and signs of its coordinates — exact!
        rep: list[int] = []
        for a, c in enumerate(t_vec):
            rep.extend([a] * int(c))
        # Use direct DFT of indicator of orbit O_t on Z_q^d!
        arr = np.zeros((q,) * d, dtype=np.float64)
        # Enumerate all points of type t_vec directly using recursive placement
        def fill_orbit(pos: int, rem: list[int], cur: list[int]) -> None:
            if pos == d:
                arr[tuple(cur)] = 1.0
                return
            for a in range(k):
                if rem[a] > 0:
                    rem[a] -= 1
                    vals = [0] if a == 0 else [a, q - a]
                    for v in vals:
                        cur.append(v)
                        fill_orbit(pos + 1, rem, cur)
                        cur.pop()
                    rem[a] += 1
        fill_orbit(0, [int(x) for x in t_vec], [])
        o_size = float(arr.sum())
        ft = np.real(np.fft.fftn(arr)).ravel()[1:] / o_size
        return ft

    # Accumulate dual potential directly over all q^d - 1 coordinates
    pot = np.zeros(n_tot - 1, dtype=np.float64)
    for j in range(len(edge_types)):
        if abs(lam_raw[j]) > 0.0:
            pot += lam_raw[j] * (orbit_avg_feature(edge_types[j]) + 1.0 / denom)
    for idx_pos, j in enumerate(active_ne_idx):
        mu_val = float(mu_raw[j])
        if mu_val > 0.0:
            pot += mu_val * (orbit_avg_feature(ne_types[j]) + 1.0 / denom)
    pm = float(pot.max())
    dkl_direct = -(pm + math.log(float(np.sum(np.exp(pot - pm)))) - math.log(n_tot - 1))
    return {"dkl_direct_all_coords": dkl_direct, "n_nonzero_freqs": n_tot - 1}


def analyze_case(
    q: int,
    d: int,
    m_val: float,
    rho_th: float,
    label: str,
    *,
    full_band: bool = True,
    with_cliques: bool = True,
    with_direct_check: bool = False,
) -> dict[str, Any]:
    types, lcs, sizes, phi = build_scheme(q, d)
    n_tot = q ** d
    denom = n_tot / m_val - 1.0
    bad_idx = 3 if q == 7 else 2
    s_mask = (types[:, 0] < d) if full_band else (types[:, bad_idx] >= 1)
    log_n = math.log(n_tot - 1) if full_band else math.log(n_tot - ((q - 2) ** d))
    is_zero = types[:, 0] == d
    is_edge = (types[:, 0] < d) & (np.sum(types[:, 2:], axis=1) == 0)
    is_ne = np.sum(types[:, 2:], axis=1) >= 1

    f_eq = phi[np.ix_(is_edge, s_mask)].T + 1.0 / denom
    f_ne = phi[np.ix_(is_ne, s_mask)].T + 1.0 / denom
    lcs_s = lcs[s_mask]

    r_er = solve_gibbs(lcs_s, log_n, f_eq)
    ne_vals_er = r_er["p"] @ f_ne
    min_a_idx = int(np.argmin(ne_vals_er))
    min_a = float(ne_vals_er[min_a_idx])
    min_a_orbit = [int(x) for x in types[is_ne][min_a_idx]]

    # Solve with physical autocorrelation nonnegativity a(v) >= 0
    if d <= 8:
        r_a = solve_gibbs(lcs_s, log_n, f_eq, f_ne)
        min_all_ne = r_a["min_in"]
        mu_full = r_a["mu"]
        active_idx = np.where(mu_full > 1e-12)[0]
    else:
        cand = np.where(ne_vals_er < 0.01)[0]
        if len(cand) == 0:
            r_a = r_er
            min_all_ne = min_a
            mu_full = np.zeros(int(is_ne.sum()))
            active_idx = np.zeros(0, dtype=np.int64)
        else:
            r_sub = solve_gibbs(lcs_s, log_n, f_eq, f_ne[:, cand])
            min_all_ne = float((r_sub["p"] @ f_ne).min())
            if min_all_ne < -1e-7:
                cand = np.where((r_sub["p"] @ f_ne < 0.01) | (ne_vals_er < 0.01))[0]
                r_sub = solve_gibbs(lcs_s, log_n, f_eq, f_ne[:, cand])
                min_all_ne = float((r_sub["p"] @ f_ne).min())
            mu_full = np.zeros(int(is_ne.sum()))
            mu_full[cand] = r_sub["mu"]
            active_idx = np.where(mu_full > 1e-12)[0]
            r_a = r_sub

    base = (3.0 / 7.0) ** d if q == 7 else (2.0 / 5.0) ** d
    d_lov = dkl_lov_only(q, d, m_val, rho_th, types, lcs) if full_band else 0.0
    delta_a = r_a["dkl"] - r_er["dkl"]
    out: dict[str, Any] = {
        "label": label,
        "q": q,
        "d": d,
        "M": m_val,
        "band": "full_Z_q^d\\{0}" if full_band else "B>=1",
        "baseline_3_over_7_or_2_over_5_pow_d": base,
        "dkl_lov_only": d_lov,
        "dkl_er_only": r_er["dkl"],
        "dkl_er_plus_a_nonneg": r_a["dkl"],
        "excess_over_lov": r_a["dkl"] - d_lov,
        "delta_a_nats": delta_a,
        "delta_a_over_baseline": delta_a / base,
        "min_a_at_er_opt": min_a,
        "min_a_orbit": min_a_orbit,
        "n_neg_orbits_at_er_opt": int(np.sum(ne_vals_er < 0.0)),
        "n_active_a_nonneg": int(np.sum(mu_full > 1e-9)),
        "min_all_ne_after_a_nonneg": min_all_ne,
        "primal_dual_gap": r_a["gap"],
        "b0_mass": float(r_a["p"][types[s_mask, bad_idx] == 0].sum()) if full_band else 0.0,
    }

    # Check pointwise Fourier cap, physical cap p_0 <= 1, w-Parseval redundancy, y-autocorrelation cap
    c_cap = 1.0 / denom
    q_indiv_max = float(np.max(r_a["p"] / sizes[s_mask]))
    out["max_q_over_fourier_cap"] = q_indiv_max / c_cap

    p0 = np.zeros(len(types), dtype=np.float64)
    p0[is_zero] = 1.0
    p0[is_ne] = (m_val / n_tot) * denom * (r_a["p"] @ f_ne)
    out["max_p0_ne"] = float(p0[is_ne].max())

    # 2^d-cliques (y_0 <= 1) and subcube-alpha checks
    if with_cliques and d <= 7:
        cube_types, cube_mat = build_clique_matrix(q, d, types)
        rhs_list = []
        for ci in range(len(cube_types)):
            c_row = cube_mat[ci]
            c0 = float(c_row[is_zero].sum())
            c_ne = c_row[is_ne]
            if c_ne.sum() == 0:
                continue
            const = 1.0 - c0 - (m_val / n_tot) * float(c_ne.sum())
            lin = -(1.0 - m_val / n_tot) * (c_ne @ phi[np.ix_(is_ne, s_mask)])
            rhs_list.append(const + lin)
        f_cl = np.column_stack(rhs_list)
        min_cl_slack = float((r_a["p"] @ f_cl).min())
        out["min_2d_clique_slack"] = min_cl_slack
        out["max_subcube_p0_k1"] = max_subcube_sum(p0, types, q, 1)
        out["max_subcube_p0_k2"] = max_subcube_sum(p0, types, q, 2)
        out["max_subcube_p0_k3"] = max_subcube_sum(p0, types, q, 3)

        # w-Parseval redundancy check on q=7
        if q == 7:
            w1 = np.array([4.0 * math.cos(math.pi * a / 7.0) ** 2 for a in range(4)])
            w_s = np.prod(w1[None, :] ** types[s_mask], axis=1)
            mu1 = np.array([2.0 * math.cos(2.0 * math.pi * a / 7.0) for a in range(4)])
            dp = np.zeros((int(s_mask.sum()), d + 1), dtype=np.float64)
            dp[:, 0] = 1.0
            ts = types[s_mask]
            for a in range(4):
                mc = int(ts[:, a].max())
                for step in range(1, mc + 1):
                    act = ts[:, a] >= step
                    dp[act, 1:] += mu1[a] * dp[act, :-1]
            w_from_er = np.sum(dp, axis=1)  # prod (1 + 2 cos(2pi chi_j/7))? Wait: 2*(1+cos) = 2 + 2cos
            w_exact_er = np.sum(dp * (2.0 ** np.arange(d, -1, -1))[None, :], axis=1)
            out["w_parseval_er_identity_err"] = float(np.max(np.abs(w_s - w_exact_er)))
            ay_rhs = (2.0 ** d) * (n_tot / m_val - 2.0 ** d) / denom
            out["min_ay_cap_slack"] = float((ay_rhs - w_s[:, None] * phi[np.ix_(is_ne | is_edge, s_mask)].T).T @ r_a["p"] @ np.ones(1) if False else np.min(ay_rhs - (r_a["p"] @ (w_s[:, None] * phi[np.ix_(is_ne | is_edge, s_mask)].T))))

    # Mirror physical-space Gibbs dual: D_KL(r || u_{V_ne}) s.t. PSD >= 0 (+ 2^d-cliques)
    if full_band and d <= 7:
        log_nne = math.log(n_tot - 3 ** d)
        f_psd = phi[np.ix_(s_mask, is_ne)].T + 1.0 / (m_val - 1.0)
        r_phys = solve_gibbs(lcs[is_ne], log_nne, None, f_psd)
        out["mirror_phys_dkl_r_psd"] = r_phys["dkl"]
        # D_KL(r) evaluated at spectral optimizer r_a
        r_at_qa = sizes[is_ne] * p0[is_ne] / (m_val - 1.0)
        nz = r_at_qa > 1e-300
        dkl_r_at_qa = float(np.sum(r_at_qa[nz] * (np.log(r_at_qa[nz]) + log_nne - lcs[is_ne][nz])))
        out["dkl_r_at_spectral_opt"] = dkl_r_at_qa
        out["joint_r_gap"] = dkl_r_at_qa - r_phys["dkl"]

    # Direct all-q^d-coordinate verification (zero orbit compression)
    if with_direct_check:
        chk = verify_dual_all_coords(
            q,
            d,
            m_val,
            types,
            r_a["lam"],
            mu_full,
            types[is_edge],
            types[is_ne],
            active_idx,
        )
        out["direct_all_coords_dkl"] = chk["dkl_direct_all_coords"]
        out["direct_all_coords_abs_err"] = abs(chk["dkl_direct_all_coords"] - r_a["dkl"])
        assert out["direct_all_coords_abs_err"] < 1e-11, out["direct_all_coords_abs_err"]
    return out


def audit_record_codes() -> list[dict[str, Any]]:
    def load_json_code(rel: str) -> list[tuple[int, ...]]:
        data = json.loads((REPO_ROOT / rel).read_text(encoding="utf-8"))
        return [tuple(int(c) for c in v) for v in data["vertices"]]

    def load_txt_code(rel: str) -> list[tuple[int, ...]]:
        pts: list[tuple[int, ...]] = []
        for s in (REPO_ROOT / rel).read_text(encoding="utf-8").splitlines():
            s = s.strip()
            if s and not s.startswith("#"):
                pts.append(tuple(int(c) for c in s.split()))
        return pts

    sys.path.insert(0, str(REPO_ROOT / "scripts"))
    import calibration_suite as cs  # type: ignore[import-not-found]

    records = [
        ("C5_d4_keyed_flat_M25", 5, [tuple(int(c) for c in p) for p in cs.c5_nonlinear_keyed_flat_4d()]),
        ("C7_d4_M108", 7, load_json_code("research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json")),
        ("C7_d5_M367", 7, load_json_code("research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json")),
        ("C7_d6_M1109", 7, load_txt_code("research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt")),
        ("C7_d6_M1118", 7, load_txt_code("research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt")),
        ("C7_d7_M3670", 7, load_txt_code("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt")),
        ("C7_d7_M3686", 7, load_txt_code("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt")),
    ]
    rows: list[dict[str, Any]] = []
    for name, q, pts in records:
        d = len(pts[0])
        m = len(pts)
        n = q ** d
        assert len(set(pts)) == m
        arr = np.zeros((q,) * d, dtype=np.float64)
        arr[tuple(np.array([p[k] for p in pts], dtype=np.int64) for k in range(d))] = 1.0
        fa = np.fft.fftn(arr)
        p0 = np.real(np.fft.ifftn(np.abs(fa) ** 2)) / m

        ne_mask = np.zeros((q,) * d, dtype=bool)
        for ax in range(d):
            shp = [1] * d
            shp[ax] = q
            bad = np.array([1 if v not in (0, 1, q - 1) else 0 for v in range(q)], dtype=bool).reshape(shp)
            ne_mask |= bad
        edge_mask = ~ne_mask
        edge_mask[(0,) * d] = False
        max_edge_err = float(np.max(np.abs(p0[edge_mask])))
        assert max_edge_err < 1e-10

        p0_ne = np.clip(p0[ne_mask], 0.0, 1.0)
        r_ne = p0_ne / (m - 1.0)
        nz = r_ne > 1e-15
        dkl_r = math.log(n - 3 ** d) + float(np.sum(r_ne[nz] * np.log(r_ne[nz])))

        hb = np.zeros_like(p0_ne)
        m1 = (p0_ne > 1e-15) & (p0_ne < 1.0 - 1e-15)
        hb[m1] = -p0_ne[m1] * np.log(p0_ne[m1]) - (1.0 - p0_ne[m1]) * np.log(1.0 - p0_ne[m1])
        p_avg = (m - 1.0) / (n - 3 ** d)
        hb_unif = -p_avg * math.log(p_avg) - (1.0 - p_avg) * math.log(1.0 - p_avg)

        ps = (np.abs(fa / m) ** 2).ravel()[1:]
        q_d = ps / ps.sum()
        nzq = q_d > 1e-15
        dkl_q = math.log(n - 1) + float(np.sum(q_d[nzq] * np.log(q_d[nzq])))
        rows.append(
            {
                "name": name,
                "q": q,
                "d": d,
                "M": m,
                "max_edge_err": max_edge_err,
                "max_p0_ne": float(p0_ne.max()),
                "frac_zero_ne": float(np.mean(p0_ne < 1e-9)),
                "dkl_q_nats": dkl_q,
                "dkl_r_nats": dkl_r,
                "hb_ratio_vs_unif": float(hb.mean()) / hb_unif,
                "phi_p0": float(np.sum(p0 ** 2)) / m,
            }
        )
    return rows


def main() -> int:
    t0 = time.monotonic()

    c7_integer_floor = [
        analyze_case(7, d, float(math.floor(VARTHETA_C7 ** d)), VARTHETA_C7, "C7_floor", full_band=True, with_cliques=True, with_direct_check=(d <= 6))
        for d in (4, 5, 6, 7)
    ]
    # Direct all-7^7-coordinate check at d=7 (823,543 coords)
    c7_d7_direct = analyze_case(7, 7, float(math.floor(VARTHETA_C7 ** 7)), VARTHETA_C7, "C7_floor_direct", full_band=True, with_cliques=False, with_direct_check=True)
    c7_integer_floor[3]["direct_all_coords_dkl"] = c7_d7_direct["direct_all_coords_dkl"]
    c7_integer_floor[3]["direct_all_coords_abs_err"] = c7_d7_direct["direct_all_coords_abs_err"]

    c7_330_floor = [
        analyze_case(7, d, float(math.floor(3.30 ** d)), VARTHETA_C7, "C7_3.30_floor", full_band=True, with_cliques=False)
        for d in (4, 5, 6, 7)
    ]
    c7_record_sizes = [
        analyze_case(7, d, float(m), VARTHETA_C7, f"C7_rec_M{m}", full_band=True, with_cliques=False)
        for d, m in ((4, 108), (5, 367), (6, 1118), (7, 3686))
    ]
    c7_b1_scaling = [
        analyze_case(7, d, VARTHETA_C7 ** d, VARTHETA_C7, "C7_vartheta_B1", full_band=False, with_cliques=(d <= 7))
        for d in range(4, 13)
    ]
    c5_sqrt5_d4_7 = [
        analyze_case(5, d, SQRT5 ** d, SQRT5, "C5_sqrt5_full", full_band=True, with_cliques=True)
        for d in (4, 5, 6, 7)
    ]
    c5_floor_d4_7 = [
        analyze_case(5, d, float(math.floor(SQRT5 ** d)), SQRT5, "C5_floor_full", full_band=True, with_cliques=False)
        for d in (4, 5, 6, 7)
    ]
    c5_b1_signflip = [
        analyze_case(5, d, SQRT5 ** d, SQRT5, "C5_sqrt5_B1", full_band=False, with_cliques=False)
        for d in (12, 13, 14, 15, 16, 17, 18)
    ]
    records = audit_record_codes()

    payload = {
        "agent": "r2_p3_w24",
        "pod": "pod3_globald",
        "status": "numerical",
        "is_candidate": False,
        "gate_passed": False,
        "excluded_mechanisms": ["T4-SHEARER-TC-1118", "single-vertex P_3^d local Lovasz field"],
        "runtime_seconds": round(time.monotonic() - t0, 4),
        "c7_integer_floor_d4_d7": c7_integer_floor,
        "c7_330_floor_d4_d7": c7_330_floor,
        "c7_record_sizes_d4_d7": c7_record_sizes,
        "c7_vartheta_b1_scaling_d4_d12": c7_b1_scaling,
        "c5_sqrt5_full_d4_d7": c5_sqrt5_d4_7,
        "c5_floor_full_d4_d7": c5_floor_d4_7,
        "c5_sqrt5_b1_signflip_d12_d18": c5_b1_signflip,
        "empirical_record_codes_p0": records,
    }
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
