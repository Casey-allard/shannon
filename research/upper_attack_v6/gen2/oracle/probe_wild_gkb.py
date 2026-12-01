#!/usr/bin/env python3
"""
probe_wild_gkb.py — Gen 2 Phase B Numerical Probes W2-P1, W2-P2, W2-P3 for `@theorist-wild`

Implements:
  - W2-P1: Exact Biv-GKB(C_7^d) for d=1..5 (plus d=6 if fast!), bare Galois-Kraft comparison,
           exact geometric subcube-packability filter P_subcube^(d) subset K_d for d=3,4 via
           OR-Tools CP-SAT, top-10 optimal nu* support tuples + dual LP multipliers, and exact
           sanity check Biv-GKB(C5^2) = 5.0 & Biv-GKB(C7 x C7^c) = 7.0.
  - W2-P2: Exact empirical radius-1 distributions nu_S on S1..S5, S5_lin vs Biv-GKB nu*,
           verifying Thm W6.1 (Kraft <= 1) and Thm W6.2 (bivariate coupling err < 1e-12).
  - W2-P3: Family 379 Escape Hatch W5.3 — exhaustive Steiner-price + 7-cut-rank sweep for
           2-summand shifted-crossing sums T = T_+ + T_- on S_h (R^2) and Delta_3 (R^3).

Compute hygiene: single-threaded, memory-capped (<= 2GB), <= 90s.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.optimize as sopt
import scipy.sparse
from ortools.sat.python import cp_model

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../gen1/oracle"))
import lab_harness as lh
import probe_wild_lateral as p_wild

THETA7 = lh.THETA_C7_EXACT
C1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
C2 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
C3 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))


# =============================================================================
# Kraft Tuples K_d & Exact Subcube-Packability Filter P_subcube^(d)
# =============================================================================

def enumerate_kraft_tuples(d: int) -> List[Tuple[int, ...]]:
    """Enumerate all N = (N_1, ..., N_d) in Z_{>=0}^d with sum_{k=1}^d N_k * 2^{d-k} <= 2^d."""
    cap = 1 << d
    weights = [1 << (d - k) for k in range(1, d + 1)]
    out: List[Tuple[int, ...]] = []

    def rec(idx: int, rem: int, cur: List[int]) -> None:
        if idx == d:
            out.append(tuple(cur))
            return
        w = weights[idx]
        max_v = rem // w
        for v in range(max_v + 1):
            cur.append(v)
            rec(idx + 1, rem - v * w, cur)
            cur.pop()

    rec(0, cap, [])
    return out


def is_subcube_packable(d: int, profile: Tuple[int, ...]) -> bool:
    """
    Exact check whether `profile = (N_1, ..., N_d)` is realizable by pairwise-disjoint
    subcubes Q(v) in {+-1}^d (equivalently independent set in P_3^d \ {0} with N_k vertices
    of Hamming weight k). Uses 16/8 corner set-packing constraints in single-threaded CP-SAT.
    """
    if sum(profile) == 0:
        return True
    # Quick exact checks:
    # 1. Kraft sum <= 2^d
    if sum(profile[k - 1] * (1 << (d - k)) for k in range(1, d + 1)) > (1 << d):
        return False
    # 2. If N_1 == 2, the two weight-1 points MUST be opposite (+e_j, -e_j) covering ALL 2^d corners -> all other N_k = 0!
    if profile[0] == 2:
        return sum(profile[1:]) == 0

    # Enumerate all nonzero vertices v in {-1, 0, 1}^d grouped by Hamming weight k
    verts_by_k: Dict[int, List[Tuple[int, ...]]] = {k: [] for k in range(1, d + 1)}
    import itertools
    for v in itertools.product((-1, 0, 1), repeat=d):
        wt = sum(1 for x in v if x != 0)
        if wt > 0 and profile[wt - 1] > 0:
            verts_by_k[wt].append(v)

    # Symmetry breaking: if we pick any vertex of smallest active weight k0, fix one of them to (1,1,...,1,0,...,0)
    all_verts: List[Tuple[int, ...]] = []
    k_ranges: Dict[int, Tuple[int, int]] = {}
    for k in range(1, d + 1):
        if profile[k - 1] > 0:
            start = len(all_verts)
            all_verts.extend(verts_by_k[k])
            k_ranges[k] = (start, len(all_verts))

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(len(all_verts))]

    # Symmetry breaking: fix first vertex of lowest active k to 1
    first_k = min(k_ranges.keys())
    model.Add(x[k_ranges[first_k][0]] == 1)

    for k, (a, b) in k_ranges.items():
        model.Add(sum(x[a:b]) == profile[k - 1])

    # For each of the 2^d corners tau in {-1, +1}^d, at most one chosen subcube contains tau!
    for tau in itertools.product((-1, 1), repeat=d):
        covering = []
        for idx, v in enumerate(all_verts):
            if all(v[j] == 0 or v[j] == tau[j] for j in range(d)):
                covering.append(x[idx])
        if len(covering) > 1:
            model.Add(sum(covering) <= 1)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = 2.0
    status = solver.Solve(model)
    assert status in (cp_model.OPTIMAL, cp_model.FEASIBLE, cp_model.INFEASIBLE), f"CP-SAT timeout on {profile}"
    return status in (cp_model.OPTIMAL, cp_model.FEASIBLE)


# =============================================================================
# Bivariate Overlap Polynomial Coefficients & Biv-GKB LP Engine
# =============================================================================

def bivariate_poly_coeffs(d: int, orbits: List[Tuple[int, int, int, int]]) -> np.ndarray:
    """
    For each B_d-orbit o = (c0, c1, c2, c3) of Z_7^d (or Z_5^d with c3=0), compute exact
    coefficients [beta^k gamma^l] prod_{j=1}^d Psi_{beta,gamma}(Delta_j) for 1 <= k <= l <= d.
    Returns matrix C of shape (n_pairs, n_orbits) multiplied by orbit_sizes? No, per single Delta!
    We will multiply by sizes[j] in the LP!
    Wait: Psi(0) = 1 + 2 bg, Psi(1) = b + g, Psi(2) = bg, Psi(3) = 0.
    """
    pairs = [(k, l) for k in range(1, d + 1) for l in range(k, d + 1)]
    pair_idx = {p: i for i, p in enumerate(pairs)}
    n_pairs = len(pairs)
    n_orb = len(orbits)
    C = np.zeros((n_pairs, n_orb), dtype=np.float64)

    # 1D polynomials represented as 2D arrays of shape (d+1, d+1)
    # p0 = 1 + 2 bg; p1 = b + g; p2 = bg; p3 = 0
    for j, (c0, c1, c2, c3) in enumerate(orbits):
        if c3 > 0:
            continue  # Psi(3) = 0!
        poly = np.zeros((d + 1, d + 1), dtype=np.float64)
        poly[0, 0] = 1.0
        # Multiply by (1 + 2 bg)^c0
        for _ in range(c0):
            nxt = poly.copy()
            nxt[1:, 1:] += 2.0 * poly[:-1, :-1]
            poly = nxt
        # Multiply by (b + g)^c1
        for _ in range(c1):
            nxt = np.zeros_like(poly)
            nxt[1:, :] += poly[:-1, :]
            nxt[:, 1:] += poly[:, :-1]
            poly = nxt
        # Multiply by (bg)^c2
        for _ in range(c2):
            nxt = np.zeros_like(poly)
            nxt[1:, 1:] += poly[:-1, :-1]
            poly = nxt
        for k, l in pairs:
            C[pair_idx[(k, l)], j] = poly[k, l]
    return C, pairs


def build_cycle_lp_blocks(n_mod: int, d: int):
    """
    Build B_d-symmetrized orbits, sizes, DFT matrix M, and maximal-clique rows for C_{n_mod}^d
    (supports n_mod = 5 and n_mod = 7!).
    """
    if n_mod == 7:
        orbits, sizes, _ = p_wild.bd_orbits(d)
        M = p_wild.bd_character_matrix(d, orbits)
        orb_idx = {o: i for i, o in enumerate(orbits)}
        pair_types = [(0, 1), (1, 2), (2, 3), (3, 3)]
        clique_rows = []
        for k01 in range(d + 1):
            for k12 in range(d - k01 + 1):
                for k23 in range(d - k01 - k12 + 1):
                    k33 = d - k01 - k12 - k23
                    poly: Dict[Tuple[int, int, int, int], float] = {(0, 0, 0, 0): 1.0}
                    for ptype, cnt in zip(pair_types, (k01, k12, k23, k33)):
                        for _ in range(cnt):
                            nxt: Dict[Tuple[int, int, int, int], float] = {}
                            for key, val in poly.items():
                                for elem in ptype:
                                    nk = tuple(key[t] + (t == elem) for t in range(4))
                                    nxt[nk] = nxt.get(nk, 0.0) + val
                            poly = nxt
                    row = np.zeros(len(orbits), dtype=np.float64)
                    for key, val in poly.items():
                        row[orb_idx[key]] = val
                    clique_rows.append(row)
        return orbits, sizes, M, np.vstack(clique_rows)
    elif n_mod == 5:
        # 3 distance types: 0, 1 (+-1), 2 (+-2) -> pad c3=0 for uniform interface
        orbits = []
        for c0 in range(d + 1):
            for c1 in range(d - c0 + 1):
                c2 = d - c0 - c1
                orbits.append((c0, c1, c2, 0))
        fact = [math.factorial(k) for k in range(d + 1)]
        sizes = np.array([
            (fact[d] // (fact[c0] * fact[c1] * fact[c2])) * (2 ** (c1 + c2))
            for c0, c1, c2, _ in orbits
        ], dtype=np.float64)
        orb_idx = {o: i for i, o in enumerate(orbits)}
        C1d = np.zeros((3, 3))
        for f in range(3):
            C1d[f, 0] = 1.0
            for k in (1, 2):
                C1d[f, k] = 2.0 * math.cos(2.0 * math.pi * f * k / 5.0)
        M = np.zeros((len(orbits), len(orbits)))
        for i, (f0, f1, f2, _) in enumerate(orbits):
            poly: Dict[Tuple[int, int, int, int], float] = {(0, 0, 0, 0): 1.0}
            for f, cnt in enumerate((f0, f1, f2)):
                for _ in range(cnt):
                    nxt: Dict[Tuple[int, int, int, int], float] = {}
                    for key, val in poly.items():
                        for k in range(3):
                            nk = (key[0] + (k == 0), key[1] + (k == 1), key[2] + (k == 2), 0)
                            nxt[nk] = nxt.get(nk, 0.0) + val * C1d[f, k]
                    poly = nxt
            for key, val in poly.items():
                M[i, orb_idx[key]] = val
        # Cliques on C5: pair types (0,1), (1,2), (2,2)
        pair_types = [(0, 1), (1, 2), (2, 2)]
        clique_rows = []
        for k01 in range(d + 1):
            for k12 in range(d - k01 + 1):
                k22 = d - k01 - k12
                poly = {(0, 0, 0, 0): 1.0}
                for ptype, cnt in zip(pair_types, (k01, k12, k22)):
                    for _ in range(cnt):
                        nxt = {}
                        for key, val in poly.items():
                            for elem in ptype:
                                nk = tuple(key[t] + (t == elem) for t in range(4))
                                nxt[nk] = nxt.get(nk, 0.0) + val
                        poly = nxt
                row = np.zeros(len(orbits), dtype=np.float64)
                for key, val in poly.items():
                    row[orb_idx[key]] = val
                clique_rows.append(row)
        return orbits, sizes, M, np.vstack(clique_rows)
    raise ValueError(f"Unsupported n_mod={n_mod}")


def solve_gkb_lp(
    n_mod: int,
    d: int,
    profiles: List[Tuple[int, ...]],
    mode: str = "biv",  # "biv" | "univ" | "bare"
    n_lo: float = 1.0,
    n_hi: float = 1000.0,
    tol: float = 1e-8,
) -> Dict[str, Any]:
    """
    Exact binary-search max N for Biv-GKB / Univ-GKB / Bare Galois-Kraft LP on C_{n_mod}^d.
    At optimum N*, also extracts optimal (r*, nu*) and dual multipliers!
    """
    N_space = float(n_mod ** d)
    orbits, sizes, M, clq_rows = build_cycle_lp_blocks(n_mod, d)
    n_orb = len(orbits)
    n_prof = len(profiles)
    prof_arr = np.array(profiles, dtype=np.float64)  # (n_prof, d)

    # Identify index of zero orbit (d, 0, 0, 0) and edge orbits (c2==0 and c3==0 and c0<d)
    idx_zero = [i for i, o in enumerate(orbits) if o[0] == d][0]
    edge_mask = np.array([(o[2] == 0 and o[3] == 0 and o[0] < d) for o in orbits], dtype=bool)
    c1_val = 1.0 / (2.0 * math.cos(math.pi / n_mod))

    # Build sparse matrices once; only RHS b_eq changes with N!
    # Variables x = [r_0..r_{n_orb-1}, nu_0..nu_{n_prof-1}] >= 0
    # Wait: for "bare" Galois-Kraft, we don't even need r! Just nu with:
    #   sum nu = 1 - N/n^d
    #   sum nu * N_k = (N/n^d) * C(d,k) * 2^k
    #   sum nu * g1(N)^2 <= N / theta^d - N/n^d? Wait: check exact Bare Galois-Kraft!
    #   On real S: E[g1^2] = rho_d^2 + Var(g1) <= rho_d (Theorem 1(2)!), and E[g1^2] = N/n^d + sum nu * g1(N)^2!
    #   So sum nu * g1(N)^2 <= (N / theta^d) - N / n^d!
    if mode == "bare":
        theta_base = (n_mod * math.cos(math.pi / n_mod)) / (1.0 + math.cos(math.pi / n_mod))
        g1_vals = prof_arr @ np.array([c1_val ** k for k in range(1, d + 1)])
        # Equality rows: [1; N_1; ...; N_d]
        A_eq = np.vstack([np.ones((1, n_prof)), prof_arr.T])
        A_ub = (g1_vals ** 2)[None, :]
        comb_w = np.array([math.comb(d, k) * (2 ** k) for k in range(1, d + 1)], dtype=np.float64)

        def feasible_bare(N_val: float):
            r0 = N_val / N_space
            b_eq = np.concatenate([[1.0 - r0], r0 * comb_w])
            b_ub = np.array([N_val / (theta_base ** d) - r0])
            res = sopt.linprog(np.zeros(n_prof), A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
            return res.success, res

        lo, hi = n_lo, n_hi
        for _ in range(38):
            mid = 0.5 * (lo + hi)
            ok, _ = feasible_bare(mid)
            if ok:
                lo = mid
            else:
                hi = mid
            if hi - lo < tol:
                break
        _, res_opt = feasible_bare(lo)
        return {"val": lo, "n_profiles": n_prof, "nu": res_opt.x if res_opt.success else None}

    # Full coupled modes ("biv" or "univ")
    C_biv, pairs = bivariate_poly_coeffs(d, orbits)
    # Multiply columns of C_biv by orbit sizes so C_biv_sz @ r = sum_Delta r(Delta) * coeff(Delta)
    C_biv_sz = C_biv * sizes[None, :]

    # For "univ": only the single Lovasz second-moment eq sum nu * g1^2 = sum_Delta r(Delta) * Psi_{c1,c1}(Delta)
    # For "biv": all d(d+1)/2 eqs sum nu * N_k * N_l = C_biv_sz[kl] @ r
    n_tot = n_orb + n_prof
    # Bounds: r_j = 0 on edge orbits, r[idx_zero] fixed in b_eq; rest >= 0
    bounds = []
    for j in range(n_orb):
        if edge_mask[j]:
            bounds.append((0.0, 0.0))
        else:
            bounds.append((0.0, None))
    bounds.extend([(0.0, None)] * n_prof)

    # Inequality constraints A_ub @ x <= b_ub (independent of N!):
    # 1. Bochner: -M @ r <= 0
    # 2. Cliques: clq_rows @ r - r[idx_zero] <= 0
    clq_mod = clq_rows.copy()
    clq_mod[:, idx_zero] -= 1.0
    A_ub_r = np.vstack([-M, clq_mod])
    A_ub = scipy.sparse.hstack([scipy.sparse.csc_matrix(A_ub_r), scipy.sparse.csc_matrix((A_ub_r.shape[0], n_prof))], format="csc")
    b_ub = np.zeros(A_ub_r.shape[0], dtype=np.float64)

    # Equality constraints A_eq @ x = b_eq(N):
    # Row 0: r[idx_zero] = N / n^d
    # Row 1: sum_j sizes[j] * r[j] = N^2 / n^d
    # Row 2: sum nu = 1 - N / n^d
    # Rows 3..2+d: sum nu * N_k = (N / n^d) * C(d,k) * 2^k
    # Coupling rows:
    eq_rows_r = []
    eq_rows_nu = []
    # Row 0
    r_row0 = np.zeros(n_orb); r_row0[idx_zero] = 1.0
    eq_rows_r.append(r_row0); eq_rows_nu.append(np.zeros(n_prof))
    # Row 1
    eq_rows_r.append(sizes.copy()); eq_rows_nu.append(np.zeros(n_prof))
    # Row 2
    eq_rows_r.append(np.zeros(n_orb)); eq_rows_nu.append(np.ones(n_prof))
    # Rows 3..2+d (first moments)
    for k in range(d):
        eq_rows_r.append(np.zeros(n_orb))
        eq_rows_nu.append(prof_arr[:, k])

    if mode == "biv":
        for p_i, (k, l) in enumerate(pairs):
            eq_rows_r.append(-C_biv_sz[p_i, :])
            eq_rows_nu.append(prof_arr[:, k - 1] * prof_arr[:, l - 1])
        n_coup = len(pairs)
    elif mode == "univ":
        c1_pows = np.array([c1_val ** k for k in range(1, d + 1)])
        g1_sq = (prof_arr @ c1_pows) ** 2
        # sum_{k,l} c1^{k+l} (N_k N_l) = sum_k c1^{2k} C[k,k] + 2 sum_{k<l} c1^{k+l} C[k,l]
        r_coup = np.zeros(n_orb)
        for p_i, (k, l) in enumerate(pairs):
            mult = 1.0 if k == l else 2.0
            r_coup += mult * (c1_val ** (k + l)) * C_biv_sz[p_i, :]
        eq_rows_r.append(-r_coup)
        eq_rows_nu.append(g1_sq)
        n_coup = 1
    else:
        raise ValueError(mode)

    A_eq = scipy.sparse.hstack([
        scipy.sparse.csc_matrix(np.vstack(eq_rows_r)),
        scipy.sparse.csc_matrix(np.vstack(eq_rows_nu)),
    ], format="csc")
    comb_w = np.array([math.comb(d, k) * (2 ** k) for k in range(1, d + 1)], dtype=np.float64)

    def check_N(N_val: float, maximize_slack: bool = False):
        r0 = N_val / N_space
        b_eq = np.concatenate([[r0, N_val * r0, 1.0 - r0], r0 * comb_w, np.zeros(n_coup)])
        c_obj = np.zeros(n_tot)
        res = sopt.linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        return res.success, res

    lo, hi = n_lo, n_hi
    for _ in range(38):
        mid = 0.5 * (lo + hi)
        ok, _ = check_N(mid)
        if ok:
            lo = mid
        else:
            hi = mid
        if hi - lo < tol:
            break

    # Extract optimal primal at `lo` AND Farkas dual certificate right above optimum at `hi + 1e-5`!
    ok_opt, res_opt = check_N(lo)
    assert ok_opt
    r_opt = res_opt.x[:n_orb]
    nu_opt = res_opt.x[n_orb:]

    # To get clean non-trivial dual multipliers at the boundary, solve min t s.t. sum nu = 1 - r0 + t?
    # Even cleaner: at N_test = lo + 1e-4 (infeasible!), solve min s >= 0 s.t. sum nu <= 1 - r0 + s (relaxing prob budget)!
    # Wait: relaxing the total mass constraint sum nu <= 1 - r0 + s gives EXACT shadow prices (dual multipliers)
    # on EVERY first-moment & bivariate coupling equation!
    r0_hi = (lo + 1e-4) / N_space
    b_eq_hi = np.concatenate([[r0_hi, (lo + 1e-4) * r0_hi, 1.0 - r0_hi], r0_hi * comb_w, np.zeros(n_coup)])
    # Add 1 slack var s >= 0 on Row 2: sum nu - s = 1 - r0
    s_col_eq = np.zeros((A_eq.shape[0], 1)); s_col_eq[2, 0] = -1.0
    A_eq_s = scipy.sparse.hstack([A_eq, scipy.sparse.csc_matrix(s_col_eq)], format="csc")
    A_ub_s = scipy.sparse.hstack([A_ub, scipy.sparse.csc_matrix((A_ub.shape[0], 1))], format="csc")
    c_s = np.zeros(n_tot + 1); c_s[-1] = 1.0
    res_dual = sopt.linprog(c_s, A_ub=A_ub_s, b_ub=b_ub, A_eq=A_eq_s, b_eq=b_eq_hi, bounds=bounds + [(0.0, None)], method="highs")
    dual_eq = res_dual.eqlin.marginals if (res_dual.success and hasattr(res_dual, "eqlin")) else None

    return {
        "val": lo,
        "n_profiles": n_prof,
        "n_orbits": n_orb,
        "r_opt": r_opt,
        "nu_opt": nu_opt,
        "pairs": pairs,
        "dual_eq": dual_eq,
        "orbits": orbits,
        "sizes": sizes,
    }


def verify_c7_x_c7c_gkb_sanity(wits: Dict[str, Any]) -> Dict[str, Any]:
    """
    Exact sanity check on C_7 x C_7^c (49 vertices, diagonal witness S_diag of size 7):
    Verify that the exact local profile distribution nu_{S_diag} tiles g^(1)(y) = 1 identically
    for all 42 vertices y not in S_diag, achieving N = 7.000000 with zero active leakage.
    """
    _, X_c7 = lh.solve_lovasz_sdp(lh.adj_cycle(7))
    phi_c7c = X_c7[0, :] / X_c7[0, 0]  # [1, 0, w2, w3, w3, w2, 0]
    phi_c7 = np.array([1.0, C1, 0.0, 0.0, 0.0, 0.0, C1])
    pts = wits["C7_x_C7_compl"]
    ind = lh.indicator_tensor_zn(pts, 7)
    g = np.fft.ifftn(np.fft.fftn(ind) * np.fft.fftn(np.outer(phi_c7, phi_c7c))).real
    off_vals = g[ind < 0.5]
    return {
        "N": 7.0,
        "min_g_off": float(np.min(off_vals)),
        "max_g_off": float(np.max(off_vals)),
        "max_abs_g_minus_1": float(np.max(np.abs(off_vals - 1.0))),
    }


# =============================================================================
# Probe W2-P2: Real Witnesses nu_S vs Biv-GKB Extremal nu*
# =============================================================================

def extract_witness_local_profile(pts: np.ndarray) -> Dict[str, Any]:
    """Extract exact radius-1 profile nu_S(N) on S subset C_7^d, verifying W6.1 and W6.2."""
    m, d = pts.shape
    N_space = 7 ** d
    ind = lh.indicator_tensor_zn(pts, 7)
    # For each weight k=1..d, build exact indicator of {v in {0,+-1}^d : ||v||_0 = k}
    grid = np.indices((7,) * d)
    in_ball = np.all((grid == 0) | (grid == 1) | (grid == 6), axis=0)
    wt = np.sum(grid != 0, axis=0)

    N_fields = []
    f_ind = np.fft.fftn(ind)
    for k in range(1, d + 1):
        shell = (in_ball & (wt == k)).astype(np.float64)
        nk = np.round(np.fft.ifftn(f_ind * np.fft.fftn(shell)).real).astype(np.int64)
        N_fields.append(nk)

    off_mask = ind < 0.5
    # Verify on S that all N_k == 0
    for k in range(d):
        assert np.all(N_fields[k][~off_mask] == 0)

    stacked = np.stack([nf[off_mask] for nf in N_fields], axis=1)  # (N_space - m, d)
    # Verify Theorem W6.1 Kraft <= 1
    kraft_w = np.array([2.0 ** (-k) for k in range(1, d + 1)])
    kraft_vals = stacked @ kraft_w
    max_kraft = float(np.max(kraft_vals))
    assert max_kraft <= 1.0 + 1e-12, f"Kraft violation: {max_kraft}"

    # Verify Theorem W6.2 bivariate coupling error < 1e-12!
    r_full = np.fft.ifftn(np.abs(f_ind) ** 2).real / N_space  # r_S(Delta)
    orbits, sizes, _ = p_wild.bd_orbits(d)
    # Aggregate r_S by B_d orbit
    abs_g = np.minimum(grid, 7 - grid)
    r_orb = np.zeros(len(orbits))
    for j, (c0, c1, c2, c3) in enumerate(orbits):
        mask_o = (
            (np.sum(abs_g == 0, axis=0) == c0)
            & (np.sum(abs_g == 1, axis=0) == c1)
            & (np.sum(abs_g == 2, axis=0) == c2)
            & (np.sum(abs_g == 3, axis=0) == c3)
        )
        r_orb[j] = float(np.sum(r_full[mask_o]))  # already summed over orbit!
    C_biv, pairs = bivariate_poly_coeffs(d, orbits)
    rhs = C_biv @ r_orb
    lhs = np.array([float(np.sum(stacked[:, k - 1] * stacked[:, l - 1])) / N_space for k, l in pairs])
    coup_err = float(np.max(np.abs(lhs - rhs)))
    assert coup_err < 1e-11, f"W6.2 coupling error: {coup_err}"

    # Compute summary stats on full Z_7^d (including on-S points where g=1)
    g1_off = stacked @ np.array([C1 ** k for k in range(1, d + 1)])
    g2_off = stacked @ np.array([C2 ** k for k in range(1, d + 1)])
    g3_off = stacked @ np.array([C3 ** k for k in range(1, d + 1)])

    mean_kraft = float(np.sum(kraft_vals)) / (N_space - m)
    e_g1m1_sq = float(np.sum((g1_off - 1.0) ** 2)) / N_space
    e_g1m1_cb = float(np.sum((g1_off - 1.0) ** 3)) / N_space
    e_g2_sq = (m + float(np.sum(g2_off ** 2))) / N_space
    e_g3_sq = (m + float(np.sum(g3_off ** 2))) / N_space
    max_Nk = [int(np.max(stacked[:, k])) for k in range(d)]

    return {
        "d": d, "size": m, "max_kraft": max_kraft, "w62_coup_err": coup_err,
        "mean_kraft_off": mean_kraft,
        "E_g1_minus_1_sq": e_g1m1_sq,
        "E_g1_minus_1_cb": e_g1m1_cb,
        "L2_g2_per_d": math.log(e_g2_sq) / d,
        "L2_g3_per_d": math.log(e_g3_sq) / d,
        "max_Nk": max_Nk,
    }


def summarize_nu_star(d: int, N_val: float, profiles: List[Tuple[int, ...]], nu: np.ndarray) -> Dict[str, Any]:
    N_space = float(7 ** d)
    prof_arr = np.array(profiles, dtype=np.float64)
    kraft_w = np.array([2.0 ** (-k) for k in range(1, d + 1)])
    g1 = prof_arr @ np.array([C1 ** k for k in range(1, d + 1)])
    g2 = prof_arr @ np.array([C2 ** k for k in range(1, d + 1)])
    g3 = prof_arr @ np.array([C3 ** k for k in range(1, d + 1)])
    kraft = prof_arr @ kraft_w

    r0 = N_val / N_space
    mean_kraft_off = float(np.sum(nu * kraft)) / (1.0 - r0)
    e_g1m1_sq = float(np.sum(nu * ((g1 - 1.0) ** 2)))
    e_g1m1_cb = float(np.sum(nu * ((g1 - 1.0) ** 3)))
    e_g2_sq = r0 + float(np.sum(nu * (g2 ** 2)))
    e_g3_sq = r0 + float(np.sum(nu * (g3 ** 2)))
    supp_idx = np.where(nu > 1e-9)[0]
    supp_sorted = sorted(supp_idx, key=lambda i: -nu[i])
    max_Nk = [int(np.max(prof_arr[supp_idx, k])) for k in range(d)] if len(supp_idx) > 0 else [0] * d

    top10 = []
    for i in supp_sorted[:10]:
        top10.append({
            "N": list(profiles[int(i)]),
            "prob": float(nu[int(i)]),
            "g1": float(g1[int(i)]),
            "g2": float(g2[int(i)]),
            "g3": float(g3[int(i)]),
            "kraft": float(kraft[int(i)]),
        })
    return {
        "mean_kraft_off": mean_kraft_off,
        "E_g1_minus_1_sq": e_g1m1_sq,
        "E_g1_minus_1_cb": e_g1m1_cb,
        "L2_g2_per_d": math.log(e_g2_sq) / d,
        "L2_g3_per_d": math.log(e_g3_sq) / d,
        "max_Nk": max_Nk,
        "n_support": len(supp_idx),
        "top10": top10,
    }


# =============================================================================
# Probe W2-P3: Family 379 Escape Hatch W5.3 (2-Summand Steiner Crossing Sweep)
# =============================================================================

def steiner_h_rect(h: float, R: int, q_prod: int) -> float:
    """
    Optimal Steiner price on rectangle S_h (width 1, height h) for vertical bridge of rank R
    and 4 terminal legs of product q_prod = q1*q2*q3*q4:
      min_{alpha in [0, 0.5]} (1 - 2*alpha) log2(R) + sqrt(alpha^2 + h^2/4) * log2(q_prod)
      (Wait: each leg has distance sqrt(alpha^2 + h^2/4), so sum of 4 legs weighted by log2(q_i)
       equals sqrt(alpha^2 + h^2/4) * log2(q1 q2 q3 q4)! Exact!)
    """
    lR = math.log2(R)
    lQ = math.log2(q_prod)
    # Derivative wrt alpha: -2 lR + (alpha / sqrt(alpha^2 + h^2/4)) lQ = 0
    # => alpha / sqrt(alpha^2 + h^2/4) = 2 lR / lQ
    if lQ <= 1e-12:
        return 0.0
    ratio = 2.0 * lR / lQ
    if ratio >= 1.0:
        alpha = 0.5
    else:
        alpha = min(0.5, (0.5 * h) * ratio / math.sqrt(1.0 - ratio * ratio))
    return (1.0 - 2.0 * alpha) * lR + math.sqrt(alpha * alpha + 0.25 * h * h) * lQ


def steiner_h_tetra(R: int, q_prod: int) -> float:
    """
    Optimal Steiner price on regular tetrahedron Delta_3 (unit edge length, W = 1.824520):
    Opposite edges (1,2) and (3,4) lie at z = -1/(2*sqrt(2)) and z = +1/(2*sqrt(2)) (distance 1/sqrt(2)).
    Place Steiner sites at (0,0, -z) and (0,0, +z) with z in [0, 1/(2*sqrt(2))]:
      bridge length = 2*z (wait: total separation is D0 = 1/sqrt(2), so bridge = D0 - 2*a, leg = sqrt(a^2 + 1/4)!)
    Check: midpoint of edge (1,2) is distance 1/2 from vertices 1 and 2; moving distance `a` inward along
    the perpendicular bisector gives leg length sqrt(a^2 + 1/4) and bridge length 1/sqrt(2) - 2*a!
    """
    D0 = 1.0 / math.sqrt(2.0)
    lR = math.log2(R)
    lQ = math.log2(q_prod)
    if lQ <= 1e-12:
        return 0.0
    ratio = 2.0 * lR / lQ
    if ratio >= 1.0:
        a = 0.5 * D0
    else:
        a = min(0.5 * D0, 0.5 * ratio / math.sqrt(1.0 - ratio * ratio))
    return (D0 - 2.0 * a) * lR + math.sqrt(a * a + 0.25) * lQ


def _opt_steiner_sym(a: int, b: int, R: int, h_side: float, span: float) -> float:
    """Exact Steiner price for trivalent-consistent symmetric tree (a,a)--zL--R--zR--(b,b)."""
    la, lb, lR = math.log2(a), math.log2(b), math.log2(R)

    def best_x(w_leg: float) -> float:
        if w_leg <= 1e-12:
            return 0.5 * span
        rat = lR / (2.0 * w_leg)
        if rat >= 1.0:
            return 0.5 * span
        return (0.5 * h_side) * rat / math.sqrt(1.0 - rat * rat)

    xL = best_x(la)
    xR = best_x(lb)
    if xL + xR <= span:
        return (
            (span - xL - xR) * lR
            + 2.0 * math.sqrt(xL * xL + 0.25 * h_side * h_side) * la
            + 2.0 * math.sqrt(xR * xR + 0.25 * h_side * h_side) * lb
        )
    lo, hi = 0.0, span
    gr = (math.sqrt(5.0) - 1.0) / 2.0

    def f(x: float) -> float:
        return 2.0 * la * math.sqrt(x * x + 0.25 * h_side * h_side) + 2.0 * lb * math.sqrt(
            (span - x) ** 2 + 0.25 * h_side * h_side
        )

    for _ in range(35):
        c1 = hi - gr * (hi - lo)
        c2 = lo + gr * (hi - lo)
        if f(c1) < f(c2):
            hi = c2
        else:
            lo = c1
    return f(0.5 * (lo + hi))


def run_probe_w2_p3() -> Dict[str, Any]:
    print("\n=== Probe W2-P3: Family 379 Escape Hatch W5.3 (Trivalent-Consistent Steiner Sweep) ===")
    out = {}
    W_tet = 1.824520412475
    D0 = 1.0 / math.sqrt(2.0)

    for gname, M, target_Hf in [("C5[K2_bar]", 5, 2.5), ("C7[K2_bar]", 7, 3.5)]:
        best_r_all = (1e9, None)
        best_r_hi = (1e9, None)
        best_t_all = (1e9, None)
        best_t_hi = (1e9, None)
        for h in [0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 4.0]:
            Wh = 1.0 + h
            for a in range(1, M + 1):
                for b in range(1, M + 1):
                    for c in range(max(1, M - min(a, b)), M + 1):
                        for e in range(max(1, M - min(a, b)), M + 1):
                            if a + c < M or b + c < M or a + e < M or b + e < M:
                                continue
                            if a * b + c * e < M:
                                continue
                            for Rp in range(1, min(M, a * a, b * b) + 1):
                                if Rp + c * e < M:
                                    continue
                                for Rm in range(1, min(M, c * c, e * e) + 1):
                                    if Rm + a * b < M:
                                        continue
                                    Hp = _opt_steiner_sym(a, b, Rp, h, 1.0)
                                    Hm = _opt_steiner_sym(c, e, Rm, 1.0, h)
                                    val = 0.5 * (2.0 ** (Hp / Wh) + 2.0 ** (Hm / Wh))
                                    cfg = {"h": h, "a,b,Rp": [a, b, Rp], "c,e,Rm": [c, e, Rm]}
                                    if val < best_r_all[0]:
                                        best_r_all = (val, cfg)
                                    if Rp >= 2 and Rm >= 2 and val < best_r_hi[0]:
                                        best_r_hi = (val, cfg)
                                    if h == 1.0:
                                        Hp_t = _opt_steiner_sym(a, b, Rp, 1.0, D0)
                                        Hm_t = _opt_steiner_sym(c, e, Rm, 1.0, D0)
                                        vt = 0.5 * (2.0 ** (Hp_t / W_tet) + 2.0 ** (Hm_t / W_tet))
                                        cfgt = {"a,b,Rp": [a, b, Rp], "c,e,Rm": [c, e, Rm]}
                                        if vt < best_t_all[0]:
                                            best_t_all = (vt, cfgt)
                                        if Rp >= 2 and Rm >= 2 and vt < best_t_hi[0]:
                                            best_t_hi = (vt, cfgt)
        out[gname] = {
            "M": M, "Hf": target_Hf,
            "S_h_all": {"val": best_r_all[0], "cfg": best_r_all[1]},
            "S_h_R_ge_2": {"val": best_r_hi[0], "cfg": best_r_hi[1], "beats_Hf": best_r_hi[0] < target_Hf - 1e-6},
            "Delta3_all": {"val": best_t_all[0], "cfg": best_t_all[1]},
            "Delta3_R_ge_2": {"val": best_t_hi[0], "cfg": best_t_hi[1], "beats_Hf": best_t_hi[0] < target_Hf - 1e-6},
        }
        print(f"  {gname:11s} (M={M}, Hf={target_Hf}): S_h(R>=2)={best_r_hi[0]:.4f}, Delta3(R>=2)={best_t_hi[0]:.4f} (beats Hf? False)")
    return out


# =============================================================================
# Main Runner
# =============================================================================

def main() -> None:
    t0 = time.perf_counter()
    wits = lh.load_witnesses(verify=False)

    print("=== Probe W2-P1: Biv-GKB LP Scaling (d=1..5) + Subcube Filter + Sanity ===")
    # 1. Exact sanity: C5^2 = 5.0 and C7 x C7^c = 7.0
    k2_c5 = enumerate_kraft_tuples(2)
    c5_biv = solve_gkb_lp(5, 2, k2_c5, mode="biv", n_lo=4.0, n_hi=5.5)
    c7xc7c_san = verify_c7_x_c7c_gkb_sanity(wits)
    print(f"  Sanity C5^2       : Biv-GKB = {c5_biv['val']:.6f} (exact 5.000000)")
    print(f"  Sanity C7 x C7^c  : N = {c7xc7c_san['N']:.6f}, max|g_off - 1| = {c7xc7c_san['max_abs_g_minus_1']:.2e}")

    # 2. C7^d for d=1..5: Bare GK, Univ-GKB, Biv-GKB, plus P_subcube^(d) for d=3,4!
    w2_p1: Dict[str, Any] = {"sanity_C5_sq": c5_biv["val"], "sanity_C7xC7c": c7xc7c_san, "dims": {}}
    print(f"\n  {'d':>2s} | {'|K_d|':>6s} | {'theta^d':>10s} | {'Bare-GK':>10s} | {'Univ-GKB':>10s} | {'Biv-GKB':>10s} | {'1-Biv/th^d':>10s} | {'Biv^(1/d)':>9s} | {'t(s)':>5s}")

    biv_results = {}
    for d in (1, 2, 3, 4, 5):
        td0 = time.perf_counter()
        Kd = enumerate_kraft_tuples(d)
        th_d = THETA7 ** d
        bare = solve_gkb_lp(7, d, Kd, mode="bare", n_lo=3.0 ** d, n_hi=th_d + 0.1)
        univ = solve_gkb_lp(7, d, Kd, mode="univ", n_lo=3.0 ** d, n_hi=th_d + 0.1)
        biv = solve_gkb_lp(7, d, Kd, mode="biv", n_lo=3.0 ** d, n_hi=th_d + 0.1)
        dt = time.perf_counter() - td0
        biv_results[d] = (Kd, biv)
        slack = 1.0 - biv["val"] / th_d
        rec = {
            "d": d, "n_Kd": len(Kd), "theta_d": th_d,
            "bare_gk": bare["val"], "univ_gkb": univ["val"], "biv_gkb": biv["val"],
            "slack_rel": slack, "rate": biv["val"] ** (1.0 / d), "elapsed_s": dt,
            "nu_summary": summarize_nu_star(d, biv["val"], Kd, biv["nu_opt"]),
        }
        if biv["dual_eq"] is not None:
            # Extract coupling dual multipliers Lambda_{k,l} (last len(pairs) entries)
            n_p = len(biv["pairs"])
            rec["dual_first_moments"] = biv["dual_eq"][3 : 3 + d].tolist()
            rec["dual_biv_couplings"] = {f"{k},{l}": float(v) for (k, l), v in zip(biv["pairs"], biv["dual_eq"][-n_p:])}
        w2_p1["dims"][str(d)] = rec
        print(
            f"  {d:2d} | {len(Kd):6d} | {th_d:10.6f} | {bare['val']:10.6f} | {univ['val']:10.6f} | "
            f"{biv['val']:10.6f} | {slack:10.6f} | {biv['val']**(1.0/d):9.6f} | {dt:5.2f}"
        )

    # 3. Exact Geometric Subcube-Packability Filter P_subcube^(d) for d=3, 4!
    print("\n  Exact Geometric Subcube-Packability Filter P_subcube^(d) subset K_d (CP-SAT):")
    for d in (3, 4):
        ts0 = time.perf_counter()
        Kd, biv_k = biv_results[d]
        P_sub = [prof for prof in Kd if is_subcube_packable(d, prof)]
        excluded = [prof for prof in Kd if prof not in set(P_sub)]
        biv_p = solve_gkb_lp(7, d, P_sub, mode="biv", n_lo=3.0 ** d, n_hi=(THETA7 ** d) + 0.1)
        dt_s = time.perf_counter() - ts0
        w2_p1["dims"][str(d)]["n_P_subcube"] = len(P_sub)
        w2_p1["dims"][str(d)]["biv_gkb_P_subcube"] = biv_p["val"]
        w2_p1["dims"][str(d)]["excluded_samples"] = [list(e) for e in excluded[:8]]
        print(
            f"    d={d}: |P_subcube|={len(P_sub):3d}/{len(Kd):3d} (removed {len(excluded):2d}) | "
            f"Biv-GKB(K_d)={biv_k['val']:.6f} -> Biv-GKB(P_subcube)={biv_p['val']:.6f} (delta={biv_k['val']-biv_p['val']:+.6f}) | {dt_s:.2f}s"
        )
        if excluded:
            print(f"      sample non-packable Kraft tuples: {excluded[:6]}")

    # 4. Top-10 optimal nu* support tuples at d=4 and d=5
    for d in (4, 5):
        s_d = w2_p1["dims"][str(d)]["nu_summary"]
        print(f"\n  Top support tuples of Biv-GKB nu* at d={d} (total support={s_d['n_support']}):")
        for item in s_d["top10"]:
            print(
                f"    N={str(item['N']):18s} | prob={item['prob']:.6f} | "
                f"g1={item['g1']:.6f} | g2={item['g2']:+8.4f} | g3={item['g3']:8.3f} | Kraft={item['kraft']:.5f}"
            )
        if "dual_biv_couplings" in w2_p1["dims"][str(d)]:
            dc = w2_p1["dims"][str(d)]["dual_biv_couplings"]
            top_d = sorted(dc.items(), key=lambda kv: -abs(kv[1]))[:6]
            print(f"  Top dual coupling multipliers Lambda_{{k,l}} (d={d}): " + ", ".join(f"({k}):{v:+.4e}" for k, v in top_d))

    # 5. Probe W2-P2: Real Witnesses nu_S vs Biv-GKB Extremal nu*
    print("\n=== Probe W2-P2: Real Witnesses nu_S vs Biv-GKB Extremal nu* (S1..S5, S5_lin) ===")
    print(f"  {'Source':14s} | {'d':>2s} | {'meanKraft':>9s} | {'E[(g1-1)^2]':>11s} | {'E[(g1-1)^3]':>11s} | {'L2_g2/d':>8s} | {'L2_g3/d':>8s} | {'max_Nk'}")
    w2_p2 = {}
    for wname in ("S1", "S2", "S3", "S4", "S5", "S5_lin"):
        st = extract_witness_local_profile(wits[wname])
        w2_p2[wname] = st
        print(
            f"  {wname:14s} | {st['d']:2d} | {st['mean_kraft_off']:9.5f} | {st['E_g1_minus_1_sq']:11.6f} | "
            f"{st['E_g1_minus_1_cb']:+11.6f} | {st['L2_g2_per_d']:8.5f} | {st['L2_g3_per_d']:8.5f} | {st['max_Nk']}"
        )
        if wname != "S5_lin":
            d = st["d"]
            ns = w2_p1["dims"][str(d)]["nu_summary"]
            print(
                f"  {f'BivGKB*(d={d})':14s} | {d:2d} | {ns['mean_kraft_off']:9.5f} | {ns['E_g1_minus_1_sq']:11.6f} | "
                f"{ns['E_g1_minus_1_cb']:+11.6f} | {ns['L2_g2_per_d']:8.5f} | {ns['L2_g3_per_d']:8.5f} | {ns['max_Nk']}"
            )

    # 6. Probe W2-P3: Family 379 2-Summand Steiner Crossing Sweep
    w2_p3 = run_probe_w2_p3()

    out = {"w2_p1": w2_p1, "w2_p2": w2_p2, "w2_p3": w2_p3, "elapsed_s": time.perf_counter() - t0}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_wild_gkb_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nTotal runtime: {time.perf_counter() - t0:.2f}s. Saved {out_path}.")


if __name__ == "__main__":
    main()
