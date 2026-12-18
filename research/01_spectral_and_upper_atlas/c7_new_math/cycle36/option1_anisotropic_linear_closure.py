#!/home/callard/shannon/.venv/bin/python
"""Cycle 36 — Option 1 Track 1A:
Closing the High-Rate Active-Free Linear Capacity Gap:
1. Coordinate-wise Anisotropic Lovasz Product Dual (exact Poisson summation + analytic sensitivity W(j*) + L-BFGS-B).
2. Priority-ordered (lowest-weight-first) Deconflicted Dual on Cycle 35's 8 uncovered codes + 12 new AF codes.
3. Exact Dual-Coset Cutting-Plane Lovasz Oracle on dense high-rate codes (n=12, m=3, d*=7,8) + exhaustive dim=6 d*=5,6 check.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35")
import option1_linear_capacity_closure as c35_lin


def _solve_cond_dual_strict(
    H_sub: np.ndarray,
    free_coords: list[int],
    objective_weights_on_U_sub: np.ndarray | None = None,
) -> dict:
    """HiGHS tolerance-hardened wrapper enforcing min_d_hat >= 0 via exact d[1:] / (1 - min_hat) scaling."""
    m_s, n_s = H_sub.shape
    B = c35_lin.f7_nullspace(H_sub) if m_s > 0 else np.eye(n_s, dtype=int)
    dim = B.shape[0]
    assert dim <= 5, f"Subblock dim={dim} > 5"
    if dim == 5 and len(free_coords) > 2:
        free_coords = free_coords[:2]
    coeffs = np.array(list(itertools.product(range(7), repeat=dim)), dtype=int)
    U_pts = (coeffs @ B) % 7
    N_U = len(U_pts)
    req_coords = [c for c in range(n_s) if c not in free_coords]
    if req_coords:
        req_pts = U_pts[:, req_coords]
        is_allowed = np.all((req_pts == 0) | (req_pts == 1) | (req_pts == 6), axis=1)
    else:
        is_allowed = np.ones(N_U, dtype=bool)
    is_allowed[0] = False
    c_tuples = [tuple(c.tolist()) for c in coeffs]
    c_to_idx = {ct: i for i, ct in enumerate(c_tuples)}
    pairs, seen = [], {0}
    for i in range(N_U):
        if is_allowed[i] and i not in seen:
            j = c_to_idx[tuple((-x) % 7 for x in c_tuples[i])]
            seen.add(i); seen.add(j)
            pairs.append((i, j))
    chi_reps, chi_seen = [], set()
    for idx, ct in enumerate(c_tuples):
        if idx in chi_seen:
            continue
        chi_seen.add(idx); chi_seen.add(c_to_idx[tuple((-x) % 7 for x in ct)])
        chi_reps.append(coeffs[idx])
    chi_mat = np.array(chi_reps, dtype=int)
    if objective_weights_on_U_sub is None:
        objective_weights_on_U_sub = np.ones(N_U, dtype=float)
    if not pairs:
        d_vec = np.zeros(N_U); d_vec[0] = 1.0
        d_hat0 = float(objective_weights_on_U_sub[0])
        return {"n": n_s, "dim": dim, "size_U": N_U, "n_vars": 0, "d_dual": d_vec, "U_pts": U_pts,
                "coeffs": coeffs, "B": B, "theta_ub_if_unweighted": float(N_U) / d_hat0, "d_hat0": d_hat0, "min_d_hat": 1.0}
    A_ub = np.zeros((len(chi_mat), len(pairs)))
    obj_c = np.zeros(len(pairs))
    for p_idx, (i, j) in enumerate(pairs):
        vals = COS_TAB[(chi_mat @ coeffs[i]) % 7]
        if i == j:
            A_ub[:, p_idx] = -vals; obj_c[p_idx] = objective_weights_on_U_sub[i]
        else:
            A_ub[:, p_idx] = -2.0 * vals; obj_c[p_idx] = objective_weights_on_U_sub[i] + objective_weights_on_U_sub[j]
    res = linprog(-obj_c, A_ub=A_ub, b_ub=np.ones(len(chi_mat)), bounds=(-1.0, 1.0), method="highs")
    assert res.success, f"LP failed: {res.message}"
    d_vec = np.zeros(N_U); d_vec[0] = 1.0
    for p_idx, (i, j) in enumerate(pairs):
        d_vec[i] = res.x[p_idx]; d_vec[j] = res.x[p_idx]
    d_hat_all = COS_TAB[(coeffs @ coeffs.T) % 7] @ d_vec
    min_d_hat = float(np.min(d_hat_all))
    assert min_d_hat >= -1e-5, f"Dual PSD tolerance exceeded: {min_d_hat}"
    if min_d_hat < 0.0:
        d_vec[1:] /= (1.0 - min_d_hat + 1e-12)
        d_hat_all = COS_TAB[(coeffs @ coeffs.T) % 7] @ d_vec
        min_d_hat = float(np.min(d_hat_all))
        assert min_d_hat >= -1e-12
    d_hat0 = float(np.dot(objective_weights_on_U_sub, d_vec))
    return {"n": n_s, "dim": dim, "size_U": N_U, "n_vars": len(pairs), "d_dual": d_vec, "U_pts": U_pts,
            "coeffs": coeffs, "B": B, "theta_ub_if_unweighted": float(N_U) / d_hat0, "d_hat0": d_hat0, "min_d_hat": min_d_hat}


c35_lin.solve_conditional_dual_lp = _solve_cond_dual_strict

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle36")
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))  # 0.5549581320873712
COS_TAB = np.cos(2.0 * math.pi * np.arange(7) / 7.0)


def anisotropic_lovasz_product(H: np.ndarray, dual_words: np.ndarray | None = None) -> dict:
    """For any U = ker(H) <= F_7^n (|U^perp| = 7^m), test d_c(x) = prod_j f_{c_j}(x_j)
    with c_j in [-0.5, C0]. Every such d_c is unconditionally PSD, d_c(0)=1, d_c(non-edge)=0.
    Exact Poisson sum: sum_{x in U} d_c(x) = (1/|U^perp|) sum_{v in U^perp} prod_j (1 + 2 c_j cos(2pi v_j / 7)).
    """
    m, n = H.shape
    if dual_words is None:
        coeffs_m = np.array(list(itertools.product(range(7), repeat=m)), dtype=int)
        U_perp = (coeffs_m @ H) % 7
    else:
        U_perp = np.vstack([np.zeros((1, n), dtype=int), dual_words])
    perp_sz = len(U_perp)
    nz_perp = U_perp[1:]
    cos_v = COS_TAB[nz_perp]  # (7^m - 1, n)

    # Exact analytic single-coordinate sensitivity W(j*)!
    # At c = C0 * 1: 1 + 2*C0*cos(2pi v / 7) vanishes iff v in {3, 4}, and at v in {3,4}, d/dc (1 + 2c cos(6pi/7)) = -2 cos(pi/7)!
    #Wait: sum_{x in U} d_c(x) at c_j = C0 - eps*delta_{j, j*}:
    # For v=0: (1 + 2 C0)^n - 2 eps (1 + 2 C0)^{n-1} + O(eps^2) = (7/TH7)^n * (1 - 2 eps / (7/TH7))
    # For v != 0 with EXACTLY ONE coordinate j* in {3, 4}:
    #   prod_{j != j*} (1 + 2 C0 cos_j) * (1 + 2 (C0 - eps) cos(6pi/7))
    #   = prod_{j != j*} (7/TH7 * tilde_g1(v_j)) * (+2 * eps * cos(pi/7))!
    # Dividing the two O(eps) terms inside (1/7^m):
    # Delta_ratio(j*) = [ sum_{v!=0: {j: v_j in {3,4}}={j*}} 2*cos(pi/7) * prod_{j != j*} tilde_g1(v_j) ] / ( 7^m * 2 / (7/TH7) )
    #Wait: compare against (7^m * (7/TH7)^n) -> d/deps [sum_{x in U} d_c(x)] / (sum_0) at eps=0:
    # Let's compute exact derivative numerically AND analytically and check match!
    tilde_g1 = (1.0 + 2.0 * C0 * COS_TAB) / (7.0 / TH7)
    tilde_g1[3] = 0.0
    tilde_g1[4] = 0.0
    is_34 = (nz_perp == 3) | (nz_perp == 4)
    n_34 = np.sum(is_34, axis=1)
    single_34_mask = n_34 == 1
    sens = np.zeros(n)
    base_val = ((7.0 / TH7) ** n) / perp_sz
    # Analytic directional derivative of sum_{x in U} d_c(x) wrt decreasing c_{j*} (i.e. d / d(-c_{j*})):
    for j_star in range(n):
        rows_j = nz_perp[single_34_mask & is_34[:, j_star]]
        if len(rows_j) > 0:
            # product of (1 + 2*C0*cos(2pi v_j/7)) for j != j_star, times 2*cos(pi/7) / perp_sz:
            others = np.delete(1.0 + 2.0 * C0 * COS_TAB[rows_j], j_star, axis=1)
            gain = float(np.sum(np.prod(others, axis=1))) * (2.0 * math.cos(math.pi / 7.0)) / perp_sz
        else:
            gain = 0.0
        cost = (2.0 * ((7.0 / TH7) ** (n - 1))) / perp_sz
        sens[j_star] = gain / cost  # > 1 iff decreasing c_{j*} strictly increases sum_{x in U} d_c(x)!

    def eval_sum(c_vec: np.ndarray) -> float:
        term0 = float(np.prod(1.0 + 2.0 * c_vec))
        # Chunk nz_perp if large
        bs = max(1, min(5000, 1_000_000 // max(1, n)))
        acc = 0.0
        for s in range(0, len(cos_v), bs):
            mat = 1.0 + 2.0 * cos_v[s : s + bs] * c_vec[None, :]
            acc += float(np.sum(np.prod(mat, axis=1)))
        return (term0 + acc) / perp_sz

    def neg_obj_and_grad(c_vec: np.ndarray):
        v0 = 1.0 + 2.0 * c_vec
        p0 = float(np.prod(v0))
        g0 = 2.0 * p0 / np.where(np.abs(v0) > 1e-15, v0, 1e-15)
        # Handle exact zero in v0 cleanly if needed
        if np.any(np.abs(v0) <= 1e-15):
            g0 = np.array([2.0 * float(np.prod(np.delete(v0, j))) for j in range(n)])
        bs = max(1, min(5000, 1_000_000 // max(1, n)))
        acc = 0.0
        g_acc = np.zeros(n)
        for s in range(0, len(cos_v), bs):
            cv = cos_v[s : s + bs]
            mat = 1.0 + 2.0 * cv * c_vec[None, :]
            # Compute prod excluding col j via prefix/suffix or direct when small
            prods = np.prod(mat, axis=1)
            acc += float(np.sum(prods))
            # Exact leave-one-out gradient without division by zero:
            for j in range(n):
                if j == 0:
                    pref = np.ones(len(cv))
                else:
                    pref = np.prod(mat[:, :j], axis=1)
                suff = np.prod(mat[:, j + 1 :], axis=1) if j + 1 < n else np.ones(len(cv))
                g_acc[j] += float(np.sum(2.0 * cv[:, j] * pref * suff))
        val = (p0 + acc) / perp_sz
        grad = (g0 + g_acc) / perp_sz
        return -val, -grad

    dim_U = n - f7_rank_fast(H)
    bounds = [(-0.5, C0)] * n
    starts = [np.full(n, C0), np.full(n, 0.35), np.full(n, 0.2), np.zeros(n)]
    # Perturb top sensitive coordinates:
    j_best = int(np.argmax(sens))
    s_pert = np.full(n, C0)
    s_pert[j_best] = -0.45
    starts.append(s_pert)
    rng = np.random.default_rng(3601)
    for _ in range(4):
        starts.append(rng.uniform(-0.4, C0, size=n))

    best_sum = eval_sum(np.full(n, C0))
    best_c = np.full(n, C0)
    for st in starts:
        res = minimize(neg_obj_and_grad, st, jac=True, method="L-BFGS-B", bounds=bounds)
        val = eval_sum(res.x)
        if val > best_sum:
            best_sum = val
            best_c = res.x.copy()

    rate_ub = (float(7 ** dim_U) / best_sum) ** (1.0 / n)
    return {
        "max_analytic_sensitivity_W": float(np.max(sens)),
        "sensitivities": [round(float(x), 5) for x in sens],
        "best_sum": float(best_sum),
        "uniform_sum": float(eval_sum(np.full(n, C0))),
        "rate_ub": float(rate_ub),
        "contracted_below_th7": bool(rate_ub < TH7 - 1e-8),
        "best_c": [float(x) for x in best_c],
    }


def f7_rank_fast(M: np.ndarray) -> int:
    return c35_lin.f7_rank(M)


def extract_priority_ordered_cover(H: np.ndarray, dual_words: np.ndarray, max_wt: int = 6) -> list[tuple[np.ndarray, list[int]]]:
    """Cycle 36 fix: prioritize LOWEST-WEIGHT (smallest support, highest rows/coord density) dual blocks FIRST
    so weight-4 blocks are never displaced by weight-6 single rows!
    """
    m, n = H.shape
    canon = {}
    for v in dual_words:
        wt = int(np.sum(v != 0))
        if wt < 3 or wt > max_wt:
            continue
        nz = np.where(v != 0)[0]
        inv0 = pow(int(v[nz[0]]), -1, 7)
        vn = (v * inv0) % 7
        key = tuple(vn.tolist())
        if key not in canon:
            canon[key] = (wt, vn, nz.tolist())
    if not canon:
        return []
    rows = sorted(canon.values(), key=lambda x: (x[0], x[2]))

    # Candidate blocks: (sort_key, H_b, S_b)
    cand_blocks = []
    for wt, vn, nz in rows:
        if wt <= 6:
            # Prefer smallest weight strongly; 1 row on wt coords has dim = wt - 1
            cand_blocks.append((wt, -1.0 / wt, vn[nz].reshape(1, wt), nz))

    if len(rows) >= 2:
        top_rows = rows[: min(80, len(rows))]
        seen_2 = set()
        for i in range(len(top_rows)):
            w1, v1, nz1 = top_rows[i]
            s1 = set(nz1)
            for j in range(i + 1, len(top_rows)):
                w2, v2, nz2 = top_rows[j]
                if not s1.intersection(nz2):
                    continue
                su = sorted(s1 | set(nz2))
                if len(su) <= 7:
                    H_2 = np.vstack([v1[su], v2[su]])
                    if c35_lin.f7_rank(H_2) == 2 and len(su) - 2 <= 5:
                        key_s = tuple(su)
                        if key_s not in seen_2:
                            seen_2.add(key_s)
                            # Effective contraction priority: 2-row on <= 7 coords (rank 2) beats 1-row on 6 coords!
                            cand_blocks.append((len(su) - 2, -2.0 / len(su), H_2, su))

    selected = []
    covered: set[int] = set()
    used_idx: set[int] = set()
    while len(covered) < n:
        best_score = None
        best_idx = None
        for idx, (eff_dim, neg_dens, H_b, S_b) in enumerate(cand_blocks):
            if idx in used_idx:
                continue
            new_c = len(set(S_b) - covered)
            if new_c == 0:
                continue
            # Strongly prefer small eff_dim (so 1-row wt=4 eff_dim=4 & 2-row 7-coord eff_dim=5 come first),
            # then maximize new_c!
            score = (-eff_dim, new_c, -neg_dens)
            if best_score is None or score > best_score:
                best_score = score
                best_idx = idx
        if best_idx is None:
            break
        used_idx.add(best_idx)
        _, _, H_b, S_b = cand_blocks[best_idx]
        selected.append((H_b, S_b))
        covered |= set(S_b)
    return selected


def priority_deconflicted_dual(H: np.ndarray, dual_words: np.ndarray, dim_U: int, extra_E: np.ndarray) -> dict:
    """Test BOTH priority-ordered multi-block cover AND best single lowest-weight block (free_coords=[])."""
    n = H.shape[1]
    blocks_prio = extract_priority_ordered_cover(H, dual_words, max_wt=6)
    best_rate = TH7
    best_detail = {"mode": "none", "rate_ub": TH7}

    if blocks_prio:
        res_cov = c35_lin.solve_multiblock_deconflicted_dual(
            blocks_prio, n_total=n, dim_U_global=dim_U, n_alt_rounds=1, extra_exact_E=extra_E
        )
        if res_cov["rate_ub"] < best_rate:
            best_rate = res_cov["rate_ub"]
            best_detail = {"mode": "priority_cover", **res_cov}

        # Also test EACH of the top-3 smallest single blocks alone (to guarantee 1 good block is never hurt by extra bad blocks!)
        for idx_b in range(min(3, len(blocks_prio))):
            res_1 = c35_lin.solve_multiblock_deconflicted_dual(
                [blocks_prio[idx_b]], n_total=n, dim_U_global=dim_U, n_alt_rounds=0, extra_exact_E=extra_E
            )
            if res_1["rate_ub"] < best_rate:
                best_rate = res_1["rate_ub"]
                best_detail = {"mode": f"single_block_{idx_b}", **res_1}

    return best_detail


def cutting_plane_dual_lovasz(H: np.ndarray, E_pts: np.ndarray, dual_words: np.ndarray, exact_check_if_dim6: bool = True) -> dict:
    """Cutting-plane dual LP over symmetric edge pairs E_pts \ {0} of U = ker(H):
      max sum d(e) s.t. d(0)=1, d(e) in [-1, 1], d_hat(chi) >= 0 for chi in quotient F_7^n / U^perp.
    If dim_U <= 6 and |U^perp| <= 2401, performs an EXHAUSTIVE final separation over ALL 7^{dim_U} characters
    to certify 100% rigorous PSD! Otherwise runs 15 rounds of random + coordinate-descent separation oracle.
    """
    m, n = H.shape
    dim_U = n - f7_rank_fast(H)
    U_perp = np.vstack([np.zeros((1, n), dtype=int), dual_words])
    perp_set = {tuple(v.tolist()) for v in U_perp}

    # Build canonical quotient coordinates (free columns of RREF(H))
    A_rref = (H.copy() % 7).astype(int)
    pivs = []
    rr = 0
    for cc in range(n):
        piv = next((ii for ii in range(rr, m) if A_rref[ii, cc] % 7 != 0), None)
        if piv is None:
            continue
        A_rref[[rr, piv]] = A_rref[[piv, rr]]
        A_rref[rr] = (A_rref[rr] * pow(int(A_rref[rr, cc]), -1, 7)) % 7
        for ii in range(m):
            if ii != rr and A_rref[ii, cc] != 0:
                A_rref[ii] = (A_rref[ii] - A_rref[ii, cc] * A_rref[rr]) % 7
        pivs.append(cc)
        rr += 1
    free_cols = [cc for cc in range(n) if cc not in pivs]

    # Pair nonzero edge vectors (e, -e mod 7)
    e_map = {tuple(v.tolist()): i for i, v in enumerate(E_pts)}
    pairs = []
    seen = {e_map[tuple([0] * n)]}
    for i, v in enumerate(E_pts):
        if i in seen:
            continue
        neg_v = tuple(((-v) % 7).tolist())
        j = e_map[neg_v]
        seen.add(i)
        seen.add(j)
        pairs.append((v, 1.0 if i == j else 2.0))
    n_p = len(pairs)
    E_rep = np.array([p[0] for p in pairs], dtype=int)  # (n_p, n)
    mult = np.array([p[1] for p in pairs], dtype=float)

    # Initial character pool: weight 1, weight 2 in quotient coords + random
    rng = np.random.default_rng(3611)
    init_chars = []
    for c1 in range(dim_U):
        for a in (1, 2, 3):
            v = np.zeros(dim_U, dtype=int); v[c1] = a; init_chars.append(v)
    for c1, c2 in itertools.combinations(range(dim_U), 2):
        for a in (1, 2, 3):
            for b in range(1, 7):
                v = np.zeros(dim_U, dtype=int); v[c1] = a; v[c2] = b; init_chars.append(v)
    for _ in range(1800):
        init_chars.append(rng.integers(0, 7, size=dim_U, dtype=int))
    ch_pool_free = np.unique(np.array(init_chars, dtype=int), axis=0)
    # Remove zero char
    ch_pool_free = ch_pool_free[np.any(ch_pool_free != 0, axis=1)]

    def free_to_full(cf: np.ndarray) -> np.ndarray:
        out = np.zeros((len(cf), n), dtype=int)
        out[:, free_cols] = cf
        return out

    active_free = ch_pool_free.copy()
    d_sol = np.zeros(n_p)
    best_ub_lp = TH7 ** n

    for rnd in range(12):
        ch_full = free_to_full(active_free)
        # Constraint: 1 + sum_p mult[p] * cos(2pi chi.e_p / 7) * d_p >= 0
        # => -(mult * cos) @ d <= 1
        cos_m = COS_TAB[(ch_full @ E_rep.T) % 7] * mult[None, :]
        res = linprog(-mult, A_ub=-cos_m, b_ub=np.ones(len(active_free)), bounds=(-1.0, 1.0), method="highs")
        assert res.success, f"Cutting-plane LP failed at round {rnd}: {res.message}"
        d_sol = res.x
        d_hat0_lp = 1.0 - float(res.fun)
        best_ub_lp = (float(7 ** dim_U) / d_hat0_lp) ** (1.0 / n)

        # Separation oracle: sample 5000 new chars + greedy coordinate descent from top-20 lowest!
        cand_f = rng.integers(0, 7, size=(4000, dim_U), dtype=int)
        cand_f = cand_f[np.any(cand_f != 0, axis=1)]
        vals = 1.0 + COS_TAB[(free_to_full(cand_f) @ E_rep.T) % 7] @ (mult * d_sol)
        min_v = float(np.min(vals))
        viol_idx = np.argsort(vals)[:150]
        if min_v >= -1e-6:
            # Also try 1-coord perturbation around top-30 lowest!
            seeds = cand_f[vals.argsort()[:30]]
            pert = []
            for sd in seeds:
                for col in range(dim_U):
                    for val in range(7):
                        nv = sd.copy(); nv[col] = val
                        if np.any(nv != 0):
                            pert.append(nv)
            if pert:
                pf = np.array(pert, dtype=int)
                pvals = 1.0 + COS_TAB[(free_to_full(pf) @ E_rep.T) % 7] @ (mult * d_sol)
                p_min = float(np.min(pvals))
                if p_min < min_v:
                    min_v = p_min
                    cand_f = pf
                    vals = pvals
                    viol_idx = np.argsort(vals)[:150]
        if min_v >= -1e-6:
            break
        new_cuts = cand_f[vals < -1e-6]
        if len(new_cuts) > 250:
            new_cuts = cand_f[viol_idx]
        active_free = np.unique(np.vstack([active_free, new_cuts]), axis=0)

    # Check exact global PSD if dim_U <= 6!
    exact_certified = False
    lam_min_sep = 0.0
    if dim_U <= 6 and exact_check_if_dim6:
        all_cf = np.array(list(itertools.product(range(7), repeat=dim_U)), dtype=int)[1:]
        keep = np.zeros(len(all_cf), dtype=bool)
        for idx, r in enumerate(all_cf):
            for v in r:
                if v != 0:
                    keep[idx] = v in (1, 2, 3)
                    break
        all_cf = all_cf[keep]
        # Iterative exact cutting plane until ZERO violations across ALL 7^{dim_U} chars!
        for _ in range(8):
            min_all = 1e9
            worst_cf = []
            for s in range(0, len(all_cf), 5000):
                blk = all_cf[s : s + 5000]
                v_b = 1.0 + COS_TAB[(free_to_full(blk) @ E_rep.T) % 7] @ (mult * d_sol)
                cur_m = float(np.min(v_b))
                if cur_m < min_all:
                    min_all = cur_m
                bad = blk[v_b < -1e-7]
                if len(bad) > 0:
                    worst_cf.append(bad[:50])
            if min_all >= -1e-7:
                exact_certified = True
                lam_min_sep = min_all
                break
            add_c = np.vstack(worst_cf)[:250]
            active_free = np.unique(np.vstack([active_free, add_c]), axis=0)
            ch_full = free_to_full(active_free)
            cos_m = COS_TAB[(ch_full @ E_rep.T) % 7] * mult[None, :]
            res = linprog(-mult, A_ub=-cos_m, b_ub=np.ones(len(active_free)), bounds=(-1.0, 1.0), method="highs")
            d_sol = res.x
            d_hat0_lp = 1.0 - float(res.fun)
            best_ub_lp = (float(7 ** dim_U) / d_hat0_lp) ** (1.0 / n)

    return {
        "n_edge_pairs": int(n_p),
        "n_cuts_final": int(len(active_free)),
        "exact_certified_all_chars": exact_certified,
        "min_char_val_seen": float(lam_min_sep if exact_certified else min_v),
        "theta_rate_ub": float(best_ub_lp),
        "contracted_below_th7": bool(best_ub_lp < TH7 - 1e-7),
    }


def main():
    t0 = time.time()
    H1 = np.array([[2, 2, 0, 0, 4, 1, 0], [3, 4, 4, 2, 1, 0, 1]], dtype=int)
    Ha = np.array([[1, 1, 2, 4]], dtype=int)
    rng = np.random.default_rng(7)

    # 1. Calibration: Poisson formula for anisotropic_lovasz_product vs direct sum on E(U_1)!
    lp1 = c35_lin.solve_conditional_dual_lp(H1, free_coords=[])
    U1_E = c35_lin.enumerate_edges_mitm(H1)
    aniso1 = anisotropic_lovasz_product(H1)
    c_test = np.array(aniso1["best_c"])
    # Direct sum of prod f_{c_j}(x_j) over U1_E:
    direct_sum = 0.0
    for x in U1_E:
        prod = 1.0
        for j in range(7):
            if x[j] in (1, 6):
                prod *= c_test[j]
        direct_sum += prod
    assert abs(direct_sum - aniso1["best_sum"]) < 1e-10, f"Poisson mismatch: {direct_sum} vs {aniso1['best_sum']}"
    print(
        f"[Calib Poisson U1] direct={direct_sum:.8f} == poisson={aniso1['best_sum']:.8f} | "
        f"aniso_rate={aniso1['rate_ub']:.6f} | max_W={aniso1['max_analytic_sensitivity_W']:.4f}"
    )

    # 2. Regenerate exact Cycle 35 random ensemble (same RNG seed 2026) + extra dim=6 d*=5,6 codes!
    r_gen = np.random.default_rng(2026)
    targets = [
        (9, 3, "dense", 4),
        (10, 3, "dense", 4),
        (12, 3, "dense", 4),
        (12, 4, "sparse", 4),
        (14, 4, "sparse", 4),
    ]
    c35_codes = []
    for n_c, m_c, style, count in targets:
        found = 0
        tries = 0
        c_m = np.array(list(itertools.product(range(7), repeat=m_c)), dtype=int)[1:]
        while found < count and tries < 8000:
            tries += 1
            if style == "dense":
                Hc = r_gen.integers(0, 7, size=(m_c, n_c), dtype=int)
            else:
                Hc = r_gen.integers(0, 7, size=(m_c, n_c), dtype=int)
                mask = r_gen.random(size=(m_c, n_c)) < 0.45
                Hc[mask] = 0
            if c35_lin.f7_rank(Hc) != m_c:
                continue
            dv = (c_m @ Hc) % 7
            if int(np.min(np.sum(dv != 0, axis=1))) < 3:
                continue
            if not bool(np.all(np.any((dv == 3) | (dv == 4), axis=1))):
                continue
            if not np.all(np.any(Hc != 0, axis=0)):
                continue
            found += 1
            c35_codes.append((f"RandAF_{style}_n{n_c}_m{m_c}_{found}", Hc))

    # Also generate 4 high-d* (d* >= 5) dim=6 exact-certifiable codes at (n=9, m=3) and (n=10, m=4)!
    high_dstar_dim6 = []
    r_hd = np.random.default_rng(3636)
    for n_c, m_c, min_dstar in [(9, 3, 5), (10, 4, 5)]:
        found = 0
        tries = 0
        c_m = np.array(list(itertools.product(range(7), repeat=m_c)), dtype=int)[1:]
        while found < 2 and tries < 10000:
            tries += 1
            Hc = r_hd.integers(0, 7, size=(m_c, n_c), dtype=int)
            if c35_lin.f7_rank(Hc) != m_c:
                continue
            dv = (c_m @ Hc) % 7
            if int(np.min(np.sum(dv != 0, axis=1))) >= min_dstar and np.all(np.any((dv == 3) | (dv == 4), axis=1)):
                found += 1
                high_dstar_dim6.append((f"HighDstar_n{n_c}_m{m_c}_{found}", Hc))

    all_test = [("U1_n7_m2", H1)] + c35_codes + high_dstar_dim6
    rows = []
    n_closed_aniso = 0
    n_closed_prio = 0
    n_closed_oracle = 0
    n_closed_any = 0

    for label, Hc in all_test:
        info = c35_lin.inspect_linear_code(Hc, name=label)
        assert info["active_free"] and info["min_dual_wt"] >= 3
        E_pts = c35_lin.enumerate_edges_mitm(Hc)

        aniso = anisotropic_lovasz_product(Hc, dual_words=info["dual_words"])
        prio = priority_deconflicted_dual(Hc, info["dual_words"], info["dim_U"], E_pts)
        # Run cutting-plane oracle on all uncovered / dense codes (and dim=6 high-d*!)
        if info["dim_U"] <= 6 or info["min_dual_wt"] >= 6 or label.startswith("RandAF_dense_n10"):
            oracle = cutting_plane_dual_lovasz(Hc, E_pts, info["dual_words"], exact_check_if_dim6=(info["dim_U"] <= 6))
        else:
            oracle = None

        c_an = aniso["contracted_below_th7"]
        c_pr = bool(prio.get("contracted_below_th7", False))
        c_or = bool(oracle and oracle["exact_certified_all_chars"] and oracle["contracted_below_th7"])
        # Note: for dim_U > 6, cutting-plane oracle without full check is diagnostic UB estimate!
        c_any = c_an or c_pr or c_or
        n_closed_aniso += int(c_an)
        n_closed_prio += int(c_pr)
        n_closed_oracle += int(c_or)
        n_closed_any += int(c_any)

        or_str = (
            f"Oracle={'EXACT' if oracle['exact_certified_all_chars'] else 'CP_est'}:{oracle['theta_rate_ub']:.5f}(min={oracle['min_char_val_seen']:.2e})"
            if oracle else "Oracle=skip"
        )
        print(
            f"[{label:23s}] dim={info['dim_U']:2d} d*={info['min_dual_wt']} | "
            f"Aniso={aniso['rate_ub']:.5f}(W={aniso['max_analytic_sensitivity_W']:.2f}) | "
            f"Prio={prio.get('rate_ub', TH7):.5f}({prio.get('mode','none')}) | {or_str} | closed={c_any}"
        )
        rows.append({
            "label": label,
            "n": info["n"],
            "m": info["m"],
            "dim_U": info["dim_U"],
            "min_dual_wt": info["min_dual_wt"],
            "anisotropic_product": aniso,
            "priority_deconflicted": prio,
            "cutting_plane_oracle": oracle,
            "closed_certified": c_any,
        })

    out = {
        "cycle": 36,
        "track": "Option 1 Track 1A — Anisotropic Products, Priority Covers & Cutting-Plane Oracle",
        "elapsed_s": time.time() - t0,
        "th7": TH7,
        "poisson_calib_err": abs(direct_sum - aniso1["best_sum"]),
        "summary": {
            "total": len(rows),
            "closed_anisotropic": n_closed_aniso,
            "closed_priority_deconf": n_closed_prio,
            "closed_exact_oracle": n_closed_oracle,
            "closed_any_certified": n_closed_any,
        },
        "entries": rows,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    p = OUT_DIR / "option1_anisotropic_linear_closure_results.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"Saved {p} in {out['elapsed_s']:.2f}s | Summary: {out['summary']}")


if __name__ == "__main__":
    main()
