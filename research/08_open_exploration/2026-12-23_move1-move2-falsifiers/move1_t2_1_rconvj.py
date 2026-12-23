#!/usr/bin/env python3
"""Move 1 (T2-1): Piecewise-linear convex-envelope R_{conv-J} & stay/move-chiral split.

Evaluates the exact tilted-pair law q(x, y) propto p(x) p(y) W_{u_1}^{otimes n}(x, y)
on saved u_1-face linear hitting-plane crystals p = Unif(K^perp) (Z_7^n) and C_5^2 control.

Because K^perp <= F_q^n is an additive subgroup, given X = x in K^perp the difference
d = Y - X is independent of x and supported solely on S(K) = K^perp cap {-1, 0, +1}^n
with exact law q_tilde(d) = u_1^{||d||_0} / Z, Z = sum_{d in S(K)} u_1^{||d||_0}.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path
from typing import Iterable

import numpy as np

OUT_DIR = Path(__file__).resolve().parent

# Exact Lovasz u_1 constants for C_7 and C_5
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VARTHETA_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
LN_INV_U1_C7 = math.log(1.0 / U1_C7)

U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VARTHETA_C5 = 5.0 / (1.0 + 2.0 * U1_C5)
LN_INV_U1_C5 = math.log(1.0 / U1_C5)

LN2 = math.log(2.0)
LN3 = math.log(3.0)
SLOPE_RIGHT = 2.0 * LN2                 # 1.3862943611198906
SLOPE_LEFT = 6.0 * math.log(1.5)        # 2.432790648648986


def h2(p: float) -> float:
    """Binary entropy (nats), exact 0 at boundaries."""
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return -(p * math.log(p) + (1.0 - p) * math.log(1.0 - p))


def h3(a: float, b: float, c: float) -> float:
    """Ternary entropy (nats), exact 0 for zero entries."""
    s = 0.0
    for x in (a, b, c):
        if x > 0.0:
            s -= x * math.log(x)
    return s


def phi3(c: float) -> float:
    """Exact minimum Shannon entropy on the 3-simplex at collision sum(p_i^2) = c."""
    c_clamped = min(1.0, max(1.0 / 3.0, c))
    if c_clamped >= 0.5:
        disc = max(0.0, 2.0 * c_clamped - 1.0)
        p = 0.5 * (1.0 + math.sqrt(disc))
        return h2(p)
    disc = max(0.0, 6.0 * c_clamped - 2.0)
    a = (2.0 + math.sqrt(disc)) / 6.0
    b = max(0.0, 1.0 - 2.0 * a)
    return h3(a, a, b)


def phi3_conv(c: float) -> float:
    """Exact piecewise-linear lower convex envelope of phi3 on [1/3, 1]."""
    c_clamped = min(1.0, max(1.0 / 3.0, c))
    r = SLOPE_RIGHT * (1.0 - c_clamped)
    l = LN3 - SLOPE_LEFT * (c_clamped - 1.0 / 3.0)
    return r if r >= l else l


def verify_phi3_inequalities() -> dict:
    """Verify -ln(c) <= phi3_conv(c) <= phi3(c) on 10,000 grid points."""
    cs = np.linspace(1.0 / 3.0, 1.0, 10001)
    max_viol_lower = 0.0
    max_viol_upper = 0.0
    for c in cs:
        cf = float(c)
        neg_ln = -math.log(cf)
        cv = phi3_conv(cf)
        ph = phi3(cf)
        if neg_ln - cv > max_viol_lower:
            max_viol_lower = neg_ln - cv
        if cv - ph > max_viol_upper:
            max_viol_upper = cv - ph
    # Also verify a_+ vs a_- branch on [1/3, 1/2)
    branch_ok = True
    for cf in np.linspace(1.0 / 3.0 + 1e-4, 0.5 - 1e-4, 500):
        disc = 6.0 * float(cf) - 2.0
        a_plus = (2.0 + math.sqrt(disc)) / 6.0
        a_minus = (2.0 - math.sqrt(disc)) / 6.0
        h_plus = h3(a_plus, a_plus, max(0.0, 1.0 - 2.0 * a_plus))
        h_minus = h3(a_minus, a_minus, max(0.0, 1.0 - 2.0 * a_minus))
        if h_plus > h_minus + 1e-12:
            branch_ok = False
    assert max_viol_lower <= 1e-13, f"Lower violation: {max_viol_lower}"
    assert max_viol_upper <= 1e-13, f"Upper violation: {max_viol_upper}"
    assert branch_ok, "Branch a_+ did not minimize h3!"
    return {
        "grid_points": int(len(cs)),
        "max_viol_neg_ln_le_conv": float(max_viol_lower),
        "max_viol_conv_le_phi3": float(max_viol_upper),
        "a_plus_minimizes_branch": branch_ok,
    }


def mod_rank_and_verify_hitting(K: list[list[int]], q: int, hit_set: set[int]) -> tuple[int, int]:
    """Compute rank of K over F_q and verify every nonzero codeword hits hit_set."""
    K_arr = np.array(K, dtype=int) % q
    r, n = K_arr.shape
    # Row-reduction mod q to compute exact rank and independent basis
    mat = K_arr.copy()
    pivot_rows: list[np.ndarray] = []
    row = 0
    for col in range(n):
        piv = -1
        for i in range(row, r):
            if mat[i, col] % q != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != row:
            mat[[row, piv]] = mat[[piv, row]]
        inv = pow(int(mat[row, col]), -1, q)
        mat[row] = (mat[row] * inv) % q
        for i in range(r):
            if i != row and mat[i, col] != 0:
                mat[i] = (mat[i] - mat[i, col] * mat[row]) % q
        pivot_rows.append(mat[row].copy())
        row += 1
    rank = len(pivot_rows)
    assert rank == r, f"Expected full row rank {r}, got {rank}"
    # Verify all q^rank - 1 nonzero vectors hit hit_set
    basis = np.array(pivot_rows, dtype=int)
    n_nonzero = 0
    for coeffs in itertools.product(range(q), repeat=rank):
        if not any(coeffs):
            continue
        n_nonzero += 1
        cw = np.zeros(n, dtype=int)
        for c, b in zip(coeffs, basis):
            cw = (cw + c * b) % q
        if not any(int(v) in hit_set for v in cw):
            raise AssertionError(f"Nonzero codeword {cw.tolist()} misses {hit_set}!")
    return rank, n_nonzero


def enumerate_S_K(K: list[list[int]], q: int, u1: float, vartheta: float) -> tuple[np.ndarray, np.ndarray, float]:
    """Exact meet-in-the-middle enumeration of S(K) = K^perp cap {-1,0,+1}^n over F_q."""
    K_arr = np.array(K, dtype=int) % q
    r, n = K_arr.shape
    n1 = n // 2
    n2 = n - n1
    K1 = K_arr[:, :n1]
    K2 = K_arr[:, n1:]

    buckets: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
    for d1 in itertools.product((-1, 0, 1), repeat=n1):
        d1_vec = np.array(d1, dtype=int)
        syn = tuple(int(v) % q for v in (K1 @ d1_vec))
        buckets[syn].append(d1)

    pts: list[tuple[int, ...]] = []
    for d2 in itertools.product((-1, 0, 1), repeat=n2):
        d2_vec = np.array(d2, dtype=int)
        need = tuple((-int(v)) % q for v in (K2 @ d2_vec))
        hits = buckets.get(need)
        if hits:
            for d1 in hits:
                pts.append(d1 + d2)

    pts_arr = np.array(pts, dtype=np.int8)
    wt = np.count_nonzero(pts_arr, axis=1)
    weights = np.power(u1, wt.astype(np.float64))
    Z = float(weights.sum())
    expected_Z = (q ** (n - r)) / (vartheta ** n)
    assert abs(Z - expected_Z) < 1e-10 * max(1.0, expected_Z), (
        f"Z mismatch: got {Z:.15f}, expected {expected_Z:.15f}"
    )
    probs = weights / Z
    return pts_arr, probs, Z


def evaluate_order(
    pts: np.ndarray,
    probs: np.ndarray,
    order: list[int],
    ln_inv_u1: float,
    compute_profile: bool = False,
) -> dict:
    """Exact sequential evaluation of R_J, R_2, R_conv_J, R_conv, R_phi, H-L for one ordering.

    Uses prefix grouping: for step t = 0..n-1 with coord i = order[t],
    conditional law q_i(y | prefix) is computed exactly from all d in S(K) sharing prefix.
    """
    n_pts, n = pts.shape
    mean_a = float(np.dot(probs, np.count_nonzero(pts, axis=1)))
    t_tot = mean_a * ln_inv_u1

    sum_H = 0.0
    sum_phi = 0.0
    sum_conv = 0.0
    sum_conv_j = 0.0
    sum_r2 = 0.0
    sum_rj = 0.0

    # Per-coordinate stay/move-chiral profile (only populated when requested)
    profile = [] if compute_profile else None

    # Represent prefixes as integer group ids refined sequentially
    # Map {-1, 0, +1} -> {0, 1, 2}
    shifted = pts[:, order].astype(np.int64) + 1
    group_ids = np.zeros(n_pts, dtype=np.int64)
    n_groups = 1

    for t in range(n):
        col = shifted[:, t]  # values in {0, 1, 2} corresponding to {-1, 0, +1}
        # Accumulate joint weights per (group, symbol)
        keys = group_ids * 3 + col
        # Group masses via bincount
        joint = np.bincount(keys, weights=probs, minlength=n_groups * 3).reshape(n_groups, 3)
        g_mass = joint.sum(axis=1)
        active = g_mass > 0.0
        jm = joint[active]
        gm = g_mass[active]
        p3 = jm / gm[:, None]  # shape (n_active, 3): cols are (-1, 0, +1)

        # Conditional collision C_i per prefix
        c_i = np.sum(p3 * p3, axis=1)
        e_ci = float(np.dot(gm, c_i))

        # Vectorized scalar entropies over active prefixes
        # Safe log for p3 > 0
        nz = p3 > 0.0
        plogp = np.zeros_like(p3)
        plogp[nz] = p3[nz] * np.log(p3[nz])
        h_row = -np.sum(plogp, axis=1)
        sum_H += float(np.dot(gm, h_row))

        # R_2 and R_J
        sum_r2 += float(np.dot(gm, -np.log(c_i)))
        sum_rj += -math.log(e_ci)

        # R_conv_J
        sum_conv_j += phi3_conv(e_ci)

        # R_conv (exact pointwise)
        cv_r = SLOPE_RIGHT * (1.0 - c_i)
        cv_l = LN3 - SLOPE_LEFT * (c_i - 1.0 / 3.0)
        cv_row = np.maximum(cv_r, cv_l)
        sum_conv += float(np.dot(gm, cv_row))

        # R_phi (exact pointwise)
        phi_row = np.empty_like(c_i)
        hi = c_i >= 0.5
        if np.any(hi):
            p_hi = 0.5 * (1.0 + np.sqrt(np.maximum(0.0, 2.0 * c_i[hi] - 1.0)))
            hp = np.zeros_like(p_hi)
            m1 = (p_hi > 0.0) & (p_hi < 1.0)
            pm = p_hi[m1]
            hp[m1] = -(pm * np.log(pm) + (1.0 - pm) * np.log(1.0 - pm))
            phi_row[hi] = hp
        lo = ~hi
        if np.any(lo):
            a_lo = (2.0 + np.sqrt(np.maximum(0.0, 6.0 * c_i[lo] - 2.0))) / 6.0
            b_lo = np.maximum(0.0, 1.0 - 2.0 * a_lo)
            hl = np.zeros_like(a_lo)
            ma = a_lo > 0.0
            hl[ma] -= 2.0 * a_lo[ma] * np.log(a_lo[ma])
            mb = b_lo > 0.0
            hl[mb] -= b_lo[mb] * np.log(b_lo[mb])
            phi_row[lo] = hl
        sum_phi += float(np.dot(gm, phi_row))

        if compute_profile:
            # p3 cols: 0 -> -1, 1 -> 0 (stay), 2 -> +1
            q_minus = p3[:, 0]
            q_zero = p3[:, 1]
            q_plus = p3[:, 2]
            alpha = q_minus + q_plus
            e_alpha = float(np.dot(gm, alpha))

            # Stay/move term: h2(alpha) - alpha * ln(1/u1)
            sm_row = np.zeros_like(alpha)
            m_a = (alpha > 0.0) & (alpha < 1.0)
            am = alpha[m_a]
            sm_row[m_a] = -(am * np.log(am) + (1.0 - am) * np.log(1.0 - am))
            sm_row -= alpha * ln_inv_u1
            s_i = float(np.dot(gm, sm_row))

            # Chiral term: alpha * h2(q_plus / alpha)
            ch_row = np.zeros_like(alpha)
            m_pos = alpha > 0.0
            r_plus = q_plus[m_pos] / alpha[m_pos]
            hc = np.zeros_like(r_plus)
            m_r = (r_plus > 0.0) & (r_plus < 1.0)
            rm = r_plus[m_r]
            hc[m_r] = -(rm * np.log(rm) + (1.0 - rm) * np.log(1.0 - rm))
            ch_row[m_pos] = alpha[m_pos] * hc
            chi_i = float(np.dot(gm, ch_row))

            # Support-type mass fractions (with tolerance 1e-15)
            has_m = q_minus > 1e-15
            has_z = q_zero > 1e-15
            has_p = q_plus > 1e-15
            one_sided_move = (has_m & ~has_z & ~has_p) | (~has_m & ~has_z & has_p)
            one_sided_stay_move = (has_m & has_z & ~has_p) | (~has_m & has_z & has_p)
            move_only = (~has_z) & (has_m | has_p)
            move_binary = (~has_z) & has_m & has_p
            stay_only = has_z & ~has_m & ~has_p
            full_3 = has_m & has_z & has_p

            profile.append({
                "step": t,
                "coord": int(order[t]),
                "n_active_prefixes": int(len(gm)),
                "E_alpha": e_alpha,
                "E_C": e_ci,
                "S_i": s_i,
                "chi_i": chi_i,
                "H_minus_t_i": float(np.dot(gm, h_row) - e_alpha * ln_inv_u1),
                "R_phi_i": float(np.dot(gm, phi_row) - e_alpha * ln_inv_u1),
                "R_conv_i": float(np.dot(gm, cv_row) - e_alpha * ln_inv_u1),
                "R_conv_J_i": float(phi3_conv(e_ci) - e_alpha * ln_inv_u1),
                "R_2_i": float(np.dot(gm, -np.log(c_i)) - e_alpha * ln_inv_u1),
                "R_J_i": float(-math.log(e_ci) - e_alpha * ln_inv_u1),
                "frac_stay_only": float(np.dot(gm, stay_only.astype(float))),
                "frac_det_move_pm1": float(np.dot(gm, one_sided_move.astype(float))),
                "frac_move_binary_mp": float(np.dot(gm, move_binary.astype(float))),
                "frac_move_only_total": float(np.dot(gm, move_only.astype(float))),
                "frac_one_sided_stay_move": float(np.dot(gm, one_sided_stay_move.astype(float))),
                "frac_full_3sym": float(np.dot(gm, full_3.astype(float))),
            })

        # Refine prefix groups for next coordinate
        if t < n - 1:
            _, new_ids = np.unique(keys, return_inverse=True)
            group_ids = new_ids.astype(np.int64)
            n_groups = int(group_ids.max()) + 1

    res = {
        "E_a": mean_a,
        "H_minus_L": sum_H - t_tot,
        "R_phi": sum_phi - t_tot,
        "R_conv": sum_conv - t_tot,
        "R_conv_J": sum_conv_j - t_tot,
        "R_2": sum_r2 - t_tot,
        "R_J": sum_rj - t_tot,
    }
    if compute_profile:
        # Exact identity verification: sum(S_i + chi_i) == H - L
        sum_sm_ch = sum(p["S_i"] + p["chi_i"] for p in profile)
        assert abs(sum_sm_ch - res["H_minus_L"]) < 1e-11, (
            f"Stay/move-chiral identity error: {sum_sm_ch} vs {res['H_minus_L']}"
        )
        res["sum_S"] = sum(p["S_i"] for p in profile)
        res["sum_chi"] = sum(p["chi_i"] for p in profile)
        res["sm_ch_identity_err"] = abs(sum_sm_ch - res["H_minus_L"])
        res["profile"] = profile
    return res


def swap_hill_search(
    pts: np.ndarray,
    probs: np.ndarray,
    start_order: list[int],
    ln_inv_u1: float,
    metric: str,
    minimize: bool,
) -> tuple[float, list[int]]:
    """Greedy adjacent-swap hill descent/ascent on a metric."""
    cur_order = list(start_order)
    cur_val = evaluate_order(pts, probs, cur_order, ln_inv_u1)[metric]
    n = len(cur_order)
    improved = True
    while improved:
        improved = False
        best_val = cur_val
        best_idx = -1
        for i in range(n - 1):
            cand = list(cur_order)
            cand[i], cand[i + 1] = cand[i + 1], cand[i]
            val = evaluate_order(pts, probs, cand, ln_inv_u1)[metric]
            if (minimize and val < best_val - 1e-12) or (not minimize and val > best_val + 1e-12):
                best_val = val
                best_idx = i
        if best_idx >= 0:
            cur_order[best_idx], cur_order[best_idx + 1] = cur_order[best_idx + 1], cur_order[best_idx]
            cur_val = best_val
            improved = True
    return cur_val, cur_order


def sweep_permutations(
    name: str,
    pts: np.ndarray,
    probs: np.ndarray,
    ln_inv_u1: float,
    exhaustive: bool,
    n_random: int = 2000,
) -> dict:
    """Exhaustive (n=6) or seeded random + greedy adjacent-swap (n=12) permutation sweep."""
    n = pts.shape[1]
    metrics = ["R_phi", "R_conv", "R_conv_J", "R_2", "R_J"]
    if exhaustive:
        orders = [list(p) for p in itertools.permutations(range(n))]
        vals: dict[str, list[float]] = {m: [] for m in metrics}
        arg_min: dict[str, tuple[float, list[int]]] = {}
        arg_max: dict[str, tuple[float, list[int]]] = {}
        for ord_ in orders:
            r = evaluate_order(pts, probs, ord_, ln_inv_u1)
            for m in metrics:
                v = r[m]
                vals[m].append(v)
                if m not in arg_min or v < arg_min[m][0]:
                    arg_min[m] = (v, ord_)
                if m not in arg_max or v > arg_max[m][0]:
                    arg_max[m] = (v, ord_)
        out = {"mode": "exhaustive", "n_perms": len(orders), "stats": {}}
        for m in metrics:
            arr = np.array(vals[m])
            out["stats"][m] = {
                "min": float(arr.min()),
                "mean": float(arr.mean()),
                "max": float(arr.max()),
                "argmin": arg_min[m][1],
                "argmax": arg_max[m][1],
            }
        return out

    rng = np.random.default_rng(20261223)
    vals = {m: [] for m in metrics}
    arg_min = {}
    arg_max = {}
    seen = [list(range(n))]
    for _ in range(n_random):
        seen.append(rng.permutation(n).tolist())
    for ord_ in seen:
        r = evaluate_order(pts, probs, ord_, ln_inv_u1)
        for m in metrics:
            v = r[m]
            vals[m].append(v)
            if m not in arg_min or v < arg_min[m][0]:
                arg_min[m] = (v, ord_)
            if m not in arg_max or v > arg_max[m][0]:
                arg_max[m] = (v, ord_)
    out = {"mode": "random_plus_swap", "n_perms": len(seen), "stats": {}}
    for m in metrics:
        arr = np.array(vals[m])
        lo_s, lo_ord = swap_hill_search(pts, probs, arg_min[m][1], ln_inv_u1, m, minimize=True)
        hi_s, hi_ord = swap_hill_search(pts, probs, arg_max[m][1], ln_inv_u1, m, minimize=False)
        out["stats"][m] = {
            "sample_min": float(arr.min()),
            "sample_mean": float(arr.mean()),
            "sample_max": float(arr.max()),
            "swap_min": float(lo_s),
            "swap_min_order": lo_ord,
            "swap_max": float(hi_s),
            "swap_max_order": hi_ord,
        }
    return out


def main() -> None:
    t0 = time.perf_counter()
    phi_check = verify_phi3_inequalities()
    print(f"[Move 1] phi3 inequalities verified: {phi_check}")

    K_A = [
        [4, 5, 0, 5, 2, 1, 0, 3, 4, 4, 0, 1],
        [5, 3, 4, 5, 5, 6, 0, 3, 1, 2, 0, 5],
        [0, 0, 0, 0, 0, 0, 0, 2, 3, 2, 0, 1],
        [0, 0, 0, 0, 0, 0, 3, 0, 0, 1, 2, 5],
    ]
    K_B = [row[:] for row in K_A]
    assert K_B[3][6] == 3 and K_B[3][7] == 0
    K_B[3][7] = 5  # 4th row, 0-indexed col 7 edited 0 -> 5

    K_3 = [[1, 2, 3]]
    K_6K = [[1, 1, 2, 4, 6, 4], [5, 3, 2, 1, 5, 6]]
    K_6Ks = [[4, 2, 1, 4, 3, 0], [4, 3, 1, 1, 0, 2]]

    def block_diag(*blocks: list[list[int]]) -> list[list[int]]:
        tot_c = sum(len(b[0]) for b in blocks)
        out = []
        off = 0
        for b in blocks:
            for row in b:
                full = [0] * off + row + [0] * (tot_c - off - len(row))
                out.append(full)
            off += len(b[0])
        return out

    witnesses = [
        ("C5_sq_ctrl", [[1, 3]], 5, {2, 3}, U1_C5, VARTHETA_C5, LN_INV_U1_C5, False),
        ("n3_base", K_3, 7, {3, 4}, U1_C7, VARTHETA_C7, LN_INV_U1_C7, False),
        ("n6_K", K_6K, 7, {3, 4}, U1_C7, VARTHETA_C7, LN_INV_U1_C7, True),
        ("n6_Kstar", K_6Ks, 7, {3, 4}, U1_C7, VARTHETA_C7, LN_INV_U1_C7, True),
        ("n9_direct", block_diag(K_3, K_3, K_3), 7, {3, 4}, U1_C7, VARTHETA_C7, LN_INV_U1_C7, False),
        ("n9_K_plus_n3", block_diag(K_6K, K_3), 7, {3, 4}, U1_C7, VARTHETA_C7, LN_INV_U1_C7, False),
        ("n12_A", K_A, 7, {3, 4}, U1_C7, VARTHETA_C7, LN_INV_U1_C7, False),
        ("n12_B", K_B, 7, {3, 4}, U1_C7, VARTHETA_C7, LN_INV_U1_C7, False),
    ]

    results: dict[str, dict] = {}
    perm_sweeps: dict[str, dict] = {}

    for name, K, q, hit_set, u1, vartheta, ln_inv_u1, ex_perm in witnesses:
        rank, n_nz = mod_rank_and_verify_hitting(K, q, hit_set)
        pts, probs, Z = enumerate_S_K(K, q, u1, vartheta)
        n = len(K[0])
        c_full = float(np.sum(probs * probs))
        default_res = evaluate_order(pts, probs, list(range(n)), ln_inv_u1, compute_profile=True)
        r_full = -math.log(c_full) - default_res["E_a"] * ln_inv_u1

        # Also double-check ordering inequality R_J <= R_conv_J <= R_conv <= R_phi <= H-L
        assert default_res["R_J"] <= default_res["R_conv_J"] + 1e-12
        assert default_res["R_conv_J"] <= default_res["R_conv"] + 1e-12
        assert default_res["R_conv"] <= default_res["R_phi"] + 1e-12
        assert default_res["R_phi"] <= default_res["H_minus_L"] + 1e-12
        assert default_res["R_conv_J"] <= default_res["R_conv"] + 1e-12
        assert default_res["R_2"] <= default_res["R_phi"] + 1e-12

        entry = {
            "q": q,
            "n": n,
            "rank": rank,
            "n_nonzero_codewords": n_nz,
            "S_K_size": int(len(pts)),
            "D_nonzero_S_K": int(len(pts) - 1),
            "Z": Z,
            "C_full": c_full,
            "R_full": r_full,
            **default_res,
        }
        results[name] = entry
        print(
            f"  [{name:12s}] |S(K)|={len(pts):3d} (D={len(pts)-1:3d}) "
            f"E[a]={default_res['E_a']:.6f} H-L={default_res['H_minus_L']:.6f} "
            f"R_phi={default_res['R_phi']:.6f} R_conv={default_res['R_conv']:.6f} "
            f"R_conv_J={default_res['R_conv_J']:.6f} R_2={default_res['R_2']:.6f} "
            f"R_J={default_res['R_J']:.6f} R_full={r_full:.6f}"
        )

        if name in ("n6_K", "n6_Kstar"):
            sw = sweep_permutations(name, pts, probs, ln_inv_u1, exhaustive=True)
            perm_sweeps[name] = sw
            print(
                f"    720-perm sweep: R_conv_J=[{sw['stats']['R_conv_J']['min']:.6f}, "
                f"{sw['stats']['R_conv_J']['max']:.6f}] | "
                f"R_conv=[{sw['stats']['R_conv']['min']:.6f}, {sw['stats']['R_conv']['max']:.6f}] | "
                f"R_phi=[{sw['stats']['R_phi']['min']:.6f}, {sw['stats']['R_phi']['max']:.6f}]"
            )
        elif name in ("n12_A", "n12_B"):
            sw = sweep_permutations(name, pts, probs, ln_inv_u1, exhaustive=False, n_random=2000)
            perm_sweeps[name] = sw
            print(
                f"    2000-perm+swap: R_conv_J=[{sw['stats']['R_conv_J']['swap_min']:.6f}, "
                f"{sw['stats']['R_conv_J']['swap_max']:.6f}] | "
                f"R_conv=[{sw['stats']['R_conv']['swap_min']:.6f}, {sw['stats']['R_conv']['swap_max']:.6f}] | "
                f"R_phi=[{sw['stats']['R_phi']['swap_min']:.6f}, {sw['stats']['R_phi']['swap_max']:.6f}]"
            )

    # Exact baseline assertions against PHASE27_SYNTHESIS.md & PHASE46_SYNTHESIS.md
    checks = []

    def check_close(label: str, got: float, exp: float, tol: float = 1e-8) -> None:
        err = abs(got - exp)
        checks.append({"label": label, "got": got, "expected": exp, "abs_err": err, "ok": err <= tol})
        assert err <= tol, f"Baseline mismatch {label}: got={got:.12f}, expected={exp:.12f}, err={err:.3e}"

    check_close("C5_sq_H_minus_L", results["C5_sq_ctrl"]["H_minus_L"], 0.0, 1e-14)
    check_close("C5_sq_R_phi", results["C5_sq_ctrl"]["R_phi"], 0.0, 1e-14)
    check_close("C5_sq_R_conv_J", results["C5_sq_ctrl"]["R_conv_J"], 0.0, 1e-14)
    assert results["C5_sq_ctrl"]["S_K_size"] == 1

    # PHASE27 n=6 K
    check_close("n6_K_Ea", results["n6_K"]["E_a"], 2.01228718899, 1e-8)
    check_close("n6_K_C_full", results["n6_K"]["C_full"], 0.326405868418, 1e-8)
    check_close("n6_K_R_full", results["n6_K"]["R_full"], -0.065347000818, 1e-8)
    check_close("n6_K_R_J", results["n6_K"]["R_J"], 0.1056487669, 1e-8)
    check_close("n6_K_R_2", results["n6_K"]["R_2"], 0.1902534730, 1e-8)
    check_close("n6_K_R_phi", results["n6_K"]["R_phi"], 0.3288200506, 1e-8)
    check_close("n6_K_H_minus_L", results["n6_K"]["H_minus_L"], 0.588069270741, 1e-8)

    # PHASE27 n=6 K*
    check_close("n6_Kstar_R_J", results["n6_Kstar"]["R_J"], -0.02039811996, 1e-8)
    check_close("n6_Kstar_R_2", results["n6_Kstar"]["R_2"], 0.03074710797, 1e-8)
    check_close("n6_Kstar_R_phi", results["n6_Kstar"]["R_phi"], 0.32819457847, 1e-8)
    check_close("n6_Kstar_R_full", results["n6_Kstar"]["R_full"], 0.04817111108, 1e-8)
    check_close("n6_Kstar_H_minus_L", results["n6_Kstar"]["H_minus_L"], 0.588069270741, 1e-8)

    # PHASE46 n=12 A & B
    check_close("n12_A_R_2", results["n12_A"]["R_2"], -0.091654324888, 1e-8)
    check_close("n12_A_R_phi", results["n12_A"]["R_phi"], 0.631184166760, 1e-8)
    check_close("n12_A_R_J", results["n12_A"]["R_J"], -0.154220326134, 1e-8)
    check_close("n12_A_R_full", results["n12_A"]["R_full"], -0.200704186987, 1e-8)
    check_close("n12_A_H_minus_L", results["n12_A"]["H_minus_L"], 1.176138541482, 1e-8)

    check_close("n12_B_R_2", results["n12_B"]["R_2"], -0.012314902275, 1e-8)
    check_close("n12_B_R_phi", results["n12_B"]["R_phi"], 0.658238108061, 1e-8)
    check_close("n12_B_H_minus_L", results["n12_B"]["H_minus_L"], 1.176138541482, 1e-8)

    # Binary Decision Criterion per Blueprint Move 1
    key_names = ["n3_base", "n6_K", "n6_Kstar", "n9_direct", "n12_A", "n12_B"]
    all_conv_j_pos_default = all(results[w]["R_conv_J"] > 0.0 for w in key_names)
    all_conv_pos_default = all(results[w]["R_conv"] > 0.0 for w in key_names)
    min_conv_j_perm = min(
        perm_sweeps["n6_K"]["stats"]["R_conv_J"]["min"],
        perm_sweeps["n6_Kstar"]["stats"]["R_conv_J"]["min"],
        perm_sweeps["n12_A"]["stats"]["R_conv_J"]["swap_min"],
        perm_sweeps["n12_B"]["stats"]["R_conv_J"]["swap_min"],
    )
    min_conv_perm = min(
        perm_sweeps["n6_K"]["stats"]["R_conv"]["min"],
        perm_sweeps["n6_Kstar"]["stats"]["R_conv"]["min"],
        perm_sweeps["n12_A"]["stats"]["R_conv"]["swap_min"],
        perm_sweeps["n12_B"]["stats"]["R_conv"]["swap_min"],
    )
    min_phi_perm = min(
        perm_sweeps["n6_K"]["stats"]["R_phi"]["min"],
        perm_sweeps["n6_Kstar"]["stats"]["R_phi"]["min"],
        perm_sweeps["n12_A"]["stats"]["R_phi"]["swap_min"],
        perm_sweeps["n12_B"]["stats"]["R_phi"]["swap_min"],
    )
    if all_conv_j_pos_default and min_conv_j_perm > 0.0:
        verdict = "PASS"
    elif all_conv_pos_default and min_conv_perm > 0.0:
        verdict = "SPLIT" if not all_conv_j_pos_default else "PASS_DEFAULT_FRAGILE_PERM"
    elif (not all_conv_j_pos_default) and all_conv_pos_default:
        verdict = "SPLIT"
    else:
        verdict = "FAIL"

    # Also evaluate max_pi R_conv_J across all 4 swept witnesses
    max_conv_j_ok = all(
        (perm_sweeps[w]["stats"]["R_conv_J"]["max"] if w.startswith("n6") else perm_sweeps[w]["stats"]["R_conv_J"]["swap_max"]) > 0.0
        for w in ("n6_K", "n6_Kstar", "n12_A", "n12_B")
    )

    elapsed = time.perf_counter() - t0
    payload = {
        "schema": "move1_t2_1_rconvj/1",
        "constants": {
            "U1_C7": U1_C7,
            "VARTHETA_C7": VARTHETA_C7,
            "LN_INV_U1_C7": LN_INV_U1_C7,
            "SLOPE_LEFT": SLOPE_LEFT,
            "SLOPE_RIGHT": SLOPE_RIGHT,
        },
        "phi3_inequality_check": phi_check,
        "baseline_checks": checks,
        "all_baselines_exact": all(c["ok"] for c in checks),
        "witnesses": results,
        "permutation_sweeps": perm_sweeps,
        "summary": {
            "verdict": verdict,
            "all_conv_j_pos_default": all_conv_j_pos_default,
            "all_conv_pos_default": all_conv_pos_default,
            "min_conv_j_perm": min_conv_j_perm,
            "min_conv_perm": min_conv_perm,
            "min_phi_perm": min_phi_perm,
            "max_conv_j_pos_all_swept": max_conv_j_ok,
            "elapsed_sec": elapsed,
        },
    }

    out_json = OUT_DIR / "results_move1.json"
    out_json.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"[Move 1] VERDICT={verdict} | min_conv_J_perm={min_conv_j_perm:.6f} | min_conv_perm={min_conv_perm:.6f} | min_phi_perm={min_phi_perm:.6f} | elapsed={elapsed:.3f}s")
    print(f"[Move 1] wrote {out_json}")


if __name__ == "__main__":
    main()
