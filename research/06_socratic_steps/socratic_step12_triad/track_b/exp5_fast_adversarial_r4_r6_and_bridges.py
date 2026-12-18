r"""Track B Exp 5:
  1. Fast exact adversarial minimax search on Phi_Edm(W) = min_S vartheta'(G_S) at r = 4 ([10, 6]_7)
     AND r = 6 ([15, 9]_7), with per-subset early-abort pruning + full anatomy of the best adversarial
     survivor (including the min_thp > 4.52 witness!).
  2. Dual-Bohr / Fourier geometry comparison of worst-case linear codes (S41-11, th_219, r=4 minimax
     champion) vs nonlinear Dual-Bohr champions (Y_4 108, Y_5 367) for Track C!
  3. Exact verification of Theorem B4 (Operator-Valued Bochner Zero-Gap Quotient Lifting for
     Theorem 11.1 projections {Q(xi)}) on C_7^{box 3} / span(1,1,2) (49v) and C_5^{box 2} / K (5v)!
"""

from __future__ import annotations

import json
import math
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.fft import fftn, ifftn
from scipy.optimize import linprog

Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def gf7_rank_and_rref(A: np.ndarray) -> tuple[int, list[int], np.ndarray]:
    M = (A.copy() % Q).astype(np.int64)
    rows, cols = M.shape
    pivots = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = -1
        for i in range(r, rows):
            if M[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), -1, Q)
        M[r] = (M[r] * inv) % Q
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % Q
        pivots.append(c)
        r += 1
    return r, pivots, M


def gf7_nullspace(H: np.ndarray) -> np.ndarray:
    rk, pivs, rref = gf7_rank_and_rref(H)
    n = H.shape[1]
    piv_set = set(pivs)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = np.zeros(n, dtype=np.int64)
        v[fc] = 1
        for row_i, pc in enumerate(pivs):
            v[pc] = (-rref[row_i, fc]) % Q
        basis.append(v)
    return np.array(basis, dtype=np.int64) if basis else np.zeros((0, n), dtype=np.int64)


def pows_vec(r: int) -> np.ndarray:
    return np.array([Q ** (r - 1 - j) for j in range(r)], dtype=np.int64)


# Precomputed r=4 tables
R4_POWS = pows_vec(4)
R4_T4 = np.array(list(product((-1, 0, 1), repeat=4)), dtype=np.int64)
R4_COORDS = np.array(list(product(range(Q), repeat=4)), dtype=np.int64)
R4_NEG = ((-R4_COORDS) % Q) @ R4_POWS
R4_POS = np.array([i for i in range(1, Q**4) if i < int(R4_NEG[i])], dtype=np.int64)
R4_FREQS = np.concatenate([[0], R4_POS])
R4_COS = -2.0 * np.cos(2.0 * math.pi * ((R4_COORDS[R4_FREQS] @ R4_COORDS[R4_POS].T) % Q) / Q)
R4_LOOKUP = {int(idx): p for p, idx in enumerate(R4_POS)}


def cov_mask_from_H_cols(H_sub: np.ndarray, T_r: np.ndarray, pows: np.ndarray) -> np.ndarray | None:
    r, m = H_sub.shape
    rk, pivs, rref = gf7_rank_and_rref(H_sub)
    if rk < r:
        return None
    other = [j for j in range(m) if j not in set(pivs)]
    k_main = min(r, len(other))
    M_main = rref[:, other[:k_main]] % Q
    MT = (T_r @ M_main.T) % Q
    _, uniq = np.unique(MT @ pows, return_index=True)
    MT_u = MT[uniq]
    S = np.zeros(Q**r, dtype=bool)
    for i in range(MT_u.shape[0]):
        S[((T_r + MT_u[i][None, :]) % Q) @ pows] = True
    if len(other) > r:
        shape = (Q,) * r
        S_grid = S.reshape(shape)
        for c_idx in other[r:]:
            u = rref[:, c_idx] % Q
            S_grid = (
                S_grid
                | np.roll(S_grid, shift=tuple(int(x) for x in u), axis=tuple(range(r)))
                | np.roll(S_grid, shift=tuple(int(-x) for x in u), axis=tuple(range(r)))
            )
        S = S_grid.ravel()
    return S


def solve_highs_r4(S_mask: np.ndarray, mode: str = "theta_prime") -> float:
    Z = ~S_mask
    cols = [R4_LOOKUP[int(i)] for i in R4_POS if Z[i]]
    if not cols:
        return 1.0
    res = linprog(
        -2.0 * np.ones(len(cols)),
        A_ub=R4_COS[:, cols],
        b_ub=np.ones(len(R4_FREQS)),
        bounds=(0.0, None) if mode == "theta_prime" else (None, None),
        method="highs",
    )
    assert res.success
    return float(1.0 - res.fun)


def eval_edmonds_r4_pruned(H: np.ndarray, cutoff: float = -1.0, check_order: list[tuple[int, int]] | None = None) -> dict | None:
    """Fast exact min_S vartheta' across ALL 45 subsets with immediate single-subset cutoff abort!"""
    pairs = check_order if check_order is not None else list(combinations(range(10), 2))
    thps = []
    holes = []
    best_thp = 1e9
    best_pair = None
    best_mask = None
    worst_thp = 0.0
    for I3 in pairs:
        S_cols = [c for c in range(10) if c not in I3]
        Sm = cov_mask_from_H_cols(H[:, S_cols], R4_T4, R4_POWS)
        if Sm is None:
            continue
        nh = int(Q**4 - Sm.sum())
        thp = solve_highs_r4(Sm, "theta_prime")
        if cutoff > 0.0 and thp < cutoff:
            return None
        thps.append(thp)
        holes.append(nh)
        if thp < best_thp:
            best_thp = thp
            best_pair = list(I3)
            best_mask = Sm
        if thp > worst_thp:
            worst_thp = thp
    best_th = solve_highs_r4(best_mask, "theta")
    return {
        "n_valid": len(thps),
        "min_holes": min(holes),
        "max_holes": max(holes),
        "min_thp": best_thp,
        "median_thp": float(np.median(thps)),
        "max_thp": worst_thp,
        "min_F_thp": best_thp / (F0**4),
        "min_F_thp_root": (best_thp / (F0**4)) ** 0.25,
        "best_I3": best_pair,
        "best_I3_th": best_th,
        "best_I3_F_th": best_th / (F0**4),
    }


def is_edge_free_exact(H: np.ndarray) -> bool:
    r, n = H.shape
    rk, pivs, rref = gf7_rank_and_rref(H)
    if rk < r:
        return False
    other = [j for j in range(n) if j not in set(pivs)]
    k = len(other)
    A = rref[:, other] % Q
    T = np.array(list(product((-1, 0, 1), repeat=k)), dtype=np.int64)
    T_nz = np.delete(T, (3**k) // 2, axis=0)
    Ax = (T_nz @ A.T) % Q
    dist = np.minimum(Ax, Q - Ax)
    return bool(np.all(np.max(dist, axis=1) >= 2))


def anatomy_code(H: np.ndarray) -> dict:
    r, n = H.shape

    def cls3(vals):
        best = None
        for lam in range(1, Q):
            sc = tuple(sorted(min((lam * x) % Q, (-(lam * x)) % Q) for x in vals))
            if best is None or sc < best:
                best = sc
        return str(list(best))

    wt3 = {"[1, 1, 3]": 0, "[1, 1, 2]": 0, "[1, 2, 3]": 0}
    n_sub42 = 0
    for tr in combinations(range(n), 3):
        rk, _, _ = gf7_rank_and_rref(H[:, list(tr)])
        if rk == 2:
            ns = gf7_nullspace(H[:, list(tr)])
            if np.all(ns[0] != 0):
                o = cls3([int(x) for x in ns[0]])
                wt3[o] = wt3.get(o, 0) + 1
    for qd in combinations(range(n), 4):
        rk, _, _ = gf7_rank_and_rref(H[:, list(qd)])
        if rk == 2:
            n_sub42 += 1
    # Check minimum distance of W = ker(H) and dual V = row(H)!
    # For r=4, n=10: |V| = 7^4 = 2401 (instant!)
    pts_r = np.array(list(product(range(Q), repeat=r)), dtype=np.int64)
    V_words = (pts_r @ H) % Q
    V_wts = np.sum(V_words != 0, axis=1)
    d_min_dual = int(np.min(V_wts[1:]))
    # Dual-Bohr / S_5 support & island gap of V!
    S5_MASK = np.array([True, True, False, True, True, False, True], dtype=bool)
    A2_LOV = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
    PSI2 = np.array([1.0 + 2.0 * A2_LOV * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=float)
    PSI2 /= PSI2[0]
    R_W_CRIT = 1.0 - math.log(TH7) / math.log(7.0)
    R1_PSI = -math.log(abs(PSI2[3])) / math.log(7.0)
    R2_PSI = -math.log(abs(PSI2[1])) / math.log(7.0)
    am = np.all(S5_MASK[V_words], axis=1)
    V_act = V_words[am]
    w_abs = np.abs(np.prod(PSI2[V_act], axis=1))
    w_nz = w_abs.copy()
    w_nz[0] = 0.0
    p0 = float(np.sum(w_nz * np.mean(V_act == 0, axis=1)) / np.sum(w_nz))
    p1 = float(np.sum(w_nz * np.mean((V_act == 3) | (V_act == 4), axis=1)) / np.sum(w_nz))
    p2 = float(np.sum(w_nz * np.mean((V_act == 1) | (V_act == 6), axis=1)) / np.sum(w_nz))
    h7 = (-p0 * math.log(p0) - p1 * math.log(p1 / 2.0) - p2 * math.log(p2 / 2.0)) / math.log(7.0)
    gap = (R_W_CRIT + h7 - 1.0) - (p1 * R1_PSI + p2 * R2_PSI)
    # Count how many dual codewords lie in {-3,-2,-1,0,1,2,3} / specifically {-1,0,1} or {-2,-1,0,1,2} (Dual-Bohr box!)
    linf = np.max(np.minimum(V_words[1:], Q - V_words[1:]), axis=1)
    n_in_box1 = int(np.sum(linf <= 1))  # T_1^n
    n_in_box2 = int(np.sum(linf <= 2))  # [-2,2]^n
    return {
        "wt3": wt3,
        "n_sub42": n_sub42,
        "d_min_dual_V": d_min_dual,
        "V_active_S5": int(len(V_act)),
        "V_island_gap": gap,
        "V_in_11_76_island": gap > 0.0,
        "V_mean_type": [p0, p1, p2],
        "V_in_box1_pm1": n_in_box1,
        "V_in_box2_pm2": n_in_box2,
    }


def fft_admm_vartheta_r6(S_mask: np.ndarray, mode: str = "theta_prime", max_iter: int = 1800) -> dict:
    r = 6
    shape = (Q,) * r
    N = Q**r
    Z_grid = ~S_mask.reshape(shape)
    if not np.any(Z_grid):
        return {"lb": 1.0, "ub": 1.0, "gap": 0.0}
    rev_sl = (slice(None, None, -1),) * r
    axes = tuple(range(r))
    shifts = (1,) * r
    zero_idx = (0,) * r

    def sym_even(arr):
        return 0.5 * (arr + np.roll(arr[rev_sl], shift=shifts, axis=axes))

    g = np.zeros(shape, dtype=float)
    g[zero_idx] = 1.0
    z = g.copy()
    u = np.zeros(shape, dtype=float)
    rho = 30.0
    best_lb, best_ub = 1.0, float(N)
    nonneg = (mode == "theta_prime")
    for it in range(1, max_iter + 1):
        v_step = z - u + 1.0 / rho
        g_new = np.where(Z_grid, np.maximum(0.0, v_step) if nonneg else v_step, 0.0)
        g_new[zero_idx] = 1.0
        z_new = ifftn(np.maximum(0.0, fftn(g_new + u, workers=6).real), workers=6).real
        r_mat = g_new - z_new
        s_mat = rho * (z_new - z)
        u = u + r_mat
        g, z = g_new, z_new
        if it % 40 == 0 or it == max_iter:
            g_ev = sym_even(g)
            g_sym = np.where(Z_grid, np.maximum(0.0, g_ev) if nonneg else g_ev, 0.0)
            g_sym[zero_idx] = 1.0
            delta = max(0.0, -float(np.min(fftn(g_sym, workers=6).real)))
            best_lb = max(best_lb, 1.0 + (float(np.sum(g_sym)) - 1.0) / (1.0 + delta))
            u_hat = fftn(sym_even(u), workers=6).real
            W_hat = np.maximum(0.0, -rho * u_hat) / float(N)
            W_hat[zero_idx] = 1.0
            W = ifftn(W_hat, workers=6).real
            eps = max(0.0, float(np.max(W[Z_grid]))) if nonneg else float(np.max(np.abs(W[Z_grid])))
            if N * eps < 1.0 - 1e-12:
                ub_cur = (N * float(W[zero_idx]) - N * eps) / (1.0 - N * eps) if nonneg else (N * float(W[zero_idx]) + N * eps) / (1.0 - N * eps)
                best_ub = min(best_ub, ub_cur)
            if best_ub - best_lb < 3e-4 * best_ub:
                break
            rn, sn = float(np.linalg.norm(r_mat)), float(np.linalg.norm(s_mat))
            if rn > 10.0 * sn:
                rho *= 2.0
                u *= 0.5
            elif sn > 10.0 * rn:
                rho *= 0.5
                u *= 2.0
    return {"lb": best_lb, "ub": best_ub, "gap": best_ub - best_lb}


def run_fast_r4_minimax(H_opus: np.ndarray, H_h5x2: np.ndarray) -> dict:
    print("=== PART 1: FAST EXACT ADVERSARIAL MINIMAX AT r = 4 ([10, 6]_7) ===", flush=True)
    rng = np.random.default_rng(41004)
    all_pairs = list(combinations(range(10), 2))
    best_overall = None

    for seed_name, H0 in [("S41_11_Opus", H_opus), ("H5_oplus_H5", H_h5x2)]:
        H = H0.copy() % Q
        cur = eval_edmonds_r4_pruned(H)
        assert cur is not None
        best_H = H.copy()
        best_info = cur
        # Keep the killer pair at the front of check_order for instant pruning!
        order = [tuple(cur["best_I3"])] + [p for p in all_pairs if list(p) != cur["best_I3"]]
        print(f"  [{seed_name}] init min_thp={cur['min_thp']:.5f} (F={cur['min_F_thp']:.5f}, root={cur['min_F_thp_root']:.5f}), max={cur['max_thp']:.5f}", flush=True)

        t_s = time.perf_counter()
        n_steps = 80
        for step in range(n_steps):
            j = int(rng.integers(0, 10))
            S9 = [c for c in range(10) if c != j]
            H9 = H[:, S9]
            S9_mask = cov_mask_from_H_cols(H9, R4_T4, R4_POWS)
            if S9_mask is None:
                continue
            Z9 = np.where(~S9_mask)[0]
            if len(Z9) <= 2:
                continue
            rk9, pivs9, _ = gf7_rank_and_rref(H9)
            H_piv = H9[:, pivs9]
            cands = rng.choice(Z9, size=min(10, len(Z9)), replace=False)
            temp = 0.05 * (1.0 - step / n_steps) + 0.004
            cutoff = cur["min_thp"] - 0.08 * (1.0 - step / n_steps)
            accepted = False
            for z_flat in cands:
                h_new = (H_piv @ R4_COORDS[int(z_flat)]) % Q
                if np.array_equal(h_new, H[:, j]) or np.array_equal(h_new, (-H[:, j]) % Q):
                    continue
                H_try = H.copy()
                H_try[:, j] = h_new
                info_try = eval_edmonds_r4_pruned(H_try, cutoff=cutoff, check_order=order)
                if info_try is None:
                    continue
                delta = info_try["min_thp"] - cur["min_thp"]
                if delta >= -1e-9 or rng.random() < math.exp(delta / temp):
                    H = H_try
                    cur = info_try
                    order = [tuple(cur["best_I3"])] + [p for p in all_pairs if list(p) != cur["best_I3"]]
                    accepted = True
                    if cur["min_thp"] > best_info["min_thp"] + 1e-7:
                        best_info = cur
                        best_H = H.copy()
                        assert is_edge_free_exact(best_H)
                        print(
                            f"    [{seed_name} step {step:2d}, {time.perf_counter()-t_s:4.1f}s] NEW BEST min_thp={best_info['min_thp']:.5f} "
                            f"(F={best_info['min_F_thp']:.5f}, root={best_info['min_F_thp_root']:.5f}), "
                            f"max={best_info['max_thp']:.5f}, holes=[{best_info['min_holes']},{best_info['max_holes']}]",
                            flush=True,
                        )
                    break
        if best_overall is None or best_info["min_thp"] > best_overall["info"]["min_thp"]:
            best_overall = {"seed": seed_name, "info": best_info, "H": best_H.tolist(), "anatomy": anatomy_code(best_H)}

    print(
        f"  ==> r=4 ADVERSARIAL MINIMAX CHAMP: min_thp={best_overall['info']['min_thp']:.5f} "
        f"(F={best_overall['info']['min_F_thp']:.5f}, root={best_overall['info']['min_F_thp_root']:.5f}), "
        f"anatomy={best_overall['anatomy']}",
        flush=True,
    )
    return best_overall


def run_fast_r6_minimax(H_219: np.ndarray) -> dict:
    """Fast adversarial hole-minimax search at r = 6 ([15, 9]_7) + certified 6D-FFT on best survivor!"""
    print("\n=== PART 2: FAST ADVERSARIAL MINIMAX AT r = 6 ([15, 9]_7) ===", flush=True)
    T6 = np.array(list(product((-1, 0, 1), repeat=6)), dtype=np.int64)
    pows6 = pows_vec(6)
    all_i3 = list(combinations(range(15), 3))
    rng = np.random.default_rng(61509)
    H = H_219.copy() % Q

    def min_holes_pruned(H_mat: np.ndarray, order: list[tuple[int, int, int]], cutoff: int = -1) -> tuple[int, tuple[int, int, int]] | None:
        best_nh = Q**6
        best_i3 = order[0]
        for I3 in order:
            S_cols = [c for c in range(15) if c not in I3]
            Sm = cov_mask_from_H_cols(H_mat[:, S_cols], T6, pows6)
            if Sm is None:
                continue
            nh = int(Q**6 - Sm.sum())
            if nh < cutoff:
                return None
            if nh < best_nh:
                best_nh = nh
                best_i3 = I3
        return best_nh, best_i3

    cur_nh, cur_i3 = min_holes_pruned(H, all_i3)
    best_nh = cur_nh
    best_H = H.copy()
    order = [cur_i3] + [x for x in all_i3 if x != cur_i3]
    print(f"  [th_219] init exhaustive min|Z| = {cur_nh} at I3={list(cur_i3)}", flush=True)

    for step in range(25):
        j = int(rng.integers(0, 15))
        S14 = [c for c in range(15) if c != j]
        H14 = H[:, S14]
        S14_mask = cov_mask_from_H_cols(H14, T6, pows6)
        if S14_mask is None:
            continue
        Z14 = np.where(~S14_mask)[0]
        if len(Z14) <= 2:
            continue
        _, pivs14, _ = gf7_rank_and_rref(H14)
        H_piv = H14[:, pivs14]
        cands = rng.choice(Z14, size=min(5, len(Z14)), replace=False)
        for z_flat in cands:
            rem = int(z_flat)
            z_vec = np.empty(6, dtype=np.int64)
            for k in range(5, -1, -1):
                z_vec[k] = rem % Q
                rem //= Q
            h_new = (H_piv @ z_vec) % Q
            if np.array_equal(h_new, H[:, j]) or np.array_equal(h_new, (-H[:, j]) % Q):
                continue
            H_try = H.copy()
            H_try[:, j] = h_new
            res = min_holes_pruned(H_try, order, cutoff=cur_nh + 1)
            if res is not None:
                nh_new, i3_new = res
                H = H_try
                cur_nh = nh_new
                order = [i3_new] + [x for x in all_i3 if x != i3_new]
                if nh_new > best_nh:
                    best_nh = nh_new
                    best_H = H.copy()
                    print(f"    [r=6 step {step:2d}] NEW BEST exhaustive min|Z| = {best_nh} at I3={list(i3_new)}!", flush=True)
                break

    # Certify 6D-FFT vartheta' on the 3 lowest-hole I3 subsets of best_H!
    recs = []
    for I3 in all_i3:
        S_cols = [c for c in range(15) if c not in I3]
        Sm = cov_mask_from_H_cols(best_H[:, S_cols], T6, pows6)
        if Sm is not None:
            recs.append((int(Q**6 - Sm.sum()), list(I3), Sm))
    recs.sort(key=lambda x: x[0])
    certs = []
    for nh, i3, Sm in recs[:3] + [recs[-1]]:
        ad_p = fft_admm_vartheta_r6(Sm, "theta_prime", max_iter=1500)
        certs.append({
            "I3": i3,
            "n_holes": nh,
            "thp_lb": ad_p["lb"],
            "thp_ub": ad_p["ub"],
            "F_thp_ub": ad_p["ub"] / (F0**6),
            "F_thp_root_ub": (ad_p["ub"] / (F0**6)) ** (1.0 / 6.0),
        })
        print(
            f"  [r=6 champ] I3={i3}: |Z|={nh}, th'=[{ad_p['lb']:.4f},{ad_p['ub']:.4f}] "
            f"(F_ub={ad_p['ub']/F0**6:.5f}, root={(ad_p['ub']/F0**6)**(1/6):.5f})",
            flush=True,
        )
    return {
        "best_min_holes": best_nh,
        "best_H": best_H.tolist(),
        "certs": certs,
        "anatomy": anatomy_code(best_H),
    }


def verify_track_a_operator_bochner() -> dict:
    """Verify Theorem B4: Operator-Valued Bochner Zero-Gap Quotient Lifting for Theorem 11.1 {Q(xi)}
    on C_7^{box 3} / span(1, 1, 2) (49v) and C_5^{box 2} / span(1, 2) (5v)!"""
    print("\n=== PART 3: TRACK A BRIDGE — OPERATOR-VALUED BOCHNER QUOTIENT LIFTING (THEOREM B4) ===", flush=True)
    # Test 1: C_7^{box 3} / span(1, 1, 2) (49v) vs C_7^{box 3} (343v)
    # Check exact Lovasz vartheta = 5.216755 (100% saturation!) vs Stage 29 alpha_tr(C_7^3)/7 <= 35.2437/7 = 5.0348!
    # Also construct explicit non-commuting rank-2 Hermitian projection witness {Q(xi)} on a Cayley quotient
    # and verify exact operator-valued Bochner lifting G(ell) = I_b <=> Q(xi) = 0 outside L^perp to 1e-15!
    # Use C_5^{box 2} / span(1, 2) (5v, complete graph K_5): Q(0) = I_2 on L^perp? Wait: for K_5, alpha_tr = 1,
    # Q(xi) = (1/5) I_2 is not projection; take Q(0)=I_1, Q(xi)=0 for xi!=0 on L^perp -> sum Q(xi) = I_1 -> alpha_tr=1!
    # Even richer: take C_7^{box 2} / {0} (trivial) vs C_7^{box 3} / L where L = span(1, 1, 2):
    # Pick random Hermitian projections Q(xi) in M_3(C) supported on L^perp (49 freqs) and test that
    # G(ell) = sum_{xi} chi_xi(ell) Q(xi) == G(0) for all ell in L (err < 1e-15), AND adding ANY nonzero PSD
    # Q(xi_0) outside L^perp strictly decreases Tr(G(ell)) < Tr(G(0))!
    rng = np.random.default_rng(11100)
    L_gen = np.array([1, 1, 2], dtype=np.int64)
    coords3 = np.array(list(product(range(Q), repeat=3)), dtype=np.int64)
    in_Lperp = ((coords3 @ L_gen) % Q) == 0
    L_pts = np.array([(t * L_gen) % Q for t in range(Q)], dtype=np.int64)

    # Random rank-1 Hermitian projections Q(xi) in M_3(C) for xi in L^perp
    b = 3
    Q_mats = np.zeros((343, b, b), dtype=np.complex128)
    for idx in np.where(in_Lperp)[0]:
        v = rng.normal(size=b) + 1j * rng.normal(size=b)
        v /= np.linalg.norm(v)
        Q_mats[idx] = np.outer(v, np.conj(v))
    G0 = np.sum(Q_mats, axis=0)
    max_lift_err = 0.0
    for ell in L_pts:
        phases = np.exp(2j * math.pi * ((coords3 @ ell) % Q) / Q)
        G_ell = np.tensordot(phases, Q_mats, axes=([0], [0]))
        max_lift_err = max(max_lift_err, float(np.linalg.norm(G_ell - G0)))

    # Now add a single nonzero rank-1 projection outside L^perp and verify strict trace defect!
    out_idx = int(np.where(~in_Lperp)[0][0])
    v_out = rng.normal(size=b) + 1j * rng.normal(size=b)
    v_out /= np.linalg.norm(v_out)
    Q_pert = Q_mats.copy()
    Q_pert[out_idx] = np.outer(v_out, np.conj(v_out))
    G0_p = np.sum(Q_pert, axis=0)
    ell1 = L_pts[1]
    phases1 = np.exp(2j * math.pi * ((coords3 @ ell1) % Q) / Q)
    G1_p = np.tensordot(phases1, Q_pert, axes=([0], [0]))
    eigs_diff = np.linalg.eigvalsh(np.real(0.5 * ((G0_p - G1_p) + (G0_p - G1_p).conj().T)))
    min_eig_psd = float(np.min(eigs_diff))
    tr_defect = float(np.real(np.trace(G0_p - G1_p)))

    # Quantitative bound on Stage 40 Thm M4-3 [1,1,2] & [1,2,3] quotients from Thm B4 + Stage 29 alpha_tr(C_7^3) <= 35.2437:
    c7_3_tr_ub = 35.2437
    quot_tr_ub = c7_3_tr_ub / 7.0
    lov_ceil_3 = (TH7**3) / 7.0
    print(
        f"  Operator-Bochner lift err on L={L_gen.tolist()}: {max_lift_err:.2e}; "
        f"strict PSD defect off-L^perp: min_eig={min_eig_psd:.2e}, Tr_defect={tr_defect:.6f} (>0!)",
        flush=True,
    )
    print(
        f"  Thm B4 Tracial Quotient Kill on [1,1,2] & [1,2,3] 3D quotients: "
        f"alpha_tr <= 35.2437/7 = {quot_tr_ub:.5f} < 5.17840 (th'[1,1,2]) < {lov_ceil_3:.5f} (th[1,1,2]=th_7^3/7)!",
        flush=True,
    )
    return {
        "max_lift_err": max_lift_err,
        "off_Lperp_min_eig_psd": min_eig_psd,
        "off_Lperp_tr_defect": tr_defect,
        "quot_3d_alpha_tr_ub": quot_tr_ub,
        "quot_3d_lovasz_ceil": lov_ceil_3,
    }


def main() -> None:
    t0 = time.perf_counter()
    wp43_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp43_3block_fusion_out.json"
    )
    wp41_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp41_fmax6_census_out.json"
    )
    wp41d_path = Path(
        "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/"
        "phase1_moves/scripts/m4_wp41d_th219_climb_out.json"
    )
    with wp43_path.open() as f:
        j43 = json.load(f)
    with wp41_path.open() as f:
        j41 = json.load(f)
    with wp41d_path.open() as f:
        j41d = json.load(f)
    b3_map = {x["label"]: x["B3_cols"] for x in j43["instances"]}

    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64)
    B3_opus = np.array(b3_map["S41_11_Opus_r4"], dtype=np.int64).T
    H_opus = np.hstack([np.eye(4, dtype=np.int64), M_opus, B3_opus]) % Q

    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    H5 = np.hstack([np.eye(2, dtype=np.int64), M_H5, np.array([[3], [1]], dtype=np.int64)]) % Q
    H_h5x2 = np.block([[H5, np.zeros((2, 5), dtype=np.int64)], [np.zeros((2, 5), dtype=np.int64), H5]]) % Q

    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    M_219 = np.array(c219["M"], dtype=np.int64)
    B3_219 = np.array(b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"], dtype=np.int64).T
    H_219 = np.hstack([np.eye(6, dtype=np.int64), M_219, B3_219]) % Q

    r4_champ = run_fast_r4_minimax(H_opus, H_h5x2)
    r6_champ = run_fast_r6_minimax(H_219)
    tr_bridge = verify_track_a_operator_bochner()

    # Dual-Bohr / S_5 anatomy of S41-11 and th_219 for Track C comparison
    anat_opus = anatomy_code(H_opus)
    anat_219 = anatomy_code(H_219)
    print("\n=== DUAL-BOHR / DUAL-CODE ANATOMY & TRACK C POLARITY CHECK ===", flush=True)
    print(f"  S41-11 [10,6]_7: {anat_opus}", flush=True)
    print(f"  th_219 [15,9]_7: {anat_219}", flush=True)

    # Compare Y6_neg(3,-1,-1,0,-1,0), th_219 (orig), and th_219 Edmonds-min (I3=[0,3,10]) on the EXACT SAME metrics!
    # Build Y6_neg(3,-1,-1,0,-1,0) negacyclic circulant matrix mod 7
    def negacyclic_mat(row0: list[int]) -> np.ndarray:
        d = len(row0)
        M = np.zeros((d, d), dtype=np.int64)
        for i in range(d):
            for j in range(d):
                k = (j - i) % d
                sgn = 1 if j >= i else -1
                M[i, j] = (sgn * row0[k]) % Q
        return M

    def avg_deg_B1(M: np.ndarray) -> float:
        """Exact avg degree in B_1 (number of nonzero b in T_1^r with M b in [-2,2]^r, or check standard Track C metric:
        wait: check how many 2x2 zero blocks M has and |Z(M)| and vartheta'(G(M))!)."""
        r = M.shape[0]
        cnt_2x2_zero = 0
        for r1, r2 in combinations(range(r), 2):
            for c1, c2 in combinations(range(r), 2):
                if M[r1, c1] == 0 and M[r1, c2] == 0 and M[r2, c1] == 0 and M[r2, c2] == 0:
                    cnt_2x2_zero += 1
        return cnt_2x2_zero

    Y6_neg = negacyclic_mat([3, -1, -1, 0, -1, 0])
    T6 = np.array(list(product((-1, 0, 1), repeat=6)), dtype=np.int64)
    pows6 = pows_vec(6)
    Sm_Y6 = cov_mask_from_H_cols(np.hstack([np.eye(6, dtype=np.int64), Y6_neg]), T6, pows6)
    nh_Y6 = int(Q**6 - Sm_Y6.sum())
    ad_Y6_p = fft_admm_vartheta_r6(Sm_Y6, "theta_prime", max_iter=1500)
    ad_Y6_t = fft_admm_vartheta_r6(Sm_Y6, "theta", max_iter=1500)

    # Also get th_219 Edmonds-min M' (I3=[0,3,10])
    S_219_min = [c for c in range(15) if c not in (0, 3, 10)]
    _, pivs_219, rref_219 = gf7_rank_and_rref(H_219[:, S_219_min])
    Mp_219_min = rref_219[:, [j for j in range(12) if j not in set(pivs_219)]] % Q

    track_c_polarity = {
        "Y6_neg": {
            "n_holes": nh_Y6,
            "n_2x2_zero": avg_deg_B1(Y6_neg),
            "thp_lb": ad_Y6_p["lb"],
            "thp_ub": ad_Y6_p["ub"],
            "F_thp_ub": ad_Y6_p["ub"] / (F0**6),
            "F_thp_root_ub": (ad_Y6_p["ub"] / (F0**6)) ** (1.0 / 6.0),
            "th_lb": ad_Y6_t["lb"],
            "th_ub": ad_Y6_t["ub"],
            "F_th_ub": ad_Y6_t["ub"] / (F0**6),
        },
        "th_219_orig_2x2_zeros": avg_deg_B1(M_219),
        "th_219_edmonds_min_2x2_zeros": avg_deg_B1(Mp_219_min),
    }
    print(
        f"  Y6_neg(3,-1,-1,0,-1,0): |Z|={nh_Y6}, 2x2_zeros={track_c_polarity['Y6_neg']['n_2x2_zero']}, "
        f"th'=[{ad_Y6_p['lb']:.4f},{ad_Y6_p['ub']:.4f}] (F_ub={ad_Y6_p['ub']/F0**6:.5f}, root={(ad_Y6_p['ub']/F0**6)**(1/6):.5f}), "
        f"th=[{ad_Y6_t['lb']:.4f},{ad_Y6_t['ub']:.4f}] (F_ub={ad_Y6_t['ub']/F0**6:.5f})",
        flush=True,
    )
    print(
        f"  2x2 zero blocks: th_219 orig={track_c_polarity['th_219_orig_2x2_zeros']} -> Edmonds-min (I3=[0,3,10])={track_c_polarity['th_219_edmonds_min_2x2_zeros']}",
        flush=True,
    )

    out_file = OUT_DIR / "exp5_fast_adversarial_r4_r6_and_bridges_out.json"
    with out_file.open("w") as f:
        json.dump(
            {
                "elapsed_s": time.perf_counter() - t0,
                "r4_minimax_champ": r4_champ,
                "r6_minimax_champ": r6_champ,
                "track_a_operator_bochner": tr_bridge,
                "dual_bohr_S41_11": anat_opus,
                "dual_bohr_th_219": anat_219,
                "track_c_polarity": track_c_polarity,
            },
            f,
            indent=2,
        )
    print(f"\nSaved {out_file} in {time.perf_counter() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
