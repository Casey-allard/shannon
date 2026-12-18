#!/usr/bin/env python3
"""
Gen 8 Phase B — Probes W8-P1, W8-P2, W8-P3 for `@theorist-wild` (#104):
  - W8-P1: (a) Exact (S_r x {+-1}^r)-symmetrized Krawtchouk-Cayley DUAL LP up to r = 20, 24
               pinning beta_c in (2/3, 3/4) across beta in {0.65, 2/3, 0.70, 0.72, 0.75}
               (reporting exact ratio & eps_M1 at r = 12, 16, 20, 24!).
           (b) Adversarial 2D (n_2, n_3) Cayley deletion hunt at r = 8, 12, 16 maximizing
               eps_M1(H') subject to exact dual LP ratio >= 0.90!
  - W8-P2: Exact D-regular NON-CAYLEY spanning expanders H' subset (C_7^c)^r at r = 3, 4
           (via random edge-preserving 2-switches inside (C_7^c)^r) across eps in {0.05, 0.10, 0.25}:
           measure Cheeger spectral gap (1 - lam_2/D), sigma_spec, and Thm W15.2' ZERO-SDP UB_opt!
  - W8-P3: Generalizing Thm W16.2(1)'s analytic primal past beta = 0.132 via 3-parameter PSD
           circulant h_1 = (1, a_1, a_2, a_3) + exact symmetrized spectral norm (replacing
           Gershgorin Delta_keep) across beta in {0.15, 0.25, 0.35, 0.50} at r = 6, 10, 14!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen6/oracle")
import probe_wild_g6 as pw6
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen7/oracle")
import probe_wild_g7 as pw7

PI = math.pi
THETA7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
ALPHA_M1 = 1.0 / (1.0 + 4.0 * math.cos(2.0 * PI / 7.0))
# Exact 1D M_1 entries: M_1(0) = (1 + 2*a + 2*a - 2*a)/7? Let's compute directly via 1D IFFT!
_m1_ev = np.array([1.0, -ALPHA_M1, ALPHA_M1, ALPHA_M1, ALPHA_M1, ALPHA_M1, -ALPHA_M1], dtype=np.float64)
M1_ENTRIES = np.fft.ifft(_m1_ev).real  # [M1(0)=0.22463, 0, M1(2)=0.13836, M1(3)=0.24932, ...]
# Note: M_1^r sum over edges of (C_7^c)^r is 1 - M_1(0)^r; Wait: eps_M1(H') = (1/7^r) sum_{deleted} M_1^r(x,y)
# = sum_{deleted shifts s} M_1(0)^{n0} M_1(2)^{n2} M_1(3)^{n3} * |O_s|! (since each shift s appears 7^r times in sum_{x,y}!)

C_COS = np.array([
    [1.0, 2.0 * math.cos(2 * PI * w * 2 / 7.0), 2.0 * math.cos(2 * PI * w * 3 / 7.0)]
    for w in range(4)
], dtype=np.float64)  # C_COS[w, col] for w in {0,1,2,3}, shift class in {0, +-2, +-3}


# =============================================================================
# Fast Exact Krawtchouk Matrix K(omega, s) for s in {0, +-2, +-3}^r (ONLY 2D poly mul!)
# =============================================================================

def build_c7c_krawtchouk(r: int) -> Tuple[List[Tuple[int, int, int, int]], List[Tuple[int, int, int]], np.ndarray, np.ndarray, np.ndarray]:
    """
    Build exact symmetrized Krawtchouk matrix K_mat of shape (n_freq, n_shift):
      - Freq orbits omega = (m0, m1, m2, m3) with m0+m1+m2+m3 = r
      - Base-edge shift orbits s = (n0, n2, n3) with n0+n2+n3 = r and (n2+n3 > 0) (so n1 == 0!)
      - K_mat[wi, si] = sum_{x in O_s} cos(2pi <omega, x> / 7)  (exact eigenvalue contribution of unit weight on O_s!)
      - Also returns shift_sizes |O_s| and shift_m1_weights = |O_s| * M1(0)^n0 * M1(2)^n2 * M1(3)^n3!
    Uses 2D polynomial multiplication in (n2, n3) — takes < 0.25s even at r = 24!
    """
    freq_orbs = []
    for m0 in range(r, -1, -1):
        for m1 in range(r - m0 + 1):
            for m2 in range(r - m0 - m1 + 1):
                freq_orbs.append((m0, m1, m2, r - m0 - m1 - m2))
    assert freq_orbs[0] == (r, 0, 0, 0)

    shift_orbs = []
    for n0 in range(r + 1):
        for n2 in range(r - n0 + 1):
            n3 = r - n0 - n2
            if n2 + n3 == 0:
                continue
            shift_orbs.append((n0, n2, n3))

    fact = [math.factorial(i) for i in range(r + 1)]
    shift_sizes = np.array([
        float(fact[r] // (fact[n0] * fact[n2] * fact[n3])) * float(1 << (n2 + n3))
        for (n0, n2, n3) in shift_orbs
    ], dtype=np.float64)
    shift_m1 = np.array([
        sz * (M1_ENTRIES[0] ** n0) * (M1_ENTRIES[2] ** n2) * (M1_ENTRIES[3] ** n3)
        for sz, (n0, n2, n3) in zip(shift_sizes, shift_orbs)
    ], dtype=np.float64)

    # Exact 2D polynomial multiplication via vectorized Pascal tree (ZERO FFT roundoff, 1e-15 relative precision up to r=30!)
    # K(omega, (n2, n3)) = [X^n2 Y^n3] f0^{m0} f1^{m1} f2^{m2} f3^{m3}, where f_w = c0 + c2*X + c3*Y.
    def _mul_1(poly: np.ndarray, w: int, d: int) -> np.ndarray:
        c0, c2, c3 = C_COS[w, 0], C_COS[w, 1], C_COS[w, 2]
        out = np.zeros_like(poly)
        out[:d + 1, :d + 1] = c0 * poly[:d + 1, :d + 1]
        out[1:d + 2, :d + 1] += c2 * poly[:d + 1, :d + 1]
        out[:d + 1, 1:d + 2] += c3 * poly[:d + 1, :d + 1]
        return out

    def _mul_batch(polys: np.ndarray, w: int, d: int) -> np.ndarray:
        c0, c2, c3 = C_COS[w, 0], C_COS[w, 1], C_COS[w, 2]
        out = np.zeros_like(polys)
        out[:, :d + 1, :d + 1] = c0 * polys[:, :d + 1, :d + 1]
        out[:, 1:d + 2, :d + 1] += c2 * polys[:, :d + 1, :d + 1]
        out[:, :d + 1, 1:d + 2] += c3 * polys[:, :d + 1, :d + 1]
        return out

    n2_arr = np.array([s[1] for s in shift_orbs], dtype=np.int64)
    n3_arr = np.array([s[2] for s in shift_orbs], dtype=np.int64)

    # Precompute f0^{m0} for m0 = 0..r
    P0 = [np.zeros((r + 1, r + 1), dtype=np.float64) for _ in range(r + 1)]
    P0[0][0, 0] = 1.0
    for m0 in range(1, r + 1):
        P0[m0] = _mul_1(P0[m0 - 1], 0, m0 - 1)

    K_mat = np.zeros((len(freq_orbs), len(shift_orbs)), dtype=np.float64)
    row_idx = 0
    for m0 in range(r, -1, -1):
        p1 = P0[m0]
        for m1 in range(r - m0 + 1):
            if m1 > 0:
                p1 = _mul_1(p1, 1, m0 + m1 - 1)
            rem = r - m0 - m1
            # Build batch cur[m2] = p1 * f2^{m2} * f3^{rem - m2} for m2 = 0..rem
            cur = p1[None, :, :].copy()
            d_cur = m0 + m1
            for step in range(1, rem + 1):
                nxt = np.empty((step + 1, r + 1, r + 1), dtype=np.float64)
                nxt[0] = _mul_1(cur[0], 3, d_cur)
                nxt[1:] = _mul_batch(cur, 2, d_cur)
                cur = nxt
                d_cur += 1
            # cur[m2] corresponds to (m0, m1, m2, rem - m2) in exact freq_orbs order!
            K_mat[row_idx:row_idx + rem + 1, :] = cur[:, n2_arr, n3_arr]
            row_idx += rem + 1
    assert row_idx == len(freq_orbs)

    # Sanity check: row 0 (omega = (r,0,0,0)) MUST equal shift_sizes to machine precision!
    row0_err = float(np.max(np.abs(K_mat[0] - shift_sizes) / shift_sizes))
    assert row0_err < 1e-13, f"Krawtchouk row0 err: {row0_err}"
    return freq_orbs, shift_orbs, shift_sizes, shift_m1, K_mat


G2_STAR = 1.0 / (2.0 * math.cos(2.0 * PI / 7.0))
G3_STAR = 1.0 / (1.0 + 2.0 * math.cos(PI / 7.0))


def solve_cayley_dual_ratio(
    K_mat: np.ndarray,
    shift_orbs: List[Tuple[int, int, int]],
    shift_sizes: np.ndarray,
    keep_mask: np.ndarray,
    r: int,
) -> float:
    """
    Exact Lovasz dual ratio 7^r / (theta(H') * theta(C_7)^r) = max lambda_0(M) / theta(C_7)^r
    where M = I + sum_{s in keep} (u_s * g*(s)) A_{O_s} >> 0!
    Parameterizing by u_s = y_s / g*(s) makes EVERY variable O(1) (u_s == 1 identically on full (C_7^c)^r!).
    Falls back to row-scaled highs-ipm at r >= 21 where unscaled simplex hits 1e12 conditioning limits.
    """
    idx_k = np.where(keep_mask)[0]
    if len(idx_k) == 0:
        return 1.0 / (THETA7 ** r)
    g_k = np.array([(G2_STAR ** shift_orbs[i][1]) * (G3_STAR ** shift_orbs[i][2]) for i in idx_k], dtype=np.float64)
    th_r = THETA7 ** r
    scales = shift_sizes[idx_k] * g_k
    c_obj = -scales
    A_ub = -(K_mat[1:, idx_k] * g_k[None, :])
    b_ub = np.ones(A_ub.shape[0], dtype=np.float64)
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(-100.0, 100.0), method="highs-ds")
    if res.success:
        return (1.0 - float(res.fun)) / th_r
    # Row-scaled interior point fallback (for r = 21, 24 with 1e12 dynamic range)
    rs = np.maximum(1.0, np.max(np.abs(A_ub), axis=1))
    res2 = linprog(c_obj / th_r, A_ub=A_ub / rs[:, None], b_ub=b_ub / rs, bounds=(-1e4, 1e4), method="highs-ipm")
    assert res2.success, f"Dual LP failed at r={r}: {res2.message}"
    return (1.0 / th_r) - float(res2.fun)


def run_w8_p1() -> Dict[str, Any]:
    print("=== Probe W8-P1: Pinning beta_c up to r=24 & 2D Adversarial (n2,n3) Max-eps_M1 Hunt ===")
    t0 = time.perf_counter()

    # Build Krawtchouk cache for needed r values
    r_needed = [6, 8, 10, 12, 15, 16, 18, 20, 21, 24]
    k_cache: Dict[int, Any] = {}
    for r in r_needed:
        freq_orbs, shift_orbs, shift_sizes, shift_m1, K_mat = build_c7c_krawtchouk(r)
        k_cache[r] = (freq_orbs, shift_orbs, shift_sizes, shift_m1, K_mat)
        if r in (8, 12, 16):
            rat_full = solve_cayley_dual_ratio(K_mat, shift_orbs, shift_sizes, np.ones(len(shift_orbs), dtype=bool), r)
            assert abs(rat_full - 1.0) < 1e-6, f"Full (C_7^c)^{r} ratio err: {rat_full}"

    # (a) Exact rational p/q trajectories (ZERO floor-rounding jitter!) up to r = 24 (7^24 = 1.92e20 vertices!)
    rat_specs = [
        ("3/5 = 0.6000", 3, 5, [10, 15, 20]),
        ("5/8 = 0.6250", 5, 8, [8, 16, 24]),
        ("2/3 = 0.6667", 2, 3, [6, 12, 18, 21, 24]),
        ("7/10= 0.7000", 7, 10, [10, 20]),
        ("17/24=0.7083", 17, 24, [24]),
        ("15/21=0.7143", 15, 21, [21]),
        ("13/18=0.7222", 13, 18, [18]),
        ("3/4 = 0.7500", 3, 4, [8, 12, 16, 20, 24]),
    ]
    beta_table = []
    for label, p, q, r_list in rat_specs:
        tc = time.perf_counter()
        pts = []
        parts = []
        for r in r_list:
            _, shift_orbs, shift_sizes, shift_m1, K_mat = k_cache[r]
            k_max = (p * r) // q
            n3_vec = np.array([s[2] for s in shift_orbs], dtype=np.int64)
            keep = (n3_vec <= k_max)
            rat = solve_cayley_dual_ratio(K_mat, shift_orbs, shift_sizes, keep, r)
            eps_m1 = float(np.sum(shift_m1[~keep]))
            pts.append({"r": r, "k_max": k_max, "ratio": round(rat, 6), "eps_M1": round(eps_m1, 6)})
            parts.append(f"r={r:2d}:{rat:.4f}(M1={eps_m1:.4f})")
        beta_table.append({"beta": label, "points": pts, "elapsed_s": round(time.perf_counter() - tc, 2)})
        print(f"  [beta={label}] " + " | ".join(parts) + f" ({beta_table[-1]['elapsed_s']:.2f}s)")

    # (b) Adversarial 2D (n2, n3) Cayley deletion hunt at r = 8, 12, 16 maximizing eps_M1 s.t. ratio >= 0.90!
    adv_rows = []
    for r in [8, 12, 16]:
        tc = time.perf_counter()
        _, shift_orbs, shift_sizes, shift_m1, K_mat = k_cache[r]
        # Greedy adversarial deletion: sort shift orbits by M_1 weight / g^* weight (highest M_1 per unit dual cost!),
        # and greedily delete an orbit whenever deleting it keeps exact dual LP ratio >= 0.90!
        # Also try sorting purely by descending M_1 weight and by descending M_1 / (g^*(2)^n2 g^*(3)^n3 |O_s|)!
        g_weights = np.array([
            sz * (G2_STAR ** n2) * (G3_STAR ** n3) for sz, (n0, n2, n3) in zip(shift_sizes, shift_orbs)
        ], dtype=np.float64)

        best_eps = 0.0
        best_rat = 1.0
        best_del_cnt = 0
        for order_name, order in [
            ("M1_over_gstar", np.argsort(-(shift_m1 / np.maximum(g_weights, 1e-30)))),
            ("desc_M1", np.argsort(-shift_m1)),
            ("desc_n3", np.argsort(-np.array([s[2] for s in shift_orbs]))),
        ]:
            keep = np.ones(len(shift_orbs), dtype=bool)
            # First binary-search prefix length k_pre that stays >= 0.90, then greedily test remaining high-M1 orbits!
            lo, hi = 0, len(order)
            while lo < hi:
                mid = (lo + hi + 1) // 2
                k_try = np.ones(len(shift_orbs), dtype=bool)
                k_try[order[:mid]] = False
                if solve_cayley_dual_ratio(K_mat, shift_orbs, shift_sizes, k_try, r) >= 0.90:
                    lo = mid
                else:
                    hi = mid - 1
            keep[order[:lo]] = False
            # Try adding top 25 remaining highest-M1 orbits greedily!
            rem = [int(i) for i in np.argsort(-shift_m1) if keep[int(i)]][:25]
            for idx_cand in rem:
                keep[idx_cand] = False
                if solve_cayley_dual_ratio(K_mat, shift_orbs, shift_sizes, keep, r) < 0.90:
                    keep[idx_cand] = True
            eps_v = float(np.sum(shift_m1[~keep]))
            rat_v = solve_cayley_dual_ratio(K_mat, shift_orbs, shift_sizes, keep, r)
            if eps_v > best_eps:
                best_eps, best_rat, best_del_cnt = eps_v, rat_v, int(np.sum(~keep))
        rec = {
            "r": r, "n_orbs": len(shift_orbs), "n_deleted_orbs": best_del_cnt,
            "max_eps_M1_at_rat_ge_090": round(best_eps, 6), "ratio": round(best_rat, 6),
            "elapsed_s": time.perf_counter() - tc,
        }
        adv_rows.append(rec)
        print(
            f"  [2D Adv Hunt r={r:2d}] max eps_M1 (s.t. ratio >= 0.90) = {best_eps:.6f} "
            f"(ratio={best_rat:.5f}, deleted {best_del_cnt}/{len(shift_orbs)} orbits) ({rec['elapsed_s']:.2f}s)"
        )

    return {"beta_table": beta_table, "adv_2d_hunt": adv_rows, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe W8-P2: Exact D-Regular Non-Cayley Expanders H' subset (C_7^c)^r at r=3, 4
# =============================================================================

def run_w8_p2() -> List[Dict[str, Any]]:
    print("\n=== Probe W8-P2: Exact D-Regular Non-Cayley Expanders H' subset (C_7^c)^r (r=3, 4) ===")
    rng = np.random.default_rng(8282)
    out = []
    c_opt = pw7.C_OPT
    S_opt = pw7.S_OPT
    c_tab = np.array([1.0, c_opt[0], c_opt[1], c_opt[2]], dtype=np.float64)

    for r in [3, 4]:
        n7 = 7 ** r
        ev_full, ev_base = pw7.build_base_eigs_r(r, c_opt, dense=False)
        pts_off = np.array(list(itertools.product([0, 2, 3, 4, 5], repeat=r)), dtype=np.int64)
        pts_off = pts_off[np.any(pts_off != 0, axis=1)]
        pows = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
        s_idx = pts_off @ pows
        neg_idx = ((-pts_off) % 7) @ pows
        half_offs = pts_off[s_idx < neg_idx]
        n_half = len(half_offs)  # 62 at r=3, 312 at r=4!
        deg_base = 2 * n_half
        all_pts = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int16)
        w_half = np.prod(c_tab[np.minimum(half_offs, 7 - half_offs)], axis=1)
        tot_base_w = 2.0 * float(n7) * float(np.sum(w_half))

        # Exact D-regular NON-CAYLEY deletion:
        # Each half-offset s partitions Z_7^r into 7^{r-1} disjoint 7-cycles (each a 2-regular graph).
        # Start by deleting k_del random half-offsets (gives exact 2*k_del-regular deleted graph M_del!),
        # THEN break Cayley symmetry with 3 * |E_del| random edge-preserving 2-switches inside (C_7^c)^r!
        # Wait: even simpler & 100% exact D-regular non-Cayley:
        # For each of the 7^{r-1} cosets of a 1D line? No, 2-switches are super fast with a hash set of deleted edges!
        for eps in [0.05, 0.10, 0.25]:
            tc = time.perf_counter()
            k_del = max(1, int(round(eps * n_half)))
            D_keep = deg_base - 2 * k_del
            sel_offs = rng.choice(n_half, size=k_del, replace=False)

            # Build edge list of deleted 2*k_del-regular graph M_del (stored as dict of neighbor sets for O(1) 2-switches!)
            del_adj = [set() for _ in range(n7)]
            del_edges = []
            for oi in sel_offs:
                off = half_offs[oi].astype(np.int16)
                v_all = ((all_pts + off[None, :]) % 7).astype(np.int64) @ pows
                for u in range(n7):
                    v = int(v_all[u])
                    del_adj[u].add(v); del_adj[v].add(u)
                    del_edges.append((u, v))
            n_del_e = len(del_edges)

            # Perform random 2-switches: pick 2 deleted edges (u,v) and (x,y); if (u,y) and (x,v) are DISTINCT
            # base edges of (C_7^c)^r NOT in del_adj, swap! (Preserves EXACT degree 2*k_del on EVERY vertex!)
            n_swaps_ok = 0
            n_try_swaps = min(4 * n_del_e, 120000)
            for _ in range(n_try_swaps):
                i1 = int(rng.integers(0, n_del_e))
                i2 = int(rng.integers(0, n_del_e))
                if i1 == i2: continue
                u, v = del_edges[i1]
                x, y = del_edges[i2]
                if u == x or u == y or v == x or v == y: continue
                if (y in del_adj[u]) or (v in del_adj[x]): continue
                # Check (u, y) and (x, v) are valid edges of (C_7^c)^r (no coord diff == +-1!)
                d1 = np.abs(all_pts[u] - all_pts[y]); d1 = np.minimum(d1, 7 - d1)
                if np.any(d1 == 1): continue
                d2 = np.abs(all_pts[x] - all_pts[v]); d2 = np.minimum(d2, 7 - d2)
                if np.any(d2 == 1): continue
                # Execute valid degree-preserving 2-switch!
                del_adj[u].remove(v); del_adj[v].remove(u)
                del_adj[x].remove(y); del_adj[y].remove(x)
                del_adj[u].add(y); del_adj[y].add(u)
                del_adj[x].add(v); del_adj[v].add(x)
                del_edges[i1] = (u, y); del_edges[i2] = (x, v)
                n_swaps_ok += 1

            # Verify EXACT D-regularity on every single vertex!
            assert all(len(s) == 2 * k_del for s in del_adj), "Regularity broken!"

            # Build unweighted A_miss_unw (for exact lambda_2(H') / D Cheeger gap) and weighted A_miss_wt (for Thm W15.2'!)
            ru, cu, dw = [], [], []
            miss_w_sum = 0.0
            for (u, v) in del_edges:
                d_uv = np.abs(all_pts[u] - all_pts[v]); d_uv = np.minimum(d_uv, 7 - d_uv)
                wv = float(np.prod(c_tab[d_uv]))
                ru.append(u); cu.append(v); dw.append(wv)
                ru.append(v); cu.append(u); dw.append(wv)
                miss_w_sum += 2.0 * wv
            ru = np.array(ru, dtype=np.int32); cu = np.array(cu, dtype=np.int32)
            A_miss_wt = sp.csr_matrix((np.array(dw, dtype=np.float64), (ru, cu)), shape=(n7, n7))
            A_miss_unw = sp.csr_matrix((np.ones(len(ru), dtype=np.float64), (ru, cu)), shape=(n7, n7))
            bar_p_w = miss_w_sum / tot_base_w

            # Exact Cheeger spectral gap of H' = A_base_unw - A_miss_unw on 1^perp!
            _, ev_base_unw = pw7.build_base_eigs_r(r, (1.0, 1.0, 1.0), dense=False)
            shape_r = (7,) * r
            def mv_H_perp(v):
                vp = v - np.mean(v)
                av = np.fft.ifftn(np.fft.fftn(vp.reshape(shape_r)) * ev_base_unw).real.ravel() - (A_miss_unw @ vp)
                return av - np.mean(av)
            lam2_H = float(spla.eigsh(spla.LinearOperator((n7, n7), matvec=mv_H_perp), k=1, which="LA", tol=1e-4, return_eigenvectors=False)[0])
            cheeger_gap = 1.0 - lam2_H / float(D_keep)

            # Exact Thm W15.2' UB_glob & UB_opt!
            def mv_opt(v):
                vf = np.fft.fftn(v.reshape(shape_r))
                av = np.fft.ifftn(vf * (ev_base - ev_full)).real.ravel()
                return av - (A_miss_wt @ v) / bar_p_w
            a_opt = max(0.0, float(spla.eigsh(spla.LinearOperator((n7, n7), matvec=mv_opt), k=1, which="LA", tol=1e-4, return_eigenvectors=False)[0]))
            Sr = S_opt ** r; th_r = THETA7 ** r
            ub_opt = (float(n7) / th_r) * (1.0 + a_opt) / (Sr + a_opt)

            rec = {
                "r": r, "N": n7, "eps_target": eps, "D_keep": D_keep, "n_2switches": n_swaps_ok,
                "cheeger_gap_1m_l2D": round(cheeger_gap, 5), "bar_p_w": round(bar_p_w, 5),
                "W15_2_UB_opt": round(ub_opt, 5), "elapsed_s": time.perf_counter() - tc,
            }
            out.append(rec)
            print(
                f"  [D-reg r={r} eps={eps:4.2f} D={D_keep:3d}/{deg_base} swaps={n_swaps_ok:5d}] "
                f"Cheeger 1-l2/D={cheeger_gap:.4f} | W15.2' UB_opt={ub_opt:.5f} "
                f"{'<-- < 1.0 ZERO SDP!' if ub_opt < 1.0 else ''} ({rec['elapsed_s']:.2f}s)"
            )
    return out


# =============================================================================
# Probe W8-P3: Generalizing Thm W16.2(1) Past beta = 0.132 via 3-Param (a1,a2,a3) + Exact Spec Norm
# =============================================================================

def run_w8_p3() -> List[Dict[str, Any]]:
    print("\n=== Probe W8-P3: 3-Param PSD Circulant h_1=(1,a1,a2,a3) + Exact Spec Norm on H'_r(beta) ===")
    # On H'_r(beta) = Cay(Z_7^r, {s in {0,+-2,+-3}^r \ {0} : n_3(s) <= beta * r}):
    # Primal P = h_1^{otimes r} - A_keep^{(h)} + alpha_spec * I >= 0:
    #   - Vanishes IDENTICALLY on ALL kept edges of H'_r(beta)!
    #   - Exact eigenvalues at EVERY freq orbit omega = (m0, m1, m2, m3) are:
    #       ev(omega) = prod_w ev_h1(w)^{m_w} - sum_{s in keep} h_1(s) * K_mat[omega, s]!
    #   - alpha_spec = max(0, -min_omega ev(omega))!
    #   - Trace = 7^r * (1 + alpha_spec), <J, P> = 7^r * (ev(0) + alpha_spec),
    #     so theta(H'_r(beta)) >= (ev(0) + alpha_spec) / (1 + alpha_spec),
    #     ratio UB = (7^r / th_7^r) * (1 + alpha_spec) / (ev(0) + alpha_spec)!
    # Test grid over (a1, a2, a3) with h_1 >= 0 (PSD circulant on Z_7) across beta in {0.15, 0.25, 0.35, 0.50} at r = 6, 10, 14!
    out = []
    # Candidate 3-param PSD circulants (1, a1, a2, a3):
    # Include exact W16.2(1) baseline (a1 = g*(3) = 0.356896, a2 = 0.0, a3 = g*(2) = 0.801938) + broad PSD grid!
    g2_star = 1.0 / (2.0 * math.cos(2.0 * PI / 7.0))  # 0.801938
    g3_star = 1.0 / (1.0 + 2.0 * math.cos(PI / 7.0))  # 0.356896
    cands = []
    # Exact W16.2(1) primal + C_OPT baseline
    for (a1, a2, a3) in [(g3_star, 0.0, g2_star), (0.8815, 0.616, 0.403)]:
        ev1 = pw7.circulant_1d_eigs((a1, a2, a3))
        if float(np.min(ev1)) >= -1e-9:
            cands.append((a1, a2, a3, ev1))
    for a1 in [0.0, 0.15, 0.30, 0.356896, 0.45, 0.60, 0.75, 0.88]:
        for a2 in [-0.25, -0.10, 0.0, 0.10, 0.25, 0.45, 0.62]:
            for a3 in [0.0, 0.20, 0.40, 0.60, 0.72, 0.801938, 0.90]:
                ev1 = pw7.circulant_1d_eigs((a1, a2, a3))
                if float(np.min(ev1)) >= -1e-9:
                    cands.append((a1, a2, a3, ev1))

    for r in [6, 10, 14]:
        tc = time.perf_counter()
        freq_orbs, shift_orbs, shift_sizes, _, K_mat = build_c7c_krawtchouk(r)
        n3_vec = np.array([s[2] for s in shift_orbs], dtype=np.float64)
        n2_vec = np.array([s[1] for s in shift_orbs], dtype=np.int64)
        n3_int = np.array([s[2] for s in shift_orbs], dtype=np.int64)
        m_mat = np.array(freq_orbs, dtype=np.int64)
        th_r = THETA7 ** r

        row_r = {"r": r, "betas": {}}
        parts = []
        for beta in [0.15, 0.25, 0.35, 0.50]:
            keep = (n3_vec <= beta * r + 1e-9)
            idx_k = np.where(keep)[0]
            K_k = K_mat[:, idx_k]
            n2_k = n2_vec[idx_k]; n3_k = n3_int[idx_k]
            best_ub = 10.0
            best_abc = None
            for (a1, a2, a3, ev1) in cands:
                # Eigenvalues of h_1^{otimes r} at each freq orbit omega: prod_{c=0}^3 ev1[c]^{m_c}
                ev_h = (ev1[0] ** m_mat[:, 0]) * (ev1[1] ** m_mat[:, 1]) * (ev1[2] ** m_mat[:, 2]) * (ev1[3] ** m_mat[:, 3])
                # Kept-edge weights h_1(s) = a2^{n2} * a3^{n3} (since n1 == 0 on all base edges!)
                h_k = (a2 ** n2_k) * (a3 ** n3_k)
                ev_diff = ev_h - (K_k @ h_k)
                a_spec = max(0.0, -float(np.min(ev_diff)))
                ev0_val = float(ev_diff[0])
                if ev0_val + a_spec > 1e-12:
                    ub = (float(7 ** r) / th_r) * (1.0 + a_spec) / (ev0_val + a_spec)
                    if ub < best_ub:
                        best_ub = ub
                        best_abc = (a1, a2, a3)
            # Also compare to exact symmetrized LP ratio!
            ex_rat = solve_cayley_dual_ratio(K_mat, shift_orbs, shift_sizes, keep, r)
            row_r["betas"][f"{beta:.2f}"] = {"UB_3param_spec": round(best_ub, 5), "best_abc": list(best_abc), "exact_LP_ratio": round(ex_rat, 5)}
            parts.append(f"b={beta:.2f}: 3p={best_ub:.4f}(ex={ex_rat:.4f})")
        row_r["elapsed_s"] = time.perf_counter() - tc
        out.append(row_r)
        print(f"  [r={r:2d}] " + " | ".join(parts) + f" ({row_r['elapsed_s']:.2f}s)")
    return out


def main() -> None:
    t0 = time.perf_counter()
    p1 = run_w8_p1()
    p2 = run_w8_p2()
    p3 = run_w8_p3()
    out = {"elapsed_s": time.perf_counter() - t0, "W8_P1": p1, "W8_P2": p2, "W8_P3": p3}
    out_path = Path(__file__).with_name("probe_wild_g8_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all W8-P1/P2/P3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
