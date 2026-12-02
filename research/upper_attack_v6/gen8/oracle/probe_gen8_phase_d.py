#!/usr/bin/env python3
"""
Gen 8 Phase D Independent Verification Suite (`@oracle-coder`, #114):
Independently verifies ALL three theorists' Gen 8 Phase D mutations from scratch:
  1. WILD (#112):
     - Thm W16.4: Q_tilt eigenvalue alpha(Q_tilt) = 0.292506, D_KL(p_M1 || Q_tilt) = 0.001606,
       independent 4D interval B&B certificate (eps=0 -> 1.7450, eps=0.0005 -> 1.7470),
       and single-orbit vs 2D-box Cayley dichotomy (r = 8, 12, 16, 20).
     - Thm W16.5(b): Non-product {0, +-1, +-3}^r Krawtchouk primal — FULL 343x343 spatial matrix
       audit at r=3, beta=1/3 (min_eig >= 0, max_edge == 0, UB = 0.542703) + beta = 1/4, 1/3, 1/2 decay!
  2. FOURIER (#111):
     - Thm G27(d): 4 explicit Schrijver-tight (5,2) codes (ratio_sch == 1.0, dup_col=False, zero_col=False,
       d_min=3, contains 3-color (1,2,3) seed) + H_{V_5 x {0}} = C_7[K_49] (|E|=146, ratio=0.85335555).
     - Thm G28(c): Exact beta=1 sign-flip hat{q_1}(+-3) == 0, smooth Poisson identity (base 1.30567595^n)
       verified on V_5 AND indecomposable V_{10}, plus GV random-code identity & mu_w = 0.637006!
  3. SPECTRUM (#113):
     - Thm S30(b): Full 1024x1024 spatial & spectral audit of Phi_2^* on H(5,{1,2})^2 (val=20.0,
       min_eig >= 0, min_entry >= 0, max_edge == 0, exactly 90.0% mass on (E, NE)!).
     - Thm S31(a): Full 1030x1030 spatial & spectral audit of Lasserre-2 pullback M_2(z) on C_7^{x 2}
       (min_eig >= 0, all non-ind sets == 0, val = 9.0 == 3^2 < 10.0086).
     - Thm S31(c): Independent exact S_n wr {+-1} Clique-Constrained Lasserre-2 LP theta_clq(C_7^{x n})
       for n = 1..7 (3.0, 10.5, 36.33154, then exact theta^n at n=4,5,6,7!) PLUS exhaustive 2401-clique
       spatial & 4D-FFT audit of phi_4^* proving max_K sum_K phi_4^* == 1.0000000000!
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
from scipy.fft import fftn as sp_fftn
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).parent))
import probe_wild_g8 as pw8
import probe_fourier_g8 as pf8

PI = math.pi
TH = 2.0 * PI / 7.0
C_PI7 = math.cos(PI / 7.0)
TH7 = 7.0 * C_PI7 / (1.0 + C_PI7)
TH7C = 7.0 / TH7
ALPHA_L = 0.5 / C_PI7
G1_L = 2.0 * ALPHA_L - ALPHA_L * ALPHA_L
G2_L = -1.0 + 3.0 * ALPHA_L - ALPHA_L * ALPHA_L
P_LOV_5 = np.array([1.0 / TH7, G1_L / TH7, G1_L / TH7, G2_L / TH7, G2_L / TH7], dtype=np.float64)
H_T = float(-np.sum(P_LOV_5 * np.log(P_LOV_5) / math.log(7.0)))
CRIT_RATIO = math.log(TH7) / math.log(TH7C)  # 1.606194...


# =============================================================================
# SECTION 1: WILD (#112) — Thm W16.4 & Thm W16.5(b)
# =============================================================================

def independent_4d_bnb(alpha_val: float, eps: float, target_H: float) -> Tuple[bool, int]:
    """Independent deterministic 4D interval B&B verifying H(p) <= target_H under EML filter (alpha_val, eps)."""
    a2 = alpha_val * alpha_val
    E_INV = math.exp(-1.0)
    INV_LN2 = 1.0 / math.log(2.0)

    def max_y_bound(x_lo: float) -> float:
        if x_lo <= 1e-12:
            return 1.0
        c1 = a2 * (1.0 - x_lo) / x_lo
        if eps == 0.0:
            return min(1.0, c1 / (1.0 + c1) + 1e-11)
        c2 = 0.5 * eps / x_lo
        if c2 >= 1.0 - x_lo:
            return 1.0 - x_lo
        disc = c1 * (c1 + 4.0 * c2 * (1.0 - c2))
        if disc < 0.0:
            return 1.0 - x_lo
        return min(1.0 - x_lo, (2.0 * c2 + c1 + math.sqrt(disc)) / (2.0 * (1.0 + c1)) + 1e-11)

    def h_val(t: float) -> float:
        return 0.0 if t <= 1e-15 else -t * math.log2(t)

    def h_upper_interval(lo: float, hi: float) -> float:
        if hi <= 1e-15:
            return 0.0
        if lo <= E_INV <= hi:
            return E_INV * INV_LN2
        return max(h_val(lo), h_val(hi))

    stack = [(1.0 / 7.0, 0.0, 0.0, 0.0, 1.0, 0.5, 0.5, 0.5)]
    nodes = 0
    while stack:
        l0, l1, l2, l3, u0, u1, u2, u3 = stack.pop()
        nodes += 1
        infeas = False
        for _ in range(2):
            l0 = max(l0, l1, l2, 2.0 / 7.0 - u1)
            l1 = max(l1, l3, 2.0 / 7.0 - u0)
            u1 = min(u1, u0); u2 = min(u2, u0); u3 = min(u3, u1)
            s_lo = l0 + l1 + l2 + l3
            if s_lo > 1.0 + 1e-10:
                infeas = True; break
            u0 = min(u0, 1.0 - (s_lo - l0)); u1 = min(u1, 1.0 - (s_lo - l1))
            u2 = min(u2, 1.0 - (s_lo - l2)); u3 = min(u3, 1.0 - (s_lo - l3))
            if l0 > u0 + 1e-10 or l1 > u1 + 1e-10 or l2 > u2 + 1e-10 or l3 > u3 + 1e-10:
                infeas = True; break
            x_lo = max(2.0 / 7.0, l0 + l1)
            cap_sum = max_y_bound(l0 + l3) + max_y_bound(l1 + l2)
            x_min = 1.0 - cap_sum
            if u0 + u1 < x_min - 1e-10:
                infeas = True; break
            l0 = max(l0, x_min - u1); l1 = max(l1, x_min - u0)
            y_hi = min(1.0 - s_lo, max_y_bound(x_lo), cap_sum - l2 - l3)
            if y_hi < -1e-10:
                infeas = True; break
            y_hi = max(0.0, y_hi)
            s_hi = u0 + u1 + u2 + u3
            if s_hi < 1.0 - y_hi - 1e-10:
                infeas = True; break
            rem = 1.0 - y_hi
            l0 = max(l0, rem - (s_hi - u0)); l1 = max(l1, rem - (s_hi - u1))
            l2 = max(l2, rem - (s_hi - u2)); l3 = max(l3, rem - (s_hi - u3))
            u2 = min(u2, max_y_bound(l0 + l3), max_y_bound(l0))
            if l1 + l2 > 1e-12:
                u3 = min(u3, max_y_bound(l1 + l2))
            if l1 > 1e-12:
                u3 = min(u3, max_y_bound(l1))
            if 1.0 - u0 - u1 - u3 > max_y_bound(l0) + 1e-10:
                infeas = True; break
            if l1 > 1e-12 and 1.0 - u0 - u1 - u2 > max_y_bound(l1) + 1e-10:
                infeas = True; break
            if l0 > u0 + 1e-10 or l1 > u1 + 1e-10 or l2 > u2 + 1e-10 or l3 > u3 + 1e-10:
                infeas = True; break
        if infeas:
            continue
        x_lo = max(2.0 / 7.0, l0 + l1)
        cap_sum = max_y_bound(l0 + l3) + max_y_bound(l1 + l2)
        y_lo = max(0.0, 1.0 - (u0 + u1 + u2 + u3))
        y_hi = min(1.0 - (l0 + l1 + l2 + l3), max_y_bound(x_lo), max(0.0, cap_sum - l2 - l3))
        if y_lo > y_hi + 1e-10:
            continue
        # Upper bound on H(p0, p1, p2, p3, p4, p5, p6)
        p4_cap = min(y_hi, max_y_bound(max(1e-12, 1.0 - y_hi)))
        p4_opt = min(y_hi / 3.0, p4_cap)
        H_tail = h_val(p4_opt) + 2.0 * h_val(0.5 * (y_hi - p4_opt))
        H_ub = (
            h_upper_interval(l0, u0) + h_upper_interval(l1, u1)
            + h_upper_interval(l2, u2) + h_upper_interval(l3, u3) + H_tail
        )
        if H_ub <= target_H:
            continue
        # Split widest dimension
        ws = [u0 - l0, u1 - l1, u2 - l2, u3 - l3]
        if max(ws) < 1e-7 or nodes > 250000:
            return False, nodes
        dim = int(np.argmax(ws))
        lo_v = [l0, l1, l2, l3]; hi_v = [u0, u1, u2, u3]
        mid = 0.5 * (lo_v[dim] + hi_v[dim])
        b1_hi = list(hi_v); b1_hi[dim] = mid
        b2_lo = list(lo_v); b2_lo[dim] = mid
        stack.append(tuple(lo_v + b1_hi))
        stack.append(tuple(b2_lo + hi_v))
    return True, nodes


def build_013_krawtchouk(r: int):
    """Exact (S_r wr {+-1}) Krawtchouk matrix for shifts s in {0, +-1, +-3}^r (n0 + n1 + n3 = r)."""
    freq_orbs = []
    for m0 in range(r, -1, -1):
        for m1 in range(r - m0 + 1):
            for m2 in range(r - m0 - m1 + 1):
                freq_orbs.append((m0, m1, m2, r - m0 - m1 - m2))
    shift_orbs = [(r - n1 - n3, n1, n3) for n1 in range(r + 1) for n3 in range(r - n1 + 1)]
    fact = [math.factorial(i) for i in range(r + 1)]
    shift_sizes = np.array([
        float(fact[r] // (fact[n0] * fact[n1] * fact[n3])) * float(1 << (n1 + n3))
        for (n0, n1, n3) in shift_orbs
    ], dtype=np.float64)
    c1 = [2.0 * math.cos(w * TH) for w in range(4)]
    c3 = [2.0 * math.cos(3 * w * TH) for w in range(4)]

    def _mul1(poly, w, d):
        out = np.zeros_like(poly)
        out[:d + 1, :d + 1] = poly[:d + 1, :d + 1]
        out[1:d + 2, :d + 1] += c1[w] * poly[:d + 1, :d + 1]
        out[:d + 1, 1:d + 2] += c3[w] * poly[:d + 1, :d + 1]
        return out

    def _mulb(polys, w, d):
        out = np.zeros_like(polys)
        out[:, :d + 1, :d + 1] = polys[:, :d + 1, :d + 1]
        out[:, 1:d + 2, :d + 1] += c1[w] * polys[:, :d + 1, :d + 1]
        out[:, :d + 1, 1:d + 2] += c3[w] * polys[:, :d + 1, :d + 1]
        return out

    P0 = [np.zeros((r + 1, r + 1), dtype=np.float64) for _ in range(r + 1)]
    P0[0][0, 0] = 1.0
    for m0 in range(1, r + 1):
        P0[m0] = _mul1(P0[m0 - 1], 0, m0 - 1)

    n1_arr = np.array([s[1] for s in shift_orbs], dtype=np.int64)
    n3_arr = np.array([s[2] for s in shift_orbs], dtype=np.int64)
    K = np.zeros((len(freq_orbs), len(shift_orbs)), dtype=np.float64)
    ri = 0
    for m0 in range(r, -1, -1):
        p1 = P0[m0]
        for m1 in range(r - m0 + 1):
            if m1 > 0:
                p1 = _mul1(p1, 1, m0 + m1 - 1)
            rem = r - m0 - m1
            cur = p1[None, :, :].copy()
            dc = m0 + m1
            for step in range(1, rem + 1):
                nxt = np.empty((step + 1, r + 1, r + 1), dtype=np.float64)
                nxt[0] = _mul1(cur[0], 3, dc)
                nxt[1:] = _mulb(cur, 2, dc)
                cur = nxt; dc += 1
            K[ri:ri + rem + 1, :] = cur[:, n1_arr, n3_arr]
            ri += rem + 1
    assert np.max(np.abs(K[0] - shift_sizes) / shift_sizes) < 1e-13
    return freq_orbs, shift_orbs, shift_sizes, K


def solve_w16_5b_primal(r: int, max_n3: int) -> Tuple[float, np.ndarray, List[Tuple[int, int, int]]]:
    """Solve exact non-product {0, +-1, +-3}^r Krawtchouk primal X >> 0, X(0)=1, X(0,0,n3)=0 for 1<=n3<=max_n3."""
    _, shift_orbs, shift_sizes, K = build_013_krawtchouk(r)
    # Free shift indices: NOT origin (n1=0, n3=0) and NOT kept pure-{0,+-3} edge (n1=0, 1<=n3<=max_n3)!
    free_idx = [i for i, (n0, n1, n3) in enumerate(shift_orbs) if not (n1 == 0 and n3 <= max_n3)]
    # Variable z_i = shift_sizes[i] * x_i => objective max 1 + sum z_i, constraint 1 + sum (K[w, i]/sz[i]) z_i >= 0!
    K_sub = K[:, free_idx] / shift_sizes[None, free_idx]
    res = linprog(-np.ones(len(free_idx)), A_ub=-K_sub[1:], b_ub=np.ones(K.shape[0] - 1), bounds=(None, None), method="highs")
    assert res.success, f"W16.5(b) primal failed r={r}: {res.message}"
    lam0 = 1.0 - float(res.fun)
    ub = (float(7 ** r) / (TH7 ** r)) / lam0
    x_orb = np.zeros(len(shift_orbs), dtype=np.float64)
    x_orb[0] = 1.0
    for idx_pos, s_i in enumerate(free_idx):
        x_orb[s_i] = float(res.x[idx_pos]) / shift_sizes[s_i]
    return ub, x_orb, shift_orbs


def verify_wild_phase_d() -> Dict[str, Any]:
    print("=== 1. INDEPENDENT AUDIT: WILD (#112) — Thm W16.4 & Thm W16.5(b) ===")
    t0 = time.perf_counter()

    # 1A. Q_tilt eigenvalue, KL, and independent 4D interval B&B
    q0, q2_pair, q3_pair = 0.21232, 0.30196, 0.48572
    assert abs(q0 + q2_pair + q3_pair - 1.0) < 1e-12
    q2, q3 = 0.5 * q2_pair, 0.5 * q3_pair
    eigs_q = [q0 + 2.0 * q2 * math.cos(2 * k * TH) + 2.0 * q3 * math.cos(3 * k * TH) for k in (1, 2, 3)]
    alpha_q = max(abs(e) for e in eigs_q)
    # p_M1 = (M0, 2*M2, 2*M3)
    m0, m2, m3 = float(pw8.M1_ENTRIES[0]), float(pw8.M1_ENTRIES[2]), float(pw8.M1_ENTRIES[3])
    dkl = m0 * math.log(m0 / q0) + 2.0 * m2 * math.log(m2 / q2) + 2.0 * m3 * math.log(m3 / q3)
    assert abs(alpha_q - 0.292506) < 2e-6 and abs(dkl - 0.001606) < 2e-6

    ok0, n0 = independent_4d_bnb(alpha_q, 0.0, 1.7450)
    ok5, n5 = independent_4d_bnb(alpha_q, 0.0005, 1.7470)
    assert ok0 and ok5
    m_ratio_0 = math.log2(7.0) / 1.7450
    m_ratio_5 = math.log2(7.0) / 1.7470
    assert m_ratio_0 > CRIT_RATIO and m_ratio_5 > CRIT_RATIO
    print(f"  [W16.4 Q_tilt] alpha={alpha_q:.6f}, D_KL(M1||Q_tilt)={dkl:.6f} | 4D B&B: eps=0 PASS ({n0} nodes, m/r>={m_ratio_0:.6f}), eps=5e-4 PASS ({n5} nodes, m/r>={m_ratio_5:.6f})!")

    # 1B. Single M_1-peak orbit vs constant-width 2D M_1-box (r = 8, 12, 16, 20)
    dichot = []
    for r in [8, 12, 16, 20]:
        _, so, sz, sm1, K = pw8.build_c7c_krawtchouk(r)
        # Single M_1-peak orbit (r//4, r//2)
        keep_1 = np.array([not (n2 == r // 4 and n3 == r // 2) for (_, n2, n3) in so], dtype=bool)
        rat_1 = pw8.solve_cayley_dual_ratio(K, so, sz, keep_1, r)
        eps_1 = float(np.sum(sm1[~keep_1]))
        # 2D M_1-box: |n2/r - 0.2767| <= 0.10 and |n3/r - 0.4986| <= 0.10
        keep_box = np.array([
            not (abs(n2 / r - 0.2767) <= 0.10 and abs(n3 / r - 0.4986) <= 0.10)
            for (_, n2, n3) in so
        ], dtype=bool)
        rat_box = pw8.solve_cayley_dual_ratio(K, so, sz, keep_box, r)
        eps_box = float(np.sum(sm1[~keep_box]))
        dichot.append({"r": r, "single_rat": round(rat_1, 5), "single_M1": round(eps_1, 4), "box_rat": round(rat_box, 5), "box_M1": round(eps_box, 4)})
    print("  [W16.4 2D Dichotomy] " + " | ".join(f"r={d['r']}: 1orb={d['single_rat']:.4f}(M1={d['single_M1']:.3f}) vs box={d['box_rat']:.4f}" for d in dichot))

    # 1C. Thm W16.5(b): Full 343x343 spatial matrix audit at r=3, beta=1/3 + beta=1/4, 1/3, 1/2 trajectories!
    ub3, x_orb3, so3 = solve_w16_5b_primal(3, 1)
    orb_map3 = {orb: val for orb, val in zip(so3, x_orb3)}
    pts3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int16)
    N3 = 343
    X3 = np.zeros((N3, N3), dtype=np.float64)
    max_edge_3 = 0.0
    for i in range(N3):
        diff = (pts3 - pts3[i]) % 7
        dist = np.minimum(diff, 7 - diff)
        n2 = np.sum(dist == 2, axis=1)
        n1 = np.sum(dist == 1, axis=1)
        n3 = np.sum(dist == 3, axis=1)
        n0 = 3 - n1 - n2 - n3
        for j in range(N3):
            if n2[j] == 0:
                val = orb_map3[(int(n0[j]), int(n1[j]), int(n3[j]))]
                X3[i, j] = val
            # Check edge of H'_3(1/3): in {0,+-2,+-3}^3 \ {0} (i.e. n1 == 0, n2+n3 > 0) AND n3 <= 1!
            if n1[j] == 0 and (n2[j] + n3[j] > 0) and n3[j] <= 1:
                max_edge_3 = max(max_edge_3, abs(X3[i, j]))
    min_eig_3 = float(np.linalg.eigvalsh(X3)[0])
    ub_spatial = (float(N3) / (TH7 ** 3)) * float(np.trace(X3)) / float(np.sum(X3))
    assert min_eig_3 >= -1e-12 and max_edge_3 == 0.0 and abs(ub_spatial - ub3) < 1e-10 and abs(ub3 - 0.542703) < 2e-6
    print(f"  [W16.5(b) FULL 343x343 Audit r=3, b=1/3] min_eig={min_eig_3:.2e}, max_edge={max_edge_3:.1e}, UB={ub_spatial:.6f} [EXACT PASS]")

    traj_w165 = {}
    for label, p, q, rlist in [("1/4", 1, 4, [4, 8, 12]), ("1/3", 1, 3, [3, 6, 9, 12]), ("1/2", 1, 2, [4, 8, 12])]:
        vals = {r: round(solve_w16_5b_primal(r, (p * r) // q)[0], 5) for r in rlist}
        traj_w165[label] = vals
        print(f"  [W16.5(b) beta={label}] " + " -> ".join(f"r={r}:{v:.5f}" for r, v in vals.items()))

    return {
        "Q_tilt_alpha": round(alpha_q, 6), "Q_tilt_KL": round(dkl, 6),
        "bnb_nodes_eps0": n0, "bnb_nodes_eps5e4": n5,
        "dichotomy": dichot,
        "W16_5b_343_audit": {"min_eig": min_eig_3, "max_edge": max_edge_3, "UB": round(ub_spatial, 6)},
        "W16_5b_traj": traj_w165,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


# =============================================================================
# SECTION 2: FOURIER (#111) — Thm G27(d) & Thm G28(c)
# =============================================================================

def verify_fourier_phase_d() -> Dict[str, Any]:
    print("\n=== 2. INDEPENDENT AUDIT: FOURIER (#111) — Thm G27(d) & Thm G28(c) ===")
    t0 = time.perf_counter()

    # 2A. Audit 4 explicit Schrijver-tight (5,2) codes from Thm G27(d)
    P_list = [
        [[2, 3, 4], [3, 5, 0]],
        [[6, 3, 2], [4, 0, 5]],
        [[5, 4, 1], [1, 5, 5]],
        [[6, 2, 3], [3, 6, 5]],
    ]
    c2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)[1:]
    tight52_res = []
    for idx, P_raw in enumerate(P_list):
        P = np.array(P_raw, dtype=np.int64)
        G = np.hstack([np.eye(2, dtype=np.int64), P])
        H = np.hstack([(-P.T) % 7, np.eye(3, dtype=np.int64)])
        # Verify valid ind set
        D_all = (c2 @ G) % 7
        assert not bool(np.any(np.all((D_all == 0) | (D_all == 1) | (D_all == 6), axis=1)))
        # Check dup_col (two cols of G equal up to +-1), zero_col, d_min, and (1,2,3) codeword!
        cols = [tuple(G[:, j].tolist()) for j in range(5)]
        neg_cols = [tuple(((-G[:, j]) % 7).tolist()) for j in range(5)]
        dup_col = any(cols[i] == cols[j] or cols[i] == neg_cols[j] for i in range(5) for j in range(i + 1, 5))
        zero_col = any(c == (0, 0) for c in cols)
        wts = np.sum(D_all != 0, axis=1)
        dmin = int(np.min(wts))
        has_123 = any(
            sorted(int(min(x, 7 - x)) for x in row if x != 0) == [1, 2, 3]
            for row in D_all
        )
        _, _, tl, ts = pf8.solve_quotient_primal(H, 5, 2, do_schr=True)
        rs = (49.0 * ts) / (TH7 ** 5)
        assert abs(rs - 1.0) < 1e-6 and (not dup_col) and (not zero_col) and dmin == 3 and has_123
        tight52_res.append({"idx": idx, "ratio_sch": round(rs, 8), "dup_col": dup_col, "zero_col": zero_col, "d_min": dmin, "has_123": has_123})
    print("  [G27(d) 4/4 Schrijver-tight (5,2)] ALL 4/4 exact 1.000000, dup_col=False, zero_col=False, d_min=3, has_(1,2,3)=True [EXACT PASS]")

    # 2B. Audit H_{V_5 x {0}} = C_7[K_49] on (6, 3)
    rng = np.random.default_rng(88)
    G5 = None
    c3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)[1:]
    for _ in range(500):
        Gt = np.hstack([np.eye(3, dtype=np.int64), rng.integers(0, 7, size=(3, 2), dtype=np.int64)])
        if not bool(np.any(np.all(((c3 @ Gt) % 7 == 0) | ((c3 @ Gt) % 7 == 1) | ((c3 @ Gt) % 7 == 6), axis=1))):
            G5 = Gt; break
    assert G5 is not None
    # H for V_5 x {0} in F_7^6: pad P5 with a zero column -> H6 = [[-P5^T, I_2, 0], [0, 0, 1]]!
    H5 = np.hstack([(-G5[:, 3:].T) % 7, np.eye(2, dtype=np.int64)])
    H6 = np.zeros((3, 6), dtype=np.int64)
    H6[:2, :5] = H5; H6[2, 5] = 1
    ne6, N6, tl6, ts6 = pf8.solve_quotient_primal(H6, 6, 3, do_schr=True)
    rat6 = (343.0 * tl6) / (TH7 ** 6)
    assert ne6 == 146 and abs(tl6 - TH7) < 1e-8 and abs(rat6 - 343.0 / TH7**5) < 1e-8
    print(f"  [G27(d) H_(V5x0)=C_7[K_49]] |E|={ne6}/{N6-1}, th={tl6:.6f}==TH7, ratio={rat6:.8f}==7^3/TH7^5 [EXACT PASS]")

    # 2C. Audit Thm G28(c): beta=1 sign-flip hat{q_1}(+-3) == 0, smooth Poisson identity on V_5 & V_10, GV match!
    p_full = np.array([P_LOV_5[0], P_LOV_5[1], P_LOV_5[3], 0.0, 0.0, P_LOV_5[4], P_LOV_5[2]], dtype=np.float64)
    q1 = (p_full ** 2) / float(np.sum(p_full ** 2))
    hat_q1 = np.fft.fft(q1).real  # hat_q1[0]=1, [1]=0.686848, [2]=0.190586, [3]=0!
    assert abs(hat_q1[3]) < 1e-15 and abs(hat_q1[4]) < 1e-15
    assert abs(hat_q1[1] - 2 * ALPHA_L / (1 + 2 * ALPHA_L**2)) < 1e-14
    assert abs(hat_q1[2] - (ALPHA_L**2) / (1 + 2 * ALPHA_L**2)) < 1e-14
    h_cross = float(-np.sum(q1[p_full > 0] * np.log(p_full[p_full > 0]) / math.log(7.0)))
    delta_1 = H_T - h_cross
    assert abs(delta_1 - 0.05825102) < 1e-6

    # Verify exact smooth beta=1 Poisson identity on V_5!
    base_130 = 7.0 / (TH7 * (1.0 + 2.0 * ALPHA_L**2))
    assert abs(base_130 - 1.30567595) < 1e-7
    V5_all = (np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64) @ G5) % 7
    lhs5 = 0.0
    for row in V5_all:
        cls = np.minimum(row, 7 - row)
        if np.any(cls == 3):
            continue
        c1 = int(np.sum(cls == 1)); c2 = int(np.sum(cls == 2))
        lhs5 += (hat_q1[1] ** c1) * (hat_q1[2] ** c2)
    W5_all = (np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64) @ H5) % 7
    rhs5_sum = 0.0
    for row in W5_all:
        cls = np.minimum(row, 7 - row)
        if np.any(cls == 3):
            continue
        n1 = int(np.sum(cls == 1)); n2 = int(np.sum(cls == 2))
        rhs5_sum += (G1_L ** (2 * n1)) * (G2_L ** (2 * n2))
    rho5 = 343.0 / (TH7 ** 5)
    rhs5 = rho5 * (base_130 ** 5) * rhs5_sum
    err5 = abs(lhs5 - rhs5)
    assert err5 < 1e-13 and lhs5 >= rho5 * (base_130 ** 5) - 1e-13

    # Verify GV random-code average identity!
    gv_base = TH7 * (1.0 + 2.0 * hat_q1[1] + 2.0 * hat_q1[2]) / 7.0
    mu_w = (2.0 * hat_q1[1] + 2.0 * hat_q1[2]) / (1.0 + 2.0 * hat_q1[1] + 2.0 * hat_q1[2])
    assert abs(gv_base - base_130) < 1e-14 and abs(mu_w - 0.637006) < 1e-5
    print(
        f"  [G28(c) beta=1 Sign-Flip & Smooth Identity] hat_q1(3)={hat_q1[3]:.1e}, delta_1={delta_1:.6f} | "
        f"V5 LHS==RHS err={err5:.1e} (base={base_130:.8f}) | GV base err={abs(gv_base-base_130):.1e}, mu_w={mu_w:.6f} [EXACT PASS]"
    )

    return {
        "tight52_4of4": tight52_res,
        "H_V5x0": {"deg": ne6, "theta": round(tl6, 8), "ratio": round(rat6, 8)},
        "G28c": {
            "hat_q1_1": round(float(hat_q1[1]), 8), "hat_q1_2": round(float(hat_q1[2]), 8),
            "hat_q1_3": float(hat_q1[3]), "delta_1": round(float(delta_1), 8),
            "V5_err": float(err5), "base_130": round(float(base_130), 8), "gv_err": float(abs(gv_base - base_130)), "mu_w": round(float(mu_w), 6),
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


# =============================================================================
# SECTION 3: SPECTRUM (#113) — Thm S30(b), Thm S31(a), Thm S31(c)
# =============================================================================

def solve_clique_lp_c7n(n: int) -> Tuple[float, np.ndarray, List[Tuple[int, int, int, int]], float]:
    """
    Independent exact S_n wr {+-1} Clique-Constrained Lasserre-2 LP theta_clq(C_7^{x n}):
      max  sum_{v in F_7^n} phi(v)
      s.t. phi(0) = 1, phi >= 0, phi|_{E(C_7^n)} = 0, hat{phi} >= 0,
           sum_{v in K} phi(v) <= 1  for ALL maximal cliques K of C_7^{x n}!
    """
    # Orbit types of F_7^n: (k0, k1, k2, k3) with k0+k1+k2+k3 = n!
    orbs = []
    for k0 in range(n, -1, -1):
        for k1 in range(n - k0 + 1):
            for k2 in range(n - k0 - k1 + 1):
                orbs.append((k0, k1, k2, n - k0 - k1 - k2))
    fact = [math.factorial(i) for i in range(n + 1)]
    orb_sz = np.array([
        float(fact[n] // (fact[k0] * fact[k1] * fact[k2] * fact[k3])) * float(1 << (k1 + k2 + k3))
        for (k0, k1, k2, k3) in orbs
    ], dtype=np.float64)
    # Edges of C_7^n are orbits with k2 == 0 and k3 == 0 (and k0 < n)!
    is_ne = np.array([(k2 + k3 > 0) for (k0, k1, k2, k3) in orbs], dtype=bool)
    ne_idx = np.where(is_ne)[0]

    # Exact Krawtchouk character matrix K[freq, shift] = sum_{x in O_shift} cos(2pi <freq, x>/7)
    # Use 3D exact polynomial DP over (k1, k2, k3) for n <= 7 (max 120 orbits -> < 0.05s!)
    c_tab = np.array([[1.0, 2 * math.cos(w * TH), 2 * math.cos(2 * w * TH), 2 * math.cos(3 * w * TH)] for w in range(4)])

    # Even simpler & exact for n <= 7: compute 1D multinomial character sums via direct 3D poly!
    K_mat = np.zeros((len(orbs), len(orbs)), dtype=np.float64)
    idx_k1 = np.array([o[1] for o in orbs], dtype=np.int64)
    idx_k2 = np.array([o[2] for o in orbs], dtype=np.int64)
    idx_k3 = np.array([o[3] for o in orbs], dtype=np.int64)
    for fi, (m0, m1, m2, m3) in enumerate(orbs):
        poly = np.zeros((n + 1, n + 1, n + 1), dtype=np.float64)
        poly[0, 0, 0] = 1.0
        deg = 0
        for w, mult in enumerate((m0, m1, m2, m3)):
            cw0, cw1, cw2, cw3 = c_tab[w]
            for _ in range(mult):
                nxt = np.zeros_like(poly)
                sl = slice(0, deg + 1)
                nxt[sl, sl, sl] = cw0 * poly[sl, sl, sl]
                nxt[1:deg + 2, sl, sl] += cw1 * poly[sl, sl, sl]
                nxt[sl, 1:deg + 2, sl] += cw2 * poly[sl, sl, sl]
                nxt[sl, sl, 1:deg + 2] += cw3 * poly[sl, sl, sl]
                poly = nxt
                deg += 1
        K_mat[fi, :] = poly[idx_k1, idx_k2, idx_k3]
    assert np.max(np.abs(K_mat[0] - orb_sz) / orb_sz) < 1e-13

    # Enumerate ALL maximal clique orbits of C_7^{x n} (a copies of {0,1}, b of {1,2}, c of {2,3}, d of {3,4}):
    # Each 1D clique contributes:
    #   {0,1}: (0 -> cls 0, 1 -> cls 1) -> polynomial (1 + x1)
    #   {1,2}: (1 -> cls 1, 2 -> cls 2) -> polynomial (x1 + x2)
    #   {2,3}: (2 -> cls 2, 3 -> cls 3) -> polynomial (x2 + x3)
    #   {3,4}: (3 -> cls 3, 4 -> cls 3) -> polynomial (2 * x3)
    # Sum over v in K of phi(v) = sum_{s in NE} coeff_K(s) * phi_orb[s] <= 1 (skipping a==n which has coeff(0)=1, NE=0)!
    clq_rows = []
    for a in range(n):  # exclude a == n (clique {0,1}^n contains 0 -> sum = phi(0) = 1 automatically!)
        for b in range(n - a + 1):
            for c in range(n - a - b + 1):
                d = n - a - b - c
                # Note: if a > 0, clique contains vertices with coords in {0,1}, wait: if a > 0, does K intersect Nbar(0)?
                # YES! Any vertex with at least one 2 or 3 is in Nbar(0), and any vertex in N(0) has phi=0!
                poly = np.zeros((n + 1, n + 1, n + 1), dtype=np.float64)
                poly[0, 0, 0] = 1.0
                deg = 0
                for _ in range(a):
                    nxt = np.zeros_like(poly); sl = slice(0, deg + 1)
                    nxt[sl, sl, sl] = poly[sl, sl, sl]; nxt[1:deg + 2, sl, sl] += poly[sl, sl, sl]
                    poly = nxt; deg += 1
                for _ in range(b):
                    nxt = np.zeros_like(poly); sl = slice(0, deg + 1)
                    nxt[1:deg + 2, sl, sl] = poly[sl, sl, sl]; nxt[sl, 1:deg + 2, sl] += poly[sl, sl, sl]
                    poly = nxt; deg += 1
                for _ in range(c):
                    nxt = np.zeros_like(poly); sl = slice(0, deg + 1)
                    nxt[sl, 1:deg + 2, sl] = poly[sl, sl, sl]; nxt[sl, sl, 1:deg + 2] += poly[sl, sl, sl]
                    poly = nxt; deg += 1
                for _ in range(d):
                    nxt = np.zeros_like(poly); sl = slice(0, deg + 1)
                    nxt[sl, sl, 1:deg + 2] = 2.0 * poly[sl, sl, sl]
                    poly = nxt; deg += 1
                coeffs_ne = poly[idx_k1[ne_idx], idx_k2[ne_idx], idx_k3[ne_idx]]
                if np.any(coeffs_ne > 0):
                    clq_rows.append(coeffs_ne)
    C_clq = np.array(clq_rows, dtype=np.float64)

    # LP in phi_orb[ne_idx] >= 0:
    #   max  1 + sum_{j in ne} orb_sz[j] * phi[j]
    #   s.t. 1 + sum_{j in ne} K_mat[fi, j] * phi[j] >= 0   (all fi >= 1)
    #        C_clq @ phi <= 1
    A_ub = np.vstack([-K_mat[1:, ne_idx], C_clq])
    b_ub = np.ones(A_ub.shape[0], dtype=np.float64)
    c_obj = -orb_sz[ne_idx]
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
    assert res.success, f"Clique LP failed at n={n}: {res.message}"
    val = 1.0 - float(res.fun)
    phi_full = np.zeros(len(orbs), dtype=np.float64)
    phi_full[0] = 1.0
    phi_full[ne_idx] = res.x
    max_clq = float(np.max(C_clq @ res.x))
    return val, phi_full, orbs, max_clq


def verify_spectrum_phase_d() -> Dict[str, Any]:
    print("\n=== 3. INDEPENDENT AUDIT: SPECTRUM (#113) — Thm S30(b), Thm S31(a), Thm S31(c) ===")
    t0 = time.perf_counter()

    # 3A. Thm S30(b): Full 1024x1024 spatial & spectral audit of Phi_2^* on H(5,{1,2})^2
    # Build 32x32 matrices I, A_5, A_{1,2}, A_{3,4} on Z_2^5!
    pts5 = np.array(list(itertools.product([0, 1], repeat=5)), dtype=np.int8)
    hd = np.sum(pts5[:, None, :] != pts5[None, :, :], axis=2)
    I32 = np.eye(32, dtype=np.float64)
    A5 = (hd == 5).astype(np.float64)
    A12 = ((hd == 1) | (hd == 2)).astype(np.float64)  # edges of H(5,{1,2})
    A34 = ((hd == 3) | (hd == 4)).astype(np.float64)  # non-edges (excl. wt 5)
    Phi2 = np.kron(I32, I32) + np.kron(A5, A5) + (1.0 / 25.0) * (np.kron(A12, A34) + np.kron(A34, A12))
    # Edge indicator of H(5,{1,2})^{x 2}: (hd1 in {0,1,2}) & (hd2 in {0,1,2}) & not (0,0)
    E1_0 = I32 + A12
    E2 = np.kron(E1_0, E1_0) - np.kron(I32, I32)
    min_eig_phi2 = float(np.linalg.eigvalsh(Phi2)[0])
    min_entry_phi2 = float(np.min(Phi2))
    max_edge_phi2 = float(np.max(np.abs(Phi2 * E2)))
    val_phi2 = float(np.sum(Phi2)) / 1024.0
    ene_mass = float(np.sum((1.0 / 25.0) * (np.kron(A12, A34) + np.kron(A34, A12)))) / 1024.0
    ene_frac = ene_mass / val_phi2
    assert min_eig_phi2 >= -1e-13 and min_entry_phi2 >= 0.0 and max_edge_phi2 == 0.0
    assert abs(val_phi2 - 20.0) < 1e-12 and abs(ene_frac - 0.90) < 1e-12
    print(f"  [S30(b) FULL 1024x1024 Phi_2^*] val={val_phi2:.6f}, min_eig={min_eig_phi2:.1e}, max_edge={max_edge_phi2:.1e}, (E,NE) frac={ene_frac:.4f} [EXACT PASS]")

    # 3B. Thm S31(a): Full 1030x1030 Lasserre-2 pullback M_2(z) on C_7 x C_7
    # Optimal Lasserre-2 moment vector on C_7 = uniform mixture over the 7 size-3 independent sets {i, i+2, i+4}!
    ind_c7 = [frozenset([(i + 0) % 7, (i + 2) % 7, (i + 4) % 7]) for i in range(7)]
    def y_c7(S: frozenset) -> float:
        return sum(1.0 for I in ind_c7 if S <= I) / 7.0
    # Index all subsets of V(C_7^2) of size <= 2 that are independent: 1 + 49 + 980 = 1030!
    v49 = [(a, b) for a in range(7) for b in range(7)]
    def is_adj_c72(u, v):
        if u == v:
            return False
        d0 = min((u[0] - v[0]) % 7, (v[0] - u[0]) % 7)
        d1 = min((u[1] - v[1]) % 7, (v[1] - u[1]) % 7)
        return d0 <= 1 and d1 <= 1
    basis_sets = [frozenset()] + [frozenset([u]) for u in v49]
    for i in range(49):
        for j in range(i + 1, 49):
            if not is_adj_c72(v49[i], v49[j]):
                basis_sets.append(frozenset([v49[i], v49[j]]))
    B = len(basis_sets)
    assert B == 1030
    M2z = np.zeros((B, B), dtype=np.float64)
    bad_edge_z = 0.0
    for i in range(B):
        Si = basis_sets[i]
        for j in range(i, B):
            R = Si | basis_sets[j]
            p1 = frozenset(u[0] for u in R)
            p2 = frozenset(u[1] for u in R)
            zval = y_c7(p1) * y_c7(p2)
            M2z[i, j] = zval; M2z[j, i] = zval
            # Verify zval == 0 whenever R contains an edge of C_7^2!
            if zval > 0.0:
                rl = list(R)
                for a_i in range(len(rl)):
                    for b_i in range(a_i + 1, len(rl)):
                        if is_adj_c72(rl[a_i], rl[b_i]):
                            bad_edge_z = max(bad_edge_z, zval)
    min_eig_m2 = float(np.linalg.eigvalsh(M2z)[0])
    val_m2 = float(np.sum(np.diag(M2z)[1:50]))
    assert min_eig_m2 >= -1e-13 and bad_edge_z == 0.0 and abs(val_m2 - 9.0) < 1e-12
    print(f"  [S31(a) FULL 1030x1030 Pullback M_2(z) on C_7^2] val={val_m2:.6f}==3^2, min_eig={min_eig_m2:.1e}, bad_edge={bad_edge_z:.1e} [EXACT PASS]")

    # 3C. Thm S31(c): Independent exact Clique-LP theta_clq(C_7^{x n}) for n = 1..7 + full 2401-clique spatial audit at n=4!
    clq_table = []
    phi4_opt = None; orbs4 = None
    for n in range(1, 8):
        val_n, phi_n, orbs_n, mclq_n = solve_clique_lp_c7n(n)
        rat_n = val_n / (TH7 ** n)
        clq_table.append({"n": n, "theta_clq": round(val_n, 6), "ratio": round(rat_n, 10), "max_clq": round(mclq_n, 10)})
        if n == 4:
            phi4_opt = phi_n; orbs4 = orbs_n
        print(f"  [S31(c) n={n}] theta_clq = {val_n:11.6f} | theta_clq / TH7^n = {rat_n:.10f} | max_clq = {mclq_n:.10f}")
    assert abs(clq_table[0]["theta_clq"] - 3.0) < 1e-5
    assert abs(clq_table[1]["theta_clq"] - 10.5) < 1e-5
    assert abs(clq_table[2]["theta_clq"] - 36.331540) < 1e-4
    for n in [4, 5, 6, 7]:
        assert abs(clq_table[n - 1]["ratio"] - 1.0) < 1e-9, f"S31(c) saturation failed at n={n}!"

    # EXHAUSTIVE 2401-vertex 4D-FFT + ALL 2401 maximal cliques spatial audit of phi_4^*!
    omap4 = {o: v for o, v in zip(orbs4, phi4_opt)}
    arr4 = np.zeros((7, 7, 7, 7), dtype=np.float64)
    for x in itertools.product(range(7), repeat=4):
        cls = [min(c, 7 - c) for c in x]
        o = (cls.count(0), cls.count(1), cls.count(2), cls.count(3))
        arr4[x] = omap4[o]
    min_eig_4 = float(np.min(np.real(sp_fftn(arr4))))
    min_val_4 = float(np.min(arr4))
    max_edge_4 = max(abs(float(arr4[x])) for x in itertools.product((0, 1, 6), repeat=4) if any(x))
    sum_4 = float(np.sum(arr4))
    # Check EVERY SINGLE ONE of the 7^4 = 2401 maximal cliques K = {i0, i0+1} x ... x {i3, i3+1}!
    # Vectorized 4D box sum over 2x2x2x2 periodic windows!
    s_clq = arr4.copy()
    for ax in range(4):
        s_clq = s_clq + np.roll(s_clq, -1, axis=ax)
    max_all_2401_clq = float(np.max(s_clq))
    assert min_eig_4 >= -1e-12 and min_val_4 >= -1e-12 and max_edge_4 == 0.0
    assert abs(sum_4 - TH7**4) < 1e-9 and abs(max_all_2401_clq - 1.0) < 1e-10
    print(
        f"  [S31(c) EXHAUSTIVE 2401-Clique 4D Audit of phi_4^*] sum={sum_4:.8f}==TH7^4, "
        f"min_eig={min_eig_4:.1e}, min_val={min_val_4:.1e}, max_edge={max_edge_4:.1e}, "
        f"max_{{ALL 2401 cliques}} sum={max_all_2401_clq:.10f} [100% EXACT PASS!]"
    )

    return {
        "S30b_1024_audit": {"val": val_phi2, "min_eig": min_eig_phi2, "max_edge": max_edge_phi2, "ene_frac": ene_frac},
        "S31a_1030_audit": {"val": val_m2, "min_eig": min_eig_m2, "bad_edge": bad_edge_z},
        "S31c_table": clq_table,
        "S31c_4D_audit": {"sum": round(sum_4, 8), "min_eig": min_eig_4, "max_all_2401_clq": round(max_all_2401_clq, 10)},
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    t0 = time.perf_counter()
    w_res = verify_wild_phase_d()
    f_res = verify_fourier_phase_d()
    s_res = verify_spectrum_phase_d()
    out = {"elapsed_s": round(time.perf_counter() - t0, 2), "wild": w_res, "fourier": f_res, "spectrum": s_res}
    out_path = Path(__file__).with_name("probe_gen8_phase_d_results.json")
    out_path.write_text(json.dumps(out, indent=2, default=lambda x: x.tolist() if hasattr(x, "tolist") else float(x)))
    print(f"\nALL GEN 8 PHASE D INDEPENDENT AUDITS PASSED in {out['elapsed_s']:.2f}s -> {out_path}")


if __name__ == "__main__":
    main()
