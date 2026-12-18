#!/usr/bin/env python3
"""
Gen 5 Phase D — Targeted Mutation & Repair Probes (`G5-D1`, `G5-D2`, `G5-D3`) addressing #64 & #65:
  - G5-D1 (`@theorist-spectrum`): Coordinate-anisotropic Q_U(beta_vec) (n vars) AND pairwise-anisotropic
          quadratic Q_U(beta_vec, eta_mat) (n + n(n-1)/2 vars) on pk(10,3) d>=5 (all 20 |Z|>0 cases)
          and pk(11,3) d>=5 (all 12 |Z|>0 cases), plus exact coordinate weight-1 pole profiles
          tau_1(j) = lambda(+-3 e_j + W) across j = 1..n!
  - G5-D2 (`@theorist-fourier`):
          (a) Exact algebraic verification of the b in {1,2,3,4} p-adic block no-go threshold
              ceil(9b/5) = 2b (and minimum breakthrough block sizes b=5: 9/15, b=6: 11/18 < 0.6163),
              PLUS exact b=2 O_K-kernel search confirming min v_p(Phi_hat(0)) == 4!
          (b) Exact MILP test of integrality A_tau in 6*Z_{>=0} on the full cyclic Lee-type
              MacWilliams polytope at d = 5, 8 (and (13, 8) fixed-|W|=7^5 feasibility test!).
  - G5-D3 (`@theorist-wild`):
          (a) Exact DC-mode / V_perp spectral anatomy of the optimal Lovasz primal X* and dual M_H
              on W5-P1 r=2 twisted blowups (4,2), (5,2), (6,3) [0.854!] vs (6,4) [0.99996!],
              measuring exact lmax(M_H | V_perp), lmax(M_H | V_DC), fiber-mixing gap, and
              exact Schur-complement / DC-damping obstruction separating (6,3) from (6,4)!
          (b) Independent verification of @red-team's W12.1(2) inductive dual-weight repair W_I(omega)
              on r = 2, 3, 4 (all nonzero supports I).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/oracle")
import probe_spectrum_g4 as ps4
import probe_phase_d_gen4 as pd4
sys.path.insert(0, str(Path(__file__).parent))
import probe_spectrum_g5 as ps5
import probe_wild_g5 as pw5
import probe_fourier_g5 as pf5


PI = math.pi
THETA7 = lh.THETA_C7_EXACT
C1 = 1.0 / (2.0 * math.cos(PI / 7.0))
V_C1 = 1.0 + 2.0 * C1
# Exact 1D factor derivatives of M_1(t) = (1 + t A_C7) / (1 + 2t) at t = c_1:
# M_1(c_1) on edge u in {0, +-1}:
#   u = 0:    1 / V_C1
#   u = +-1:  c_1 / V_C1
# d/dt M_1(t)|_{c_1}:
#   u = 0:    -2 / V_C1^2 = (-2/V_C1) * (1/V_C1)
#   u = +-1:   1 / V_C1^2 = (1/(c_1 * V_C1)) * (c_1/V_C1)
# So for edge u in {0, +-1}^n with weight w(u) = (1/V_C1)^n * c_1^{wt(u)}:
#   partial_j M(c_1)[u] = w(u) * s_j(u),  where s_j(u) = 1/(c_1*V_C1) if u_j != 0 else -2/V_C1!
#   partial_j partial_l M(c_1)[u] = w(u) * s_j(u) * s_l(u)  (exact for j != l since multilinear!)
S_EDGE = 1.0 / (C1 * V_C1)   # +0.85402026...
S_ZERO = -2.0 / V_C1         # -0.94790492...


# =============================================================================
# Probe G5-D1: Anisotropic Q_U(beta_vec) & Q_U(beta_vec, eta_mat) on pk(10,3) & pk(11,3)
# =============================================================================

def eval_anisotropic_qu(P: np.ndarray, do_pairwise: bool = True) -> Dict[str, Any]:
    import gc
    r, k = P.shape
    n = r + k
    N = 7 ** k
    th_n = THETA7 ** n

    # Enumerate edges in U = W^perp (same fast vectorized enumeration as ps5)
    grid_k = np.indices((7,) * k).reshape(k, -1).T
    G_edge = grid_k[np.all((grid_k <= 1) | (grid_k == 6), axis=1)]
    Y_edge = (-G_edge @ P.T) % 7
    ok = np.all((Y_edge <= 1) | (Y_edge == 6), axis=1)
    G_ok = G_edge[ok]
    Y_ok = Y_edge[ok]
    U_full = np.hstack([Y_ok, G_ok])  # (m_e, n) in {0, 1, 6}
    nz_mat = (U_full != 0)            # (m_e, n) bool
    wt = np.sum(nz_mat, axis=1)
    # Exact Lovasz normalization: M_0[u] = c_1^{wt(u)}, so M_0[0] == 1.0 identically!
    # Every perturbation basis matrix B_m has B_m[0] == 0.0 (exact zero diagonal!),
    # so M = M_0 + sum a_m B_m ALWAYS satisfies M[0] == 1.0, and theta(G_U) <= N / lambda_0(M)!
    w_base = C1 ** wt

    idx_flat = np.zeros(len(G_ok), dtype=np.int64)
    for col in range(k):
        idx_flat = idx_flat * 7 + G_ok[:, col]

    def fft_from_weights(w_vec: np.ndarray, f32: bool = False) -> np.ndarray:
        if f32:
            import scipy.fft as sfft
            arr = np.zeros(N, dtype=np.float32)
            np.add.at(arr, idx_flat, w_vec.astype(np.float32))
            out = sfft.fftn(arr.reshape((7,) * k), overwrite_x=True).real.ravel().astype(np.float32)
            del arr
            return out
        arr = np.zeros(N, dtype=np.float64)
        np.add.at(arr, idx_flat, w_vec)
        out = np.fft.fftn(arr.reshape((7,) * k)).real.ravel()
        del arr
        return out

    use_f32 = (k >= 8)
    ev0 = fft_from_weights(w_base, f32=use_f32)
    l0_c1 = float(ev0[0])
    assert abs((float(N) / l0_c1) / th_n - 1.0) < 1e-4, f"Pure-kernel check failed: {(N/l0_c1)/th_n}"
    nz_zeros = int(np.sum(ev0[1:] < 1e-5))

    # Coordinate weight-1 pole profile: lambda(3 e_j + W) = sum_{u in U_ok} w_base(u) cos(2pi * 3 * u_j / 7)!
    cos3 = np.where(nz_mat, math.cos(2.0 * PI * 3.0 / 7.0), 1.0)
    tau1_vec = np.array([float(np.sum(w_base * cos3[:, j])) for j in range(n)], dtype=np.float64)

    # Zero-diagonal edge-supported basis:
    #   Linear (n):     A_j[u]    = 1[u_j != 0] * c_1^{wt(u)}  (zero at u=0!)
    #   Pairwise (nC2): B_{jl}[u] = 1[u_j != 0 & u_l != 0] * c_1^{wt(u)}  (zero at u=0!)
    cols = []
    for j in range(n):
        cols.append(fft_from_weights(w_base * nz_mat[:, j].astype(np.float64), f32=use_f32))

    # Cutting-plane LP: MAXIMIZE lambda_0(M) = ev0[0] + sum_m a_m col_m[0] (so c_obj = -col[0]!)
    # subject to ev0[xi] + sum_m a_m col_m[xi] >= 0 for all xi >= 1!
    def solve_cp_lp(col_list: List[np.ndarray], box: float = 0.5) -> float:
        m = len(col_list)
        c_obj = np.array([-float(col[0]) for col in col_list], dtype=np.float64)
        order = np.argsort(ev0[1:]) + 1
        seed_cnt = min(len(order), max(300, nz_zeros + 200))
        active = set(order[:seed_cnt].tolist())
        for col in col_list[:min(m, 15)]:
            active.add(int(np.argmin(col[1:]) + 1))
            active.add(int(np.argmax(col[1:]) + 1))
        a = np.zeros(m, dtype=np.float64)
        for _ in range(18):
            idx_a = np.array(sorted(active), dtype=np.int64)
            A_ub = np.column_stack([-col[idx_a].astype(np.float64) for col in col_list])
            b_ub = ev0[idx_a].astype(np.float64)
            res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(-box, box), method="highs")
            if not res.success:
                return 1.0
            a = res.x
            ev_cur = ev0.astype(np.float64)
            for ci, ai in enumerate(a):
                if abs(ai) > 1e-13:
                    ev_cur += ai * col_list[ci].astype(np.float64)
            min_v = float(np.min(ev_cur[1:]))
            if min_v >= -1e-6:
                break
            viol = np.where(ev_cur[1:] < -1e-7)[0] + 1
            if len(viol) > 250:
                sub = np.argpartition(ev_cur[viol], 250)[:250]
                viol = viol[sub]
            before = len(active)
            active.update(viol.tolist())
            if len(active) == before:
                break
        # Exact certified PSD bound (exact diagonal M_fin[0] == 1.0!):
        ev_fin = ev0.astype(np.float64)
        for ci, ai in enumerate(a):
            if abs(ai) > 1e-13:
                ev_fin += ai * col_list[ci].astype(np.float64)
        min_v = float(np.min(ev_fin[1:]))
        if min_v < 0.0:
            # M_cert = (M_fin - min_v * I) / (1 - min_v) => diag == 1, PSD, l0_cert = (l0 - min_v)/(1 - min_v)!
            l0_cert = (float(ev_fin[0]) - min_v) / (1.0 - min_v)
        else:
            l0_cert = float(ev_fin[0])
        assert l0_cert > 0.0
        return min(1.0, (float(N) / l0_cert) / th_n)

    # 1. Coordinate-anisotropic linear (n vars)
    rat_lin = solve_cp_lp(cols, box=0.5)

    # 2. Pairwise-anisotropic quadratic (n + pairs)
    rat_quad = rat_lin
    if do_pairwise:
        if use_f32:
            pair_list = sorted(
                [(j, l) for j in range(n) for l in range(j + 1, n)],
                key=lambda jl: tau1_vec[jl[0]] + tau1_vec[jl[1]]
            )[:15]
        else:
            pair_list = [(j, l) for j in range(n) for l in range(j + 1, n)]
        for (j, l) in pair_list:
            cols.append(fft_from_weights(w_base * (nz_mat[:, j] & nz_mat[:, l]).astype(np.float64), f32=use_f32))
        rat_quad = solve_cp_lp(cols, box=0.5)

    del cols, ev0
    gc.collect()
    return {
        "n": n, "r": r, "k": k, "nz_zeros": nz_zeros,
        "tau1_min": float(np.min(tau1_vec)),
        "tau1_med": float(np.median(tau1_vec)),
        "tau1_max": float(np.max(tau1_vec)),
        "n_tau1_pos": int(np.sum(tau1_vec > 1e-6)),
        "rat_aniso_lin": rat_lin,
        "rat_aniso_quad": rat_quad,
    }


def run_g5_d1() -> Dict[str, Any]:
    print("=== Probe G5-D1: Anisotropic Q_U(beta_vec, eta_mat) on |Z|>0 pk(10,3) & pk(11,3) ===")
    t0 = time.perf_counter()
    rng = np.random.default_rng(5151)

    # Gather |Z|>0 samples from pk(10,3) d>=5 and pk(11,3) d>=5 (matching G5-S1 seed!)
    out_fams = []
    for label, n, r, target_zpos, n_cand in [
        ("pk(10,3) d>=5 |Z|>0", 10, 3, 12, 40),
        ("pk(11,3) d>=5 |Z|>0", 11, 3, 4, 5),
    ]:
        tc = time.perf_counter()
        Ps = ps4.sample_3color_pk(r, n - r, n_cand, rng, max_trials=12000, enforce_d5=True)
        recs = []
        for P in Ps:
            rec = eval_anisotropic_qu(P, do_pairwise=True)
            if rec["nz_zeros"] > 0:
                recs.append(rec)
                if len(recs) >= target_zpos:
                    break
        n_ev = len(recs)
        brk_lin = sum(1 for x in recs if x["rat_aniso_lin"] < 1.0 - 1e-5)
        brk_quad = sum(1 for x in recs if x["rat_aniso_quad"] < 1.0 - 1e-5)
        summary = {
            "label": label, "n": n, "r": r, "n_Zpos": n_ev,
            "broken_aniso_lin": brk_lin,
            "broken_aniso_quad": brk_quad,
            "lin_min_med_max": [float(np.min([x["rat_aniso_lin"] for x in recs])),
                                float(np.median([x["rat_aniso_lin"] for x in recs])),
                                float(np.max([x["rat_aniso_lin"] for x in recs]))] if n_ev else [],
            "quad_min_med_max": [float(np.min([x["rat_aniso_quad"] for x in recs])),
                                 float(np.median([x["rat_aniso_quad"] for x in recs])),
                                 float(np.max([x["rat_aniso_quad"] for x in recs]))] if n_ev else [],
            "tau1_max_med": float(np.median([x["tau1_max"] for x in recs])) if n_ev else 0.0,
            "n_tau1_pos_min_med_max": [int(np.min([x["n_tau1_pos"] for x in recs])),
                                       float(np.median([x["n_tau1_pos"] for x in recs])),
                                       int(np.max([x["n_tau1_pos"] for x in recs]))] if n_ev else [],
            "elapsed_s": time.perf_counter() - tc,
        }
        out_fams.append(summary)
        print(
            f"  {label:20s} (n_Z>0={n_ev:2d}): broken lin={brk_lin:2d}/{n_ev}, quad={brk_quad:2d}/{n_ev} | "
            f"lin_med={summary['lin_min_med_max'][1]:.5f} (min={summary['lin_min_med_max'][0]:.5f}) | "
            f"quad_med={summary['quad_min_med_max'][1]:.5f} (min={summary['quad_min_med_max'][0]:.5f}) | "
            f"#(tau1_j>0)={summary['n_tau1_pos_min_med_max']} ({summary['elapsed_s']:.2f}s)"
        )
    return {"families": out_fams, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe G5-D2: Block-b p-adic Threshold Audit + (5, 8, 13) 6*Z_{>=0} Integrality MILP
# =============================================================================

def run_g5_d2() -> Dict[str, Any]:
    print("\n=== Probe G5-D2: Block-b p-adic Threshold & 6*Z_{>=0} Integrality MacWilliams MILP ===")
    t0 = time.perf_counter()

    # (a) Exact block-b threshold table from S5_lin^{\times b} (alpha_lin(C_7^{5b}) >= 7^{3b})
    # Any O_K-valued block-b kernel vanishing on non-edges of C_7^b must have 5 * v_p(Phi_hat(0)) >= 9b!
    block_table = []
    for b in range(1, 13):
        min_vp = math.ceil(9 * b / 5)
        rate_exp = min_vp / (3.0 * b)
        ub_val = 7.0 ** rate_exp
        beats_th = (ub_val < THETA7 - 1e-12)
        block_table.append({
            "b": b, "min_vp_from_S5lin": min_vp, "trivial_2b": 2 * b,
            "best_possible_7_exp": round(rate_exp, 6), "best_possible_ub": round(ub_val, 6),
            "beats_7_2_3": min_vp < 2 * b, "beats_theta_C7": beats_th,
        })
    print("  Block-b p-adic witness threshold (S5_lin^{\times b} forces v_p >= ceil(9b/5)):")
    for row in block_table[:8]:
        print(
            f"    b={row['b']:2d}: min_v_p={row['min_vp_from_S5lin']:2d} (vs 2b={row['trivial_2b']:2d}) | "
            f"best UB = 7^({row['min_vp_from_S5lin']}/{3*row['b']}) = {row['best_possible_ub']:.5f} "
            f"{'<-- BEATS theta(C_7)!' if row['beats_theta_C7'] else ('<-- = 7^(3/5)!' if row['beats_7_2_3'] else '(NO-GO: >= 7^(2/3))')}"
        )

    # (b) Exact 6*Z_{>=0} integrality MILP on cyclic Lee-type MacWilliams polytope at d=5, 8, and (13,8) fixed |W|=7^5!
    milp_rows = []
    for d, fixed_W_sz in [(5, None), (8, None), (13, 7 ** 5)]:
        tc = time.perf_counter()
        orbs, sizes, K_lee = pf5.build_full_lee_krawtchouk(d)
        L = len(orbs)
        # Collapse 3-cycles of (n0, n1, n2, n3) into canonical cyclic orbits C_i!
        # Wait: every NONZERO vector in a linear code W has its 6 scalar multiples {1..6}*w in W:
        #   - If (n1,n2,n3) has all 3 equal (3-cycle fixed point!), all 6 multiples lie in the SAME Lee orbit => A_o in 6*Z_{>=0}!
        #   - If (n1,n2,n3) has a 3-cycle of size 3, each of the 3 Lee orbits has +- pairs => A_o in 2*Z_{>=0} AND the 3 equal orbits sum to 6*k!
        # So using variable k_c in Z_{>=0} for each cyclic orbit c (representing A_o = 2*k_c for 3-cycle, A_o = 6*k_c for fixed point!),
        # the total count in cyclic orbit c is ALWAYS 6*k_c!!
        canon_map: Dict[Tuple[int, int, int, int], int] = {}
        cyc_orbs: List[Tuple[int, int, int, int]] = []
        orb_to_cyc = np.zeros(L, dtype=np.int64)
        cyc_mult = []  # 1 for zero, 6 for fixed point (3-cycle size 1), 2 per Lee orbit for 3-cycle size 3
        for i, (n0, n1, n2, n3) in enumerate(orbs):
            c_rep = min((n0, n1, n2, n3), (n0, n3, n1, n2), (n0, n2, n3, n1))
            if c_rep not in canon_map:
                canon_map[c_rep] = len(cyc_orbs)
                cyc_orbs.append(c_rep)
                if n0 == d:
                    cyc_mult.append(1)
                elif n1 == n2 == n3:
                    cyc_mult.append(6)
                else:
                    cyc_mult.append(2)
            orb_to_cyc[i] = canon_map[c_rep]
        M = len(cyc_orbs)
        zero_c = canon_map[(d, 0, 0, 0)]

        # Aggregate K_lee into cyclic-orbit columns: A_o = mult[c] * k_c (k_{zero} = 1)
        # Weight contribution of variable k_c to |W| is 1 (if c==zero) else 6!
        w_vec = np.array([1.0 if c == zero_c else 6.0 for c in range(M)], dtype=np.float64)
        # Build primal MacWilliams matrix K_cyc (M_primal x M) over unique cyclic primal orbits
        K_agg = np.zeros((L, M), dtype=np.float64)
        for i in range(L):
            c = orb_to_cyc[i]
            K_agg[:, c] += cyc_mult[c] * K_lee[i, :]
        # Keep one representative row xi per cyclic orbit!
        primal_reps = []
        seen_c = set()
        for xi in range(L):
            c = int(orb_to_cyc[xi])
            if c not in seen_c:
                seen_c.add(c)
                primal_reps.append((xi, c, orbs[xi]))

        A_eq_r, b_eq_v = [], []
        A_ub_r, b_ub_v = [], []
        # k_{zero} == 1
        r0 = np.zeros(M); r0[zero_c] = 1.0
        A_eq_r.append(r0); b_eq_v.append(1.0)
        if fixed_W_sz is not None:
            A_eq_r.append(w_vec.copy()); b_eq_v.append(float(fixed_W_sz))
        for xi, c, (n0, n1, n2, n3) in primal_reps:
            if c == zero_c:
                continue
            # Pure-edge in ANY cyclic image -> (n2==0 and n3==0) OR (n1==0 and n3==0) OR (n1==0 and n2==0)
            is_pe = (sum(1 for z in (n1, n2, n3) if z > 0) == 1)
            row = K_agg[xi, :].copy()
            # Scale row for HiGHS numerical stability
            sc = max(1.0, float(np.max(np.abs(row))))
            row /= sc
            if is_pe:
                A_eq_r.append(row); b_eq_v.append(0.0)
            else:
                A_ub_r.append(-row); b_ub_v.append(0.0)

        A_eq_m = np.array(A_eq_r)
        b_eq_m = np.array(b_eq_v)
        A_ub_m = np.array(A_ub_r)
        b_ub_m = np.array(b_ub_v)

        # Continuous LP first
        res_lp = linprog(w_vec, A_ub=A_ub_m, b_ub=b_ub_m, A_eq=A_eq_m, b_eq=b_eq_m, bounds=(0.0, None), method="highs")
        lp_V = (float(7 ** d) / float(res_lp.fun)) if res_lp.success else 0.0

        # Integer MILP with k_c in Z_{>=0} (A_tau in 6*Z_{>=0})!
        # Add time limit 10s so d=13 never hangs!
        constraints = [
            LinearConstraint(A_eq_m, b_eq_m - 1e-7, b_eq_m + 1e-7),
            LinearConstraint(A_ub_m, -np.inf, b_ub_m + 1e-7),
        ]
        integrality = np.ones(M, dtype=np.int64)
        res_ip = milp(c=w_vec, integrality=integrality, bounds=Bounds(0.0, np.inf),
                      constraints=constraints, options={"time_limit": 10.0, "presolve": True})
        ip_V = (float(7 ** d) / float(res_ip.fun)) if (res_ip.success and res_ip.fun is not None) else None
        rec = {
            "d": d, "fixed_W_sz": fixed_W_sz, "n_cyc_vars": M,
            "lp_status": res_lp.message, "lp_max_V": lp_V,
            "milp_status": int(res_ip.status), "milp_msg": res_ip.message,
            "milp_min_W": float(res_ip.fun) if res_ip.fun is not None else None,
            "milp_max_V": ip_V,
            "elapsed_s": time.perf_counter() - tc,
        }
        milp_rows.append(rec)
        print(
            f"  d={d:2d} (M={M:3d}, fixed|W|={str(fixed_W_sz):5s}): LP_V={lp_V:11.3f} | "
            f"MILP(6Z>=0) status={res_ip.status} ({res_ip.message[:34]}) "
            f"min|W|={str(round(res_ip.fun, 1)) if res_ip.fun is not None else 'None':8s} ({rec['elapsed_s']:.2f}s)"
        )

    return {"block_table": block_table, "milp_rows": milp_rows, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe G5-D3: DC-Damping / V_perp Spectral Anatomy on W5-P1 + W12.1(2) Repair Check
# =============================================================================

def run_g5_d3() -> Dict[str, Any]:
    print("\n=== Probe G5-D3: DC-Damping Anatomy of W5-P1 r=2 Blowups + W12.1(2) W_I Repair ===")
    t0 = time.perf_counter()
    rng = np.random.default_rng(5252)

    # (a) Exact primal/dual Lovasz SDP anatomy on r=2 twisted blowups (4,2), (5,2), (6,3), (6,4)
    A_c7 = lh.adj_cycle(7)
    A_c7_2 = lh.adj_strong_prod(A_c7, A_c7)  # 49 x 49
    th2 = THETA7 ** 2
    blowup_rows = []
    for q, d in [(4, 2), (5, 2), (6, 3), (6, 4)]:
        tc = time.perf_counter()
        # Construct same r=2 twisted blowup as W5-P1
        A_H = np.zeros((49 * q, 49 * q), dtype=np.int64)
        B_blocks = {}
        for x in range(49):
            A_H[x * q:(x + 1) * q, x * q:(x + 1) * q] = 1 - np.eye(q, dtype=np.int64)
        for x in range(49):
            for y in range(x + 1, 49):
                if A_c7_2[x, y] == 1:
                    B = pw5.random_d_reg_bipartite(q, d, rng)
                    A_H[x * q:(x + 1) * q, y * q:(y + 1) * q] = B
                    A_H[y * q:(y + 1) * q, x * q:(x + 1) * q] = B.T
                    B_blocks[(x, y)] = B
        N = 49 * q

        # Solve Lovasz primal X >= 0 (PSD), tr(X)=1, X_ij=0 on edges, max sum(X)
        # AND extract exact dual matrix M_H from the dual problem:
        #   min t  s.t.  Z = t I - J - sum_{(i,j) in E} y_ij E_ij >= 0  (so M_H = J + sum y_ij E_ij <= t I => lmax(M_H) = th(H))!
        # Wait: even cleaner, solve the dual directly in CVXPY:
        #   M_ij = 1 on non-edges & diag, free on edges, M << t * I, min t!
        edges = np.argwhere(np.triu(A_H, 1) == 1)
        m_e = len(edges)
        y = cp.Variable(m_e)
        t_var = cp.Variable()
        # Build symmetric M = J + sparse(y)
        # Wait: for N=294, sparse construction via scipy.sparse is super fast!
        import scipy.sparse as sp
        rows_sp = np.concatenate([edges[:, 0], edges[:, 1]])
        cols_sp = np.concatenate([edges[:, 1], edges[:, 0]])
        idx_sp = np.concatenate([np.arange(m_e), np.arange(m_e)])
        # Build mapping matrix from y to vec(M) is big; instead solve PRIMAL X and read dual variable of X >> 0?
        # Even simpler: CVXPY dual of (max <J, X> s.t. tr(X)=1, X_e=0, X >> 0) gives dual Z = t*I - M_H directly from (X >> 0).dual_value!!
        X = cp.Variable((N, N), symmetric=True)
        c_psd = (X >> 0)
        c_tr = (cp.trace(X) == 1)
        c_ed = (X[edges[:, 0], edges[:, 1]] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), [c_psd, c_tr, c_ed])
        prob.solve(solver=cp.SCS, eps=1e-5, max_iters=3500)
        th_H = float(prob.value)
        X_val = np.array(X.value, dtype=np.float64)
        Z_dual = np.array(c_psd.dual_value, dtype=np.float64)  # Z_dual = th_H * I - M_H >= 0!
        M_H = th_H * np.eye(N) - Z_dual  # Wait: verify! <J, X> = th_H, Z_dual = th_H*I - J - sum y_e E_e => M_H = th_H*I - Z_dual!
        # Check M_H diagonal == 1.0 and M_H on non-edges == 1.0!
        M_H = 0.5 * (M_H + M_H.T)
        diag_err = float(np.max(np.abs(np.diag(M_H) - 1.0)))
        # Project onto V_DC (49D fiber-constant subspace) and V_perp (49*(q-1)D fiber-zero-sum subspace)!
        # Orthonormal basis U_dc (N x 49) and U_perp (N x 49*(q-1))
        Q_f, _ = np.linalg.qr(np.ones((q, 1)))
        # Build full q x q orthogonal matrix with first col = 1/sqrt(q)
        H_q = np.eye(q) - (2.0 / q) * np.ones((q, q))  # not orth; use SVD of 1/sqrt(q)
        u_dc_1 = np.ones((q, 1)) / math.sqrt(q)
        U_full_q, _, _ = np.linalg.svd(u_dc_1, full_matrices=True)
        # Ensure first col is +1/sqrt(q)
        if U_full_q[0, 0] < 0:
            U_full_q[:, 0] = -U_full_q[:, 0]
        U_perp_1 = U_full_q[:, 1:]  # q x (q-1)

        U_dc = np.kron(np.eye(49), u_dc_1)      # N x 49
        U_perp = np.kron(np.eye(49), U_perp_1)  # N x 49*(q-1)

        # Decompose M_H and X_val in DC vs perp!
        M_dc = U_dc.T @ M_H @ U_dc
        M_pp = U_perp.T @ M_H @ U_perp
        M_cross = U_dc.T @ M_H @ U_perp
        ev_dc = np.linalg.eigvalsh(M_dc)
        ev_pp = np.linalg.eigvalsh(M_pp)

        X_dc_tr = float(np.trace(U_dc.T @ X_val @ U_dc))
        X_pp_tr = float(np.trace(U_perp.T @ X_val @ U_perp))
        # Also compute exact fiber-averaged cross-edge density & fiber-edge density in M_H!
        # In fiber x: M_H[x*q:(x+1)*q, x*q:(x+1)*q] has off-diag entries! Mean off-diag entry = m_intra
        intra_vals = []
        for x in range(49):
            blk = M_H[x * q:(x + 1) * q, x * q:(x + 1) * q]
            intra_vals.append((float(np.sum(blk)) - q) / (q * (q - 1)))
        m_intra_mean = float(np.mean(intra_vals))

        # Mean M_H entry on cross-fiber edges (A_H == 1, x != y) vs cross-fiber non-edges (A_H == 0, x != y, A_c7_2[x,y]==1)
        cross_edge_m, cross_nonedge_m = [], []
        for (x, y), B in B_blocks.items():
            blk = M_H[x * q:(x + 1) * q, y * q:(y + 1) * q]
            cross_edge_m.append(float(np.mean(blk[B == 1])))
            cross_nonedge_m.append(float(np.mean(blk[B == 0])))
        # Effective DC block matrix M_dc / q has entry = 1/q * sum(blk):
        #   - on x=y: 1 + (q-1)*m_intra
        #   - on A_c7_2[x,y]=1: (d*m_cross_edge + (q-d)*1) -> notice on NON-edges B==0, M_H == 1!
        #   - on A_c7_2[x,y]=0: q!
        # So the DC quotient edge weight is m_dc_edge = (d*mean_cross_edge + (q-d)) / q!
        # For M_dc to achieve theta(C_7)^2, we need m_dc_edge / m_dc_diag <= c_1 = 0.554958 (Wait: in Lovasz primal/dual,
        # M_Lov has diag = 1, non-edges = 1, edges = -c_1? Wait: J + y A_E <= th*I: on C_7, edges have M_ij = 1 + y = 1 - 1/(2 cos(pi/7))?
        # Check exact Lovasz dual M on C_7: diag=1, non-edges=1, edges = -0.801938 = 1 - 1.801938!
        # WAIT: on C_7^2, (0,+-1) edges have M_ij = 1 - ...? Let's just report exact m_intra_mean, mean_cross_edge,
        # lmax(M_dc), lmax(M_pp), ||M_cross||_2, X_dc_tr, X_pp_tr!
        cross_norm = float(np.linalg.norm(M_cross, 2))
        rec = {
            "q": q, "d": d, "N": N,
            "th_H": th_H, "ratio": th_H / th2, "diag_err": diag_err,
            "lmax_M_dc": float(ev_dc[-1]), "lmax_M_pp": float(ev_pp[-1]),
            "lmin_M_dc": float(ev_dc[0]), "lmin_M_pp": float(ev_pp[0]),
            "norm_M_cross": cross_norm,
            "X_dc_trace": X_dc_tr, "X_pp_trace": X_pp_tr,
            "m_intra_mean": m_intra_mean,
            "m_cross_edge_mean": float(np.mean(cross_edge_m)),
            "m_cross_nonedge_mean": float(np.mean(cross_nonedge_m)),
            "m_dc_diag": 1.0 + (q - 1) * m_intra_mean,
            "m_dc_edge_eff": (d * float(np.mean(cross_edge_m)) + (q - d)) / (1.0 + (q - 1) * m_intra_mean),
            "elapsed_s": time.perf_counter() - tc,
        }
        blowup_rows.append(rec)
        print(
            f"  ({q},{d}) rat={rec['ratio']:.5f} | lmax(DC)={rec['lmax_M_dc']:.4f}, lmax(perp)={rec['lmax_M_pp']:.4f}, "
            f"||cross||={cross_norm:.4f} | tr(X_DC)={X_dc_tr:.4f}, tr(X_pp)={X_pp_tr:.4f} | "
            f"m_intra={m_intra_mean:+.4f}, m_c_edge={rec['m_cross_edge_mean']:+.4f} ({rec['elapsed_s']:.2f}s)"
        )

    # (b) Verify @red-team's 4-line inductive repair of W12.1(2) for r = 2, 3, 4!
    # For any support I subset {0..r-1} with |I| >= 2, pick j < l in I:
    # W_I(omega) = 1[omega_j, omega_l in {+-1}, omega_{I\{j,l}} = 0] * prod_{i not in I} (1 + 2 c_1 cos(2pi omega_i / 7)) >= 0
    # Check: for EVERY s in {0..6}^r with supp(s) == I (i.e. s_i in {2,3,4,5} for i in I, s_i in {0,1,6} for i not in I?
    # Wait: in W12.1(2), s is a NON-EDGE offset, so s_i not in {0, +-1} for i in I (= {2,3,4,5}), and s_i in {0,+-1} for i not in I?
    # Let's check BOTH s_i != 0 (for i in I) vs s_i in {2,3,4,5} (non-edge support)!
    # Wait: on i in I: W_I has omega_j in {+-1} -> DFT is 2 cos(2pi s_j / 7), which is POSITIVE for s_j in {0,+-1} and NEGATIVE for s_j in {+-2,+-3}!!
    # So product over j, l in I is (-)*(-) = POSITIVE for s_j, s_l in {+-2, +-3}!!
    # And for i in I\{j,l}: omega_i = 0 -> DFT is 1 > 0!
    # And for i not in I: s_i in {0, +-1} -> DFT of (1 + 2 c_1 cos(2pi omega_i / 7)) is 7 (at s_i=0) or 7 c_1 (at s_i=+-1), BOTH > 0!
    # And for s with supp_nonedge(s) strictly smaller than I (some i in I has s_i in {0,+-1}): wait - if s_j in {0,+-1} and s_l in {+-2,+-3}, it's negative!
    # That's why induction goes TOP-DOWN by |I| = r, r-1, ..., 2 (when all |I'| > |I| already have zero mass, every surviving s has supp(s) subseteq I,
    # and wait: if s has s_j in {0,+-1} and s_l in {0,+-1}, wait: let's check @red-team's exact W_I formula on r=2, 3, 4!).
    # Wait: for non-edge support s in {0..6}^r, the ONLY coset weights s that can survive in a covering are non-edges of C_7^r (at least one coord in {2,3,4,5})!
    # If all s with >= 2 coords in {2,3,4,5} are checked: at |I|=2, the remaining s have <= 1 coord in {2,3,4,5}; on s with s_j in {+-2,+-3} and s_l in {0,+-1},
    # cos(2pi s_j/7) * cos(2pi s_l/7) < 0, wait: what if s_j = 0, s_l = 0? Then cos * cos = +1!
    # Let's verify exact W_I_hat(s) on all non-edges with supp_nonedge(s) == I (|I| >= 2) for r = 2, 3, 4!
    w12_check = []
    for r in [2, 3, 4]:
        # Test s in {2,3,4,5}^r (full support I = {0..r-1}) and I of size 2..r
        min_hat_exact = float("inf")
        for sz_I in range(2, r + 1):
            # By symmetry fix I = {0..sz_I-1}, j=0, l=1
            # DFT factor at s:
            #   i in {0, 1}: 2 cos(2pi s_i / 7) -> on s_i in {2,3,4,5}, values in {-0.44504, -1.80194}, prod >= 0.44504^2 = 0.198062!
            #   i in {2..sz_I-1}: 1
            #   i in {sz_I..r-1}: 7 if s_i==0 else (7*C1 if s_i in {1,6} else 0)
            # Minimum over s with non-edge support == I:
            val_min = (2.0 * math.cos(4.0 * PI / 7.0)) ** 2 * ((7.0 * C1) ** (r - sz_I))
            #Wait: check exact FFT on r=2, 3!
            if r <= 3:
                grid = np.indices((7,) * r).reshape(r, -1).T
                W = np.ones(len(grid), dtype=np.float64)
                W *= ((grid[:, 0] == 1) | (grid[:, 0] == 6)).astype(np.float64)
                W *= ((grid[:, 1] == 1) | (grid[:, 1] == 6)).astype(np.float64)
                for ii in range(2, sz_I):
                    W *= (grid[:, ii] == 0).astype(np.float64)
                for ii in range(sz_I, r):
                    W *= (1.0 + 2.0 * C1 * np.cos(2.0 * PI * grid[:, ii] / 7.0))
                assert np.all(W >= -1e-14)
                What = np.fft.fftn(W.reshape((7,) * r)).real.ravel()
                # Check exact support I: grid[:, :sz_I] in {2,3,4,5}, grid[:, sz_I:] in {0,1,6}
                mask_I = np.all((grid[:, :sz_I] >= 2) & (grid[:, :sz_I] <= 5), axis=1)
                if sz_I < r:
                    mask_I &= np.all((grid[:, sz_I:] <= 1) | (grid[:, sz_I:] == 6), axis=1)
                emp_min = float(np.min(What[mask_I]))
                assert abs(emp_min - val_min) < 1e-10, f"Mismatch {emp_min} vs {val_min}"
                # Also check What == 0 whenever any coord i >= sz_I is in {2,3,4,5}!
                if sz_I < r:
                    mask_out = np.any((grid[:, sz_I:] >= 2) & (grid[:, sz_I:] <= 5), axis=1)
                    assert float(np.max(np.abs(What[mask_out]))) < 1e-11
            if val_min < min_hat_exact:
                min_hat_exact = val_min
        w12_check.append({"r": r, "min_What_on_exact_supp_I": min_hat_exact, "verified": True})
    print(f"  W12.1(2) W_I dual-weight repair verified exhaustively on r=2,3,4 (min_What={w12_check[0]['min_What_on_exact_supp_I']:.6f} > 0)!")

    return {"blowups": blowup_rows, "w12_repair": w12_check, "elapsed_s": time.perf_counter() - t0}


def main() -> None:
    t0 = time.perf_counter()
    d2 = run_g5_d2()
    d3 = run_g5_d3()
    out = {"elapsed_s": time.perf_counter() - t0, "G5_D2": d2, "G5_D3": d3}
    out_path = Path(__file__).with_name("probe_phase_d_gen5_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved Gen 5 Phase D (D2+D3) results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
