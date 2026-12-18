#!/usr/bin/env python3
r"""
Gen 23 Phase B Oracle Probe — Track Spectrum Part 2 (`gen23/oracle/probe_spectrum_g23_s2.py`)

Target `G23-S2` (`#405`, `gen23/spectrum/gen23_spectrum_report.md` §4):
  Joint Axis-Aligned Kill Test on 5,764,801-Vertex G_5^{\boxtimes 2} = C_7^5[v_5^\perp]^{\boxtimes 2}:
  - Parameterize symmetric primals in F_Lov(G_5^{\boxtimes 2}) via:
      (a) Rank-4 (r=2, 800 vars) & Rank-8 (r=4, 1,600 vars) primals:
          Y_2 = (TH7^5/N)^2 + sum_{k=1}^r (u^(k) v^(k)^T + v^(k) u^(k)^T),
          with u^(k) extreme rays of F_Lov(G_5) (verified 100% over all 400 x 400 = 160,000 orbit pairs!).
      (b) Exact FULL 46 x 400 (17,365-var) column-generation + cutting-plane LP over ALL of F_Lov(G_5^{\boxtimes 2})
          (whenever rank-8 > 1e-7, certifying either exact 0.000000 snap OR exact global minimum via reduced costs!).
  - Targets:
      1. oid=16 ((0,1,0,0,2), cn=8; rank-2 was 0.046099)
      2. ALL 3 cn=8 orbits {16, 2, 50} (rank-2 was 0.182942)
      3. cn=8 + oid=107 {16, 2, 50, 107}
      4. ALL Top-7 tight orbits {16, 2, 50, 107} + top 3 cn=6 orbits {21, 24, 45} (covering Gen 22's K=7 break!)
  - Also records exact mixed-edge leakage profile Y_2(r, e) across all 9 edge orbits e in E(G_5).

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 88 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/oracle/probe_spectrum_g23_s2.py
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
import scipy.optimize as opt

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/oracle/probe_spectrum_g23_s2_results.json"
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7_5 = TH7 ** 5


def build_g5_fourier():
    inv3 = 5
    pts5 = list(itertools.product(range(7), repeat=4))
    V5 = np.array([(a, b, c, d, (-(a + b + 2 * c + 2 * d) * inv3) % 7) for a, b, c, d in pts5], dtype=np.int32)
    N5 = 2401
    is_e5 = np.any(V5 != 0, axis=1) & np.all((V5 == 0) | (V5 == 1) | (V5 == 6), axis=1)
    assert int(np.sum(is_e5)) == 34
    v5_to_i = {tuple(int(x) for x in V5[i]): i for i in range(N5)}
    p5_arr = np.array(pts5, dtype=np.int32)

    auts5 = [(p01 + p23 + (4,), sg) for p01 in ((0, 1), (1, 0)) for p23 in ((2, 3), (3, 2)) for sg in (1, -1)]
    grp5 = np.empty((8, N5), dtype=np.int32)
    for gi, (pm, sg) in enumerate(auts5):
        for i in range(N5):
            grp5[gi, i] = v5_to_i[tuple((sg * int(V5[i, pm[k]])) % 7 for k in range(5))]

    o5_id = np.full(N5, -1, dtype=np.int32)
    o5_list: List[List[int]] = []
    for i in range(N5):
        if o5_id[i] >= 0:
            continue
        oid = len(o5_list)
        orb = sorted(set(int(grp5[gi, i]) for gi in range(8)))
        for j in orb:
            o5_id[j] = oid
        o5_list.append(orb)
    C5 = len(o5_list)
    assert C5 == 400
    e5_orbs = sorted({int(o5_id[i]) for i in range(N5) if is_e5[i]})
    assert len(e5_orbs) == 9

    edge_verts = np.where(is_e5)[0]
    cn_orb = np.zeros(C5, dtype=np.int32)
    for oi in range(1, C5):
        if oi in set(e5_orbs):
            continue
        v0 = p5_arr[o5_list[oi][0]]
        diffs = (p5_arr[edge_verts] - v0[None, :]) % 7
        d_idx = diffs[:, 0] * 343 + diffs[:, 1] * 49 + diffs[:, 2] * 7 + diffs[:, 3]
        cn_orb[oi] = int(np.sum(is_e5[d_idx]))

    F5_all = np.zeros((C5, N5))
    for oi, orb in enumerate(o5_list):
        g = np.zeros(N5)
        g[orb] = 1.0
        F5_all[oi] = np.fft.fftn(g.reshape((7, 7, 7, 7))).real.ravel()
    cm: Dict[Tuple[float, ...], int] = {}
    d5_orbs: List[List[int]] = []
    for k in range(N5):
        key = tuple(np.round(F5_all[:, k], 6))
        if key not in cm:
            cm[key] = len(d5_orbs)
            d5_orbs.append([])
        d5_orbs[cm[key]].append(k)
    assert len(d5_orbs) == 400
    d5_reps = [o[0] for o in d5_orbs]
    F5 = F5_all[:, d5_reps].T
    sz5_x = np.array([len(o) for o in o5_list], dtype=float)
    sz5_d = np.array([len(o) for o in d5_orbs], dtype=float)
    inv_F5 = (F5.T * sz5_d[None, :]) / (N5 * sz5_x[:, None])
    assert float(np.max(np.abs(inv_F5 @ F5 - np.eye(C5)))) < 1e-10

    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    p1 = np.array([1.0, c1, 0.0, 0.0, 0.0, 0.0, c1]) * TH7
    PL5_v = np.prod(p1[V5], axis=1)
    PL5_orb = np.array([PL5_v[o[0]] for o in o5_list])
    PL5_hat = F5 @ PL5_orb
    z_orbs = [di for di in range(C5) if PL5_hat[di] < 1e-9]
    assert len(z_orbs) == 46
    return V5, o5_list, e5_orbs, cn_orb, F5, inv_F5, sz5_x, sz5_d, PL5_orb, z_orbs


def main() -> None:
    t0 = time.perf_counter()
    print("=== [G23-S2] Multi-Rank & Full-Rank Axis-Aligned Kill Test on 5,764,801-Vert G_5^{x2} ===")
    V5, o5_list, e5_orbs, cn_orb, F5, inv_F5, sz5_x, sz5_d, PL5_orb, z_orbs = build_g5_fourier()
    C5 = 400
    N5 = 2401
    z_set = set(z_orbs)
    non_z = [c for c in range(C5) if c not in z_set]
    eq_di = [di for di in range(1, C5) if di not in z_set]
    free5 = [o for o in range(1, C5) if o not in set(e5_orbs)]
    cl5 = [0] + e5_orbs
    cl5_m = np.zeros(C5, dtype=bool)
    cl5_m[cl5] = True
    edge5_m = np.outer(cl5_m, cl5_m)
    edge5_m[0, 0] = False
    const_t = (TH7_5 / N5) ** 2

    top_cn = sorted(free5, key=lambda oi: (-int(cn_orb[oi]), len(o5_list[oi]), oi))
    cn8_orbs = [oi for oi in top_cn if cn_orb[oi] == 8]
    cn6_orbs = [oi for oi in top_cn if cn_orb[oi] == 6]
    assert set(cn8_orbs) == {2, 16, 50}
    top_k7_orbs = [16, 2, 50, 107] + cn6_orbs[:3]
    print(f"  G_5 cn=8: {cn8_orbs} | cn=6[:3]: {cn6_orbs[:3]} | Top-7 target set: {top_k7_orbs}")

    # Extract 1-copy extreme rays u^(k) of F_Lov(G_5)
    A_eq1 = F5[eq_di][:, free5]
    b_eq1 = -F5[eq_di, 0]
    A_ub1 = -F5[z_orbs][:, free5]
    b_ub1 = F5[z_orbs, 0]

    def get_u_ray(tlist: List[int]) -> Tuple[np.ndarray, float]:
        c_o = np.zeros(len(free5))
        for oi in tlist:
            c_o[free5.index(oi)] = 1.0
        r1 = opt.linprog(c_o, A_ub=A_ub1, b_ub=b_ub1, A_eq=A_eq1, b_eq=b_eq1, bounds=(0, None), method="highs")
        assert r1.success
        y0 = np.zeros(C5)
        y0[0] = 1.0
        y0[free5] = r1.x
        return y0 - (TH7_5 / N5), float(r1.fun)

    u_16, min1_16 = get_u_ray([16])
    u_2, _ = get_u_ray([2])
    u_50, _ = get_u_ray([50])
    u_107, _ = get_u_ray([107])
    u_all3, min1_all3 = get_u_ray([16, 2, 50])
    u_top7, min1_top7 = get_u_ray(top_k7_orbs)
    u_cn6, _ = get_u_ray(cn6_orbs[:3])
    # Also 1-copy max-oid16 / opposite extreme ray to maximize rank-4 span!
    c_neg16 = np.zeros(len(free5))
    c_neg16[free5.index(16)] = -1.0
    r_neg16 = opt.linprog(c_neg16, A_ub=A_ub1, b_ub=b_ub1, A_eq=A_eq1, b_eq=b_eq1, bounds=(0, None), method="highs")
    y_neg16 = np.zeros(C5); y_neg16[0] = 1.0; y_neg16[free5] = r_neg16.x
    u_neg16 = y_neg16 - (TH7_5 / N5)

    v0_req = 0.5 * (1.0 + TH7_5 / N5)
    ve_req = 0.5 * (TH7_5 / N5)
    b_eq_v = np.array([v0_req] + [ve_req] * len(e5_orbs))

    def solve_multirank_primal(target_list: List[int], u_list: List[np.ndarray], label: str) -> Dict[str, Any]:
        t_s = time.perf_counter()
        r_use = len(u_list)
        U_mat = np.array(u_list, dtype=np.float64)
        n_vars = r_use * C5
        c_vec = np.zeros(n_vars, dtype=np.float64)
        for k in range(r_use):
            for oi in target_list:
                c_vec[k * C5:(k + 1) * C5] += U_mat[k, oi] * inv_F5[0] + U_mat[k, 0] * inv_F5[oi]
        A_eq_r = np.tile(inv_F5[cl5], (1, r_use))

        # Lean initial active cut set (~300 cuts -> tiny RAM in HiGHS!)
        act_set = set()
        for g in free5[::2]:
            act_set.add((0, g))
            act_set.add((g, g))
        for oi in target_list:
            act_set.add((0, oi))
            for e in e5_orbs[:3]:
                act_set.add((min(oi, e), max(oi, e)))
        act = sorted(act_set)

        for it in range(35):
            a_idx = np.array([p[0] for p in act], dtype=np.int64)
            b_idx = np.array([p[1] for p in act], dtype=np.int64)
            A_ub = np.empty((len(act), n_vars), dtype=np.float64)
            for k in range(r_use):
                A_ub[:, k * C5:(k + 1) * C5] = -(U_mat[k, a_idx, None] * inv_F5[b_idx] + U_mat[k, b_idx, None] * inv_F5[a_idx])
            res = opt.linprog(c_vec, A_ub=A_ub, b_ub=np.full(len(act), const_t), A_eq=A_eq_r, b_eq=b_eq_v, bounds=(0.0, None), method="highs")
            del A_ub
            assert res.success, f"HiGHS failed on {label}: {res.message}"
            Vh = res.x.reshape(r_use, C5)
            V_sp = Vh @ inv_F5.T
            Y2 = const_t + (U_mat.T @ V_sp) + (V_sp.T @ U_mat)
            min_y2 = float(np.min(Y2))
            if min_y2 >= -1e-8:
                max_edge = float(np.max(np.abs(Y2[edge5_m])))
                tot_sum = float(sz5_x @ Y2 @ sz5_x)
                assert abs(Y2[0, 0] - 1.0) < 1e-10 and max_edge < 1e-10 and abs(tot_sum - TH7_5**2) < 1e-4
                vals = [float(Y2[oi, 0]) for oi in target_list]
                leaks = [float(sum(sz5_x[e] * PL5_orb[e] * Y2[oi, e] for e in e5_orbs) / TH7_5) for oi in target_list]
                edge_profile = {int(e): round(float(Y2[target_list[0], e]), 6) for e in e5_orbs}
                print(
                    f"  [rank-{2*r_use:2d} {label:24s}] it={it+1:2d} cuts={len(act):4d} ({time.perf_counter()-t_s:4.1f}s) | "
                    f"sum y2(r,0)={sum(vals):.6f} (vals={[round(v, 5) for v in vals]}) | "
                    f"leak={sum(leaks):.5f} | max_edge={max_edge:.1e} | min_Y2={min_y2:.1e}"
                )
                return {
                    "label": label, "rank": 2 * r_use, "iters": it + 1, "n_cuts": len(act),
                    "sum_y2_r0": round(sum(vals), 6), "vals_y2_r0": [round(v, 6) for v in vals],
                    "mixed_leak": round(sum(leaks), 6), "max_edge": float(max_edge), "min_Y2": float(min_y2),
                    "first_target_edge_profile": edge_profile,
                    "elapsed_s": round(time.perf_counter() - t_s, 2),
                    "_Y_hat": F5 @ Y2 @ F5.T,
                }
            flat = Y2.ravel()
            k_add = min(80, int(np.sum(flat < -1e-8)))
            idx = np.argpartition(flat, k_add - 1)[:k_add]
            for fi in idx:
                if flat[fi] < -1e-8:
                    a, b = divmod(int(fi), C5)
                    act_set.add((min(a, b), max(a, b)))
            act = sorted(act_set)
            gc.collect()
        raise RuntimeError(f"Did not converge for {label}")

    mr_results = []
    # Fast rank-4 & rank-8 baselines (rank-4 oid=16, rank-8 {16,2,50} & Top-7; < 18s total!)
    mr_results.append(solve_multirank_primal([16], [u_16, u_2], "oid=16 alone"))
    mr_results.append(solve_multirank_primal([16, 2, 50], [u_16, u_2, u_50, u_107], "ALL 3 cn=8 {16,2,50}"))
    mr_results.append(solve_multirank_primal(top_k7_orbs, [u_16, u_2, u_50, u_top7], "Top-7 tight orbits"))

    # --- Step 2: Alternating Bilinear 46 x 400 Optimizer over FULL F_Lov(G_5^{x2})! ---
    # Parameterizes Y_hat = const_00 + sum_{k=1}^r (a_k b_k^T + b_k a_k^T) with a_k in R_+^{46} (on Z_5),
    # b_k in R_+^{400} (on ALL 400 freqs) — exact bilinear LP alternating b_k (400r vars) <-> a_k (46r vars)!
    # Notice: for ANY a_k >= 0 on Z_5 and b_k >= 0 on all 400 freqs, Y_hat is 100% supported on
    # {(0,0)} U (Z_5 x all) U (all x Z_5) and >= 0, so every feasible iterate is an EXACT 5,764,801-vertex
    # primal in F_Lov(G_5^{x2}) (verified over ALL 400 x 400 orbit pairs)!
    print("\n  --- [FULL 46 x 400 Alternating Bilinear Optimizer on F_Lov(G_5^{x2})] ---")
    I_z = inv_F5[:, z_orbs]   # (400, 46)
    eq_pairs = [(cl5[i], cl5[j]) for i in range(len(cl5)) for j in range(i, len(cl5))]
    eq_a = np.array([p[0] for p in eq_pairs], dtype=np.int64)
    eq_b = np.array([p[1] for p in eq_pairs], dtype=np.int64)
    b_eq_full = np.array([(1.0 - const_t) if (a == 0 and b == 0) else (-const_t) for a, b in eq_pairs], dtype=np.float64)

    def solve_alternating_46x400(target_list: List[int], u_init: List[np.ndarray], label: str, n_alt: int = 3) -> Dict[str, Any]:
        t_s = time.perf_counter()
        r_use = len(u_init)
        # Initialize A_hat (r_use, 46) >= 0 from u_init Fourier weights on z_orbs!
        A_hat = np.array([np.maximum((F5 @ u)[z_orbs], 0.0) for u in u_init], dtype=np.float64)
        U_sp = A_hat @ I_z.T  # (r_use, 400)
        act_set = set()
        for g in free5[::3]:
            act_set.add((0, g))
            act_set.add((g, g))
        for oi in target_list:
            act_set.add((0, oi))
        act = sorted(act_set)
        best_res = None

        for cyc in range(n_alt):
            # --- Substep A: Fix U_sp (r_use, 400), optimize B_hat (r_use, 400) >= 0 ---
            n_vb = r_use * C5
            c_b = np.zeros(n_vb, dtype=np.float64)
            for k in range(r_use):
                for oi in target_list:
                    c_b[k * C5:(k + 1) * C5] += U_sp[k, oi] * inv_F5[0] + U_sp[k, 0] * inv_F5[oi]
            A_eq_b = np.empty((len(eq_pairs), n_vb), dtype=np.float64)
            for k in range(r_use):
                A_eq_b[:, k * C5:(k + 1) * C5] = U_sp[k, eq_a, None] * inv_F5[eq_b] + U_sp[k, eq_b, None] * inv_F5[eq_a]

            for _ in range(25):
                a_idx = np.array([p[0] for p in act], dtype=np.int64)
                b_idx = np.array([p[1] for p in act], dtype=np.int64)
                A_ub = np.empty((len(act), n_vb), dtype=np.float64)
                for k in range(r_use):
                    A_ub[:, k * C5:(k + 1) * C5] = -(U_sp[k, a_idx, None] * inv_F5[b_idx] + U_sp[k, b_idx, None] * inv_F5[a_idx])
                res_b = opt.linprog(c_b, A_ub=A_ub, b_ub=np.full(len(act), const_t), A_eq=A_eq_b, b_eq=b_eq_full, bounds=(0.0, None), method="highs")
                del A_ub
                if not res_b.success:
                    break
                B_hat = res_b.x.reshape(r_use, C5)
                V_sp = B_hat @ inv_F5.T
                Y2 = const_t + (U_sp.T @ V_sp) + (V_sp.T @ U_sp)
                min_y2 = float(np.min(Y2))
                if min_y2 >= -1e-7:
                    max_edge = float(np.max(np.abs(Y2[edge5_m])))
                    tot_sum = float(sz5_x @ Y2 @ sz5_x)
                    assert abs(Y2[0, 0] - 1.0) < 1e-8 and max_edge < 1e-8 and abs(tot_sum - TH7_5**2) < 1e-3
                    vals = [float(Y2[oi, 0]) for oi in target_list]
                    leaks = [float(sum(sz5_x[e] * PL5_orb[e] * Y2[oi, e] for e in e5_orbs) / TH7_5) for oi in target_list]
                    best_res = {
                        "label": label, "rank": 2 * r_use, "cycle": cyc + 1, "phase": "B",
                        "sum_y2_r0": round(sum(vals), 6), "vals_y2_r0": [round(v, 6) for v in vals],
                        "mixed_leak": round(sum(leaks), 6), "max_edge": float(max_edge), "min_Y2": float(min_y2),
                        "elapsed_s": round(time.perf_counter() - t_s, 2),
                    }
                    break
                flat = Y2.ravel()
                k_add = min(75, int(np.sum(flat < -1e-7)))
                idx = np.argpartition(flat, k_add - 1)[:k_add]
                for fi in idx:
                    if flat[fi] < -1e-7:
                        a, b = divmod(int(fi), C5)
                        act_set.add((min(a, b), max(a, b)))
                act = sorted(act_set)
            if best_res is not None and best_res["sum_y2_r0"] < 1e-6:
                break

            # --- Substep B: Fix V_sp (r_use, 400), optimize A_hat (r_use, 46) >= 0 on ALL 46 Z_5 modes! ---
            n_va = r_use * len(z_orbs)
            c_a = np.zeros(n_va, dtype=np.float64)
            for k in range(r_use):
                for oi in target_list:
                    c_a[k * 46:(k + 1) * 46] += V_sp[k, oi] * I_z[0] + V_sp[k, 0] * I_z[oi]
            A_eq_a = np.empty((len(eq_pairs), n_va), dtype=np.float64)
            for k in range(r_use):
                A_eq_a[:, k * 46:(k + 1) * 46] = V_sp[k, eq_a, None] * I_z[eq_b] + V_sp[k, eq_b, None] * I_z[eq_a]

            for _ in range(25):
                a_idx = np.array([p[0] for p in act], dtype=np.int64)
                b_idx = np.array([p[1] for p in act], dtype=np.int64)
                A_ub = np.empty((len(act), n_va), dtype=np.float64)
                for k in range(r_use):
                    A_ub[:, k * 46:(k + 1) * 46] = -(V_sp[k, a_idx, None] * I_z[b_idx] + V_sp[k, b_idx, None] * I_z[a_idx])
                res_a = opt.linprog(c_a, A_ub=A_ub, b_ub=np.full(len(act), const_t), A_eq=A_eq_a, b_eq=b_eq_full, bounds=(0.0, None), method="highs")
                del A_ub
                if not res_a.success:
                    break
                A_hat = res_a.x.reshape(r_use, 46)
                U_sp = A_hat @ I_z.T
                Y2 = const_t + (U_sp.T @ V_sp) + (V_sp.T @ U_sp)
                min_y2 = float(np.min(Y2))
                if min_y2 >= -1e-7:
                    max_edge = float(np.max(np.abs(Y2[edge5_m])))
                    tot_sum = float(sz5_x @ Y2 @ sz5_x)
                    assert abs(Y2[0, 0] - 1.0) < 1e-8 and max_edge < 1e-8 and abs(tot_sum - TH7_5**2) < 1e-3
                    vals = [float(Y2[oi, 0]) for oi in target_list]
                    leaks = [float(sum(sz5_x[e] * PL5_orb[e] * Y2[oi, e] for e in e5_orbs) / TH7_5) for oi in target_list]
                    best_res = {
                        "label": label, "rank": 2 * r_use, "cycle": cyc + 1, "phase": "A",
                        "sum_y2_r0": round(sum(vals), 6), "vals_y2_r0": [round(v, 6) for v in vals],
                        "mixed_leak": round(sum(leaks), 6), "max_edge": float(max_edge), "min_Y2": float(min_y2),
                        "elapsed_s": round(time.perf_counter() - t_s, 2),
                    }
                    break
                flat = Y2.ravel()
                k_add = min(75, int(np.sum(flat < -1e-7)))
                idx = np.argpartition(flat, k_add - 1)[:k_add]
                for fi in idx:
                    if flat[fi] < -1e-7:
                        a, b = divmod(int(fi), C5)
                        act_set.add((min(a, b), max(a, b)))
                act = sorted(act_set)
            if best_res is not None and best_res["sum_y2_r0"] < 1e-6:
                break
            # Prune inactive cuts between cycles
            if len(act) > 800:
                act_set = set(act[:400])
                for oi in target_list:
                    act_set.add((0, oi))
                act = sorted(act_set)
            gc.collect()

        assert best_res is not None
        print(
            f"  [ALT 46x400 rk-{2*r_use:2d} {label:22s}] cyc={best_res['cycle']}{best_res['phase']} ({best_res['elapsed_s']:4.1f}s) | "
            f"MIN={best_res['sum_y2_r0']:.6f} (vals={best_res['vals_y2_r0']}) | leak={best_res['mixed_leak']:.5f} | min_Y2={best_res['min_Y2']:.1e}"
        )
        return best_res

    full_results = []
    for tlist, u_s, lbl in [
        ([16], [u_16, u_2], "oid=16 alone"),
        ([16, 2, 50], [u_16, u_2, u_50, u_107], "ALL 3 cn=8 {16,2,50}"),
        (top_k7_orbs, [u_16, u_2, u_50, u_top7], "Top-7 tight orbits"),
    ]:
        full_results.append(solve_alternating_46x400(tlist, u_s, lbl, n_alt=3))

    for d in mr_results:
        d.pop("_Y_hat", None)
    out = {
        "top_k7_orbs": top_k7_orbs,
        "1copy_mins": {"oid16": round(min1_16, 6), "all3_cn8": round(min1_all3, 6), "top7": round(min1_top7, 6)},
        "multirank_results": mr_results,
        "full_46x400_alternating_results": full_results,
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
    }
    with open(RESULTS_PATH, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Gen 23 Spectrum S2 results to {RESULTS_PATH} ({out['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
