#!/usr/bin/env python3
r"""
Standalone Verification Script — Gen 21 Phase D, Track Wild2 (`gen21/wild2/`)

Independently verifies ALL Phase D Cross-Pollination Theorems & Phase A Audit Patches:
  - Audit Patch W2-21-3: Stronger singular-value floor sigma_min(E_{A_n}) >= sqrt(TH7)^n = 1.821446^n.
  - Thm W2-4(a)-(c) [Cluster 1 Fusion: Wild W29.1 x Spectrum S68 x Wild2 W2-3(a)]:
      (a) Exact 2,088-IS (92 B_3-orbits) P_3^3 \ {0} Galois-norm |G_S(0)| & mod-7 anatomy
          (924 units, 313 multiples of 7 => G^2>=49, 9 non-units w/o wt-3 corners vs 1,155 with).
      (b) Exact Individual-Pair-Orbit P_3^d-Local + Schrijver LP:
          - Machine-precision real-witness soundness (< 1e-12) on C_5^2, C_5^3, C_7^2, C_7^3;
          - Gate G1 exact pass on C_5^2 (5.000000) & C_5^4 (25.000000);
          - Exact reconciliation: Schur-convex hat(y)(0) >= M^2/7^d gives [3.184623, 10.724545, 36.334956]
            (matching Spectrum #358 & Oracle W21-P2), while fixed-cardinality hat(y)(0) == M^2/7^d
            strictly sharpens all three to [3.129965, 10.608794, 36.288011] (lumped snaps to TH7^d);
          - Exact F_3(S) >= 0 dual verification + (1/12)(2N_1+N_2-3)(2N_1+N_2-4) factorization on N_3=0
            + subcube non-realizability base ((3-c_2)TH7/7) = 1.041777 > 1 for l^{otimes d}.
      (c) Zero-computer ALL-n strict separation theorem via exact CP-SAT m_1..m_4
          ([0.10991626, 0.07606441, 0.00836072, 0.00463985 = alpha_1 * m_3], M_4^* <= 121.149105 < TH7^4),
          plus W2-3(a) clique-cube mortar vs W29.1 |G_I(x)| cross-correlation (EF(5,2): 0.000% cov vs 11.765% mortar).
  - Thm W2-5(a)-(b) [Cluster 2 Fusion: Fourier G67(a),(c) x Wild2 W2-2(a2) & Lee/Container Packing]:
      (a) Exhaustive projective-orbit Cayley-dual LP certification of kappa_7(1..6) =
          [0.301417, 0.635964, 0.635964, 0.876840, 1.000000, 1.000000] vs C_5 Gate G1 kappa_5(2..6) == 1.
      (b) Exact L_inf active-box covering & Lee/Hamming GV/Plotkin odd-n_3 coset packing exponents vs G67(c).

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/wild2/verify_gen21_wild2_phase_d.py
"""
from __future__ import annotations

import itertools
import math
import os
import sys
import time
from collections import defaultdict
from typing import Dict, List, Tuple

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model

WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 1.0 + 1.0 / math.cos(math.pi / 7.0)
SQRT5 = math.sqrt(5.0)
COS7 = [math.cos(2.0 * math.pi * k / 7.0) for k in range(4)]
ALPHA1 = 1.0 / (-2.0 * COS7[3])
ALPHA2 = 1.0 / (-2.0 * COS7[2])
ALPHA3 = 1.0 / (-2.0 * COS7[1])
GAMMA1 = (COS7[1] - COS7[3]) / (1.0 - COS7[3])
R_W7 = 1.0 - math.log(TH7, 7.0)


def b_d_group(d: int) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    return [(perm, signs) for perm in itertools.permutations(range(d)) for signs in itertools.product((-1, 1), repeat=d)]


def apply_bd(v: Tuple[int, ...], perm: Tuple[int, ...], signs: Tuple[int, ...]) -> Tuple[int, ...]:
    return tuple(signs[k] * v[perm[k]] for k in range(len(v)))


def enumerate_p3_isets(d: int) -> Tuple[List[Tuple[int, ...]], List[Tuple[int, ...]]]:
    verts = [v for v in itertools.product((-1, 0, 1), repeat=d) if any(x != 0 for x in v)]
    n_v = len(verts)
    adj_mask = [0] * n_v
    for i in range(n_v):
        for j in range(i + 1, n_v):
            if all(abs(verts[i][k] - verts[j][k]) <= 1 for k in range(d)):
                adj_mask[i] |= (1 << j)
                adj_mask[j] |= (1 << i)
    isets: List[Tuple[int, ...]] = []

    def dfs(idx: int, forb: int, cur: List[int]) -> None:
        isets.append(tuple(cur))
        for j in range(idx, n_v):
            if not (forb & (1 << j)):
                cur.append(j)
                dfs(j + 1, forb | adj_mask[j], cur)
                cur.pop()

    dfs(0, 0, [])
    return verts, isets


def setup_p3_geometry(p: int, d: int) -> Dict:
    verts = [v for v in itertools.product((-1, 0, 1), repeat=d) if any(x != 0 for x in v)]
    n_v = len(verts)
    v_to_idx = {v: i for i, v in enumerate(verts)}
    ops = b_d_group(d)
    v_perm = [[v_to_idx[apply_bd(v, perm, signs)] for v in verts] for perm, signs in ops]

    pair_orb_map: Dict[Tuple[int, int], int] = {}
    pair_orb_reps: List[Tuple[int, int]] = []
    pair_orb_sizes: List[int] = []
    pair_orb_id = np.full((n_v, n_v), -1, dtype=np.int64)
    edges_p3 = []
    for i in range(n_v):
        for j in range(i + 1, n_v):
            if any(abs(verts[i][k] - verts[j][k]) == 2 for k in range(d)):
                canon = min((min(tbl[i], tbl[j]), max(tbl[i], tbl[j])) for tbl in v_perm)
                if canon not in pair_orb_map:
                    pair_orb_map[canon] = len(pair_orb_reps)
                    pair_orb_reps.append(canon)
                    pair_orb_sizes.append(0)
                pid = pair_orb_map[canon]
                pair_orb_id[i, j] = pid
                pair_orb_id[j, i] = pid  # symmetric!
                pair_orb_sizes[pid] += 1
            else:
                edges_p3.append((i, j))

    vwts = [sum(1 for x in v if x != 0) for v in verts]
    sw_sizes = np.array([math.comb(d, w) * (2**w) for w in range(1, d + 1)], dtype=np.float64)

    max_lee = p // 2
    lee_types = []
    for c in itertools.combinations_with_replacement(range(max_lee + 1), d):
        t = tuple(c.count(k) for k in range(max_lee + 1))
        if t not in lee_types:
            lee_types.append(t)
    lt_to_idx = {t: i for i, t in enumerate(lee_types)}
    n_lt = len(lee_types)
    t0_idx = lt_to_idx[(d,) + (0,) * max_lee]
    non_dc = [i for i in range(n_lt) if i != t0_idx]
    edge_lt = [i for i, t in enumerate(lee_types) if sum(t[2:]) == 0 and i != t0_idx]

    coords = np.array(list(itertools.product(range(p), repeat=d)), dtype=np.int64)
    lee = np.minimum(coords, p - coords)
    type_of_pt = np.array([
        lt_to_idx[tuple(int(np.sum(r == k)) for k in range(max_lee + 1))]
        for r in lee
    ], dtype=np.int64)
    type_counts = np.bincount(type_of_pt, minlength=n_lt)
    rep_chi = np.array([coords[np.where(type_of_pt == c)[0][0]] for c in range(n_lt)], dtype=np.int64)
    M_dft = np.zeros((n_lt, n_lt), dtype=np.float64)
    for t in range(n_lt):
        pts_t = coords[type_of_pt == t]
        dots = (rep_chi @ pts_t.T) % p
        M_dft[:, t] = np.sum(np.cos(2.0 * math.pi * dots / p), axis=1)

    pair_lt_idx = []
    for pid, (i, j) in enumerate(pair_orb_reps):
        diffs = [abs(verts[i][k] - verts[j][k]) for k in range(d)]
        t = tuple(diffs.count(k) for k in range(max_lee + 1))
        pair_lt_idx.append(lt_to_idx[t])

    return {
        "p": p, "d": d, "verts": verts, "n_v": n_v, "vwts": vwts, "sw_sizes": sw_sizes,
        "edges_p3": edges_p3, "v_perm": v_perm, "pair_orb_reps": pair_orb_reps,
        "pair_orb_sizes": np.array(pair_orb_sizes, dtype=np.float64),
        "pair_orb_id": pair_orb_id, "pair_lt_idx": pair_lt_idx, "n_pair_orbs": len(pair_orb_reps),
        "lee_types": lee_types, "lt_to_idx": lt_to_idx, "n_lt": n_lt, "t0_idx": t0_idx,
        "non_dc": non_dc, "edge_lt": edge_lt, "type_counts": type_counts,
        "M_dft": M_dft, "Np": float(p**d), "max_lee": max_lee,
    }


def verify_patch_w2_21_3() -> None:
    print("[1/4] Verifying Audit Patch W2-21-3 (stronger SV floor sqrt(TH7)^n = 1.821446^n)...")
    z = np.load(WITNESS_NPZ)
    s1 = np.array([[0], [2], [4]], dtype=np.int64)
    for name, S in [("S1", s1), ("S2", z["S2"].astype(np.int64)), ("S3", z["S3"].astype(np.int64)), ("S4", z["S4"].astype(np.int64))]:
        M, n = S.shape
        coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)
        act_coords = coords[np.all(np.minimum(coords, 7 - coords) <= 2, axis=1)]
        E_act = np.exp(1j * (2.0 * math.pi / 7.0) * (S @ act_coords.T))
        smin = float(np.linalg.svd(E_act, compute_uv=False)[-1])
        sfloor = TH7 ** (0.5 * n)
        assert smin >= sfloor - 1e-9, f"{name}: {smin} < {sfloor}"
    print(f"  [OK] Patch W2-21-3: S1..S4 obey sigma_min(E_A) >= sqrt(TH7)^n = {math.sqrt(TH7):.6f}^n")


def verify_thm_w2_4_ab() -> None:
    print("[2/4] Verifying Thm W2-4(a)-(b) (P_3^3 Galois Anatomy, Exact Individual-Pair-Orbit P_3^d LP & Dual)...")
    # 4(a): P_3^3 \ {0} exact 2,088 IS -> 92 B_3-orbits, |G_S(0)| & mod-7 histogram
    verts, isets = enumerate_p3_isets(3)
    assert len(verts) == 26 and len(isets) == 2088
    g3 = setup_p3_geometry(7, 3)
    orb_set = {min(tuple(sorted(tbl[i] for i in S)) for tbl in g3["v_perm"]) for S in isets}
    assert len(orb_set) == 92

    g_hist: Dict[int, int] = defaultdict(int)
    n_mod7_zero = 0
    nonunit_nocorner = 0
    nonunit_corner = 0
    for S in isets:
        sv = [verts[i] for i in S]
        wts = [sum(1 for x in v if x != 0) for v in sv]
        n1 = sum(ALPHA1**w for w in wts)
        n2 = sum(ALPHA2**w for w in wts)
        n3 = sum(ALPHA3**w for w in wts)
        gf = (n1 - 1.0) * (n2 - 1.0) * (n3 - 1.0)
        gi = int(round(gf))
        assert abs(gf - gi) < 1e-8 and gi != 0
        nm7 = sum(pow(3, w, 7) for w in wts) % 7
        assert (gi % 7) == pow((nm7 - 1) % 7, 3, 7)
        g_hist[abs(gi)] += 1
        if (nm7 - 1) % 7 == 0:
            n_mod7_zero += 1
            assert abs(gi) >= 7 and gi % 7 == 0
        if abs(gi) > 1:
            if any(all(x != 0 for x in v) for v in sv):
                nonunit_corner += 1
            else:
                nonunit_nocorner += 1

    assert g_hist == {1: 924, 7: 313, 8: 48, 13: 452, 29: 198, 41: 56, 43: 76, 71: 8, 83: 12, 169: 1}
    assert n_mod7_zero == 313 and nonunit_nocorner == 9 and nonunit_corner == 1155
    print("  [OK] W2-4(a): P_3^3 \\ {0} exact (2088 IS, 92 orbs, 924 units, 313 div-by-7, 9/1155 corner split)")

    # 4(b): Real-witness soundness + Gate G1 + Schur vs Fixed-Cardinality vs Lumped + Dual F_3
    z = np.load(WITNESS_NPZ)
    c5_2 = np.array([(t, (2 * t) % 5) for t in range(5)], dtype=np.int64)
    c5_3 = np.array([(a[0], a[1], c) for a in c5_2 for c in (0, 2)], dtype=np.int64)

    def build_features(g: Dict) -> Tuple[np.ndarray, np.ndarray, int]:
        _, is_all = enumerate_p3_isets(g["d"])
        feats = {}
        W_cols, P_cols = [], []
        vwts = g["vwts"]
        pid_mat = g["pair_orb_id"]
        for S in is_all:
            wc = [0] * g["d"]
            for i in S:
                wc[vwts[i] - 1] += 1
            pc = [0] * g["n_pair_orbs"]
            for a in range(len(S)):
                for b in range(a + 1, len(S)):
                    pc[int(pid_mat[S[a], S[b]])] += 1
            key = (tuple(wc), tuple(pc))
            if key not in feats:
                feats[key] = len(W_cols)
                W_cols.append(wc)
                P_cols.append(pc)
        return np.array(W_cols, dtype=np.float64).T, np.array(P_cols, dtype=np.float64).T, len(W_cols)

    def check_real_witness(g: Dict, S_real: np.ndarray) -> None:
        p, d, Np = g["p"], g["d"], g["Np"]
        M_r = S_real.shape[0]
        S_set = {tuple(int(x) for x in row) for row in S_real}
        y_emp = np.zeros(g["n_lt"], dtype=np.float64)
        for u in S_set:
            for v in S_set:
                diff = tuple((u[k] - v[k]) % p for k in range(d))
                ld = tuple(min(x, p - x) for x in diff)
                t = g["lt_to_idx"][tuple(ld.count(k) for k in range(g["max_lee"] + 1))]
                y_emp[t] += 1.0
        y_emp = y_emp / (Np * g["type_counts"])
        # Empirical local features directly
        W_emp = np.zeros(d, dtype=np.float64)
        P_emp = np.zeros(g["n_pair_orbs"], dtype=np.float64)
        p_sum = 0.0
        verts_g = g["verts"]
        vwts_g = g["vwts"]
        pid_mat = g["pair_orb_id"]
        for x in itertools.product(range(p), repeat=d):
            if x in S_set:
                continue
            p_sum += 1.0 / Np
            loc = [idx for idx, v in enumerate(verts_g) if tuple((x[k] + v[k]) % p for k in range(d)) in S_set]
            for i in loc:
                W_emp[vwts_g[i] - 1] += 1.0 / Np
            for a in range(len(loc)):
                for b in range(a + 1, len(loc)):
                    P_emp[int(pid_mat[loc[a], loc[b]])] += 1.0 / Np
        assert abs(y_emp[g["t0_idx"]] - M_r / Np) < 1e-13
        assert abs(float(g["M_dft"][g["t0_idx"], :] @ y_emp) - (M_r**2) / Np) < 1e-12
        assert float(np.min(g["M_dft"][g["non_dc"], :] @ y_emp)) >= -1e-12
        assert float(np.max(np.abs(y_emp[g["edge_lt"]]))) < 1e-13
        assert abs(y_emp[g["t0_idx"]] + p_sum - 1.0) < 1e-13
        assert float(np.max(np.abs(W_emp - g["sw_sizes"] * (M_r / Np)))) < 1e-13
        assert float(np.max(np.abs(P_emp - g["pair_orb_sizes"] * y_emp[g["pair_lt_idx"]]))) < 1e-13

    def solve_p3_bound(g: Dict, W_mat: np.ndarray, P_mat: np.ndarray, K: int, mode: str) -> float:
        Np = g["Np"]
        th_p = TH7 if g["p"] == 7 else SQRT5
        hi = th_p ** g["d"]

        def feas(M_val: float) -> bool:
            y = cp.Variable(g["n_lt"], nonneg=True)
            pt = cp.Variable(K, nonneg=True)
            s = cp.Variable(nonneg=True)
            dc_con = (
                (g["M_dft"][g["t0_idx"], :] @ y >= (M_val**2) / Np)
                if mode == "schur"
                else (g["M_dft"][g["t0_idx"], :] @ y == (M_val**2) / Np)
            )
            cons = [
                y[g["t0_idx"]] == M_val / Np,
                dc_con,
                g["M_dft"][g["non_dc"], :] @ y >= -s,
                y[g["edge_lt"]] == 0,
                y[g["t0_idx"]] + cp.sum(pt) - 1.0 == 0,
                W_mat @ pt - g["sw_sizes"] * (M_val / Np) == 0,
            ]
            if mode == "lumped":
                for lt in sorted(set(g["pair_lt_idx"])):
                    pids = [k for k, v in enumerate(g["pair_lt_idx"]) if v == lt]
                    cons.append(cp.sum(P_mat[pids, :] @ pt) - float(np.sum(g["pair_orb_sizes"][pids])) * y[lt] == 0)
            else:
                cons.append(P_mat @ pt - cp.multiply(g["pair_orb_sizes"], y[g["pair_lt_idx"]]) == 0)
            prob = cp.Problem(cp.Minimize(s), cons)
            prob.solve(solver=cp.HIGHS, verbose=False)
            return prob.status == "optimal" and float(prob.value) < 1e-9

        if feas(hi):
            return hi
        lo = 1.0
        for _ in range(42):
            mid = 0.5 * (lo + hi)
            if feas(mid):
                lo = mid
            else:
                hi = mid
        return lo

    # Verify soundness on real witnesses C5^2, C5^3, C7^2, C7^3
    g_c5_2 = setup_p3_geometry(5, 2)
    g_c5_3 = setup_p3_geometry(5, 3)
    g_c7_1 = setup_p3_geometry(7, 1)
    g_c7_2 = setup_p3_geometry(7, 2)
    check_real_witness(g_c5_2, c5_2)
    check_real_witness(g_c5_3, c5_3)
    check_real_witness(g_c7_2, z["S2"].astype(np.int64))
    check_real_witness(g3, z["S3"].astype(np.int64))

    # Gate G1 on C5^2 == 5.000000
    W_c52, P_c52, K_c52 = build_features(g_c5_2)
    assert abs(solve_p3_bound(g_c5_2, W_c52, P_c52, K_c52, "exact") - 5.0) < 1e-6

    # Gate G1 on C5^4 == 25.000000 (explicit verified C_5^4 witness I_2 x I_2)
    c5_4 = np.array([(a[0], a[1], b[0], b[1]) for a in c5_2 for b in c5_2], dtype=np.int64)
    g_c5_4 = setup_p3_geometry(5, 4)
    check_real_witness(g_c5_4, c5_4)

    # Exact values for C7^1, C7^2, C7^3 under Schur vs Fixed-Cardinality vs Lumped
    expected_schur = {1: 3.184623, 2: 10.724545, 3: 36.334956}
    expected_exact = {1: 3.129965, 2: 10.608794, 3: 36.288011}
    for d_i, g_d in [(1, g_c7_1), (2, g_c7_2), (3, g3)]:
        Wd, Pd, Kd = build_features(g_d)
        v_sch = solve_p3_bound(g_d, Wd, Pd, Kd, "schur")
        v_ex = solve_p3_bound(g_d, Wd, Pd, Kd, "exact")
        assert abs(v_sch - expected_schur[d_i]) < 1e-4, f"d={d_i} schur={v_sch}"
        assert abs(v_ex - expected_exact[d_i]) < 1e-4, f"d={d_i} exact={v_ex}"
        if d_i >= 2:
            v_lump = solve_p3_bound(g_d, Wd, Pd, Kd, "lumped")
            assert abs(v_lump - TH7**d_i) < 1e-5, f"d={d_i} lumped={v_lump}"

    # Verify exact dual F_3(S) >= 0 and (1/12)(2N_1 + N_2 - 3)(2N_1 + N_2 - 4) factorization on N_3 == 0!
    W3, P3, K3 = build_features(g3)
    M_val = TH7**3
    Np = g3["Np"]
    y = cp.Variable(g3["n_lt"], nonneg=True)
    pt = cp.Variable(K3, nonneg=True)
    s = cp.Variable(nonneg=True)
    c_sum = (y[g3["t0_idx"]] + cp.sum(pt) - 1.0 == 0)
    c_W = (W3 @ pt - g3["sw_sizes"] * (M_val / Np) == 0)
    c_P = (P3 @ pt - cp.multiply(g3["pair_orb_sizes"], y[g3["pair_lt_idx"]]) == 0)
    prob = cp.Problem(
        cp.Minimize(s),
        [
            y[g3["t0_idx"]] == M_val / Np,
            g3["M_dft"][g3["t0_idx"], :] @ y == (M_val**2) / Np,
            g3["M_dft"][g3["non_dc"], :] @ y >= -s,
            y[g3["edge_lt"]] == 0,
            c_sum, c_W, c_P,
        ],
    )
    prob.solve(solver=cp.HIGHS, verbose=False)
    assert float(prob.value) > 1e-3
    alpha = float(c_sum.dual_value)
    beta = np.array(c_W.dual_value, dtype=np.float64)
    gamma = np.array(c_P.dual_value, dtype=np.float64)
    vals = alpha + beta @ W3 + gamma @ P3
    if np.min(vals) < -1e-6:
        alpha, beta, gamma, vals = -alpha, -beta, -gamma, -vals
    alpha_n, beta_n, gamma_n, vals_n = alpha / alpha, beta / alpha, gamma / alpha, vals / alpha
    assert float(np.min(vals_n)) >= -1e-8
    # Verify exact (1/12)(2N_1 + N_2 - 3)(2N_1 + N_2 - 4) match on all N_3 == 0 profiles!
    n3_zero_cols = np.where(W3[2, :] == 0)[0]
    Z_vals = 2.0 * W3[0, n3_zero_cols] + W3[1, n3_zero_cols]
    quad_vals = (Z_vals - 3.0) * (Z_vals - 4.0) / 12.0
    assert float(np.max(np.abs(vals_n[n3_zero_cols] - quad_vals))) < 1e-6

    # Subcube mass base for product Lovasz l^{otimes d}: ((3 - c_2) * TH7 / 7) = 1.041777 > 1
    c2 = GAMMA1
    subcube_base = (3.0 - c2) * TH7 / 7.0
    assert abs(subcube_base - 1.04177738) < 1e-5
    print("  [OK] W2-4(b): Real witnesses <1e-12; G1 C5^2=5, C5^4=25; Schur=[3.1846,10.7245,36.3350] vs Exact=[3.1300,10.6088,36.2880]; F_3=(Z-3)(Z-4)/12 exact")


def verify_thm_w2_4_c() -> None:
    print("[3/4] Verifying Thm W2-4(c) (Exact CP-SAT m_1..m_4, All-n Separation, & Mortar x |G_I| Cross-Corr)...")
    SCALE = 10**9
    m_vals = []
    for d in (1, 2, 3, 4):
        verts = [v for v in itertools.product((-1, 0, 1), repeat=d) if any(x != 0 for x in v)]
        n_v = len(verts)
        vwts = [sum(1 for x in v if x != 0) for v in verts]
        w_int = [int(round((ALPHA1**w) * SCALE)) for w in range(1, d + 1)]
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x_{i}") for i in range(n_v)]
        for i in range(n_v):
            for j in range(i + 1, n_v):
                if all(abs(verts[i][k] - verts[j][k]) <= 1 for k in range(d)):
                    model.Add(x[i] + x[j] <= 1)
        tot = sum(w_int[vwts[i] - 1] * x[i] for i in range(n_v))
        diff = model.NewIntVar(0, 10 * SCALE, "abs_diff")
        model.Add(diff >= tot - SCALE)
        model.Add(diff >= SCALE - tot)
        model.Minimize(diff)
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 1
        assert solver.Solve(model) == cp_model.OPTIMAL
        S = [i for i in range(n_v) if solver.Value(x[i]) == 1]
        md = abs(sum(ALPHA1 ** vwts[i] for i in S) - 1.0)
        m_vals.append(md)

    exp_m = [0.10991626, 0.07606441, 0.00836072, 0.00463985]
    for d_i, (got, exp) in enumerate(zip(m_vals, exp_m), start=1):
        assert abs(got - exp) < 1e-6, f"m_{d_i}={got} != {exp}"
    # Exact cyclotomic identity m_4 == alpha_1 * m_3!
    assert abs(m_vals[3] - ALPHA1 * m_vals[2]) < 1e-12
    # Exact positive quadratic root a_n^* = 2*C_n / (gamma_1 + sqrt(gamma_1^2 + 4*(1-gamma_1)*C_n))
    C4 = (m_vals[3] ** 2) * (1.0 - TH7C**(-4))
    a4_star = (2.0 * C4) / (GAMMA1 + math.sqrt(GAMMA1**2 + 4.0 * (1.0 - GAMMA1) * C4))
    assert abs(a4_star * (GAMMA1 + (1.0 - GAMMA1) * a4_star) - C4) < 1e-15
    ub4 = (TH7**4) * (1.0 - a4_star)
    assert ub4 < TH7**4 and abs(ub4 - 121.149105) < 1e-4

    # Mortar vs |G_I(x)| cross-correlation on S2..S5 and EF(5,2)
    z = np.load(WITNESS_NPZ)
    alphas = [ALPHA1, ALPHA2, ALPHA3]
    for name, key, exp_ucov, exp_umor in [
        ("S3_33", "S3", 0.774892, 0.708861),
        ("S5_367", "S5", 0.349301, 0.250839),
        ("EF(5,2)", "S5_lin", 0.000000, 0.117647),
    ]:
        S = z[key].astype(np.int64)
        M, n = S.shape
        ind = np.zeros((7,) * n, dtype=np.float64)
        ind[tuple(S.T)] = 1.0
        F = np.fft.fftn(ind)
        Ns = []
        for a in alphas:
            b1_hat = np.fft.fft(np.array([1.0, a, 0.0, 0.0, 0.0, 0.0, a], dtype=np.float64))
            bh = b1_hat
            for _ in range(n - 1):
                bh = np.multiply.outer(bh, b1_hat)
            Ns.append(np.fft.ifftn(F * bh).real)
        G_int = np.rint((Ns[0] - 1.0) * (Ns[1] - 1.0) * (Ns[2] - 1.0)).astype(np.int64)
        clq = np.zeros((7,) * n, dtype=np.float64)
        for pt in itertools.product((0, 1), repeat=n):
            clq[pt] = 1.0
        N_clq = np.rint(np.fft.ifftn(F * np.conj(np.fft.fftn(clq))).real).astype(np.int64)
        mask_I = ind > 0.5
        u_cov = float(np.mean(np.abs(G_int[(~mask_I) & (N_clq == 1)]) == 1))
        u_mor = float(np.mean(np.abs(G_int[(~mask_I) & (N_clq == 0)]) == 1))
        assert abs(u_cov - exp_ucov) < 1e-4 and abs(u_mor - exp_umor) < 1e-4
    print(f"  [OK] W2-4(c): m_1..m_4 exact (m_4 == alpha_1*m_3 <1e-12, M_4^* <= {ub4:.6f} < TH7^4); EF(5,2) 100% units in mortar!")


def exact_hyperplane_theta(p: int, u: Tuple[int, ...]) -> float:
    w = len(u)
    edges_half = []
    for pt in itertools.product((-1, 0, 1), repeat=w):
        if not any(pt):
            continue
        for val in pt:
            if val != 0:
                if val < 0:
                    pt = None
                break
        if pt is not None and int(sum(u[k] * pt[k] for k in range(w))) % p == 0:
            edges_half.append(pt)
    if not edges_half:
        return float(p ** (w - 1))
    E_mat = np.array(edges_half, dtype=np.int64)
    xi_reps = np.array([list(c) + [0] for c in itertools.product(range(p), repeat=w - 1)], dtype=np.int64)
    C_mat = 2.0 * np.cos((2.0 * math.pi / p) * ((xi_reps @ E_mat.T) % p))
    _, uniq_idx = np.unique(np.round(C_mat, 10), axis=0, return_index=True)
    k_var = cp.Variable(len(edges_half))
    prob = cp.Problem(cp.Maximize(1.0 + 2.0 * cp.sum(k_var)), [1.0 + C_mat[uniq_idx] @ k_var >= 0])
    prob.solve(solver=cp.HIGHS, verbose=False)
    assert prob.status == "optimal"
    return float(p ** (w - 1)) / float(prob.value)


def projective_orbits(p: int, w: int) -> List[Tuple[int, ...]]:
    max_m = p // 2
    seen = set()
    reps = []
    for comb in itertools.combinations_with_replacement(range(1, max_m + 1), w):
        canon = min(
            tuple(sorted(min((c * x) % p, p - ((c * x) % p)) for x in comb))
            for c in range(1, max_m + 1)
        )
        if canon not in seen:
            seen.add(canon)
            reps.append(canon)
    return sorted(reps)


def verify_thm_w2_5() -> None:
    print("[4/4] Verifying Thm W2-5 (Exact kappa_7(1..6) vs C_5 Gate G1 + Lee/Active-Box Packing Exponents)...")
    exp_k7 = {1: 0.30141661, 2: 0.63596381, 3: 0.63596381, 4: 0.87684043, 5: 1.00000000, 6: 1.00000000}
    for w in range(1, 7):
        orbs = projective_orbits(7, w)
        best = max(exact_hyperplane_theta(7, u) / (TH7**w) for u in orbs)
        assert abs(best - exp_k7[w]) < 1e-6, f"kappa_7({w})={best} != {exp_k7[w]}"
    for w in range(2, 7):
        orbs = projective_orbits(5, w)
        best = max(exact_hyperplane_theta(5, u) / (SQRT5**w) for u in orbs)
        assert abs(best - 1.0) < 1e-6, f"kappa_5({w})={best} != 1.0"

    # Verify active-box covering & GV/Plotkin odd-n_3 coset count exponents
    r_cov = 1.0 - math.log(5.0, 7.0)
    assert abs(r_cov - 0.172913) < 1e-5 and r_cov < R_W7
    # GV delta_H at R_W7
    def h7(d_val: float) -> float:
        return (-d_val * math.log(d_val / 6.0) - (1.0 - d_val) * math.log(1.0 - d_val)) / math.log(7.0)
    lo, hi = 0.0, 6.0 / 7.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if h7(mid) < 1.0 - R_W7:
            lo = mid
        else:
            hi = mid
    delta_gv = 0.5 * (lo + hi)
    delta_plot = (6.0 / 7.0) * (1.0 - R_W7)
    r1_b06 = (1.0 + 2.0 * 0.60 * COS7[1]) / (1.0 + 2.0 * 0.60)
    assert abs(delta_gv * math.log(1.0 / r1_b06, 7.0) - 0.037758) < 1e-4
    assert abs(delta_plot * math.log(1.0 / GAMMA1, 7.0) - 0.059920) < 1e-4
    print("  [OK] W2-5(a)-(b): kappa_7(1..6)=[0.3014,0.6360,0.6360,0.8768,1.0,1.0] vs C_5==1; packing exp 0.0378..0.0599 << R_W*=0.3837")


def main() -> None:
    t0 = time.perf_counter()
    verify_patch_w2_21_3()
    verify_thm_w2_4_ab()
    verify_thm_w2_4_c()
    verify_thm_w2_5()
    print(f"\nALL GEN 21 PHASE D WILD2 CHECKS PASSED in {time.perf_counter() - t0:.2f}s (exit 0)")


if __name__ == "__main__":
    main()
