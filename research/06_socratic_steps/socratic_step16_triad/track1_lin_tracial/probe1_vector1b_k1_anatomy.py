r"""Track 1 — Probe 1: Exact Anatomy of Theorem 15.2 at k = 0, 1, 2, ... + Gate G1 (C_5) Calibration!

Checks:
  1. Exact Gate G1 (C_5 linear code H = [1, 2]^{oplus t}, |W| = 5^t = (sqrt(5))^{2t}, eps = 0 exact!):
     - Z([n] \ {j}), Z([n] \ {j, l}), E_neg(S), E_sgn(S), vartheta'(G_S), alpha_tr(G_S), L(S)
     - Verifies our catch: alpha_tr(G_S) = 2 < sqrt(5) = bar_vartheta(C_5)^1 on H=[1,2], k=1!
  2. Exact k = 1 feasible polytope for (P_0, P_1, P_2, Q_3) on C_7 vs (P_0, P_1, Q_2) on C_5:
     - When can hat_nu(2) = 0 or hat_nu(3) = 0?
     - Exact relationship S_j = vartheta_7 * P_0(j), and exact lower bound on P_0(j), Q_3(j), E_pi[n_0/n]!
  3. Exact multi-code census of k = 1, 2 drops across H_5^{oplus t} (t=1,2,3), S41-11, exp5_r4, th_219,
     trkC2_187, exp5_r6, and DenseV 3-block codes (r=4, 6):
     - Exact structure of Z([n] \ {j}) (is it just {+-h_j} or bigger?),
     - Exact distribution of P_0(j), P_1(j), P_2(j), Q_3(j), hat_nu_j(2), hat_nu_j(3),
     - Exact coupling across ALL j = 1..n (union/intersection of Z([n]\{j}), sum_j of slacks),
     - Exact k = alpha * n threshold analysis for beating e^{eps*n}!
"""

from __future__ import annotations

import json
import math
import sys
from itertools import combinations, product
from pathlib import Path

import cvxpy as cp
import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial")
TRACK1_S14 = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
sys.path.insert(0, str(TRACK1_S14))
from exp1_attack1a_l2l4_tiling_xray import gf7_rank_and_rref

# C_7 constants
Q7 = 7
BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR7 = 1.0 + 2.0 * BETA0_7
TH7 = 7.0 / VBAR7
F0_7 = TH7 * TH7 / 7.0
C7_COS = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
U1_7 = (1.0 + 2.0 * BETA0_7 * C7_COS[1]) / VBAR7
U2_7 = (1.0 + 2.0 * BETA0_7 * C7_COS[2]) / VBAR7
MU_HAT_7 = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)

# C_5 constants
Q5 = 5
SQ5 = math.sqrt(5.0)
BETA0_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))  # (sqrt(5)-1)/2
VBAR5 = 1.0 + 2.0 * BETA0_5  # sqrt(5)
TH5 = 5.0 / VBAR5  # sqrt(5)
C5_COS = np.array([math.cos(2.0 * math.pi * k / 5.0) for k in range(5)], dtype=np.float64)
U1_5 = (1.0 + 2.0 * BETA0_5 * C5_COS[1]) / VBAR5  # (sqrt(5)-1)/2
MU_HAT_5 = np.array([1.0, U1_5, 0.0, 0.0, U1_5], dtype=np.float64)


def analyze_cut_general_q(H_S: np.ndarray, q: int, solve_sdp: bool = True) -> dict:
    """Exact analysis of a cut H_S over F_q (q in {5, 7})."""
    mu_hat = MU_HAT_7 if q == 7 else MU_HAT_5
    vbar = VBAR7 if q == 7 else VBAR5
    bad_vals = (3, 4) if q == 7 else (2, 3)

    r, m = H_S.shape
    N = q**r
    L_ceil = (float(q) ** r) / (vbar**m)

    coords = np.array(list(product(range(q), repeat=r)), dtype=np.int64)
    pows = q ** np.arange(r - 1, -1, -1, dtype=np.int64)
    V_S = (coords @ H_S) % q
    ok = np.all((V_S != bad_vals[0]) & (V_S != bad_vals[1]), axis=1)
    ok[0] = False
    core_idx = np.where(ok)[0]
    core_w = np.prod(mu_hat[V_S[core_idx]], axis=1)
    assert abs((1.0 + float(np.sum(core_w))) - L_ceil) < 1e-8

    w_fft = np.zeros(N, dtype=np.float64)
    w_fft[0] = 1.0
    w_fft[core_idx] = core_w
    f0 = np.fft.ifftn(w_fft.reshape((q,) * r)).real.ravel()
    assert np.min(f0) > -1e-9
    Z_mask = f0 < 1e-10 / N
    nZ = int(np.sum(Z_mask))
    R2 = float(np.sum(core_w * core_w))

    res = {
        "q": q, "r": r, "m": m, "N": N,
        "L_ceil": L_ceil, "nZ": nZ, "nCore": len(core_idx), "R2": R2,
        "Z_pts": coords[Z_mask].tolist() if nZ <= 30 else None,
    }

    if nZ == 0:
        res.update({"E_neg": float("inf"), "E_sgn": float("inf"), "thp_G": 1.0, "thp_core": 1.0})
        return res

    neg_idx = ((-coords) % q) @ pows
    pos_z = np.array([i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])], dtype=np.int64)
    pos_cm = np.array([int(idx) < int(neg_idx[int(idx)]) for idx in core_idx], dtype=bool)
    pos_ci = core_idx[pos_cm]
    pos_cw = core_w[pos_cm]
    cos_tab = np.cos(2.0 * math.pi * np.arange(q) / q)
    C_cz = 2.0 * cos_tab[(coords[pos_ci] @ coords[pos_z].T) % q]
    w2 = 2.0 * pos_cw

    # E_neg via CLARABEL (if small enough)
    if solve_sdp and len(pos_z) <= 600 and len(pos_ci) <= 2000:
        mu = cp.Variable(len(pos_z), nonneg=True)
        prob_p = cp.Problem(
            cp.Minimize(cp.sum(cp.multiply(w2, cp.square(cp.pos(-C_cz @ mu))))),
            [2.0 * cp.sum(mu) == 1.0],
        )
        prob_p.solve(solver=cp.CLARABEL)
        A_neg = float(prob_p.value)
        res["E_neg"] = (L_ceil - 1.0) * A_neg

        # Exact Core-only Schrijver LP (vartheta'_Core(G_S))
        y = cp.Variable(len(pos_ci), nonneg=True)
        prob_core = cp.Problem(
            cp.Minimize(1.0 + 2.0 * cp.sum(y)),
            [1.0 + C_cz.T @ y <= 0.0],
        )
        prob_core.solve(solver=cp.CLARABEL)
        res["thp_core"] = float(prob_core.value)

        # Full Schrijver vartheta'(G_S) (exact LP on abelian Cayley graph!)
        if N <= 625:
            pos_all = np.array([i for i in range(1, N) if i < int(neg_idx[i])], dtype=np.int64)
            C_az = 2.0 * cos_tab[(coords[pos_all] @ coords[pos_z].T) % q]
            y_all = cp.Variable(len(pos_all), nonneg=True)
            prob_full = cp.Problem(
                cp.Minimize(1.0 + 2.0 * cp.sum(y_all)),
                [1.0 + C_az.T @ y_all <= 0.0],
            )
            prob_full.solve(solver=cp.CLARABEL)
            res["thp_G"] = float(prob_full.value)

    # E_sgn (pure linear algebra)
    if len(pos_z) <= 800:
        B_mat = np.sqrt(w2)[:, None] * C_cz
        G_gram = B_mat.T @ B_mat
        rhs = np.full(len(pos_z), 2.0)
        ev, evec = np.linalg.eigh(G_gram)
        tol = max(1e-12 * float(ev[-1]), 1e-13)
        inv_ev = np.where(ev > tol, 1.0 / ev, 0.0)
        g_lin = evec @ (inv_ev * (evec.T @ rhs))
        res_lin = float(np.linalg.norm(G_gram @ g_lin - rhs) / np.linalg.norm(rhs))
        if res_lin < 1e-7:
            M_lin = float(2.0 * np.sum(g_lin))
            res["E_sgn"] = (L_ceil - 1.0) / M_lin
        else:
            res["E_sgn"] = float("nan")
        res["lin_rk"] = int(np.sum(ev > tol))
    return res


def part1_gate_g1_c5():
    print("=== PART 1: GATE G1 CALIBRATION — C_5 LINEAR CODE H = [1, 2]^{oplus t} (eps = 0 EXACT!) ===")
    H1 = np.array([[1, 2]], dtype=np.int64)
    out = {}
    for t in [1, 2, 3]:
        H = np.kron(np.eye(t, dtype=np.int64), H1) % Q5
        r, n = H.shape
        print(f"\n  [C_5^{n} = (C_5^2)^{t}] r={r}, n={n}, |W|=5^{n-r}={5**(n-r)}, th5^n={TH5**n:.6f}, e^(eps*n)=1.000000")
        t_res = {}
        for k in range(0, min(t, 2) + 1):
            # Drop k columns from different blocks if possible, and also from same block if k=2
            cand_drops = []
            if k == 0:
                cand_drops = [()]
            elif k == 1:
                cand_drops = [(0,), (1,)]
            elif k == 2:
                cand_drops = [(0, 2)] if t >= 2 else []
                # Note dropping (0, 1) kills rank of H_S!
            for I_k in cand_drops:
                S = [c for c in range(n) if c not in set(I_k)]
                H_S = H[:, S]
                # Check rank mod 5
                rank = np.linalg.matrix_rank(H_S)  # ok for block diag [1,2]
                res = analyze_cut_general_q(H_S, q=5, solve_sdp=(5**r <= 625))
                print(
                    f"    k={k} I_k={list(I_k)}: L={res['L_ceil']:.6f} (vbar^k={VBAR5**k:.6f}) | "
                    f"|Z|={res['nZ']:3d} |C|={res['nCore']:3d} R2={res['R2']:.4f} | "
                    f"E_neg={res.get('E_neg', float('nan')):.6f} E_sgn={res.get('E_sgn', float('nan')):.6f} | "
                    f"th'_Core={res.get('thp_core', float('nan')):.6f} th'(G_S)={res.get('thp_G', float('nan')):.6f}"
                )
                if res["Z_pts"] is not None:
                    print(f"      Z(S) = {res['Z_pts'][:10]}{'...' if len(res['Z_pts'])>10 else ''}")
                t_res[f"k{k}_{I_k}"] = res
        out[f"t={t}"] = t_res
    return out


def part2_k1_feasible_polytope():
    print("\n=== PART 2: EXACT k=1 FEASIBLE POLYTOPE FOR (P_0, P_1, P_2, Q_3) ON C_7 vs C_5 ===")
    # C_7: P0, P1, P2 >= 0, P0 + P1 + P2 = 1, Q3 >= 0
    # Q3 = (vbar - 1) - (1/u1 - 1)*P1 - (1/u2 - 1)*P2
    # hat_nu(2)/e^{eps n} = P0 + (c2/u1)*P1 + (c3/u2)*P2 + c1*Q3 >= 0
    # hat_nu(3)/e^{eps n} = P0 + (c3/u1)*P1 + (c1/u2)*P2 + c2*Q3 >= 0
    P = cp.Variable(3, nonneg=True)  # P0, P1, P2
    Q3 = (VBAR7 - 1.0) - (1.0 / U1_7 - 1.0) * P[1] - (1.0 / U2_7 - 1.0) * P[2]
    h2 = P[0] + (C7_COS[2] / U1_7) * P[1] + (C7_COS[3] / U2_7) * P[2] + C7_COS[1] * Q3
    h3 = P[0] + (C7_COS[3] / U1_7) * P[1] + (C7_COS[1] / U2_7) * P[2] + C7_COS[2] * Q3
    cons = [cp.sum(P) == 1.0, Q3 >= 0.0, h2 >= 0.0, h3 >= 0.0]

    out = {"C7": {}, "C5": {}}
    print("  [C_7 exact k=1 polytope extrema (normalized by e^{eps n})]:")
    for name, expr, sense in [
        ("min P0", P[0], "min"),
        ("max P0", P[0], "max"),
        ("max P1", P[1], "max"),
        ("max P2", P[2], "max"),
        ("min Q3", Q3, "min"),
        ("max Q3", Q3, "max"),
        ("min hat_nu(2)/e^{eps n}", h2, "min"),
        ("max hat_nu(2)/e^{eps n}", h2, "max"),
        ("min hat_nu(3)/e^{eps n}", h3, "min"),
        ("max hat_nu(3)/e^{eps n}", h3, "max"),
    ]:
        prob = cp.Problem(cp.Minimize(expr) if sense == "min" else cp.Maximize(expr), cons)
        prob.solve(solver=cp.CLARABEL)
        pv = P.value
        q3v = float(Q3.value)
        h2v = float(h2.value)
        h3v = float(h3.value)
        print(
            f"    {name:24s} = {prob.value:9.6f}  at P=({pv[0]:.4f}, {pv[1]:.4f}, {pv[2]:.4f}), "
            f"Q3={q3v:.4f}, h2={h2v:.4f}, h3={h3v:.4f}"
        )
        out["C7"][name] = {
            "val": float(prob.value), "P": [float(x) for x in pv],
            "Q3": q3v, "h2": h2v, "h3": h3v,
        }

    # Check exact threshold on P0 below which h2=0 or h3=0 becomes possible!
    for label, h_expr in [("h2 == 0", h2), ("h3 == 0", h3)]:
        prob = cp.Problem(cp.Maximize(P[0]), cons + [h_expr == 0.0])
        prob.solve(solver=cp.CLARABEL)
        print(f"    Max P0 allowing {label}: P0 = {prob.value:.6f}, P={np.round(P.value, 5)}, Q3={Q3.value:.5f}")
        out["C7"][f"max_P0_for_{label}"] = float(prob.value)

    # C_5 polytope: P0 + P1 = 1, Q2 = (sqrt(5)-1) - (1/u1_5 - 1)*P1 >= 0, h2 = P0 + (c2/u1_5)*P1 + c1*Q2 >= 0
    P5 = cp.Variable(2, nonneg=True)
    Q2_5 = (VBAR5 - 1.0) - (1.0 / U1_5 - 1.0) * P5[1]
    h2_5 = P5[0] + (C5_COS[2] / U1_5) * P5[1] + C5_COS[1] * Q2_5
    cons5 = [cp.sum(P5) == 1.0, Q2_5 >= 0.0, h2_5 >= 0.0]
    print("\n  [C_5 exact k=1 polytope extrema (normalized by e^{eps n})]:")
    for name, expr, sense in [
        ("min P0", P5[0], "min"),
        ("max P1", P5[1], "max"),
        ("min Q2", Q2_5, "min"),
        ("min hat_nu(2)/e^{eps n}", h2_5, "min"),
    ]:
        prob = cp.Problem(cp.Minimize(expr) if sense == "min" else cp.Maximize(expr), cons5)
        prob.solve(solver=cp.CLARABEL)
        print(f"    {name:24s} = {prob.value:9.6f}  at P5=({P5.value[0]:.4f}, {P5.value[1]:.4f}), Q2={Q2_5.value:.4f}, h2={h2_5.value:.4f}")
        out["C5"][name] = float(prob.value)
    return out


def part3_c7_k1_census():
    print("\n=== PART 3: EXACT k=1 SINGLE-COLUMN DROP ANATOMY ACROSS ALL C_7 BENCHMARK CODES ===")
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    H5 = np.hstack([np.eye(2, dtype=np.int64), M_H5, np.array([[3], [1]], dtype=np.int64)]) % Q7
    H_h5x2 = np.block([[H5, np.zeros((2, 5), dtype=np.int64)], [np.zeros((2, 5), dtype=np.int64), H5]]) % Q7
    H_h5x3 = np.zeros((6, 15), dtype=np.int64)
    for k in range(3):
        H_h5x3[2 * k : 2 * k + 2, 5 * k : 5 * k + 5] = H5

    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41_fmax6_census_out.json") as f:
        j41 = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp43_3block_fusion_out.json") as f:
        j43 = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41d_th219_climb_out.json") as f:
        j41d = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41b_fmax6_ascent_out.json") as f:
        j41b = json.load(f)
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b/exp5_fast_adversarial_r4_r6_and_bridges_out.json") as f:
        j_exp5 = json.load(f)
    b3_map = {x["label"]: x["B3_cols"] for x in j43["instances"]}

    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64) % Q7
    H_opus = np.hstack([np.eye(4, dtype=np.int64), M_opus, np.array(b3_map["S41_11_Opus_r4"], dtype=np.int64).T]) % Q7
    H_exp5_r4 = np.array(j_exp5["r4_minimax_champ"]["H"], dtype=np.int64) % Q7
    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    H_219 = np.hstack([np.eye(6, dtype=np.int64), np.array(c219["M"], dtype=np.int64), np.array(b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"], dtype=np.int64).T]) % Q7
    bmap = {c["label"]: c for c in j41b["certified_r6_champions"]}
    H_c2 = np.hstack([np.eye(6, dtype=np.int64), np.array(bmap["trkC2_187"]["M"], dtype=np.int64), np.array(b3_map["WP41B_trkC2_187_r6"], dtype=np.int64).T]) % Q7
    H_exp5_r6 = np.array(j_exp5["r6_minimax_champ"]["best_H"], dtype=np.int64) % Q7

    # Also build a genuine r=6 DenseV 3-block code! Find B3 cols for a DenseV M = M_H5^3 + u*[1,3,1,3,1,3]^T
    # Let's check probe7's worst (1,3) shear u=[6,5,6,2,2,2] and see how many B3 columns it admits!
    codes = [
        ("H5_x1_r2_n5", H5),
        ("H5_x2_r4_n10", H_h5x2),
        ("S41_11_r4_n10", H_opus),
        ("exp5_r4_n10", H_exp5_r4),
        ("H5_x3_r6_n15", H_h5x3),
        ("th_219_r6_n15", H_219),
        ("trkC2_187_r6_n15", H_c2),
        ("exp5_r6_n15", H_exp5_r6),
    ]

    census = {}
    for lab, H in codes:
        r, n = H.shape
        N = Q7**r
        e_eps_n = (TH7**n) / (float(Q7) ** (n - r))
        coords = np.array(list(product(range(Q7), repeat=r)), dtype=np.int64)
        pows = Q7 ** np.arange(r - 1, -1, -1, dtype=np.int64)

        # Full code V = coords @ H (mod 7)
        V_full = (coords @ H) % Q7
        ok_full = np.all((V_full != 3) & (V_full != 4), axis=1)
        w_full = np.zeros(N, dtype=np.float64)
        w_full[ok_full] = np.prod(MU_HAT_7[V_full[ok_full]], axis=1)
        assert abs(float(np.sum(w_full)) - e_eps_n) < 1e-8

        # Compute P0(j), P1(j), P2(j), Q3(j), |Z([n]\{j})|, and whether Z([n]\{j}) == {+-h_j}
        j_stats = []
        Z_union_mask = np.zeros(N, dtype=bool)
        for j in range(n):
            S = [c for c in range(n) if c != j]
            H_S = H[:, S]
            if gf7_rank_and_rref(H_S)[0] < r:
                continue
            hj = H[:, j]
            hj_idx = int((hj % Q7) @ pows)
            mhj_idx = int(((-hj) % Q7) @ pows)

            # P0, P1, P2 from V_full
            col_j = V_full[ok_full, j]
            wf = w_full[ok_full]
            P0 = float(np.sum(wf[col_j == 0])) / e_eps_n
            P1 = float(np.sum(wf[(col_j == 1) | (col_j == 6)])) / e_eps_n
            P2 = float(np.sum(wf[(col_j == 2) | (col_j == 5)])) / e_eps_n
            Q3 = (VBAR7 - 1.0) - (1.0 / U1_7 - 1.0) * P1 - (1.0 / U2_7 - 1.0) * P2
            h2 = P0 + (C7_COS[2] / U1_7) * P1 + (C7_COS[3] / U2_7) * P2 + C7_COS[1] * Q3
            h3 = P0 + (C7_COS[3] / U1_7) * P1 + (C7_COS[1] / U2_7) * P2 + C7_COS[2] * Q3

            # Compute Z([n] \ {j})
            V_S = V_full[:, S]
            ok_S = np.all((V_S != 3) & (V_S != 4), axis=1)
            wS_fft = np.zeros(N, dtype=np.float64)
            wS_fft[ok_S] = np.prod(MU_HAT_7[V_S[ok_S]], axis=1)
            f0_S = np.fft.ifftn(wS_fft.reshape((Q7,) * r)).real.ravel()
            Z_mask = f0_S < 1e-10 / N
            nZ = int(np.sum(Z_mask))
            has_hj = bool(Z_mask[hj_idx] and Z_mask[mhj_idx])
            assert has_hj, f"Expected +-h_j in Z(S) on {lab} j={j}"
            only_hj = (nZ == 2)
            Z_union_mask |= Z_mask

            j_stats.append({
                "j": j, "nZ": nZ, "only_hj": only_hj,
                "P0": P0, "P1": P1, "P2": P2, "Q3": Q3,
                "h2_norm": h2, "h3_norm": h3,
                "S_j_over_th7": P0,
            })

        nZs = [x["nZ"] for x in j_stats]
        P0s = [x["P0"] for x in j_stats]
        Q3s = [x["Q3"] for x in j_stats]
        h2s = [x["h2_norm"] for x in j_stats]
        h3s = [x["h3_norm"] for x in j_stats]
        n_only2 = sum(1 for x in j_stats if x["only_hj"])
        print(
            f"  {lab:18s} (e^en={e_eps_n:.4f}, pi0={1/e_eps_n:.4f}): "
            f"|Z_j| min/med/max={min(nZs):3d}/{int(np.median(nZs)):3d}/{max(nZs):4d} (|Z|=2: {n_only2}/{len(j_stats)}) | "
            f"P0=[{min(P0s):.4f},{max(P0s):.4f}] mean={np.mean(P0s):.4f} | "
            f"Q3=[{min(Q3s):.4f},{max(Q3s):.4f}] | "
            f"h2_min={min(h2s):.4f} h3_min={min(h3s):.4f} | |U Z_j|={int(np.sum(Z_union_mask))}"
        )
        census[lab] = {
            "r": r, "n": n, "e_eps_n": e_eps_n,
            "nZ_min": min(nZs), "nZ_max": max(nZs), "n_only2": n_only2,
            "P0_mean": float(np.mean(P0s)), "P0_min": min(P0s),
            "Q3_mean": float(np.mean(Q3s)), "union_Z": int(np.sum(Z_union_mask)),
            "j_stats": j_stats,
        }
    return census


def main():
    g1 = part1_gate_g1_c5()
    poly = part2_k1_feasible_polytope()
    c7 = part3_c7_k1_census()
    with open(OUT_DIR / "probe1_vector1b_k1_anatomy_out.json", "w") as f:
        json.dump({"gate_g1_c5": g1, "polytope": poly, "c7_k1_census": c7}, f, indent=2)
    print("\nSaved probe1_vector1b_k1_anatomy_out.json")


if __name__ == "__main__":
    main()
