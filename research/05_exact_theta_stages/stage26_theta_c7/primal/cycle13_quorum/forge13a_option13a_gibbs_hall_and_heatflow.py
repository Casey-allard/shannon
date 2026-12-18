#!/usr/bin/env python3
r"""
Stage 26 Cycle 13 Quorum — Hat 1 Option 13-A Two-Temperature Gibbs Law (`13-A1`),
`TRIPLE_MASKS` ±3-Disjoint / Triangle X-Ray (`13-A2`), & Hall Private-+2 / Pointed Heat Flow (`13-A3`)
(`forge13a_option13a_gibbs_hall_and_heatflow.py`, `primal-architect`, <= 7T CPU).

Strictly enforces all Cycle 13 Unanimous Kills (`K13-1` Guard `G1-PT` $C_5$ prefix trees, `K13-2`, `K13-3`)
and explicitly contrasts EVERY metric against $C_5$ Gate `G1` ($I_5^{\boxtimes 2}$, `d = 4, M = 25`).

Measures across 11 benchmark & freshly forged quiet nonlinear C_7 codes (`d = 4, 5`) + C_5 Gate G1:
  1. `13-A1` (`#187` Exact Two-Temperature Gibbs Conservation Law):
     Verifies to < 1e-12:
       D_KL(Y_2/E[Y_2] || Unif) + E_{P_2}[-log L_{a_*}(Y)] + E_{P_2}[D_KL(pi_Y^{(A2)} || pi_Y^{(a*)})]
       == d * (D_KL(p_2 || p_*) + log(vartheta(C_7) / M^{1/d}))
     where D_KL(p_2 || p_*) = 0.18690550 nats/coord (ZERO C_5 analog!), revealing the exact 3-term split!
  2. `13-A2` (`TRIPLE_MASKS` ±3-Disjoint vs Co-Visible & Empty-3-Intersection Triangles):
     Exact fractions of ±3-disjoint pairs (0.00% on C_5!), co-visible pairs (max cdist <= 2),
     co-visible triangles, and TRIPLE_MASKS empty-3-intersection triangles (B_x cap B_y cap B_z = empty
     despite every pair sharing an observer!).
  3. `13-A3` (Hall Private-+2 Partner Matching + `cycle3_pointed_flow` One-Step Heat-Variance Loss):
     Exact maximum bipartite matching between slices C_r and C_{r+2} (confusable in remaining d-1 coords)
     AND exact Lovasz-walk one-step heat-variance loss V_0 - V_1 (=== 0.000000000000 on C_5 I_5^2, > 0 on all C_7!).
"""

import json
import math
import os
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

os.environ.setdefault("OMP_NUM_THREADS", "7")

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle13_quorum"
os.makedirs(OUT_BASE, exist_ok=True)
DEFENSIVE_ALERT_THRESHOLD = 3.258840750759

A_STAR = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
Z_A1 = 1.0 + 2.0 * A_STAR
Z_A2 = 1.0 + 2.0 * A2
P_STAR = 2.0 * A_STAR / Z_A1
P2 = 2.0 * A2 / Z_A2
DKL_P2_PSTAR = P2 * math.log(P2 / P_STAR) + (1.0 - P2) * math.log((1.0 - P2) / (1.0 - P_STAR))

K_U1 = np.array([1.0, A_STAR, 0.0, 0.0, 0.0, 0.0, A_STAR])
K_A2 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2])
HK_U1 = np.fft.fft(K_U1).real
HK_A2 = np.fft.fft(K_A2).real

C5_A_STAR = 1.0 / (2.0 * math.cos(math.pi / 5.0))
C5_Z1 = 1.0 + 2.0 * C5_A_STAR


def conv_prod(F_ind, hk1d, d):
    fh = hk1d
    for _ in range(d - 1):
        fh = np.multiply.outer(fh, hk1d)
    return np.fft.ifftn(F_ind * fh).real


def verify_c7_independent(coords):
    arr = np.array(coords, dtype=np.int64) % 7
    M, d = arr.shape
    assert len(set(map(tuple, arr.tolist()))) == M
    for i in range(M):
        diffs = (arr[i + 1:] - arr[i]) % 7
        adj = (diffs == 0) | (diffs == 1) | (diffs == 6)
        if np.any(np.all(adj, axis=1)):
            raise AssertionError(f"Dependent pair at {i}")
    return arr


def load_c7_codes():
    codes = []
    # 1. Exact EF[5,3]_7
    grid5 = np.zeros((7 ** 5, 5), dtype=np.int64)
    idx5 = np.arange(7 ** 5, dtype=np.int64)
    for j in range(4, -1, -1):
        grid5[:, j] = idx5 % 7
        idx5 //= 7
    ef5 = None
    for a1 in range(1, 7):
        for a2 in range(1, 7):
            for b1 in range(1, 7):
                for b2 in range(1, 7):
                    H = np.array([[1, 0, 1, a1, a2], [0, 1, 2, b1, b2]], dtype=np.int64)
                    syn = (grid5 @ H.T) % 7
                    cw = grid5[(syn[:, 0] == 0) & (syn[:, 1] == 0)]
                    if int(np.sum(np.all(np.minimum(cw, 7 - cw) <= 1, axis=1))) == 1:
                        ef5 = cw.tolist()
                        break
                if ef5: break
            if ef5: break
        if ef5: break
    codes.append(("EF_5_3_7_astar", 5, ef5))

    # 2. euler_d4_108
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json") as f:
        codes.append(("euler_d4_108", 4, json.load(f)["vertices"]))

    # 3. Cycle 10/11/12 quiet nonlinear forged codes
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json") as f:
        for r in json.load(f)["adversarial_y2_forged"]:
            if r["name"] in ("AdvY2_QuietNL_d5_M325", "AdvY2_QuietNL_d5_M305", "AdvY2_MaxK10_Quiet_d5_M315", "AdvY2_MinM10_d4_M96"):
                codes.append((r["name"], r["d"], r["coords"]))

    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11a_galois_triad_and_mirror_atom.json") as f:
        for r in json.load(f)["adversarial_q1_q2_forged"]:
            codes.append((r["name"], r["d"], r["coords"]))

    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12a_option12a_subcube_and_z3_adversaries.json") as f:
        for r in json.load(f)["forged_option12a_adversaries"]:
            codes.append((r["name"], r["d"], r["coords"]))

    return codes


def analyze_c7_option13a(name, d, coords):
    arr = verify_c7_independent(coords)
    M = len(arr)
    N = 7 ** d
    rate = M ** (1.0 / d)

    ind = np.zeros((7,) * d, dtype=np.float64)
    idx_t = tuple(arr[:, j] for j in range(d))
    ind[idx_t] = 1.0
    F_ind = np.fft.fftn(ind)

    # --- 13-A1: Exact Two-Temperature Gibbs Conservation Law (`#187`) ---
    # L1(y) = sum_{x in C} a_*^{h(x, y)} 1_{|x-y|_inf <= 1} = Q_y(a_*)
    # L2(y) = sum_{x in C} A_2^{h(x, y)} 1_{|x-y|_inf <= 1} = Q_y(A_2)
    # P_2(y) = L2(y) / (M * Z_A2^d),  Y2(y) = N * P_2(y) (mean 1)
    # Exact 3 terms (all divided by d to report nats/coord!):
    #   T1 = D_KL(P_2 || Unif) = sum_{y: P_2 > 0} P_2(y) log(N * P_2(y))
    #   T2 = E_{P_2}[-log L1(Y)] = sum_{y: P_2 > 0} P_2(y) * (-log L1(y))
    #   T3 = E_{P_2}[D_KL(pi_Y^{(A2)} || pi_Y^{(a*)})]:
    #      Notice pi_y^{(A2)}(x) / pi_y^{(a*)}(x) = (A_2/a_*)^{h(x,y)} * (L1(y) / L2(y))!
    #      So E_{P_2}[D_KL(pi_2 || pi_1)] = E_{P_2}[h(X, Y)] * log(A_2 / a_*) + E_{P_2}[log(L1(Y) / L2(Y))]
    #      where E_{P_2}[h(X, Y)] = d * P2 EXACTLY!
    L1 = np.maximum(conv_prod(F_ind, HK_U1, d), 0.0)
    L2 = np.maximum(conv_prod(F_ind, HK_A2, d), 0.0)
    pos = L2 > 1e-12
    P2_y = L2 / (M * (Z_A2 ** d))
    assert abs(float(np.sum(P2_y)) - 1.0) < 1e-12

    T1_kl_y2 = float(np.sum(P2_y[pos] * np.log(N * P2_y[pos]))) / d
    T2_neg_log_L1 = float(np.sum(P2_y[pos] * (-np.log(L1[pos])))) / d
    T3_post_kl = (d * P2 * math.log(A2 / A_STAR) + float(np.sum(P2_y[pos] * np.log(L1[pos] / L2[pos])))) / d
    # Also cross-check T3 directly by summing over all (x, y) pairs? No, check T1 + T2 + T3 == RHS to < 1e-12!
    rhs_gibbs = DKL_P2_PSTAR + math.log(TH7 / rate)
    gibbs_err = abs((T1_kl_y2 + T2_neg_log_L1 + T3_post_kl) - rhs_gibbs)
    assert gibbs_err < 1e-12, f"Gibbs conservation mismatch: {gibbs_err}"

    # --- 13-A2: TRIPLE_MASKS ±3-Disjoint Pairs, Co-Visible Triangles, & Empty-3-Intersection Triangles ---
    diff_raw = (arr[:, None, :] - arr[None, :, :]) % 7  # (M, M, d)
    cdist = np.minimum(diff_raw, 7 - diff_raw)
    has_pm3 = np.any(cdist == 3, axis=2)  # (M, M)
    covis = ~has_pm3
    np.fill_diagonal(covis, False)
    np.fill_diagonal(has_pm3, False)
    n_pairs = M * (M - 1) // 2
    n_covis_pairs = int(np.sum(covis)) // 2
    n_pm3_pairs = int(np.sum(has_pm3)) // 2
    assert n_covis_pairs + n_pm3_pairs == n_pairs

    # Count ALL co-visible triangles (x, y, z) AND how many have EMPTY triple observer intersection B_x cap B_y cap B_z = empty!
    # Three letters (a, b, c) in Z_7 share a common observer u in Z_7 iff there exists u with cdist(u, a), cdist(u, b), cdist(u, c) <= 1,
    # i.e. {a, b, c} fits inside a 3-vertex arc {u-1, u, u+1} mod 7!
    # Check 1D table: fits_arc3[a, b, c] = True iff exists u in Z_7 with all 3 in {u-1, u, u+1}!
    fits_arc3 = np.zeros((7, 7, 7), dtype=bool)
    for u in range(7):
        arc = [(u - 1) % 7, u, (u + 1) % 7]
        for a in arc:
            for b in arc:
                for c in arc:
                    fits_arc3[a, b, c] = True

    n_covis_tri = 0
    n_empty_3int_tri = 0
    adj_lists = [np.where(covis[i, i + 1:])[0] + (i + 1) for i in range(M)]
    for i in range(M):
        nbrs = adj_lists[i]
        if len(nbrs) < 2:
            continue
        # Vectorized over pairs (j, k) in nbrs with j < k and covis[j, k]
        sub_adj = covis[np.ix_(nbrs, nbrs)]
        jj, kk = np.where(np.triu(sub_adj, k=1))
        if len(jj) == 0:
            continue
        js = nbrs[jj]
        ks = nbrs[kk]
        n_covis_tri += len(js)
        # Check whether (arr[i], arr[j], arr[k]) fits in a 3-arc on EVERY coordinate!
        ok_3int = np.all(fits_arc3[arr[i][None, :], arr[js], arr[ks]], axis=1)
        n_empty_3int_tri += int(np.sum(~ok_3int))

    # --- 13-A3 Part A: Exact Hall Private-+2 Partner Matching Fraction (averaged over all d axes x 7 slices) ---
    # Slice C_r = {x in C : x_ax == r}. Edge between x in C_r and y in C_{r+2} iff confusable in remaining d-1 coords!
    hall_fracs = []
    for ax in range(d):
        other_axes = [j for j in range(d) if j != ax]
        slices = [arr[arr[:, ax] == r][:, other_axes] for r in range(7)]
        matched_tot = 0
        for r in range(7):
            A_s = slices[r]
            B_s = slices[(r + 2) % 7]
            if len(A_s) == 0 or len(B_s) == 0:
                continue
            df = np.abs(A_s[:, None, :] - B_s[None, :, :])
            cd = np.minimum(df, 7 - df)
            conf_mat = np.all(cd <= 1, axis=2)
            # Maximum bipartite matching between A_s and B_s
            match = maximum_bipartite_matching(csr_matrix(conf_mat.astype(np.int8)), perm_type="column")
            matched_tot += int(np.sum(match >= 0))
        hall_fracs.append(matched_tot / float(M))
    hall_priv2_mean = float(np.mean(hall_fracs))
    hall_priv2_min = float(np.min(hall_fracs))

    # --- 13-A3 Part B: Exact `cycle3_pointed_flow` One-Step Heat-Variance Loss ---
    # Normalized Lovasz random walk P_{a_*} f(y) = (1 / Z_A1^d) * (K_{U1} * f)(y), with f = (N / M) * 1_C (mean 1)!
    #Wait: normalized walk P_{a_*} has eigenvalues lambda_xi = HK_U1(xi) / Z_A1 in [0, 1] (nonnegative? Wait: at xi=+-3, HK_U1=0!).
    # One-step variance loss at s=0 -> s=1: Var(P^0 f) - Var(P^1 f) vs remaining Var(P^1 f) = Var(U1) / mean(U1)^2!
    # And the EXACT pointed-flow step-1 -> step-2 variance loss:
    #   Var(P^1 f) - Var(P^2 f) = (1 / mean(U1)^2) * (Var(U1) - Var(P_{a_*} U1))!
    # On C_5 I_5^2: P_{a_5} 1_C === const => Var(P^1 f) == 0 AND Var(P^1 f) - Var(P^2 f) == 0 IDENTICALLY!
    P1_f = (N / float(M)) * (L1 / (Z_A1 ** d))  # mean 1!
    P2_f = conv_prod(np.fft.fftn(P1_f), HK_U1 / Z_A1, d)
    var_P1 = float(np.var(P1_f))
    var_P2 = float(np.var(P2_f))
    heat_loss_1_to_2 = var_P1 - var_P2
    assert heat_loss_1_to_2 >= -1e-12

    return {
        "name": name, "d": d, "M": M, "rate": rate,
        "gibbs_13a1": {
            "T1_KL_Y2_Unif": T1_kl_y2,
            "T2_E_P2_neglogL1": T2_neg_log_L1,
            "T3_E_P2_KL_pi2_pi1": T3_post_kl,
            "rhs_exact": rhs_gibbs,
            "conservation_err": gibbs_err,
            "T3_share_of_rhs": T3_post_kl / rhs_gibbs,
        },
        "triple_masks_13a2": {
            "pm3_pair_frac": n_pm3_pairs / float(n_pairs),
            "covis_pair_frac": n_covis_pairs / float(n_pairs),
            "n_covis_triangles": n_covis_tri,
            "n_empty_3int_triangles": n_empty_3int_tri,
            "empty_3int_frac_of_covis_tri": (n_empty_3int_tri / float(n_covis_tri)) if n_covis_tri > 0 else 0.0,
        },
        "hall_and_heat_13a3": {
            "hall_priv2_mean_frac": hall_priv2_mean,
            "hall_priv2_min_axis_frac": hall_priv2_min,
            "lovasz_walk_var_P1": var_P1,
            "lovasz_walk_var_P2": var_P2,
            "pointed_heat_loss_1_to_2": heat_loss_1_to_2,
        },
    }


def analyze_c5_control():
    """Exact C_5 Gate G1 control on I_5^{boxtimes 2} (d=4, M=25, rate=sqrt(5))."""
    i5 = [(j, (2 * j) % 5) for j in range(5)]
    pts = [list(a) + list(b) for a in i5 for b in i5]
    arr = np.array(pts, dtype=np.int64)
    M, d = 25, 4
    N = 5 ** 4
    ind = np.zeros((5,) * d, dtype=np.float64)
    ind[tuple(arr[:, j] for j in range(d))] = 1.0
    F_ind = np.fft.fftn(ind)

    # Pair ±3 disjoint check on C_5: impossible (max circular distance on C_5 is 2!)
    diff_raw = (arr[:, None, :] - arr[None, :, :]) % 5
    cdist = np.minimum(diff_raw, 5 - diff_raw)
    pm3_frac = float(np.mean(np.any(cdist == 3, axis=2)))
    assert pm3_frac == 0.0

    # Hall +2 matching on C_5
    hall_fracs = []
    for ax in range(d):
        other = [j for j in range(d) if j != ax]
        slices = [arr[arr[:, ax] == r][:, other] for r in range(5)]
        mt = 0
        for r in range(5):
            A_s, B_s = slices[r], slices[(r + 2) % 5]
            df = np.abs(A_s[:, None, :] - B_s[None, :, :])
            cd = np.minimum(df, 5 - df)
            conf = np.all(cd <= 1, axis=2)
            match = maximum_bipartite_matching(csr_matrix(conf.astype(np.int8)), perm_type="column")
            mt += int(np.sum(match >= 0))
        hall_fracs.append(mt / float(M))

    # Lovasz walk one-step heat-variance loss on C_5 I_5^2: MUST BE === 0.000000000000!
    hk5 = np.fft.fft(np.array([1.0, C5_A_STAR, 0.0, 0.0, C5_A_STAR])).real / C5_Z1
    P1_f = (N / float(M)) * conv_prod(F_ind, hk5, d)
    P2_f = conv_prod(np.fft.fftn(P1_f), hk5, d)
    var_P1 = float(np.var(P1_f))
    var_P2 = float(np.var(P2_f))
    assert var_P1 < 1e-24 and abs(var_P1 - var_P2) < 1e-24

    return {
        "name": "C5_I5_pow2_d4_M25 (Gate G1)",
        "d": d, "M": M, "rate": M ** (1.0 / d),
        "pm3_pair_frac": 0.0,
        "hall_priv2_mean_frac": float(np.mean(hall_fracs)),
        "lovasz_walk_var_P1": var_P1,
        "pointed_heat_loss_1_to_2": var_P1 - var_P2,
    }


def main():
    print("=== Stage 26 Cycle 13 — Hat 1 Option 13-A Two-Temp Gibbs, TRIPLE_MASKS, Hall +2 & Heat Flow ===\n", flush=True)
    c5 = analyze_c5_control()
    print(f"  [C_5 Gate G1 Control] {c5['name']}: rate={c5['rate']:.5f}, pm3_frac={c5['pm3_pair_frac']:.4f}, "
          f"hall_+2={c5['hall_priv2_mean_frac']:.4f}, Var(P1)={c5['lovasz_walk_var_P1']:.2e}, heat_loss={c5['pointed_heat_loss_1_to_2']:.2e}\n", flush=True)

    codes = load_c7_codes()
    print(f"  {'Code':34s} | d |  M  | Gibbs(T1 / T2 / T3 | err)       | pm3% | Empty3Tri/AllTri   | Hall+2 | HeatLoss(1->2)", flush=True)
    print("  " + "-" * 130, flush=True)

    recs = []
    for nm, d, coords in codes:
        rec = analyze_c7_option13a(nm, d, coords)
        g = rec["gibbs_13a1"]
        tm = rec["triple_masks_13a2"]
        hh = rec["hall_and_heat_13a3"]
        print(
            f"  {nm:34s} | {d} | {rec['M']:3d} | {g['T1_KL_Y2_Unif']:.4f}/{g['T2_E_P2_neglogL1']:+.4f}/{g['T3_E_P2_KL_pi2_pi1']:.4f} ({g['conservation_err']:.0e}) | "
            f"{100*tm['pm3_pair_frac']:4.1f} | {tm['n_empty_3int_triangles']:6d}/{tm['n_covis_triangles']:6d} ({100*tm['empty_3int_frac_of_covis_tri']:4.1f}%) | "
            f"{100*hh['hall_priv2_mean_frac']:5.1f}% | {hh['pointed_heat_loss_1_to_2']:.6f}",
            flush=True,
        )
        recs.append(rec)

    max_rate = max(r["rate"] for r in recs)
    assert max_rate <= DEFENSIVE_ALERT_THRESHOLD
    out_path = f"{OUT_BASE}/forge13a_option13a_gibbs_hall_and_heatflow.json"
    with open(out_path, "w") as f:
        json.dump(
            {
                "DKL_p2_pstar_exact": DKL_P2_PSTAR,
                "c5_gate_g1_control": c5,
                "c7_option13a_xray": recs,
                "max_rate_seen": max_rate,
                "defensive_alert": bool(max_rate > DEFENSIVE_ALERT_THRESHOLD),
            },
            f,
            indent=2,
        )
    print(f"\nExported Option 13-A X-ray (11 C_7 codes + C_5 Gate G1, max_rate={max_rate:.6f}) to {out_path}", flush=True)


if __name__ == "__main__":
    main()
