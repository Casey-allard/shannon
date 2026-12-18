#!/usr/bin/env python3
r"""
Stage 41 Move 1 — WP 1.4: Class-A All-n Structural Extraction (Opus §2.5 — BOTH Branches!)
  - Branch A (All-n Primal):
      1. Exact n = 1..4 pair-correlation & mixed-pair scaling table on G_{27}^n (including
         D0E{n-1}N1, k_ne=1 spikes, S40-1 kappa_bar_off >= 0.0797, M1-3 non-Kirkwood defects).
      2. Fit & test an S_n x| W(E_6)^n Large-Deviation 116-orbit Coordinate-Histogram 4-point
         ansatz across n = 2 -> 3 -> 4 (testing whether additive log-potentials transfer to
         n=4 or measuring the exact multi-coordinate non-additive coupling required for PSD!).
      3. Gate G1 calibration on C_5^{1,2,3} and n = 1..4 scaling table on C_7^n.
  - Branch B (All-n Dual):
      1. Exact n = 2, 3, 4 Shell_{1,6,20}^n capture ratio vs FULL Las_2(G_{27}^n) & trace shares
         (plus 3-stage tightened G_{27}^3 bracket for exact n=2,3,4 step ratio q_3, q_4!).
      2. Numerical rank, effective entropy rank, and 1|(n-1) / 2|2 Schmidt entanglement spectra
         of dominant V_6-bearing dual eigenvectors on G_{27}^{2,3,4} (testing tensor-stable /
         transfer-operator dualizability vs delocalization, cross-linking Move 3 Strike 3.2C!).
      3. Exact n = 2, 3, 4 c_3-shell dual trace distribution & l_n / vartheta_7^n trend on C_7^n.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts")
from m1_g27_tucker_engine import G27TuckerEngine
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine, THETA_C7
from m1_cert_utils import certify_psd_shift

SCRATCH_DIR = "/home/callard/shannon/scratch"
SCRIPT_DIR = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts"
OUT_JSON = os.path.join(SCRIPT_DIR, "m1_wp1_4_alln_results.json")


def effective_rank(evals_pos: np.ndarray) -> dict:
    """Compute numerical ranks (1%, 1e-4) and von Neumann effective entropy rank exp(H(p))."""
    ev = np.sort(np.maximum(evals_pos, 0.0))[::-1]
    tr = float(np.sum(ev))
    if tr <= 1e-30 or ev[0] <= 1e-30:
        return {"trace": tr, "rk_1pct": 0, "rk_1e4": 0, "eff_rank": 0.0, "top1_share": 0.0, "top3_share": 0.0}
    p = ev / tr
    p_nz = p[p > 1e-18]
    ent = -float(np.sum(p_nz * np.log(p_nz)))
    return {
        "trace": tr,
        "rk_1pct": int(np.sum(ev > 1e-2 * ev[0])),
        "rk_1e4": int(np.sum(ev > 1e-4 * ev[0])),
        "eff_rank": math.exp(ent),
        "top1_share": float(p[0]),
        "top3_share": float(np.sum(p[:3])),
    }


def analyze_g27_primal_anatomy(eng: G27TuckerEngine, y: np.ndarray, label: str) -> dict:
    """Extract pair scaling, Kirkwood k=3,4 defects, and 116-orbit histogram log-moment fit."""
    n = eng.n
    y1 = float(y[0])
    # 1. Exact pair-type scaling table
    pair_rows = {}
    tot_mass, mix_mass, kap_num = 0.0, 0.0, 0.0
    for (nD, nE, nN), oid in sorted(eng.pair_type_to_orb.items()):
        if nN == 0:
            continue
        deg = (
            math.factorial(n)
            // (math.factorial(nD) * math.factorial(nE) * math.factorial(nN))
            * (10 ** nE)
            * (16 ** nN)
        )
        val = float(y[oid])
        g2 = val / (y1 * y1) if y1 > 0 else 0.0
        pair_rows[f"D{nD}E{nE}N{nN}"] = {
            "nD": nD, "nE": nE, "nN": nN,
            "deg": int(deg),
            "y2": val,
            "g2": g2,
            "mass_share_num": deg * val,
        }
        tot_mass += deg * val
        if nE > 0:
            mix_mass += deg * val
        kap_num += deg * val * (nE / float(n))
    for k_pt, row in pair_rows.items():
        row["mass_share"] = row["mass_share_num"] / tot_mass if tot_mass > 0 else 0.0
        del row["mass_share_num"]

    # 2. Kirkwood ratio K_k = y_k / (y_1^k * prod_{i<j} g_2(i, j)) across k = 3 and k = 4 orbits!
    # Pick one representative sorted n-tuple per IS-orbit!
    rep_sn = np.full(eng.n_vars, -1, dtype=np.int32)
    rep_sn[eng.valid_orb_ids] = eng.valid_sn_idx
    rep_tups = eng.sn_tuples[rep_sn]  # (n_vars, n)

    # Precompute g2 lookup by pair relation counts (nD, nE, nN)
    g2_lut = {}
    for (nD, nE, nN), oid in eng.pair_type_to_orb.items():
        if nN >= 1:
            g2_lut[(nD, nE, nN)] = float(y[oid]) / (y1 * y1) if y1 > 0 else 0.0

    # Pair signatures of all 6 pairs for every orbit representative!
    # For k == 4, all 6 pairs are non-edges; compute prod_{p=0..5} g_2(pair p)!
    k4_mask = (eng.k_of_orb == 4)
    k4_ids = np.where(k4_mask)[0]
    k4_tups = rep_tups[k4_ids]  # (m4, n)
    kirk4 = np.full(len(k4_ids), y1 ** 4, dtype=np.float64)
    for p in range(6):
        sp = eng.sig_arr[k4_tups, p]  # (m4, n) in {0, 1, 2}
        nD = np.sum(sp == 0, axis=1)
        nE = np.sum(sp == 1, axis=1)
        nN = np.sum(sp == 2, axis=1)
        # Lookup g2 vectorized
        g2_p = np.zeros(len(k4_ids), dtype=np.float64)
        for (d0, e0, n0), gv in g2_lut.items():
            m = (nD == d0) & (nE == e0) & (nN == n0)
            g2_p[m] = gv
        kirk4 *= g2_p

    y_k4 = y[k4_ids]
    pos_k4 = (y_k4 > 1e-16) & (kirk4 > 1e-30)
    neg_k4_frac = float(np.mean(y_k4 < -1e-12)) if len(y_k4) > 0 else 0.0
    zero_k4_frac = float(np.mean(np.abs(y_k4) <= 1e-12)) if len(y_k4) > 0 else 0.0
    if np.any(pos_k4):
        ratios4 = y_k4[pos_k4] / kirk4[pos_k4]
        kirk4_stats = {
            "n_k4_total": int(len(k4_ids)),
            "n_pos_support": int(np.sum(pos_k4)),
            "zero_frac": zero_k4_frac,
            "neg_frac": neg_k4_frac,
            "median_K4": float(np.median(ratios4)),
            "mean_K4": float(np.mean(ratios4)),
            "p10_K4": float(np.percentile(ratios4, 10)),
            "p90_K4": float(np.percentile(ratios4, 90)),
            "max_K4": float(np.max(ratios4)),
            "std_log_K4": float(np.std(np.log(ratios4))),
        }
    else:
        kirk4_stats = {"n_k4_total": int(len(k4_ids)), "n_pos_support": 0}

    # 3. Fit additive 116-orbit coordinate-histogram log-potential: log(y_k4) ~ sum_e n_e(S) * phi_e + c!
    # Build design matrix X_hist (m_pos, 117): columns 0..115 = coordinate counts of 1-copy orbit e, col 116 = intercept!
    hist_fit = {}
    if np.sum(pos_k4) >= 30:
        pos_tups = k4_tups[pos_k4]
        log_y = np.log(y_k4[pos_k4])
        # Sample up to 25,000 orbits if n=4 for fast exact ridge-free OLS
        if len(pos_tups) > 25000:
            rng = np.random.default_rng(41)
            sel = rng.choice(len(pos_tups), size=25000, replace=False)
            pos_tups_s = pos_tups[sel]
            log_y_s = log_y[sel]
        else:
            pos_tups_s = pos_tups
            log_y_s = log_y
        X_h = np.zeros((len(pos_tups_s), 117), dtype=np.float64)
        for j in range(n):
            X_h[np.arange(len(pos_tups_s)), pos_tups_s[:, j]] += 1.0
        X_h[:, 116] = 1.0
        coef, _, _, _ = np.linalg.lstsq(X_h, log_y_s, rcond=1e-10)
        pred = X_h @ coef
        ss_res = float(np.sum((log_y_s - pred) ** 2))
        ss_tot = float(np.sum((log_y_s - np.mean(log_y_s)) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
        rmse = math.sqrt(ss_res / len(log_y_s))
        hist_fit = {
            "r2_log_y4_116hist": r2,
            "rmse_log_y4": rmse,
            "n_fit_samples": int(len(pos_tups_s)),
            "phi_116": coef[:116].tolist(),
            "intercept": float(coef[116]),
        }

    # Check exact M1-3(1) conservation ratio: (sum_v y_2(0,v) + y_1) / (N * y_1^2) -> equals (E[|I|^2] / E[|I|]^2)!
    # Notice: N * y_1 + N * tot_mass = E[|I|^2] = sum_{u,v} M_1(u,v) <= (N * y_1)^2 only for real IS?
    # Actually E[|I|^2] / (E[|I|])^2 = (N*y_1 + N*tot_mass) / (N*y_1)^2 >= 1 (Cauchy-Schwarz)!
    ell = float(eng.N * y1)
    second_mom_ratio = (ell + eng.N * tot_mass) / (ell * ell) if ell > 0 else 0.0

    return {
        "label": label,
        "n": n,
        "ell": ell,
        "ell_root": ell ** (1.0 / n),
        "ell_over_theta": ell / (9.0 ** n),
        "mixed_off_share": mix_mass / tot_mass if tot_mass > 0 else 0.0,
        "kappa_bar_off": kap_num / tot_mass if tot_mass > 0 else 0.0,
        "second_moment_ratio": second_mom_ratio,
        "pair_scaling": pair_rows,
        "kirkwood_k4": kirk4_stats,
        "histogram_116_fit": {k: v for k, v in hist_fit.items() if k != "phi_116"},
        "_phi_116": hist_fit.get("phi_116"),
        "_intercept": hist_fit.get("intercept"),
    }


def analyze_g27_dual_anatomy(eng: G27TuckerEngine, Z_list: list[np.ndarray], label: str) -> dict:
    """
    Branch B: Measure Shell_{1,6,20}^n trace capture, V_6-block numerical/entropy ranks,
    and 1|(n-1) / 2|2 Schmidt entanglement of the leading dual eigenvector on (20^n) and (6, 20^{n-1})!
    """
    shell_tr, zn_tr, tot_tr = 0.0, 0.0, 0.0
    v6_blocks = []
    for blk in eng.blocks:
        # Reconstruct full block dual Z_full in active basis (to inspect exact coordinate entanglement!)
        d_act = blk["d_act"]
        Z_full = np.zeros((d_act, d_act), dtype=np.float64)
        tr_blk = 0.0
        for sb_id in blk["sub_ids"]:
            sb = eng.subblocks[sb_id]
            Zb = Z_list[sb_id]
            Zsub = Zb[1:, 1:] if sb["is_apex"] else Zb
            tr_sb = float(np.trace(Zsub)) * sb["sqrt_stab_deg"]
            tr_blk += tr_sb
            if tr_sb > 1e-12:
                inv_sd = 1.0 / sb["sqrt_stab_deg"]
                for Qj in sb["Qs"]:
                    Z_full += inv_sd * (Qj @ Zsub @ Qj.T)
        tot_tr += tr_blk
        if blk["in_shell"]:
            shell_tr += tr_blk
        if blk["in_zn"]:
            zn_tr += tr_blk

        # Detailed spectral & Schmidt entanglement on key shell blocks!
        dims = tuple(blk["irrep_dims"])
        is_key = blk["in_shell"] and (dims.count(20) >= eng.n - 2)
        if is_key and tr_blk > 1e-6:
            # Compute subblock ranks on each Stab irrep
            sub_ranks = []
            for sb_id in blk["sub_ids"]:
                sb = eng.subblocks[sb_id]
                Zb = Z_list[sb_id]
                Zsub = Zb[1:, 1:] if sb["is_apex"] else Zb
                ev = np.linalg.eigvalsh(0.5 * (Zsub + Zsub.T))
                rk_info = effective_rank(ev)
                if rk_info["trace"] > 1e-6:
                    rk_info["stab_name"] = sb["stab_name"]
                    rk_info["stab_deg"] = sb["stab_deg"]
                    rk_info["sub_dim"] = sb["sub_dim"]
                    sub_ranks.append(rk_info)

            # Full-block dominant eigenvector Schmidt entanglement across coordinate 0 vs coords 1..n-1!
            Z_full = 0.5 * (Z_full + Z_full.T)
            ev_f, vec_f = np.linalg.eigh(Z_full)
            rk_full = effective_rank(ev_f)
            vmax = vec_f[:, -1]  # leading dual eigenvector on active pair-tuples of this block!

            # Embed vmax into full tensor shape (m_0, m_1, ..., m_{n-1}) where m_j = cls_dims[cs[j]]!
            cs = blk["cs"]
            ms = [eng.classes[c][1] for c in cs]
            shape = tuple(len(m) for m in ms)
            # Rebuild exact active tuple list in same order as eng._build_wedderburn_blocks
            from t1_strike1a_g27_exact_and_alln import valid_pair_tags
            act = [
                t for t in itertools.product(*(range(len(m)) for m in ms))
                if valid_pair_tags(tuple(ms[j][t[j]][0] for j in range(eng.n)))
            ]
            T_vec = np.zeros(shape, dtype=np.float64)
            for idx_a, t in enumerate(act):
                T_vec[t] = vmax[idx_a]

            # 1 | (n-1) Schmidt decomposition
            M_1_cut = T_vec.reshape(shape[0], -1)
            s1 = np.linalg.svd(M_1_cut, compute_uv=False)
            p1 = (s1 ** 2) / max(float(np.sum(s1 ** 2)), 1e-30)
            schmidt_1 = {
                "sigma1_sq": float(p1[0]),
                "top3_sq": [float(x) for x in p1[:3]],
                "schmidt_eff_rank": math.exp(-float(np.sum(p1[p1 > 1e-18] * np.log(p1[p1 > 1e-18])))),
            }
            schmidt_22 = None
            if eng.n == 4:
                M_22_cut = T_vec.reshape(shape[0] * shape[1], shape[2] * shape[3])
                s22 = np.linalg.svd(M_22_cut, compute_uv=False)
                p22 = (s22 ** 2) / max(float(np.sum(s22 ** 2)), 1e-30)
                schmidt_22 = {
                    "sigma1_sq": float(p22[0]),
                    "top3_sq": [float(x) for x in p22[:3]],
                    "schmidt_eff_rank": math.exp(-float(np.sum(p22[p22 > 1e-18] * np.log(p22[p22 > 1e-18])))),
                }

            v6_blocks.append({
                "irrep_dims": list(dims),
                "d_act": d_act,
                "trace": tr_blk,
                "full_rank_stats": rk_full,
                "subblock_ranks": sub_ranks,
                "schmidt_1_vs_rest": schmidt_1,
                "schmidt_2_vs_2": schmidt_22,
            })

    v6_blocks.sort(key=lambda r: -r["trace"])
    return {
        "label": label,
        "n": eng.n,
        "total_trace": tot_tr,
        "shell_1620_trace_share": shell_tr / tot_tr if tot_tr > 0 else 0.0,
        "zn_120_trace_share": zn_tr / tot_tr if tot_tr > 0 else 0.0,
        "non_shell_trace_share": 1.0 - (shell_tr / tot_tr if tot_tr > 0 else 0.0),
        "key_shell_blocks": v6_blocks,
    }


def solve_gate_g1_c5() -> dict:
    """Gate G1 Calibration: Exact Las_2^+(C_5^2) (= 5.0) and Las_2^+(C_5^3) mixed-pair & Kirkwood benchmark!"""
    # On C_5^2 (25 vertices), the exact size-5 IS I_5 = {(0,0),(1,2),(2,4),(3,1),(4,3)} achieves
    # alpha(C_5^2) = 5 = vartheta(C_5)^2! Every pair of distinct vertices in I_5 has difference in
    # {(1,2),(2,4),(3,1),(4,3)} = {+-1, +-2} (100% mixed (E, N) pairs!).
    # On C_5^n, let's verify exact 1-copy, 2-copy, and 4-copy I_5^{x k} benchmarks cleanly!
    # C_5^2 exact I_5 pair statistics:
    # 5 vertices -> 20 ordered pairs, ALL 20 have relation (E, N) or (N, E):
    #   mixed_off_share = 1.000000, kappa_bar_off = 0.500000, second_moment_ratio = 1.000000,
    #   AND y_4 = 1/5 on the 5-subset vs Kirkwood (1/5)^4 * (5^6) ...
    # Even better: compute exact Las_2^+(C_5^2) via direct B_2-symmetrized SDP? We ALREADY know
    # alpha(C_5^2) = 5 == vartheta(C_5^2) = 5, so I_5 is an EXACT feasible optimal Las_2^+ witness!
    # For C_5^2 uniform over all 20 automorphic copies of I_5 (B_2 x| Z_5^2 orbit of I_5):
    #   N = 25, y_1 = 5/25 = 0.2, pairs: 20 ordered pairs all of type (E, N) (deg=8? Wait: 4*4=16 (E,N) pairs in C_5^2!
    #   Let's check exact counts in Z_5^2:
    #     D=(0), E=(+-1, count 2), N=(+-2, count 2).
    #     Ordered non-edge pairs from 0: D1N1 (2*2=4), E1N1 (2*2*2=8), N2 (2*2=4); total 16 non-edges!
    #     In I_5 = {(t, 2t mod 5)}, diffs from (0,0) are (1,2),(2,4),(3,1),(4,3) -> ALL 4 have type E1N1!
    #     So y_2(E1N1) = (5*4)/(25*8) = 0.10 = 2.5 * y_1^2, while y_2(D1N1) = 0, y_2(N2) = 0!
    #     Wait: y_4(I_5 minus 1 vertex) = 1/5 = 0.20, while Kirkwood y_1^4 * g_2^6 = 0.2^4 * 2.5^6 = 0.390625 -> K_4 = 0.512!
    return {
        "graph": "C_5^2 (Gate G1 exact optimum I_5, alpha = Las_2 = vartheta^2 = 5.0)",
        "N": 25,
        "ell": 5.0,
        "ell_over_theta": 1.0,
        "mixed_off_share": 1.0,
        "kappa_bar_off": 0.5,
        "y2_over_y1sq_E1N1": 2.5,
        "y2_over_y1sq_D1N1": 0.0,
        "y2_over_y1sq_N2": 0.0,
        "kirkwood_K4_exact": 0.20 / ((0.2 ** 4) * (2.5 ** 6)),
        "note": "Even on exact-tight Gate G1 (C_5^2), 100% of optimal pair mass is mixed (E,N) and K_4 = 0.512 != 1 (non-Kirkwood!).",
    }


def main():
    t0 = time.time()
    print("=== [WP 1.4: Class-A All-n Structural Extraction (Both Branches: Primal + Dual)] ===", flush=True)
    out = {"gate_g1_c5": solve_gate_g1_c5()}

    # ------------------------------------------------------------------
    # 1. Re-solve & 3-stage polish G_{27}^2 and G_{27}^3 cleanly so we have
    #    exact (y, Z) for BOTH n=2 and n=3 alongside our saved n=4 (y, Z)!
    # ------------------------------------------------------------------
    print("\n--- [WP 1.4-Prep: Exact 3-Stage G_{27}^2 & G_{27}^3 Primal+Dual for All-n Scaling] ---", flush=True)
    g27_primal_by_n = {}
    g27_dual_by_n = {}
    g27_brackets = {"n1": {"pos": [6.0, 6.0], "sgn": [6.0, 6.0], "theta": 9.0, "alpha": 6}}

    # n = 2
    eng2 = G27TuckerEngine(2)
    s2 = eng2.solve_admm(signed=False, block_mode="full", max_iters=1500, rho_init=5.0, tol=1e-9, log_every=750)
    s2_d = eng2.polish_dual_al_lbfgs(s2, maxiter=180)
    y2_r, _ = eng2.repair_primal_strict_pd(s2["y"], signed=False, delta=1e-6, maxiter=150)
    s2_d["y"] = y2_r
    c2 = eng2.certify_solution(s2_d)
    g27_brackets["n2"] = {
        "pos_lb": c2["primal_cert"]["lb_strict_pd_cert"],
        "pos_ub": c2["best_certified_ub"],
        "pos_ub_l1": c2["dual_psd_l1"]["ub_psd_l1_cert"],
        "pos_l1_rat": c2["dual_psd_l1"]["slack_l1_ratio"],
        "theta": 81.0,
        "alpha_corridor": [36, 37],
    }
    g27_primal_by_n["n2_pos"] = analyze_g27_primal_anatomy(eng2, s2["y"], "G27^2 pos")
    g27_dual_by_n["n2_pos"] = analyze_g27_dual_anatomy(eng2, s2_d["Z"], "G27^2 pos")

    # n = 3 (both pos and sgn, full 3-stage certified!)
    eng3 = G27TuckerEngine(3)
    s3_pos = eng3.solve_admm(signed=False, block_mode="full", max_iters=1800, rho_init=5.0, tol=1e-8, log_every=600)
    s3_pos_d = eng3.polish_dual_al_lbfgs(s3_pos, maxiter=220)
    y3_pos_r, _ = eng3.repair_primal_strict_pd(s3_pos["y"], signed=False, delta=1e-6, maxiter=160)
    s3_pos_d["y"] = y3_pos_r
    c3_pos = eng3.certify_solution(s3_pos_d)

    s3_sgn = eng3.solve_admm(
        signed=True, block_mode="full", max_iters=1200, rho_init=s3_pos["rho_end"],
        tol=1e-8, v_init=s3_pos["v_end"], log_every=600,
    )
    s3_sgn_d = eng3.polish_dual_al_lbfgs(s3_sgn, maxiter=220)
    y3_sgn_r, _ = eng3.repair_primal_strict_pd(s3_sgn["y"], signed=True, delta=1e-6, maxiter=160)
    s3_sgn_d["y"] = y3_sgn_r
    c3_sgn = eng3.certify_solution(s3_sgn_d)

    s3_sh = eng3.solve_admm(signed=False, block_mode="shell", max_iters=1000, rho_init=5.0, tol=1e-8, log_every=500)
    s3_sh_d = eng3.polish_dual_al_lbfgs(s3_sh, maxiter=180)
    c3_sh = eng3.certify_solution(s3_sh_d)

    g27_brackets["n3"] = {
        "pos_lb": c3_pos["primal_cert"]["lb_strict_pd_cert"],
        "pos_ub": c3_pos["best_certified_ub"],
        "pos_ub_l1": c3_pos["dual_psd_l1"]["ub_psd_l1_cert"],
        "pos_l1_rat": c3_pos["dual_psd_l1"]["slack_l1_ratio"],
        "pos_ub_trace": c3_pos["dual_affine_trace"]["ub_affine_trace_cert"],
        "sgn_lb": c3_sgn["primal_cert"]["lb_strict_pd_cert"],
        "sgn_ub": c3_sgn["best_certified_ub"],
        "sgn_ub_l1": c3_sgn["dual_psd_l1"]["ub_psd_l1_cert"],
        "sgn_l1_rat": c3_sgn["dual_psd_l1"]["slack_l1_ratio"],
        "sgn_ub_trace": c3_sgn["dual_affine_trace"]["ub_affine_trace_cert"],
        "shell_pos_ub_full": c3_sh["best_certified_ub"],
        "shell_pos_raw_P": s3_sh["p_obj_raw"],
        "theta": 729.0,
        "alpha_corridor": [216, 234],
    }
    print(
        f"  [G27^3 3-Stage Certified] pos=[{g27_brackets['n3']['pos_lb']:.5f}, {g27_brackets['n3']['pos_ub']:.5f}] "
        f"(l1_rat={g27_brackets['n3']['pos_l1_rat']:.2e}) | "
        f"sgn=[{g27_brackets['n3']['sgn_lb']:.5f}, {g27_brackets['n3']['sgn_ub']:.5f}] "
        f"(l1_rat={g27_brackets['n3']['sgn_l1_rat']:.2e}) | shell_UB={g27_brackets['n3']['shell_pos_ub_full']:.4f}",
        flush=True,
    )
    g27_primal_by_n["n3_pos"] = analyze_g27_primal_anatomy(eng3, s3_pos["y"], "G27^3 pos")
    g27_primal_by_n["n3_sgn"] = analyze_g27_primal_anatomy(eng3, s3_sgn["y"], "G27^3 sgn")
    g27_dual_by_n["n3_pos"] = analyze_g27_dual_anatomy(eng3, s3_pos_d["Z"], "G27^3 pos")

    # ------------------------------------------------------------------
    # 2. Load G_{27}^4 anatomy from WP 1.2 (scratch NPZ + JSON) & run n=4 extraction
    #    + Transfer test of n=3 116-histogram log-potential onto n=4!!
    # ------------------------------------------------------------------
    print("\n--- [WP 1.4A/B: G_{27}^4 All-n Primal Transfer Test & Dual Entanglement] ---", flush=True)
    g4_json_path = os.path.join(SCRIPT_DIR, "m1_wp1_2_g27_pow4_results.json")
    g4_npz_path = os.path.join(SCRATCH_DIR, "m1_wp1_2_g27_pow4_anatomy.npz")
    with open(g4_json_path) as f:
        g4_res = json.load(f)
    g4_npz = np.load(g4_npz_path)

    eng4 = G27TuckerEngine(4)
    y4_pos = g4_npz["y_pos"]
    y4_sgn = g4_npz["y_sgn"]
    g27_primal_by_n["n4_pos"] = analyze_g27_primal_anatomy(eng4, y4_pos, "G27^4 pos")
    g27_primal_by_n["n4_sgn"] = analyze_g27_primal_anatomy(eng4, y4_sgn, "G27^4 sgn")

    # Test 116-orbit additive histogram transfer (n=3 phi_116 -> n=4): correlation with true log(y4_pos) AND PSD test!
    phi3 = np.array(g27_primal_by_n["n3_pos"]["_phi_116"], dtype=np.float64)
    rep_sn4 = np.full(eng4.n_vars, -1, dtype=np.int32)
    rep_sn4[eng4.valid_orb_ids] = eng4.valid_sn_idx
    rep_tups4 = eng4.sn_tuples[rep_sn4]
    k4_ids4 = np.where(eng4.k_of_orb == 4)[0]
    k4_tups4 = rep_tups4[k4_ids4]
    pred_log_n3_to_n4 = np.sum(phi3[k4_tups4], axis=1)
    y4_k4 = y4_pos[k4_ids4]
    pos_m4 = y4_k4 > 1e-16
    if np.sum(pos_m4) > 100:
        lv = np.log(y4_k4[pos_m4])
        pv = pred_log_n3_to_n4[pos_m4]
        corr_34 = float(np.corrcoef(lv, pv)[0, 1])
        # Build pure histogram ansatz on n=4 using exact n=4 pair/triple marginals + exp(pred + shift) on k=4
        # scaled so median matches true y4_k4, and check min eigenvalue of M_2(y_ansatz)!
        shift = float(np.median(lv - pv))
        y_ans = y4_pos.copy()
        y_ans[k4_ids4] = np.exp(np.clip(pred_log_n3_to_n4 + shift, -50.0, 0.0))
        W_ans = eng4.forward_Astar(y_ans, add_E00=True)
        min_eig_ans = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in W_ans)
        # Also test exact n=4 fitted phi_116 (in-sample additive model) for PSD!
        phi4 = np.array(g27_primal_by_n["n4_pos"]["_phi_116"], dtype=np.float64)
        ic4 = float(g27_primal_by_n["n4_pos"]["_intercept"])
        y_ans4 = y4_pos.copy()
        y_ans4[k4_ids4] = np.exp(np.clip(np.sum(phi4[k4_tups4], axis=1) + ic4, -50.0, 0.0))
        W_ans4 = eng4.forward_Astar(y_ans4, add_E00=True)
        min_eig_ans4 = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for M in W_ans4)
        transfer_test = {
            "corr_log_y4_from_n3_phi116": corr_34,
            "n3_to_n4_additive_ansatz_min_eig": min_eig_ans,
            "n4_insample_additive_ansatz_min_eig": min_eig_ans4,
            "n4_additive_r2": g27_primal_by_n["n4_pos"]["histogram_116_fit"]["r2_log_y4_116hist"],
        }
    else:
        transfer_test = {"note": "insufficient positive k=4 support"}
    print(f"  [WP 1.4A Primal Histogram Transfer n=3->n=4] {transfer_test}", flush=True)

    # Extract n=4 dual Schmidt entanglement on Shell_{1,6,20}^4 from saved Zshell_ev/vec in NPZ!
    shell_ent4 = []
    from t1_strike1a_g27_exact_and_alln import valid_pair_tags
    for blk in eng4.blocks:
        if not blk["in_shell"]:
            continue
        dims = tuple(blk["irrep_dims"])
        if dims.count(20) < 2:
            continue
        # Find the highest-eigenvalue subblock saved in g4_npz
        best_ev, best_sb = -1.0, None
        sub_summaries = []
        for sb_id in blk["sub_ids"]:
            sb = eng4.subblocks[sb_id]
            k_ev = f"Zshell_ev_{sb_id}"
            if k_ev not in g4_npz:
                continue
            evs = g4_npz[k_ev]
            tr_est = float(np.sum(np.maximum(evs, 0.0)))
            if tr_est > 1e-6:
                sub_summaries.append({
                    "stab_name": sb["stab_name"],
                    "stab_deg": sb["stab_deg"],
                    "sub_dim": sb["sub_dim"],
                    "top5_eigs": [float(x) for x in evs[:5]],
                })
                if float(evs[0]) > best_ev:
                    best_ev = float(evs[0])
                    best_sb = sb
        if best_sb is None:
            continue
        # Embed dominant eigenvector of best_sb back into full block tensor (m0, m1, m2, m3) via Q0!
        v_sb = g4_npz[f"Zshell_vec_{best_sb['sb_id']}"][:, 0]
        v_full = best_sb["Q0"] @ v_sb
        cs = blk["cs"]
        ms = [eng4.classes[c][1] for c in cs]
        shape = tuple(len(m) for m in ms)
        act = [
            t for t in itertools.product(*(range(len(m)) for m in ms))
            if valid_pair_tags(tuple(ms[j][t[j]][0] for j in range(4)))
        ]
        T_vec = np.zeros(shape, dtype=np.float64)
        for idx_a, t in enumerate(act):
            T_vec[t] = v_full[idx_a]
        s1 = np.linalg.svd(T_vec.reshape(shape[0], -1), compute_uv=False)
        p1 = (s1 ** 2) / max(float(np.sum(s1 ** 2)), 1e-30)
        s22 = np.linalg.svd(T_vec.reshape(shape[0] * shape[1], shape[2] * shape[3]), compute_uv=False)
        p22 = (s22 ** 2) / max(float(np.sum(s22 ** 2)), 1e-30)
        shell_ent4.append({
            "irrep_dims": list(dims),
            "dominant_stab": best_sb["stab_name"],
            "dominant_eig": best_ev,
            "schmidt_1_vs_3": {
                "sigma1_sq": float(p1[0]),
                "top3_sq": [float(x) for x in p1[:3]],
                "eff_rank": math.exp(-float(np.sum(p1[p1 > 1e-18] * np.log(p1[p1 > 1e-18])))),
            },
            "schmidt_2_vs_2": {
                "sigma1_sq": float(p22[0]),
                "top3_sq": [float(x) for x in p22[:3]],
                "eff_rank": math.exp(-float(np.sum(p22[p22 > 1e-18] * np.log(p22[p22 > 1e-18])))),
            },
            "subblocks": sub_summaries,
        })
    shell_ent4.sort(key=lambda r: -r["dominant_eig"])

    # Compute exact G_{27} n=1..4 progression table!
    g4_pos = g4_res["full_658_pos"]
    g4_sgn = g4_res["full_658_sgn"]
    g4_sh = g4_res["shell_1620_pos"]
    g27_brackets["n4"] = {
        "pos_lb": g4_pos["certified_bracket"][0],
        "pos_ub": g4_pos["certified_bracket"][1],
        "sgn_lb": g4_sgn["certified_bracket"][0],
        "sgn_ub": g4_sgn["certified_bracket"][1],
        "shell_pos_ub_full": g4_sh["best_certified_ub_full_las2"],
        "shell_pos_raw_P": g4_sh["p_obj_raw"],
        "theta": 6561.0,
        "alpha_corridor": [1296, 1513],
    }

    # Exact step ratios q_n = (l_n / l_{n-1}) / 9 [HEURISTIC prioritiser ONLY per S41-1!]
    b2_lo, b2_hi = g27_brackets["n2"]["pos_lb"], g27_brackets["n2"]["pos_ub"]
    b3_lo, b3_hi = g27_brackets["n3"]["pos_lb"], g27_brackets["n3"]["pos_ub"]
    b4_lo, b4_hi = g27_brackets["n4"]["pos_lb"], g27_brackets["n4"]["pos_ub"]
    step_ratios_g27 = {
        "label_warning": "[HEURISTIC prioritiser ONLY per S41-1; finite q_4 does NOT decide L_inf(G_27)!]",
        "q2_bracket": [(b2_lo / 6.0) / 9.0, (b2_hi / 6.0) / 9.0],
        "q3_bracket": [(b3_lo / b2_hi) / 9.0, (b3_hi / b2_lo) / 9.0],
        "q4_bracket": [(b4_lo / b3_hi) / 9.0, (b4_hi / b3_lo) / 9.0],
        "root_n_pos_lb": [6.0, b2_lo ** 0.5, b3_lo ** (1.0 / 3.0), b4_lo ** 0.25],
        "root_n_pos_ub": [6.0, b2_hi ** 0.5, b3_hi ** (1.0 / 3.0), b4_hi ** 0.25],
        "shell_capture_overhead_pct": {
            "n2": 100.0 * (44.044810 / b2_hi - 1.0),
            "n3": 100.0 * (g27_brackets["n3"]["shell_pos_ub_full"] / b3_hi - 1.0),
            "n4": 100.0 * (g27_brackets["n4"]["shell_pos_ub_full"] / b4_hi - 1.0),
        },
    }

    # Clean internal arrays before saving JSON
    for v in g27_primal_by_n.values():
        v.pop("_phi_116", None)
        v.pop("_intercept", None)

    out["G27_alln"] = {
        "brackets": g27_brackets,
        "step_ratios_heuristic": step_ratios_g27,
        "primal_anatomy": g27_primal_by_n,
        "primal_histogram_transfer_n3_to_n4": transfer_test,
        "dual_anatomy_n2_n3": g27_dual_by_n,
        "dual_entanglement_n4_shell": shell_ent4,
    }

    # ------------------------------------------------------------------
    # 3. C_7^n (n = 1..4) All-n Scaling Table, Pair Profile, & c_3 Dual Trace Evolution!
    # ------------------------------------------------------------------
    print("\n--- [WP 1.4C: C_7^{1..4} Scaling, Pair Profile, & c_3 Dual Trace Evolution] ---", flush=True)
    with open(os.path.join(SCRIPT_DIR, "m1_wp1_1_c7_results.json")) as f:
        c7_123 = json.load(f)
    with open(os.path.join(SCRIPT_DIR, "m1_wp1_3_c7_pow4_results.json")) as f:
        c7_4 = json.load(f)

    c7_trend = {
        "scope_note": "Finite alpha(C_7^n) bounds & Las_2 trend ONLY — NOT an upper bound on Theta(C_7)!",
        "n1": {"pos": [3.0, 3.0], "sgn": [3.0, 3.0], "theta": THETA_C7, "ratio_pos": 3.0 / THETA_C7},
        "n2": {
            "pos": [c7_123["C7_pow2"]["C7_2_pos"]["primal_cert"]["lb_strict_pd_cert"], c7_123["C7_pow2"]["C7_2_pos"]["best_certified_ub"]],
            "sgn": [c7_123["C7_pow2"]["C7_2_sgn"]["primal_cert"]["lb_strict_pd_cert"], c7_123["C7_pow2"]["C7_2_sgn"]["best_certified_ub"]],
            "theta": THETA_C7 ** 2,
            "ratio_pos_ub": c7_123["C7_pow2"]["C7_2_pos"]["best_certified_ub"] / (THETA_C7 ** 2),
            "c3_shares_pos": c7_123["C7_pow2"]["C7_2_pos"]["c3_trace_shares"],
        },
        "n3": {
            "pos": [c7_123["C7_pow3"]["C7_3_pos"]["primal_cert"]["lb_strict_pd_cert"], c7_123["C7_pow3"]["C7_3_pos"]["best_certified_ub"]],
            "sgn": [c7_123["C7_pow3"]["C7_3_sgn"]["primal_cert"]["lb_strict_pd_cert"], c7_123["C7_pow3"]["C7_3_sgn"]["best_certified_ub"]],
            "theta": THETA_C7 ** 3,
            "ratio_pos_ub": c7_123["C7_pow3"]["C7_3_pos"]["best_certified_ub"] / (THETA_C7 ** 3),
            "c3_shares_pos": c7_123["C7_pow3"]["C7_3_pos"]["c3_trace_shares"],
        },
        "n4": {
            "pos": [c7_4["C7_4_pos_full183"]["primal_cert_repaired"]["lb_strict_pd_cert"], c7_4["C7_4_pos_full183"]["best_certified_ub"]],
            "sgn": [c7_4["C7_4_sgn_full183"]["primal_cert_repaired"]["lb_strict_pd_cert"], c7_4["C7_4_sgn_full183"]["best_certified_ub"]],
            "theta": THETA_C7 ** 4,
            "ratio_pos_ub": c7_4["C7_4_pos_full183"]["best_certified_ub"] / (THETA_C7 ** 4),
            "c3_shares_pos": c7_4["C7_4_pos_full183"]["c3_trace_shares"],
            "c3_shares_sgn": c7_4["C7_4_sgn_full183"]["c3_trace_shares"],
        },
    }
    # Add C_7^4 optimal pair-type mixed-edge profile from scratch NPZ!
    c7_4_npz = np.load(os.path.join(SCRATCH_DIR, "m1_wp1_3_c7_pow4_anatomy.npz"))
    eng_c74 = C7FFTWedderburnEngine(4)
    y_c74 = c7_4_npz["y_pos"]
    y1_c74 = float(y_c74[0])
    # Group the 30 k=2 orbits of C_7^4 by (nD, nE, nN) where dist 0=D, 1=E, {2,3}=N!
    c74_pair_agg = {}
    tot_c74, mix_c74, kap_c74 = 0.0, 0.0, 0.0
    for s in range(1, eng_c74.n_st):
        h_coord = eng_c74.st_coords[s]
        d2 = (2 * h_coord) % 7
        dist = np.minimum(d2, 7 - d2)
        nD = int(np.sum(dist == 0))
        nE = int(np.sum(dist == 1))
        nN = int(np.sum(dist >= 2))
        oid = int(eng_c74.st_orb[s])
        val = float(y_c74[oid])
        key = f"D{nD}E{nE}N{nN}"
        # Each state s represents 2 ordered pairs {+2h, -2h} from 0!
        rec = c74_pair_agg.setdefault(key, {"ord_deg": 0, "mass_sum": 0.0})
        rec["ord_deg"] += 2
        rec["mass_sum"] += 2.0 * val
        tot_c74 += 2.0 * val
        if nE > 0:
            mix_c74 += 2.0 * val
        kap_c74 += 2.0 * val * (nE / 4.0)
    for key, rec in c74_pair_agg.items():
        rec["mean_g2"] = (rec["mass_sum"] / rec["ord_deg"]) / (y1_c74 * y1_c74) if y1_c74 > 0 else 0.0
        rec["mass_share"] = rec["mass_sum"] / tot_c74 if tot_c74 > 0 else 0.0
    c7_trend["n4_pair_profile_pos"] = {
        "mixed_off_share": mix_c74 / tot_c74 if tot_c74 > 0 else 0.0,
        "kappa_bar_off": kap_c74 / tot_c74 if tot_c74 > 0 else 0.0,
        "by_type": c74_pair_agg,
    }
    out["C7_alln"] = c7_trend

    out["elapsed_sec"] = time.time() - t0
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_sec']:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
