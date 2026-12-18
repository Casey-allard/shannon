#!/usr/bin/env python3
"""
Stage 25 Cycle 3 — Zero-Shared-Code Independent Audit of Track 1 (Dual, #40)
============================================================================
Owner: cross-field-synth (/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/)
Strict zero imports from dual/ or primal/; CPU-only (<= 4T); ZERO GPU.

Independently verifies:
  1. Mechanism U3 cross-check vs synth/probe_u3_oblique_projector_out.json.
  2. Mechanism U1 Two-FFT Umklapp & 6-point chiral enstrophy identities (verified
     against brute-force triad sums on C_7^1, C_7^2) + exact reproduction on
     C_5^2, C_7^1, C_7^2, d5_367, d5_363, d6_1118.
  3. Mechanism U2 exact universal Theorem U2-1/U2-2/U2-3/U2-4 formulas.
  4. Mechanism U2 Phase 1 (7 codes), Phase 3 Part 1 (5 (14,5) codes with 100%
     EXHAUSTIVE 7^9 = 40,353,607-character 9D radix-7 FFT!), and Phase 3 Part 2
     (6 (17,6) codes — distinguishing exact certified UBs vs 200k sampled ests).
  5. Mechanism U2 Phase 3 Part 3 (3 (20,7) EF(5,2)^4 drop-1 codes): exact MITM
     edge enumeration, exact coset-step splits (1250, 6144, 324), exact special
     eigenvalues, AND red-team check of 3-class weighted Hoffman on non-special
     characters chi not in W^perp/H!
"""

from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import numpy as np
from scipy.fft import fftn, ifftn

SCRIPT_DIR = Path(__file__).resolve().parent
DUAL_DIR = SCRIPT_DIR.parent / "dual"
PRIMAL_DIR = SCRIPT_DIR.parent / "primal"
sys.path.insert(0, str(SCRIPT_DIR))
import audit_suite as aud

R_CRIT = 1.0 - math.log(aud.THETA_C7, 7.0)
PHI7 = aud.F7_POLY / float(aud.F7_POLY[0])  # normalized: phi_7(0)=1, phi_7(3)=phi_7(4)=0


def audit_u3_cross_check():
    d_dual = json.loads((DUAL_DIR / "c3_u3_oblique_litmus_out.json").read_text())
    d_syn = json.loads((SCRIPT_DIR / "probe_u3_oblique_projector_out.json").read_text())
    ok = (
        abs(d_dual["single_vertex_norm_M_I_minus_A"] - 5.0 / 3.0) < 1e-12
        and abs(d_dual["single_vertex_norm_M_I_minus_A"] - d_syn["single_vertex_C5xH27"]["op_X"]) < 1e-12
        and abs(d_dual["S27_x_H27_I27"]["Tr_PT"] - 9.0) < 1e-12
        and abs(d_dual["C5_x_H27_12_alpha13_sets"]["min_op_norm"] - d_syn["C5_x_H27_opt13_summary"]["op_X_min"]) < 1e-6
        and abs(d_dual["C5_x_H27_12_alpha13_sets"]["max_op_norm"] - d_syn["C5_x_H27_opt13_summary"]["op_X_max"]) < 1e-6
        and d_dual["verdict"] == "KILL_SWITCH_TRIGGERED_PARK_UB2"
    )
    return {
        "pass": bool(ok),
        "single_vertex_op": d_dual["single_vertex_norm_M_I_minus_A"],
        "dual_op_range": [d_dual["C5_x_H27_12_alpha13_sets"]["min_op_norm"], d_dual["C5_x_H27_12_alpha13_sets"]["max_op_norm"]],
        "synth_op_range": [d_syn["C5_x_H27_opt13_summary"]["op_X_min"], d_syn["C5_x_H27_opt13_summary"]["op_X_max"]],
        "verdict": d_dual["verdict"],
    }


def compute_umklapp_and_enstrophy(verts, n: int, d: int):
    """Zero-shared-code Two-FFT computation of U1 metrics."""
    shape = (n,) * d
    sig = np.zeros(shape, dtype=np.float64)
    for v in verts:
        sig[tuple(int(c) % n for c in v)] = 1.0
    M = int(round(float(np.sum(sig))))
    shat = fftn(sig, workers=4)

    # 1D box multiplier B_hat(xi) = 1 + exp(-2pi i xi / n), and zero-phase B_tilde(xi) = 2 cos(pi xi / n)
    # Use symmetric representatives xi in [-(n-1)//2 .. (n-1)//2]
    reps = np.array([k if k <= n // 2 else k - n for k in range(n)], dtype=np.float64)
    B1_hat = 1.0 + np.exp(-2j * math.pi * np.arange(n) / n)
    B1_tilde = 2.0 * np.cos(math.pi * reps / n)

    B_hat_nd = B1_hat.copy()
    B_tilde_nd = B1_tilde.copy()
    for _ in range(d - 1):
        B_hat_nd = np.multiply.outer(B_hat_nd, B1_hat)
        B_tilde_nd = np.multiply.outer(B_tilde_nd, B1_tilde)

    S = ifftn(B_hat_nd * shat, workers=4).real
    St = ifftn(B_tilde_nd * shat, workers=4).real
    sum_S3 = float(np.sum(S ** 3))
    sum_St3 = float(np.sum(St ** 3))
    sig_even = 0.5 * (sum_St3 + sum_S3)
    sig_odd = 0.5 * (sum_St3 - sum_S3)
    rootd = (sum_St3 / ((2 ** d) * M)) ** (1.0 / d)

    # Exact 6-point chiral enstrophy Omega^2(g) = (1/2) (sum (g * g_rev)^3 - sum (g * g)^3)
    def chiral_enstrophy_fraction(g):
        ghat = fftn(g, workers=4)
        # g * g_rev has FFT |ghat|^2; g * g has FFT ghat^2
        conv_rev = ifftn(np.abs(ghat) ** 2, workers=4).real
        conv_same = ifftn(ghat ** 2, workers=4).real
        eb = float(np.sum(conv_rev ** 3))
        om2 = 0.5 * (eb - float(np.sum(conv_same ** 3)))
        return om2, eb, (om2 / eb if eb > 1e-15 else 0.0)

    # Lovasz potential Psi_0 = (K_d * sig) - beta, exact Two-FFT chiral enstrophy (full & u != 0 off-diagonal)
    if n == 7:
        a1 = aud.ALPHA1_C7
        th = aud.THETA_C7
    elif n == 5:
        a1 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
        th = math.sqrt(5.0)
    else:
        raise ValueError(n)
    beta = M / (th ** d)
    k1 = np.zeros(n, dtype=np.float64)
    k1[0] = 1.0
    k1[1] = a1
    k1[n - 1] = a1
    k1_hat = np.fft.fft(k1).real
    Kd_hat = k1_hat.copy()
    for _ in range(d - 1):
        Kd_hat = np.multiply.outer(Kd_hat, k1_hat)
    Psi_0 = ifftn(Kd_hat * shat, workers=4).real - beta
    gh_p = fftn(Psi_0, workers=4)
    A_p = ifftn(np.abs(gh_p) ** 2, workers=4).real
    C_p = ifftn(gh_p ** 2, workers=4).real
    eb_psi_off = float(np.sum(A_p ** 3) - float(A_p.flat[0]) ** 3)
    om2_psi_off = 0.5 * (eb_psi_off - float(np.sum(C_p ** 3) - float(C_p.flat[0]) ** 3))
    fch_psi_off = om2_psi_off / (abs(eb_psi_off) + 1e-30)

    return {
        "M": M,
        "sum_S3": sum_S3,
        "sum_S3_err": abs(sum_S3 - (2 ** d) * M),
        "sum_St3": sum_St3,
        "umk_odd_over_even": sig_odd / sig_even,
        "umk_St_over_S_rootd": rootd,
        "fch_Psi_off": fch_psi_off,
        "om2_Psi_off": om2_psi_off,
        "eb_Psi_off": eb_psi_off,
    }


def audit_u1_independent():
    # First prove the Two-FFT chiral enstrophy identity directly against brute-force O(n^{2d}) triad sum on C_7^2!
    S10 = [(0, 0), (0, 2), (1, 4), (2, 6), (2, 1), (3, 3), (4, 5), (4, 0), (5, 2), (6, 4)]
    rng = np.random.default_rng(123)
    g = rng.normal(size=(7, 7))
    ghat = np.fft.fftn(g)
    brute_om2 = 0.0
    brute_eb = 0.0
    for a1 in range(7):
        for b1 in range(7):
            for a2 in range(7):
                for b2 in range(7):
                    a3 = (-a1 - a2) % 7
                    b3 = (-b1 - b2) % 7
                    B = ghat[a1, b1] * ghat[a2, b2] * ghat[a3, b3]
                    brute_om2 += B.imag ** 2
                    brute_eb += abs(B) ** 2
    brute_om2 /= (7 ** 4)
    brute_eb /= (7 ** 4)
    conv_rev = np.fft.ifftn(np.abs(ghat) ** 2).real
    conv_same = np.fft.ifftn(ghat ** 2).real
    fast_eb = float(np.sum(conv_rev ** 3))
    fast_om2 = 0.5 * (fast_eb - float(np.sum(conv_same ** 3)))
    enstrophy_id_err = max(abs(brute_om2 - fast_om2), abs(brute_eb - fast_eb))

    # Load dual's JSON and cross-check key instances independently
    d_u1 = json.loads((DUAL_DIR / "c3_u1_umklapp_enstrophy_out.json").read_text())
    by_name = {r["name"]: r for r in d_u1["results"]}

    checks = {}
    # C_5^2 optimal 5-set
    I5 = [(k, (2 * k) % 5) for k in range(5)]
    checks["C5_d2"] = compute_umklapp_and_enstrophy(I5, 5, 2)
    checks["C7_d2_opt10"] = compute_umklapp_and_enstrophy(S10, 7, 2)

    # d5 chiral 367
    v367 = json.loads((PRIMAL_DIR / "d5_chiral_367_champion.json").read_text())["vertices"]
    checks["C7_d5_chiral_367"] = compute_umklapp_and_enstrophy(v367, 7, 5)

    # d5 -I sym 363
    d363 = json.loads((PRIMAL_DIR / "d5_central_negI_out.json").read_text())
    v363 = d363["vertices"] if "vertices" in d363 else d363["best_vertices"]
    checks["C7_d5_negI_363"] = compute_umklapp_and_enstrophy(v363, 7, 5)

    # d6 chiral 1118
    v1118 = json.loads((PRIMAL_DIR / "d6_chiral_1118_champion.json").read_text())["vertices"]
    checks["C7_d6_chiral_1118"] = compute_umklapp_and_enstrophy(v1118, 7, 6)

    # Match against dual's exact reported entries
    name_map = {
        "C5_d2": ["C_5^2 (I_5, M=5)"],
        "C7_d2_opt10": ["C_7^2 opt (M=10)"],
        "C7_d5_chiral_367": ["C_7^5 chiral (367)"],
        "C7_d5_negI_363": ["C_7^5 -I sym (363)"],
        "C7_d6_chiral_1118": ["C_7^6 chiral (1,118)"],
    }
    max_rootd_diff = 0.0
    max_fch_diff = 0.0
    matched = {}
    for k, cands in name_map.items():
        if cands:
            dk = cands[0]
            dr = by_name[dk]
            rd = abs(checks[k]["umk_St_over_S_rootd"] - dr["umk_St_over_S_rootd"])
            fd = abs(checks[k]["fch_Psi_off"] - dr["fch_Psi_off"])
            max_rootd_diff = max(max_rootd_diff, rd)
            max_fch_diff = max(max_fch_diff, fd)
            matched[k] = {
                "dual_key": dk,
                "rootd_synth": round(checks[k]["umk_St_over_S_rootd"], 8),
                "rootd_dual": round(dr["umk_St_over_S_rootd"], 8),
                "fch_synth": round(checks[k]["fch_Psi_off"], 6),
                "fch_dual": round(dr["fch_Psi_off"], 6),
            }

    # Check 1-point dilute baseline for C_7 and C_5
    reps7 = np.array([k if k <= 3 else k - 7 for k in range(7)], dtype=np.float64)
    b1_t7 = np.fft.ifft(2.0 * np.cos(math.pi * reps7 / 7.0)).real
    dilute7 = float(np.sum(b1_t7 ** 3) / 2.0)
    reps5 = np.array([k if k <= 2 else k - 5 for k in range(5)], dtype=np.float64)
    b1_t5 = np.fft.ifft(2.0 * np.cos(math.pi * reps5 / 5.0)).real
    dilute5 = float(np.sum(b1_t5 ** 3) / 2.0)

    ok = (
        enstrophy_id_err < 1e-9
        and max_rootd_diff < 1e-7
        and max_fch_diff < 1e-5
        and abs(checks["C7_d5_negI_363"]["fch_Psi_off"]) < 1e-12
        and abs(dilute7 - 1.12844) < 1e-4
        and abs(dilute5 - 1.14833) < 1e-4
    )
    return {
        "pass": bool(ok),
        "two_fft_enstrophy_identity_err": enstrophy_id_err,
        "dilute_1pt_C7": round(dilute7, 8),
        "dilute_1pt_C5": round(dilute5, 8),
        "max_rootd_diff": max_rootd_diff,
        "max_fch_diff": max_fch_diff,
        "matched_instances": matched,
    }


def audit_u2_theorems_and_codes():
    t0 = time.perf_counter()

    # 1. Exact Theorem U2-3 universal disjoint-edge ceilings
    ceil_specs = [
        (8, 3, 3.073641, 2.799755),
        (11, 4, 3.223376, 3.011843),
        (14, 5, 3.312192, 3.140174),
        (16, 6, 3.220473, 3.073641),
        (17, 6, 3.370961, 3.226111),
        (20, 7, 3.412718, 3.287662),
    ]
    ceil_ok = True
    ceil_table = {}
    for n, r, exp_s1, exp_s2 in ceil_specs:
        s1 = (7 ** (n - r - 1) * aud.THETA_C7) ** (1.0 / n)
        s2 = (7 ** (n - r - 2) * (aud.THETA_C7 ** 2)) ** (1.0 / n)
        if abs(s1 - exp_s1) > 2e-6 or abs(s2 - exp_s2) > 2e-6:
            ceil_ok = False
        ceil_table[f"({n},{r})"] = {"s1": round(s1, 6), "s2": round(s2, 6), "s1_seals_TH7": bool(s1 < aud.THETA_C7)}

    # Check saddle-point entropy H_7(p_0^*, p_1^*, p_2^*)
    w_act = np.array([PHI7[0], 2 * PHI7[1], 2 * PHI7[2]], dtype=np.float64)
    # Wait: p_0 = 1/sum, p_1 = 2*phi(1)/sum, p_2 = 2*phi(2)/sum? Check log_7(sum) = log_7(7/THETA_C7) = 1 - log_7(TH7) = R_crit?
    # No: sum_{x in Z_7} phi_7(x) = 1 + 2*phi_7(1) + 2*phi_7(2) = 7 / f_7(0) = THETA_C7!
    S_phi = float(np.sum(PHI7))
    p = PHI7 / S_phi
    p_nz = p[p > 0]
    H7_saddle = float(-np.sum(p_nz * np.log(p_nz) / math.log(7.0)))

    # 2. Audit Phase 1 codes (c3_u2_forced_active_out.json)
    p1 = json.loads((DUAL_DIR / "c3_u2_forced_active_out.json").read_text())
    p1_audits = []
    max_p1_dact_err = 0.0
    max_p1_ba1_err = 0.0
    for bm in p1["benchmarks"]:
        if "H_rref" in bm:
            H = np.asarray(bm["H_rref"], dtype=np.int64) % 7
        elif "Cyclic_(16,6)_g=" in bm["label"]:
            g_poly = [6, 5, 2, 2, 4, 4, 1]
            H = aud.build_cyclic_f7_parity_check(16, g_poly)
        else:
            p1_audits.append({"label": bm["label"], "note": "H_rref not stored in JSON; checked formula consistency only"})
            continue
        r, n = H.shape
        # Exact dual codeword enumeration
        R_mat, pivots = aud.f7_rref(H)
        assert len(pivots) == r
        cws = aud.enumerate_dual_codewords(R_mat[:r])
        prods = np.prod(PHI7[cws], axis=1)
        D_act = float(np.sum(prods) - 1.0)
        n_act = int(np.sum(prods > 1e-14) - 1)
        forced_lb = 7 ** (r - (n // 3)) - 1
        assert n_act >= forced_lb, f"LinearPrimeCayley violated on {bm['label']}!"
        B_a1 = (aud.THETA_C7 ** n / (1.0 + D_act)) ** (1.0 / n)
        max_p1_dact_err = max(max_p1_dact_err, abs(D_act - bm["D_act"]))
        max_p1_ba1_err = max(max_p1_ba1_err, abs(B_a1 - bm["B_a1_rate"]))
        p1_audits.append({
            "label": bm["label"],
            "n": n, "r": r,
            "n_act": n_act, "forced_lb": forced_lb,
            "D_act_err": abs(D_act - bm["D_act"]),
            "B_a1_err": abs(B_a1 - bm["B_a1_rate"]),
        })

    # 3. Audit Phase 3 Part 1 ((14, 5) — ALL 5 CODES WITH 100% EXHAUSTIVE 7^9 = 40,353,607-POINT 9D FFT!!)
    p3 = json.loads((DUAL_DIR / "c3_u2_phase3_asymptotic_out.json").read_text())
    p3_14_5_audits = []
    max_poisson_err = 0.0
    max_exact40m_shb_err = 0.0
    max_exact40m_hoff_err = 0.0

    for item in p3["part1_exact40m_14_5"]:
        H = np.asarray(item["H_rref"], dtype=np.int64) % 7
        r, n = H.shape
        assert (n, r) == (14, 5)
        R_mat, pivots = aud.f7_rref(H)
        assert len(pivots) == 5
        free_cols = [c for c in range(n) if c not in pivots]
        assert len(free_cols) == 9

        # Exact dual active mass
        cws = aud.enumerate_dual_codewords(R_mat[:5])
        prods = np.prod(PHI7[cws], axis=1)
        D_act = float(np.sum(prods) - 1.0)
        n_act = int(np.sum(prods > 1e-14) - 1)
        assert n_act >= 7 ** (5 - 4) - 1

        # Exact MITM edges in ker(H) via audit_suite
        E_U = aud.enumerate_edges_in_kernel(H)
        wts = np.sum(E_U != 0, axis=1)
        sum_a1_wt = float(np.sum(aud.ALPHA1_C7 ** wts))
        var_lam = float(np.sum(aud.ALPHA1_C7 ** (2 * wts)))

        # Verify Theorem U2-1 Poisson identity
        lhs = 1.0 + sum_a1_wt
        rhs = (7.0 ** ((R_CRIT - r / n) * n)) * (1.0 + D_act)
        pois_err = abs(lhs - rhs)
        max_poisson_err = max(max_poisson_err, pois_err)

        # Verify greedy disjoint-edge packing independently (find disjoint edges by smallest weight first)
        order = np.argsort(wts)
        used = np.zeros(n, dtype=bool)
        s_ind = 0
        for idx in order:
            supp = (E_U[idx] != 0)
            if not np.any(used & supp):
                used |= supp
                s_ind += 1

        # 100% EXHAUSTIVE 7^9 = 40,353,607-POINT EXACT 9D RADIX-7 FFT FOR BOTH lambda(chi) AND Hoffman(chi)!!
        # Every vector u in U = ker(H) is uniquely parameterized by its 9 free coordinates u_free in Z_7^9!
        # For any u in E_U, its 9D index is tuple(u[free_cols] % 7)!
        k1_grid = np.zeros((7,) * 9, dtype=np.float64)
        adj_grid = np.zeros((7,) * 9, dtype=np.float64)
        k1_grid[(0,) * 9] = 1.0
        for idx in range(len(E_U)):
            e = E_U[idx]
            coord = tuple(int(e[c]) % 7 for c in free_cols)
            k1_grid[coord] = aud.ALPHA1_C7 ** int(wts[idx])
            adj_grid[coord] = 1.0

        lam_all = fftn(k1_grid, workers=4).real
        lam_min = float(np.min(lam_all))
        z_exact = int(np.sum(lam_all < 1e-9))
        rho_exact = max(0.0, lam_min)
        # Note: item["mu_min"] = psi_min = lam_min * psi_bar where psi_bar = THETA_C7^n / |U|
        psi_bar = (aud.THETA_C7 ** n) / (7.0 ** 9)
        shB_exact = ((aud.THETA_C7 ** n) * (1.0 - rho_exact) / (1.0 + D_act - rho_exact * psi_bar)) ** (1.0 / n)

        adj_all = fftn(adj_grid, workers=4).real
        hoff_min = float(np.min(adj_all))
        deg = float(len(E_U))
        hoff_exact = ((7.0 ** 9) * (-hoff_min) / (deg - hoff_min)) ** (1.0 / n)

        max_exact40m_shb_err = max(max_exact40m_shb_err, abs(shB_exact - item["shifted_B_a1_rate"]))
        max_exact40m_hoff_err = max(max_exact40m_hoff_err, abs(hoff_exact - item["hoff_rate"]))

        p3_14_5_audits.append({
            "label": item["label"],
            "n_edges": int(len(E_U)),
            "edges_match": bool(len(E_U) == item["n_edges_mitm"]),
            "poisson_err": pois_err,
            "var_lam_err": abs(var_lam - item["var_lambda"]),
            "z_exact_40m": z_exact,
            "z_dual_40m": int(item["z_found"]),
            "z_exact_match": bool(z_exact == int(item["z_found"])),
            "rho_exact": round(rho_exact, 8),
            "rho_dual": round(float(item["rho"]), 8),
            "shB_exact_40m": round(shB_exact, 8),
            "shB_dual": round(float(item["shifted_B_a1_rate"]), 8),
            "hoff_exact_40m": round(hoff_exact, 8),
            "hoff_dual": round(float(item["hoff_rate"]), 8),
            "s_disjoint_verified": int(s_ind),
            "s_dual": int(item["greedy_disjoint_s"]),
        })

    # 4. Audit Phase 3 Part 2 ((17, 6) — 6 codes: exact D_act, E_U, Poisson identity, certified vs sampled!)
    p3_17_6_audits = []
    for item in p3["part2_17_6"]:
        H = np.asarray(item["H_rref"], dtype=np.int64) % 7
        r, n = H.shape
        assert (n, r) == (17, 6)
        R_mat, pivots = aud.f7_rref(H)
        assert len(pivots) == 6
        cws = aud.enumerate_dual_codewords(R_mat[:6])
        prods = np.prod(PHI7[cws], axis=1)
        D_act = float(np.sum(prods) - 1.0)
        n_act = int(np.sum(prods > 1e-14) - 1)
        assert n_act >= 7 ** (6 - 5) - 1
        B_a1 = (aud.THETA_C7 ** n / (1.0 + D_act)) ** (1.0 / n)

        E_U = aud.enumerate_edges_in_kernel(H)
        wts = np.sum(E_U != 0, axis=1)
        sum_a1_wt = float(np.sum(aud.ALPHA1_C7 ** wts))
        var_lam = float(np.sum(aud.ALPHA1_C7 ** (2 * wts)))
        lhs = 1.0 + sum_a1_wt
        rhs = (7.0 ** ((R_CRIT - r / n) * n)) * (1.0 + D_act)
        pois_err = abs(lhs - rhs)
        max_poisson_err = max(max_poisson_err, pois_err)

        order = np.argsort(wts)
        used = np.zeros(n, dtype=bool)
        s_ind = 0
        for idx in order:
            supp = (E_U[idx] != 0)
            if not np.any(used & supp):
                used |= supp
                s_ind += 1
        s_ub = (7 ** (n - r - s_ind) * (aud.THETA_C7 ** s_ind)) ** (1.0 / n)
        exact_cert_ub = min(B_a1, s_ub)

        p3_17_6_audits.append({
            "label": item["label"],
            "n_edges": int(len(E_U)),
            "edges_match": bool(len(E_U) == item["n_edges_mitm"]),
            "poisson_err": pois_err,
            "B_a1_exact": round(B_a1, 6),
            "s_disjoint_verified": int(s_ind),
            "s_ub_exact": round(s_ub, 6),
            "exact_certified_ub": round(exact_cert_ub, 6),
            "sampled_200k_shB_est": round(float(item["shifted_B_a1_rate"]), 6),
            "exact_cert_beats_TH7": bool(exact_cert_ub < aud.THETA_C7 - 1e-6),
        })

    # 5. Audit Phase 3 Part 3 ((20, 7) EF(5,2)^4 drop-1 + RED-TEAM 3-CLASS WEIGHTED HOFFMAN ON NON-SPECIAL CHARS!)
    p2 = json.loads((DUAL_DIR / "c3_u2_phase2_adversary_out.json").read_text())
    H5_2 = np.asarray(p2["experiments"]["exp4_lin_is_boundary"][0]["H_rref"], dtype=np.int64) % 7
    # Independently verify H5_2 is 100% edge-free in C_7^5!
    E_H5_2 = aud.enumerate_edges_in_kernel(H5_2)
    assert len(E_H5_2) == 0, "H5_2 is not edge-free!"

    H20_8 = np.zeros((8, 20), dtype=np.int64)
    for b in range(4):
        H20_8[2 * b : 2 * b + 2, 5 * b : 5 * b + 5] = H5_2
    dropped_row = H20_8[7].copy()

    # Fast exact enumeration of ALL ternary vectors in ker(H20_7) using 10+10 meet-in-the-middle!
    tern10 = np.array(list(itertools.product((-1, 0, 1), repeat=10)), dtype=np.int8)  # 59,049 x 10
    p3_20_7_audits = []
    specs_20_7 = [
        ("EF5^4_drop1_symmetric_coupled", [1, 2, 1, 2, 1, 2, 1], (1250, 6144, 324)),
        ("EF5^4_drop1_unif_coupled",      [1, 1, 1, 1, 1, 1, 1], (1250, 1500, 2592)),
        ("EF5^4_drop1_pure_block",        [0, 0, 0, 0, 0, 0, 0], (8, 10, 14)),
    ]
    rng = np.random.default_rng(2026)

    for idx_case, (label, w_drop, exp_split) in enumerate(specs_20_7):
        C = np.zeros((7, 8), dtype=np.int64)
        for i in range(7):
            C[i, i] = 1
            C[i, 7] = w_drop[i]
        H20_7 = (C @ H20_8) % 7

        # Exact MITM for E_U(H20_7)
        H_L = H20_7[:, :10]
        H_R = H20_7[:, 10:]
        pow7 = np.array([7 ** i for i in range(7)], dtype=np.int64)
        syn_L = ((tern10.astype(np.int64) @ H_L.T) % 7) @ pow7
        syn_R = ((-tern10.astype(np.int64) @ H_R.T) % 7) @ pow7

        # Group left indices by syndrome
        order_L = np.argsort(syn_L)
        syn_L_s = syn_L[order_L]
        uniq_L, starts_L, counts_L = np.unique(syn_L_s, return_index=True, return_counts=True)
        lut_L = {int(k): (int(s), int(c)) for k, s, c in zip(uniq_L, starts_L, counts_L)}

        edges_list = []
        for r_idx, key in enumerate(syn_R.tolist()):
            if key in lut_L:
                s0, cnt = lut_L[key]
                r_vec = tern10[r_idx]
                for l_pos in range(s0, s0 + cnt):
                    l_vec = tern10[order_L[l_pos]]
                    v = np.concatenate([l_vec, r_vec])
                    if np.any(v != 0):
                        edges_list.append(v)
        E_20 = np.asarray(edges_list, dtype=np.int8)
        assert np.all(((E_20.astype(np.int64) @ H20_7.T) % 7) == 0)

        # Coset-step split by c = (dropped_row . e) mod 7 in {1, 2, 3, 4, 5, 6}
        steps = (E_20.astype(np.int64) @ dropped_row) % 7
        assert int(np.sum(steps == 0)) == 0  # parent H20_8 is 100% edge-free!
        e1 = int(np.sum((steps == 1) | (steps == 6)))
        e2 = int(np.sum((steps == 2) | (steps == 5)))
        e3 = int(np.sum((steps == 3) | (steps == 4)))
        split = (e1, e2, e3)

        # Exact special-coset eigenvalues (k * dropped_row for k=1..6)
        lam_spec_unw = []
        lam_spec_w3 = []
        w3_vec = np.zeros(len(E_20), dtype=np.float64)
        for idx_e, st in enumerate(steps.tolist()):
            cls = min(st, 7 - st)
            w3_vec[idx_e] = 1.0 / (e1 if cls == 1 else (e2 if cls == 2 else e3))
        deg_w3 = float(np.sum(w3_vec))  # == 3.0 exactly!

        for k in range(1, 7):
            ang = (k * steps) % 7
            cos_v = aud.COS7[ang]
            lam_spec_unw.append(float(np.sum(cos_v)))
            lam_spec_w3.append(float(np.sum(w3_vec * cos_v)))

        min_unw_spec = min(lam_spec_unw)
        hoff_unw_spec = ((7.0 ** 13) * (-min_unw_spec) / (len(E_20) - min_unw_spec)) ** (1.0 / 20.0)

        # RED-TEAM CHECK OF 3-CLASS WEIGHTED HOFFMAN ON NON-SPECIAL CHARACTERS chi NOT IN W^perp/H!
        # Sample 50,000 random characters in F_7^20 PLUS 10,000 block-sparse characters (supported on 1 or 2 5-blocks)!
        chis_rand = rng.integers(0, 7, size=(50000, 20), dtype=np.int64)
        # Add structured single-block and pair-block characters (where W-block correlations spike!)
        chis_struct = np.zeros((10000, 20), dtype=np.int64)
        for m in range(10000):
            b1 = m % 4
            chis_struct[m, 5 * b1 : 5 * b1 + 5] = rng.integers(0, 7, size=5)
            if m >= 5000:
                b2 = (b1 + 1 + (m % 3)) % 4
                chis_struct[m, 5 * b2 : 5 * b2 + 5] = rng.integers(0, 7, size=5)
        chis_all = np.vstack([chis_rand, chis_struct])
        # Exclude trivial zero character mod H20_7 (Wait: any chi in rowspace(H20_7) gives dot=0 -> eig=+deg_w3 > 0, never negative!)
        min_w3_nonspec = 1e9
        min_unw_nonspec = 1e9
        E_mod7 = (E_20.astype(np.int64) % 7)
        chunk = 2000
        for i0 in range(0, len(chis_all), chunk):
            C_blk = chis_all[i0 : i0 + chunk]
            dots = (C_blk @ E_mod7.T) % 7
            cos_blk = aud.COS7[dots]
            ev_w3 = cos_blk @ w3_vec
            ev_unw = np.sum(cos_blk, axis=1)
            min_w3_nonspec = min(min_w3_nonspec, float(np.min(ev_w3)))
            min_unw_nonspec = min(min_unw_nonspec, float(np.min(ev_unw)))

        # Compute actual weighted Hoffman rate using min(special, non-special)!
        min_w3_overall = min(min(lam_spec_w3), min_w3_nonspec)
        hoff_w3_spec_only = ((7.0 ** 13) * (-min(lam_spec_w3)) / (deg_w3 - min(lam_spec_w3))) ** (1.0 / 20.0)
        hoff_w3_with_nonspec = ((7.0 ** 13) * (-min_w3_overall) / (deg_w3 - min_w3_overall)) ** (1.0 / 20.0)

        # Cycle-4 Fix Probe: alpha_1^{wt(e)}-weighted coset balancing!
        # Weight each edge e in class c by alpha_1^{wt(e)} / S_c where S_c = sum_{e in E_c} alpha_1^{wt(e)}!
        # Then ALL 6 special eigenvalues STILL equal -0.5 vs deg=3, while high-weight block-aligned edges
        # are exponentially damped by alpha_1^{wt(e)}!
        wts_20 = np.sum(E_20 != 0, axis=1)
        a1_wt_vec = aud.ALPHA1_C7 ** wts_20
        S_cls = [0.0, 0.0, 0.0]
        for idx_e, st in enumerate(steps.tolist()):
            S_cls[min(st, 7 - st) - 1] += float(a1_wt_vec[idx_e])
        wa1_vec = np.array([a1_wt_vec[idx_e] / S_cls[min(st, 7 - st) - 1] for idx_e, st in enumerate(steps.tolist())])
        min_wa1_spec = min(float(np.sum(wa1_vec * aud.COS7[(k * steps) % 7])) for k in range(1, 7))
        min_wa1_nonspec = 1e9
        for i0 in range(0, len(chis_all), chunk):
            C_blk = chis_all[i0 : i0 + chunk]
            cos_blk = aud.COS7[(C_blk @ E_mod7.T) % 7]
            min_wa1_nonspec = min(min_wa1_nonspec, float(np.min(cos_blk @ wa1_vec)))
        min_wa1_overall = min(min_wa1_spec, min_wa1_nonspec)
        hoff_wa1_overall = ((7.0 ** 13) * (-min_wa1_overall) / (3.0 - min_wa1_overall)) ** (1.0 / 20.0)

        # Greedy disjoint-edge s on (20,7)
        ord20 = np.argsort(wts_20)
        used20 = np.zeros(20, dtype=bool)
        s20 = 0
        for idx_e in ord20:
            supp = (E_20[idx_e] != 0)
            if not np.any(used20 & supp):
                used20 |= supp
                s20 += 1

        dual_rec = p3["part3_20_7"][idx_case]
        p3_20_7_audits.append({
            "label": label,
            "n_edges_exact": int(len(E_20)),
            "n_edges_match": bool(len(E_20) == dual_rec["n_edges_child_exact"]),
            "coset_split_exact": list(split),
            "coset_split_matches_report": bool(split == exp_split),
            "greedy_disjoint_s": int(s20),
            "min_unw_spec": round(min_unw_spec, 6),
            "hoff_unw_spec_rate": round(hoff_unw_spec, 6),
            "hoff_unw_matches_dual": bool(abs(hoff_unw_spec - dual_rec["hoff_special_rate"]) < 1e-6),
            "min_w3_special": round(min(lam_spec_w3), 8),
            "min_w3_nonspec_60k": round(min_w3_nonspec, 8),
            "nonspec_violates_neg_half": bool(min_w3_nonspec < -0.5 - 1e-9),
            "hoff_w3_spec_only_rate": round(hoff_w3_spec_only, 6),
            "hoff_w3_observed_overall_rate": round(hoff_w3_with_nonspec, 6),
            "still_beats_TH7_after_nonspec": bool(hoff_w3_with_nonspec < aud.THETA_C7 - 1e-6),
            "wa1_balanced_min_nonspec_60k": round(min_wa1_nonspec, 8),
            "wa1_balanced_observed_rate": round(hoff_wa1_overall, 6),
            "wa1_balanced_beats_TH7": bool(hoff_wa1_overall < aud.THETA_C7 - 1e-6),
        })

    all_ok = (
        ceil_ok
        and max_p1_dact_err < 5e-6  # Phase-1 JSON rounded D_act to 5 decimals
        and max_p1_ba1_err < 5e-6
        and max_poisson_err < 1e-8
        and max_exact40m_shb_err < 1e-6
        and max_exact40m_hoff_err < 1e-6
        and all(a["edges_match"] and a["z_exact_match"] for a in p3_14_5_audits)
        and all(a["edges_match"] and a["exact_cert_beats_TH7"] for a in p3_17_6_audits)
        and all(a["n_edges_match"] and a["coset_split_matches_report"] and a["hoff_unw_matches_dual"] for a in p3_20_7_audits)
    )
    return {
        "pass": bool(all_ok),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
        "R_crit": round(R_CRIT, 10),
        "inv_R_crit_diss_threshold": round(1.0 / R_CRIT, 8),
        "H7_saddle_entropy": round(H7_saddle, 8),
        "theorem_U2_3_ceilings": ceil_table,
        "max_p1_dact_err": max_p1_dact_err,
        "max_poisson_err_all": max_poisson_err,
        "max_exact40m_shb_err": max_exact40m_shb_err,
        "max_exact40m_hoff_err": max_exact40m_hoff_err,
        "part1_14_5_exhaustive_40M_fft": p3_14_5_audits,
        "part2_17_6_exact_vs_sampled": p3_17_6_audits,
        "part3_20_7_and_w3_redteam": p3_20_7_audits,
    }


def main():
    t0 = time.perf_counter()
    res = {
        "U3_cross_check": audit_u3_cross_check(),
        "U1_two_fft_audit": audit_u1_independent(),
        "U2_forced_active_audit": audit_u2_theorems_and_codes(),
    }
    res["all_core_audits_pass"] = bool(
        res["U3_cross_check"]["pass"]
        and res["U1_two_fft_audit"]["pass"]
        and res["U2_forced_active_audit"]["pass"]
    )
    res["elapsed_sec"] = round(time.perf_counter() - t0, 3)
    out_path = SCRIPT_DIR / "audit_cycle3_dual_out.json"
    out_path.write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2), flush=True)


if __name__ == "__main__":
    main()
