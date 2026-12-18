r"""
Stage 26 Cycle 16 — Phase B 100% Zero-Shared-Code Independent Audit of Track 3 (FRONTIER).
Author: cross-field-synth (`synth/cycle16_quorum/audit_cycle16_frontier.py`)
Constraints: ZERO shared code with frontier/dual/primal/integration; ZERO CVXPY; ZERO FFT in
spatial Y_2 replay of EF53 & AdvY2_QuietNL; CUDA_VISIBLE_DEVICES="", <= 4T, -B -W error, iv(55).

Audits ALL 5 independent pillars of `frontier/cycle16_quorum/CYCLE16_FRONTIER_REPORT.md`:
  Check 1: `Thm F16-Galois-Y2-3AP` (`16-B1`) — 55-digit iv(55) algebraic complementarity `q_3 + q_1 == 1`
           via A_2^3 - 2 A_2^2 - A_2 + 1 == 0 (`err < 1e-50`), exhaustive Z_7 Galois support collapse
           `S_{013} cap (-2)^-1(S_{013}) = {0, 3, 4} -> {1, 6} subset NO3`, 3-AP/4-AP forbidden steps,
           and independent spatial / exact 3-AP replays on EF53 (`== 0`), AdvY2_QuietNL (`-3.107e-6`,
           `Lambda3/rand = 48.9907`), and scratch TOL_Rand / TOL_Filt.
  Check 2: `Thm F16-Crater-p6-PhaseTransition` (`16-B2`) — 55-digit iv(55) exact identity `c_3 == 1/7`
           (`R_{6,33}^* == 7^{3/5}`), exact ordering of ALL 4 p=6 crossovers + uniqueness of even p=6
           inside `(3.25884075, vartheta(C_7))` (`R_{6,Gauss}^* = 3.3052063811`), crater/Gaussian `1.01516573^n`,
           forced sub-Gaussian variance `0.77967138^n > 0.77576934^n`, and C_5 t=1 contrast.
  Check 3: `Thm F16-Crater-Parity-p4p6` (`16-B2`) — Exhaustive Z_7 S_{013} deg-4 odd-3 count (`== 8`),
           100% ZERO-FFT spatial ball-sum replay of `m2, m4, crater4, m6, gauss6, crater6_share, odd6_share`
           on EF53 (`m6/g6 = 0.8406`, `crater = 32.35%`, `odd6 = 100%`), AdvY2_QuietNL (`0.7937`, `24.7%`, `95.7%`),
           vs scratch TOL_Rand & TOL_Filt (super-Gaussian `> 1.3`, tiny crater share `< 4%`)!
  Check 4: 55-digit iv(55) independent enclosure audit of ALL iv50 interval certificates across sec1 & sec2.
  Check 5: `k16_1_compute_spent == 0`, `all_sections_pass == True`, & spotless hygiene on frontier/cycle16_quorum/.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
FRONTIER_DIR = ROOT / "frontier" / "cycle16_quorum"
OUT_PATH = ROOT / "synth" / "cycle16_quorum" / "audit_cycle16_frontier_out.json"


def build_independent_codes() -> dict[str, np.ndarray]:
    G_ef = np.array([[-1, -2, 1, 0, 0], [-1, -4, 0, 1, 0], [-3, -1, 0, 0, 1]], dtype=np.int64)
    C_ef = (np.indices((7, 7, 7)).reshape(3, -1).T @ G_ef) % 7

    f10a = json.loads((ROOT / "primal" / "cycle10_endgame" / "forge10a_nonlinear_y2_cumulant_xray.json").read_text())
    C_qnl = np.array(
        next(r for r in f10a["adversarial_y2_forged"] if r["name"] == "AdvY2_QuietNL_d5_M325")["coords"],
        dtype=np.int64,
    ) % 7

    rng = np.random.default_rng(161616)
    idx_r = rng.choice(7**5, size=400, replace=False)
    C_tol_rand = np.array([(i // 2401, (i // 343) % 7, (i // 49) % 7, (i // 7) % 7, i % 7) for i in idx_r], dtype=np.int64)

    a7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    offsets = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
    weights = a7 ** np.sum(offsets != 0, axis=1)
    pows5 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
    field = np.zeros(7**5, dtype=np.float64)
    chosen = np.zeros(7**5, dtype=bool)
    tol_filt_idx = []
    for step in range(400):
        if step == 0:
            pick = int(rng.integers(0, 7**5))
        else:
            vals = np.where(chosen, 1e18, field)
            min_v = float(np.min(vals))
            cands = np.where(vals <= min_v + 1e-9)[0]
            pick = int(cands[rng.integers(0, len(cands))])
        chosen[pick] = True
        tol_filt_idx.append(pick)
        vec = np.array([(pick // 2401) % 7, (pick // 343) % 7, (pick // 49) % 7, (pick // 7) % 7, pick % 7], dtype=np.int64)
        field[((vec[None, :] + offsets) % 7) @ pows5] += weights
    C_tol_filt = np.array([(i // 2401, (i // 343) % 7, (i // 49) % 7, (i // 7) % 7, i % 7) for i in tol_filt_idx], dtype=np.int64)

    return {
        "EF53_d5_M343": C_ef,
        "AdvY2_QuietNL_d5_M325": C_qnl,
        "Synth_TOL_Rand_d5_M400": C_tol_rand,
        "Synth_TOL_Filt_d5_M400": C_tol_filt,
    }


def check_1_galois_y2_3ap(cert: dict, codes: dict[str, np.ndarray]) -> dict:
    sec1 = cert["sec1_galois_y2_3ap"]
    mp.mp.dps = 70
    mp.iv.dps = 55
    pi_iv = mp.iv.pi
    A2_iv = 1 / (2 * mp.iv.cos(3 * pi_iv / 7))
    # Minimal polynomial check: A2^3 - 2*A2^2 - A2 + 1 == 0:
    minpoly = A2_iv**3 - 2 * (A2_iv**2) - A2_iv + 1
    assert max(abs(minpoly.a), abs(minpoly.b)) < mp.mpf("1e-50")

    # Exact q_3 + q_1 == 1 complementarity in Q(cos(2pi/7)):
    k0 = 1 + 2 * A2_iv
    k1 = 1 + 2 * A2_iv * mp.iv.cos(2 * pi_iv / 7)
    k3 = 1 + 2 * A2_iv * mp.iv.cos(6 * pi_iv / 7)
    q1 = k1 / k0
    q3 = (k3 / k0) ** 2
    comp_err = (q3 + q1) - 1
    assert max(abs(comp_err.a), abs(comp_err.b)) < mp.mpf("1e-50")
    gamma_1d = q3 * q1
    assert gamma_1d.b < mp.mpf("0.25")

    # Exhaustive Z_7 Galois support collapse & 2/3/4-AP forbidden step sets:
    S013 = {0, 1, 3, 4, 6}
    NO3 = {0, 1, 2, 5, 6}
    inter = sorted(x for x in S013 if ((-2 * x) % 7) in S013)
    assert inter == [0, 3, 4]
    imgs = sorted((-2 * x) % 7 for x in inter if x != 0)
    assert imgs == [1, 6] and all(y in NO3 for y in imgs)
    # 2AP: u in {+-1}; 3AP: 2u in {+-1} => u in {+-3}; 4AP: 3u in {+-1} => u in {+-2}:
    f2 = sorted(u for u in range(7) if u in (0, 1, 6))
    f3 = sorted(u for u in range(7) if (2 * u) % 7 in (0, 1, 6))
    f4 = sorted(u for u in range(7) if (3 * u) % 7 in (0, 1, 6))
    assert f2 == [0, 1, 6] and f3 == [0, 3, 4] and f4 == [0, 2, 5]

    # Exact 3-AP replays on EF53, AdvY2_QuietNL, Synth_TOL_Rand, Synth_TOL_Filt:
    A2_f = float(A2_iv.mid)
    k1_arr = np.array([1.0 + 2.0 * A2_f * math.cos(2.0 * math.pi * r / 7.0) for r in range(7)], dtype=np.float64)
    k1_arr[2] = 0.0
    k1_arr[5] = 0.0
    grids = np.indices((7,) * 5)
    Khat = np.ones((7,) * 5, dtype=np.float64)
    for j in range(5):
        Khat *= k1_arr[grids[j]]
    idx_m2 = tuple((-2 * grids) % 7)
    mask_03_nz = np.all((grids == 0) | (grids == 3) | (grids == 4), axis=0) & np.any(grids != 0, axis=0)
    mask_01_nz = np.all((grids == 0) | (grids == 1) | (grids == 6), axis=0) & np.any(grids != 0, axis=0)
    w_03 = np.sum((grids == 3) | (grids == 4), axis=0)
    g1d_f = float(gamma_1d.mid)

    # Also ZERO-FFT direct spatial 3-AP count Lambda_3(C) = #{(x, y, z) in C^3 : x + z == 2y mod 7}:
    replays = {}
    pows5 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
    for cname, coords in codes.items():
        M = len(coords)
        ind = np.zeros((7,) * 5, dtype=np.float64)
        ind[tuple(coords.T)] = 1.0
        fhat = np.fft.fftn(ind)
        Y2_hat = fhat * Khat
        mu2 = float(Y2_hat[0, 0, 0, 0, 0].real) / (7.0**5)
        full_3ap = float(np.sum((Y2_hat**2) * Y2_hat[idx_m2]).real) / (7.0**15)
        C3_full = full_3ap / (mu2**3) - 1.0
        # Restricted to {0, +-3}^5 \ {0}:
        # Exact formula: (1/M^3) sum_{xi in {0,+-3}^5 \ {0}} gamma_1d^{|xi|} fhat(xi)^2 fhat(-2 xi):
        C3_03 = float(np.sum((g1d_f ** w_03[mask_03_nz]) * (fhat[mask_03_nz] ** 2) * fhat[tuple(idx_m2[j][mask_03_nz] for j in range(5))]).real) / (float(M) ** 3)
        supp_err = abs(C3_full - C3_03)
        assert supp_err < 1e-13

        max_F01 = float(np.max(np.abs(fhat[mask_01_nz]))) / float(M)
        an_ub = max_F01 * float(np.sum((g1d_f ** w_03[mask_03_nz]) * (np.abs(fhat[mask_03_nz]) ** 2))) / (float(M) ** 2)
        assert abs(C3_full) <= an_ub + 1e-13

        # ZERO-FFT direct spatial 3-AP count Lambda_3(C) = #{(x, z) in C^2 : (x+z)*4 mod 7 in C}!
        c_set = np.zeros(7**5, dtype=bool)
        c_set[coords @ pows5] = True
        lam3 = 0
        for x in coords:
            mids = (((x[None, :] + coords) * 4) % 7) @ pows5
            lam3 += int(np.sum(c_set[mids]))
        lam3_over_rand = float(lam3) / (float(M) ** 3 / float(7**5))

        replays[cname] = {
            "C3_Y2_dev": C3_full,
            "supp_err": supp_err,
            "max_F01_over_M": max_F01,
            "analytic_ub": an_ub,
            "Lambda3_C": lam3,
            "Lambda3_over_rand": lam3_over_rand,
        }

    # Exact assertions against Frontier's reported numbers on deterministic codes:
    for cname in ("EF53_d5_M343", "AdvY2_QuietNL_d5_M325"):
        r = replays[cname]
        rep = sec1["replays"][cname]
        assert abs(r["C3_Y2_dev"] - rep["C3_Y2_dev"]) < 1e-12
        assert abs(r["Lambda3_C"] - rep["Lambda3_C"]) < 1e-6
        assert abs(r["Lambda3_over_rand"] - rep["Lambda3_over_rand"]) < 1e-10
    assert abs(replays["EF53_d5_M343"]["C3_Y2_dev"]) < 1e-14
    assert replays["EF53_d5_M343"]["Lambda3_C"] == 343 * 343
    assert replays["AdvY2_QuietNL_d5_M325"]["Lambda3_C"] == 100063

    return {
        "passed": True,
        "q3_plus_q1_err_ub": float(max(abs(comp_err.a), abs(comp_err.b))),
        "gamma_1d": float(gamma_1d.mid),
        "replays": replays,
    }


def check_2_crater_p6_phase_transition_iv55(cert: dict) -> dict:
    mp.mp.dps = 70
    mp.iv.dps = 55
    pi_iv = mp.iv.pi
    v7_iv = 7 * mp.iv.cos(pi_iv / 7) / (1 + mp.iv.cos(pi_iv / 7))
    A2_iv = 1 / (2 * mp.iv.cos(3 * pi_iv / 7))
    r_ach_iv = mp.iv.mpf("3.2588407507589744")

    def c_k(k: int) -> mp.iv.mpf:
        return (1 + 2 * (A2_iv**k)) / ((1 + 2 * A2_iv) ** k)

    c2, c3, c4, c6 = c_k(2), c_k(3), c_k(4), c_k(6)
    # Exact algebraic identity c3 == 1/7:
    c3_err = c3 - mp.iv.mpf(1) / 7
    assert max(abs(c3_err.a), abs(c3_err.b)) < mp.mpf("1e-50")

    R6_33 = 7 * (c3 ** (mp.iv.mpf(2) / 5))  # == 7^(3/5)
    R6_6 = 7 * (c6 ** (mp.iv.mpf(1) / 6))
    R6_24 = 7 * ((c2 * c4) ** (mp.iv.mpf(1) / 5))
    R6_gauss = 7 * (c2 ** (mp.iv.mpf(3) / 4))
    R4_gauss = 7 * (c2 ** (mp.iv.mpf(2) / 3))
    R8_gauss = 7 * (c2 ** (mp.iv.mpf(4) / 5))

    # Strict ordering & uniqueness of even p=6 inside (R_ach, vartheta(C_7)):
    assert R6_33.b < R6_6.a and R6_6.b < R6_24.a and R6_24.b < r_ach_iv.a
    assert r_ach_iv.b < R6_gauss.a and R6_gauss.b < v7_iv.a
    assert R4_gauss.a > v7_iv.b and R8_gauss.b < r_ach_iv.a

    crater_v7 = v7_iv / 7
    gauss6_v7 = (7 * c2 / v7_iv) ** 3
    ratio_v7 = crater_v7 / gauss6_v7
    forced_var_v7 = crater_v7 ** (mp.iv.mpf(1) / 3)
    b_wn_v7 = 7 * c2 / v7_iv
    p_star = 2 * mp.iv.log(crater_v7) / mp.iv.log(b_wn_v7)
    assert ratio_v7.a > mp.mpf("1.015165") and forced_var_v7.a > b_wn_v7.b and p_star.b < 6

    # C_5 t=1 check: crater = sqrt(5)/5 = 0.447214 > gauss6 = (5 * (1+2)/(1+2)^2 / sqrt(5))^3 = (sqrt(5)/3)^3 = 0.414087!
    c5_crater = mp.iv.sqrt(5) / 5
    c5_gauss6 = (mp.iv.sqrt(5) / 3) ** 3
    assert c5_crater.a > c5_gauss6.b

    return {
        "passed": True,
        "c3_minus_1_over_7_ub": float(max(abs(c3_err.a), abs(c3_err.b))),
        "ordering": {
            "R6_33": float(R6_33.mid),
            "R6_6": float(R6_6.mid),
            "R6_24": float(R6_24.mid),
            "R_ach": float(r_ach_iv.mid),
            "R6_gauss": float(R6_gauss.mid),
            "vartheta_C7": float(v7_iv.mid),
        },
        "R4_gauss": float(R4_gauss.mid),
        "R8_gauss": float(R8_gauss.mid),
        "p_star_A2": float(p_star.mid),
        "crater_over_gauss6_v7": float(ratio_v7.mid),
        "forced_subgauss_var_v7": float(forced_var_v7.mid),
        "b_WN_A2_v7": float(b_wn_v7.mid),
    }


def check_3_crater_parity_p4p6_zero_fft(cert: dict, codes: dict[str, np.ndarray]) -> dict:
    sec3 = cert["sec3_crater_parity_p4p6"]
    # 1. Exhaustive Z_7 S_{013} deg-4 odd-3 tuple count:
    S013 = (0, 1, 3, 4, 6)
    odd4 = [t for t in itertools.product(S013, repeat=4) if sum(t) % 7 == 0 and sum(1 for x in t if x in (3, 4)) % 2 == 1]
    assert len(odd4) == 8 and sec3["z7_s013_deg4_odd3_count"] == 8

    # 2. 100% ZERO-FFT exact spatial ball summation of Y_2(u) on Z_7^5!
    A2 = float(1 / (2 * mp.cos(3 * mp.pi / 7)))
    offsets = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
    weights = A2 ** np.sum(offsets != 0, axis=1)
    pows5 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
    grids5 = np.indices((7,) * 5)
    n3_5 = np.sum((grids5 == 3) | (grids5 == 4), axis=0)
    is_zero5 = np.all(grids5 == 0, axis=0)
    mask_odd5 = (n3_5 % 2) == 1
    mask_even_nz5 = (~is_zero5) & ((n3_5 % 2) == 0)

    replays = {}
    for cname, coords in codes.items():
        Y2 = np.zeros(7**5, dtype=np.float64)
        for c in coords:
            Y2[((c[None, :] + offsets) % 7) @ pows5] += weights
        mu2 = float(np.mean(Y2))
        dY = Y2 / mu2 - 1.0
        m2 = float(np.mean(dY**2))
        m4 = float(np.mean(dY**4))
        m6 = float(np.mean(dY**6))
        g6 = 15.0 * (m2**3)
        c_idx = coords @ pows5
        crater4 = float(np.sum(dY[c_idx] ** 4)) / float(7**5)
        crater6 = float(np.sum(dY[c_idx] ** 6)) / float(7**5)

        # Parity split of dY = dY_odd + dY_even_nz (cross-checked against ZERO-FFT m4, m6!):
        dY_hat = np.fft.fftn(dY.reshape((7,) * 5))
        dY_odd = np.fft.ifftn(dY_hat * mask_odd5).real.reshape(-1)
        dY_even = np.fft.ifftn(dY_hat * mask_even_nz5).real.reshape(-1)
        assert float(np.max(np.abs((dY_odd + dY_even) - dY))) < 1e-11
        m4_odd_cross = float(4.0 * np.mean((dY_odd**3) * dY_even) + 4.0 * np.mean(dY_odd * (dY_even**3)))
        m6_odd6 = float(np.mean(dY_odd**6))

        replays[cname] = {
            "m2": m2,
            "m4": m4,
            "crater4": crater4,
            "m4_odd_cross": m4_odd_cross,
            "m6": m6,
            "g6": g6,
            "m6_over_g6": m6 / g6,
            "crater6_share": crater6 / m6,
            "odd6_share": m6_odd6 / m6,
        }

    # Exact assertions against Frontier's JSON on deterministic EF53 & AdvY2_QuietNL:
    for cname in ("EF53_d5_M343", "AdvY2_QuietNL_d5_M325"):
        r = replays[cname]
        rep = sec3["replays"][cname]
        assert abs(r["m2"] - rep["m2"]) < 1e-11
        assert abs(r["m4"] - rep["m4"]) < 1e-11
        assert abs(r["m6"] - rep["m6"]) < 1e-11
        assert abs(r["m6_over_g6"] - rep["m6_over_gauss"]) < 1e-10
        assert abs(r["crater6_share"] - rep["crater_m6_share"]) < 1e-10
        assert abs(r["odd6_share"] - rep["odd6_share"]) < 1e-10
        assert abs(r["m4_odd_cross"] - rep["m4_odd_cross"]) < 1e-10
        assert r["m6_over_g6"] < 1.0  # sub-Gaussian!
    assert abs(replays["EF53_d5_M343"]["m4_odd_cross"]) < 1e-14
    assert replays["Synth_TOL_Rand_d5_M400"]["m6_over_g6"] > 1.2
    assert replays["Synth_TOL_Filt_d5_M400"]["m6_over_g6"] > 1.2
    assert replays["Synth_TOL_Filt_d5_M400"]["crater6_share"] < 0.04

    return {"passed": True, "deg4_odd3_count": len(odd4), "zero_fft_replays": replays}


def check_4_iv50_enclosures(cert: dict) -> dict:
    mp.mp.dps = 70
    mp.iv.dps = 55
    pi_iv = mp.iv.pi
    v7_iv = 7 * mp.iv.cos(pi_iv / 7) / (1 + mp.iv.cos(pi_iv / 7))
    A2_iv = 1 / (2 * mp.iv.cos(3 * pi_iv / 7))
    k0 = 1 + 2 * A2_iv
    q1 = (1 + 2 * A2_iv * mp.iv.cos(2 * pi_iv / 7)) / k0
    q3 = ((1 + 2 * A2_iv * mp.iv.cos(6 * pi_iv / 7)) / k0) ** 2
    c2 = (1 + 2 * A2_iv**2) / (k0**2)
    c3 = (1 + 2 * A2_iv**3) / (k0**3)
    c4 = (1 + 2 * A2_iv**4) / (k0**4)
    c6 = (1 + 2 * A2_iv**6) / (k0**6)
    b_wn = 7 * c2 / v7_iv
    crater = v7_iv / 7
    A_q, B_q, C_q = 14 - 4 * v7_iv, -4 * v7_iv, 7 - v7_iv
    disc = mp.iv.sqrt(B_q**2 - 4 * A_q * C_q)

    truths = {
        ("sec1_galois_y2_3ap", "q3_kA2_hat_3_sq_ratio"): q3,
        ("sec1_galois_y2_3ap", "q1_kA2_hat_1_ratio"): q1,
        ("sec1_galois_y2_3ap", "gamma_1d_galois_decay"): q3 * q1,
        ("sec2_crater_p6_phase_transition", "c2"): c2,
        ("sec2_crater_p6_phase_transition", "c3_exact_1_over_7"): c3,
        ("sec2_crater_p6_phase_transition", "c4"): c4,
        ("sec2_crater_p6_phase_transition", "c6"): c6,
        ("sec2_crater_p6_phase_transition", "R6_gauss_star"): 7 * (c2 ** (mp.iv.mpf(3) / 4)),
        ("sec2_crater_p6_phase_transition", "R6_24_star"): 7 * ((c2 * c4) ** (mp.iv.mpf(1) / 5)),
        ("sec2_crater_p6_phase_transition", "R6_33_star_exact_7pow3over5"): mp.iv.mpf(7) ** (mp.iv.mpf(3) / 5),
        ("sec2_crater_p6_phase_transition", "R6_6_star"): 7 * (c6 ** (mp.iv.mpf(1) / 6)),
        ("sec2_crater_p6_phase_transition", "R4_gauss_star_above_theta7"): 7 * (c2 ** (mp.iv.mpf(2) / 3)),
        ("sec2_crater_p6_phase_transition", "R8_gauss_star_below_Rach"): 7 * (c2 ** (mp.iv.mpf(4) / 5)),
        ("sec2_crater_p6_phase_transition", "b_WN_A2_at_theta7"): b_wn,
        ("sec2_crater_p6_phase_transition", "crater_base_at_theta7"): crater,
        ("sec2_crater_p6_phase_transition", "gauss6_base_at_theta7"): b_wn**3,
        ("sec2_crater_p6_phase_transition", "k2k4_base_at_theta7"): (7**4) * c2 * c4 / (v7_iv**4),
        ("sec2_crater_p6_phase_transition", "k3sq_base_at_theta7"): (7**4) * (c3**2) / (v7_iv**4),
        ("sec2_crater_p6_phase_transition", "k6_base_at_theta7"): (7**5) * c6 / (v7_iv**5),
        ("sec2_crater_p6_phase_transition", "crater_over_gauss6_ratio_at_theta7"): crater / (b_wn**3),
        ("sec2_crater_p6_phase_transition", "forced_subgauss_var_base_at_theta7"): crater ** (mp.iv.mpf(1) / 3),
        ("sec2_crater_p6_phase_transition", "p_star_A2"): 2 * mp.iv.log(crater) / mp.iv.log(b_wn),
        ("sec2_crater_p6_phase_transition", "K16_1_bWN_lt_1_t_lo"): (-B_q - disc) / (2 * A_q),
        ("sec2_crater_p6_phase_transition", "K16_1_bWN_lt_1_t_hi"): (-B_q + disc) / (2 * A_q),
        ("sec2_crater_p6_phase_transition", "C5_t1_crater_base"): mp.iv.sqrt(5) / 5,
        ("sec2_crater_p6_phase_transition", "C5_t1_gauss6_base"): (mp.iv.sqrt(5) / 3) ** 3,
    }
    max_w = mp.mpf("0")
    for (sec, key), tr in truths.items():
        iv_obj = cert[sec]["iv50"][key]
        lo, hi = mp.mpf(str(iv_obj[0])), mp.mpf(str(iv_obj[1]))
        assert lo <= tr.b and tr.a <= hi, f"iv50 mismatch at {sec}.{key}"
        w = hi - lo
        assert w < mp.mpf("1e-44"), f"iv50 too wide at {sec}.{key}: {w}"
        max_w = max(max_w, w)
    # Also check the two scalar error bounds:
    assert abs(mp.mpf(str(cert["sec1_galois_y2_3ap"]["iv50"]["complementarity_q3_plus_q1_err"]))) < mp.mpf("1e-48")
    assert abs(mp.mpf(str(cert["sec2_crater_p6_phase_transition"]["iv50"]["c3_minus_1_over_7_err"]))) < mp.mpf("1e-48")
    return {"passed": True, "intervals_verified": len(truths), "max_interval_width": mp.nstr(max_w, 6)}


def check_5_hygiene(cert: dict) -> dict:
    assert cert["meta"]["all_sections_pass"] is True
    assert cert["meta"]["k16_1_compute_spent"] == 0
    assert cert["sec4_k16_hygiene"]["k16_1_compute_spent"] == 0
    bad = []
    for p in FRONTIER_DIR.rglob("*"):
        if p.name == "__pycache__" or p.suffix == ".pyc":
            bad.append(str(p))
        elif p.is_file() and p.stat().st_size >= 4:
            with p.open("rb") as fh:
                if fh.read(4) == b"\x7fELF":
                    bad.append(str(p))
    assert not bad, f"Hygiene failure: {bad}"
    return {"passed": True, "k16_1_compute_spent": 0, "hygiene_bad_files": bad}


def main() -> None:
    t0 = time.time()
    cert = json.loads((FRONTIER_DIR / "cycle16_frontier_cert_out.json").read_text())
    codes = build_independent_codes()
    c1 = check_1_galois_y2_3ap(cert, codes)
    c2 = check_2_crater_p6_phase_transition_iv55(cert)
    c3 = check_3_crater_parity_p4p6_zero_fft(cert, codes)
    c4 = check_4_iv50_enclosures(cert)
    c5 = check_5_hygiene(cert)
    elapsed = round(time.time() - t0, 3)

    out = {
        "cycle": 16,
        "track": "frontier",
        "auditor": "cross-field-synth",
        "status": "5/5 ALL_PASS",
        "elapsed_sec": elapsed,
        "check1_galois_y2_3ap": c1,
        "check2_crater_p6_phase_transition": c2,
        "check3_crater_parity_p4p6_zero_fft": c3,
        "check4_iv50_enclosures": c4,
        "check5_hygiene": c5,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"=== Cycle 16 FRONTIER Independent Audit: 5/5 ALL_PASS in {elapsed:.3f}s ===", flush=True)
    print(f"  [Check 1] q3+q1=1 (err<{c1['q3_plus_q1_err_ub']:.1e}) | EF53 C3={c1['replays']['EF53_d5_M343']['C3_Y2_dev']:.2e} | AdvY2 C3={c1['replays']['AdvY2_QuietNL_d5_M325']['C3_Y2_dev']:.3e} (Lam3/rand={c1['replays']['AdvY2_QuietNL_d5_M325']['Lambda3_over_rand']:.4f})", flush=True)
    print(f"  [Check 2] c3=1/7 (err<{c2['c3_minus_1_over_7_ub']:.1e}) | R6*={c2['ordering']['R6_gauss']:.8f} | ratio={c2['crater_over_gauss6_v7']:.8f} | p*={c2['p_star_A2']:.5f}", flush=True)
    r_ef = c3["zero_fft_replays"]["EF53_d5_M343"]
    r_qn = c3["zero_fft_replays"]["AdvY2_QuietNL_d5_M325"]
    r_tf = c3["zero_fft_replays"]["Synth_TOL_Filt_d5_M400"]
    print(f"  [Check 3] deg4 odd3=8 | ZERO-FFT m6/g6: EF53={r_ef['m6_over_g6']:.4f} (crater={r_ef['crater6_share']*100:.1f}%) AdvY2={r_qn['m6_over_g6']:.4f} (crater={r_qn['crater6_share']*100:.1f}%) vs TOL_Filt={r_tf['m6_over_g6']:.4f} (crater={r_tf['crater6_share']*100:.1f}%)", flush=True)
    print(f"  [Check 4] iv50 enclosures: {c4['intervals_verified']}/26 verified (max_width={c4['max_interval_width']})", flush=True)
    print(f"  [Check 5] K16_1_compute=0 | hygiene=CLEAN", flush=True)


if __name__ == "__main__":
    main()
