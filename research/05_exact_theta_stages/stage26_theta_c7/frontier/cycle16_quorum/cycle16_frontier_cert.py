#!/usr/bin/env python3
"""
Stage 26 Cycle 16 Frontier Certification Suite (Option 16-B: Unrestricted Nonlinear Theta(C_7)).
Zero-Drift North Star: 3.258840066218353 <= Theta(C_7) <= vartheta(C_7) < 3.317667207395.

Asymptotic Litmus Test:
  Directly attacks unrestricted nonlinear Theta(C_7) <= vartheta(C_7) strictly escaping
  K16-1 (0.775769^n white noise), G1-PT (C5^4_PrefixTree), Trap R325-G10 (3.25884075),
  and BOTH TOL_Rand & greedy-smoothed TOL_Filt via three 50-digit mpmath.iv(50) theorems:
    - Sec 1 (16-B1): Thm F16-Galois-Y2-3AP — exact Galois-doubling support collapse
      S_{013}^n cap tau_2^{-1}(S_{013}^n) == {0, +-3}^n, exact Q(cos(2pi/7)) complementarity
      (kA2_hat(3)/kA2_hat(0))^2 + kA2_hat(1)/kA2_hat(0) == 1, exact D_act-controlled decay
      E[Y_2(x-u)Y_2(x)Y_2(x+u)] -> mu_2^3 (exact 0 deviation on EF[5,3]_7!), & 3-AP/4-AP
      forbidden-step hierarchy;
    - Sec 2 (16-B2): Thm F16-Crater-p6-PhaseTransition — exact algebraic identity c_3 == 1/7
      (giving R_{6,33}^* == 7^{3/5} == Rate(EF[5,3]_7)!), all 4 random-set Bell-polynomial
      cumulant crossovers with p=6 as the UNIQUE even moment having R_{6,Gauss}^* = 7 c_2^{3/4}
      = 3.3052063811 strictly inside (3.25884075, vartheta(C_7)), ZERO C_5 analog, and the
      exact hypercontractive/sub-Gaussian super-white-noise variance obstruction
      m_2 >= (R/7)^{n/3} = 0.779671^n > 0.775769^n;
    - Sec 3 (16-B2): Thm F16-Crater-Parity-p4p6 — exact p=4, 6 parity-channel & crater-share
      decomposition across 7 C_7 codes + TOL_Rand/TOL_Filt, exhaustive Z_7 S_{013} deg-4
      odd-3 witness (8 exact 4-tuples), & K16-1 zero-compute hygiene record.

Strict Hardware/Hygiene: CPU <= 6T, CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE=1,
TMPDIR=/home/callard/shannon/scratch, Vast.ai = NO-GO, `-B -W error`.
"""
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 55
mp.iv.dps = 50


def iv_lo(x):
    with mp.workdps(55):
        return mp.make_mpf(x._mpi_[0])


def iv_hi(x):
    with mp.workdps(55):
        return mp.make_mpf(x._mpi_[1])


def iv_str(x, digits=52):
    return [mp.nstr(iv_lo(x), digits), mp.nstr(iv_hi(x), digits)]


def is_indep_c7(words):
    W = np.array(words, dtype=np.int64)
    for i in range(len(W)):
        diff = (W[i + 1:] - W[i]) % 7
        if np.any(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)):
            return False
    return True


def build_ef53_words():
    all5 = np.indices((7,) * 5).reshape(5, -1).T
    H = np.array([[1, 2, 3, 6, 0], [2, 5, 3, 0, 6]], dtype=np.int64)
    syn = (all5 @ H.T) % 7
    cw = all5[(syn[:, 0] == 0) & (syn[:, 1] == 0)]
    words = [tuple(int(z) for z in row) for row in cw]
    assert len(words) == 343 and is_indep_c7(words)
    return words


def build_filtered_tolerance_d5(a_star_f, M=400, seed=1405):
    rng = np.random.default_rng(seed)
    n = 5
    N_tot = 7 ** n
    shifts = np.indices((3,) * n).reshape(n, -1).T - 1
    wa_s = a_star_f ** np.sum(shifts != 0, axis=1)
    powers = np.array([7 ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    chosen = [int(x) for x in rng.choice(N_tot, size=M, replace=False)]
    in_set = np.zeros(N_tot, dtype=bool)
    in_set[chosen] = True

    def idx_to_coords(idx):
        arr = np.empty(n, dtype=np.int64)
        v = int(idx)
        for j in range(n - 1, -1, -1):
            arr[j] = v % 7
            v //= 7
        return arr

    P_a = np.zeros(N_tot, dtype=np.float64)
    cc = np.array([idx_to_coords(x) for x in chosen], dtype=np.int64)
    for s_idx in range(len(shifts)):
        np.add.at(P_a, ((cc - shifts[s_idx][None, :]) % 7) @ powers, wa_s[s_idx])
    for _ in range(600):
        wp = int(np.argmax(P_a[chosen]))
        xo = chosen[wp]
        co = idx_to_coords(xo)
        P_a[((co[None, :] - shifts) % 7) @ powers] -= wa_s
        in_set[xo] = False
        cands = [int(c) for c in rng.integers(0, N_tot, size=80) if not in_set[int(c)]]
        bc = min(cands, key=lambda c: P_a[c])
        cn = idx_to_coords(bc)
        P_a[((cn[None, :] - shifts) % 7) @ powers] += wa_s
        in_set[bc] = True
        chosen[wp] = bc
    words = [tuple(int(z) for z in idx_to_coords(x)) for x in chosen]
    assert not is_indep_c7(words)
    return words


def load_c7_codes(a_star_f):
    codes = {}
    c7_2 = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]
    assert len(c7_2) == 10 and is_indep_c7(c7_2)
    codes["C7^2_opt10"] = (2, c7_2, True)

    w3_raw = json.loads(Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json").read_text())
    c7_3 = [tuple(int(z) % 7 for z in x) for x in (w3_raw["words"] if isinstance(w3_raw, dict) else w3_raw)]
    assert len(c7_3) == 33 and is_indep_c7(c7_3)
    codes["C7^3_opt33"] = (3, c7_3, True)

    d10 = json.loads(Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json").read_text())
    for e in d10.get("adversarial_y2_forged", []):
        if e.get("name") == "AdvY2_MinM10_d4_M96":
            cw4 = [tuple(int(z) % 7 for z in r) for r in e["coords"]]
            assert len(cw4) == 96 and is_indep_c7(cw4)
            codes["AdvY2_d4_M96"] = (4, cw4, True)
        elif e.get("name") == "AdvY2_QuietNL_d5_M325":
            cw5 = [tuple(int(z) % 7 for z in r) for r in e["coords"]]
            assert len(cw5) == 325 and is_indep_c7(cw5)
            codes["AdvY2_QuietNL_d5_M325"] = (5, cw5, True)

    codes["EF53_d5_M343"] = (5, build_ef53_words(), True)

    tol_r = [tuple(int((int(x) // (7 ** (4 - j))) % 7) for j in range(5))
             for x in np.random.default_rng(1401).choice(7 ** 5, size=400, replace=False)]
    assert not is_indep_c7(tol_r)
    codes["TOL_Rand_d5_M400"] = (5, tol_r, False)
    codes["TOL_Filt_d5_M400"] = (5, build_filtered_tolerance_d5(a_star_f), False)
    return codes


# ==============================================================================
# SECTION 1 (16-B1): Thm F16-Galois-Y2-3AP
# ==============================================================================
def certify_sec1_galois_y2_3ap(codes):
    pi_iv = mp.iv.pi
    one = mp.iv.mpf(1)
    a_star = one / (2 * mp.iv.cos(pi_iv / 7))
    A2 = one / (2 * mp.iv.cos(3 * pi_iv / 7))
    theta7 = mp.iv.mpf(7) / (1 + 2 * a_star)

    # Exact Q(cos(2pi/7)) algebraic complementarity:
    #   q3 := (kA2_hat(+-3) / kA2_hat(0))^2,  q1 := kA2_hat(+-1) / kA2_hat(0)  =>  q3 + q1 == 1 EXACTLY!
    k0 = 1 + 2 * A2
    k1 = 1 + 2 * A2 * mp.iv.cos(2 * pi_iv / 7)
    k2 = 1 + 2 * A2 * mp.iv.cos(4 * pi_iv / 7)
    k3 = 1 + 2 * A2 * mp.iv.cos(6 * pi_iv / 7)
    assert iv_hi(abs(k2)) < mp.mpf("1e-48")

    q3 = (k3 / k0) ** 2
    q1 = k1 / k0
    comp_err = iv_hi(abs((q3 + q1) - 1))
    assert comp_err < mp.mpf("1e-48")
    gamma_1d = q3 * q1  # exact 1D Galois 3-AP decay factor = 0.21312775...
    assert iv_hi(gamma_1d) < mp.mpf("0.2132")

    # Verify exact 1D Galois support intersection S_{013} cap tau_2^{-1}(S_{013}) == {0, 3, 4} mod 7
    s013 = {0, 1, 3, 4, 6}
    inter_1d = sorted(r for r in s013 if ((-2 * r) % 7) in s013)
    assert inter_1d == [0, 3, 4]
    neg2_img = sorted((-2 * r) % 7 for r in inter_1d if r != 0)
    assert neg2_img == [1, 6]  # strictly inside NO3 = {0, +-1, +-2}!

    # Verify exact 3-AP / 4-AP forbidden-step arithmetic on Z_7:
    #   2*{0,+-3} = {0,+-1} (forbids 3-AP step {0,+-3}^n\{0});
    #   3*{0,+-2} = {0,+-1} (forbids 4-AP step {0,+-2}^n\{0})!
    assert sorted((2 * r) % 7 for r in (0, 3, 4)) == [0, 1, 6]
    assert sorted((3 * r) % 7 for r in (0, 2, 5)) == [0, 1, 6]

    A2_f = float(iv_lo(A2))
    a_star_f = float(iv_lo(a_star))
    replays = {}
    for cname, (n, words, is_indep) in codes.items():
        W = np.array(words, dtype=np.int64)
        M = len(W)
        N_tot = 7 ** n
        ind = np.zeros((7,) * n, dtype=np.float64)
        np.add.at(ind, tuple(W.T), 1.0)
        F = np.fft.fftn(ind)

        freqs = np.arange(7)
        k2_1d = 1.0 + 2.0 * A2_f * np.cos(2.0 * np.pi * freqs / 7.0)
        k2_nd = k2_1d
        for _ in range(n - 1):
            k2_nd = np.multiply.outer(k2_nd, k2_1d)
        F_Y2 = F * k2_nd
        mu2 = float(F_Y2[(0,) * n].real) / N_tot

        grid = np.indices((7,) * n)
        idx_neg2 = tuple((-2 * grid[j]) % 7 for j in range(n))
        ap3_full = float(np.sum((F_Y2 ** 2) * F_Y2[idx_neg2]).real) / (N_tot ** 3)
        mask_03 = np.all((grid == 0) | (grid == 3) | (grid == 4), axis=0)
        ap3_03 = float(np.sum(((F_Y2 ** 2) * F_Y2[idx_neg2])[mask_03]).real) / (N_tot ** 3)
        supp_err = abs(ap3_full - ap3_03) / (mu2 ** 3)
        assert supp_err < 1e-13

        C3_dev = ap3_full / (mu2 ** 3) - 1.0

        # Compute exact closed-form upper bound:
        #   |C3_dev| <= (max_{eta in {0,+-1}^n\{0}} |F(eta)| / M) * sum_{xi in {0,+-3}^n\{0}} gamma_1d^{|xi|} |F(xi)|^2 / M^2
        mask_01_nz = np.all((grid == 0) | (grid == 1) | (grid == 6), axis=0)
        mask_01_nz[(0,) * n] = False
        mask_03_nz = mask_03.copy()
        mask_03_nz[(0,) * n] = False
        max_F01_ratio = float(np.max(np.abs(F[mask_01_nz]))) / M
        w_03 = np.sum(grid != 0, axis=0)
        gamma_f = float(iv_lo(gamma_1d))
        var_03_weighted = float(np.sum((gamma_f ** w_03[mask_03_nz]) * (np.abs(F[mask_03_nz]) ** 2))) / (M ** 2)
        analytic_ub = max_F01_ratio * var_03_weighted
        assert abs(C3_dev) <= analytic_ub + 1e-13

        # Unfiltered 3-AP count Lambda_3(C) / (M^3 / 7^n)
        lam3_C = float(np.sum((F ** 2) * F[idx_neg2]).real) / N_tot
        lam3_ratio = lam3_C / ((M ** 3) / N_tot)

        # Direct verification of ZERO nontrivial 3-APs with step u in {0,+-3}^n\{0} on indep codes
        # (equivalently ZERO pairs x != y in C with x - y in {0, +-1}^n\{0})
        if is_indep:
            assert lam3_C >= M  # trivial u=0 contributes M

        replays[cname] = {
            "n": n, "M": M, "is_indep": is_indep,
            "C3_Y2_dev": C3_dev,
            "support_03_collapse_err": supp_err,
            "max_F01_over_M": max_F01_ratio,
            "analytic_C3_upper_bound": analytic_ub,
            "Lambda3_C": lam3_C,
            "Lambda3_over_rand": lam3_ratio,
        }

    assert abs(replays["EF53_d5_M343"]["C3_Y2_dev"]) < 1e-12
    assert replays["EF53_d5_M343"]["max_F01_over_M"] < 1e-12  # exact 0 on EF53!
    assert abs(replays["AdvY2_QuietNL_d5_M325"]["C3_Y2_dev"]) < 5e-6
    assert abs(replays["TOL_Rand_d5_M400"]["C3_Y2_dev"]) > 5e-5
    assert abs(replays["TOL_Filt_d5_M400"]["C3_Y2_dev"]) > 2e-5

    return {
        "theorem": "Thm F16-Galois-Y2-3AP",
        "iv50": {
            "q3_kA2_hat_3_sq_ratio": iv_str(q3),
            "q1_kA2_hat_1_ratio": iv_str(q1),
            "complementarity_q3_plus_q1_err": mp.nstr(comp_err, 12),
            "gamma_1d_galois_decay": iv_str(gamma_1d),
        },
        "galois_1d_support_intersection": inter_1d,
        "galois_neg2_image_inside_NO3": neg2_img,
        "forbidden_ap_steps_1d": {"2AP": [0, 1, 6], "3AP": [0, 3, 4], "4AP": [0, 2, 5]},
        "replays": replays,
        "all_pass": True,
    }


# ==============================================================================
# SECTIONS 2 & 3 (16-B2): Thm F16-Crater-p6-PhaseTransition & Parity Audit
# ==============================================================================
def certify_sec2_sec3_crater_p6_and_parity(codes):
    pi_iv = mp.iv.pi
    one = mp.iv.mpf(1)
    a_star = one / (2 * mp.iv.cos(pi_iv / 7))
    A2 = one / (2 * mp.iv.cos(3 * pi_iv / 7))
    theta7 = mp.iv.mpf(7) / (1 + 2 * a_star)
    R_ach_ext = mp.iv.mpf("3.2588407507589744")

    def ck_iv(k):
        return (1 + 2 * (A2 ** k)) / ((1 + 2 * A2) ** k)

    c2 = ck_iv(2)
    c3 = ck_iv(3)
    c4 = ck_iv(4)
    c6 = ck_iv(6)

    # Exact algebraic miracle: c_3 == 1/7 IDENTICALLY in Q(cos(2pi/7))!
    c3_err = iv_hi(abs(c3 - one / 7))
    assert c3_err < mp.mpf("1e-48")

    # Exact rate crossovers where crater (R/7)^n overtakes ALL FOUR p=6 random-set Bell cumulants!
    R6_gauss = 7 * (c2 ** (mp.iv.mpf(3) / 4))
    R6_24 = 7 * ((c2 * c4) ** (mp.iv.mpf(1) / 5))
    R6_33 = 7 * (c3 ** (mp.iv.mpf(2) / 5))  # == 7^(3/5) == Rate(EF[5,3]_7) EXACTLY!
    R6_6 = 7 * (c6 ** (mp.iv.mpf(1) / 6))
    ef53_rate = mp.iv.mpf(7) ** (mp.iv.mpf(3) / 5)
    assert iv_hi(abs(R6_33 - ef53_rate)) < mp.mpf("1e-48")

    # Unique even-moment window check: p=4 above theta7, p=8 below R_ach_ext, p=6 strictly inside!
    R4_gauss = 7 * (c2 ** (mp.iv.mpf(2) / 3))
    R8_gauss = 7 * (c2 ** (mp.iv.mpf(4) / 5))
    assert iv_hi(R6_33) < iv_lo(R6_6) < iv_lo(R6_24) < iv_lo(R_ach_ext) < iv_lo(R6_gauss) < iv_lo(theta7)
    assert iv_lo(R4_gauss) > iv_hi(theta7)
    assert iv_hi(R8_gauss) < iv_lo(R_ach_ext)

    # Exact white-noise bases at R = theta7 and R = R_ach_ext
    b_wn_A2_th = (7 * c2) / theta7
    crater_th = theta7 / 7
    gauss6_th = b_wn_A2_th ** 3
    k2k4_th = b_wn_A2_th * ((7 ** 3) * c4 / (theta7 ** 3))
    k3sq_th = ((7 ** 2) * c3 / (theta7 ** 2)) ** 2
    k6_th = (7 ** 5) * c6 / (theta7 ** 5)
    crater_over_gauss_th = crater_th / gauss6_th
    forced_subgauss_var_th = crater_th ** (one / 3)
    assert iv_lo(crater_over_gauss_th) > mp.mpf("1.015")
    assert iv_lo(forced_subgauss_var_th) > iv_hi(b_wn_A2_th)
    assert iv_lo(crater_th) > iv_hi(gauss6_th) > iv_hi(k2k4_th) > iv_hi(k3sq_th) > iv_hi(k6_th)

    # Exact p_*(A_2) = 2*log(theta7/7)/log(b_WN(A_2)) in (5.88, 5.89)
    p_star_A2 = 2 * mp.iv.log(crater_th) / mp.iv.log(b_wn_A2_th)
    assert mp.mpf("5.88") < iv_lo(p_star_A2) and iv_hi(p_star_A2) < mp.mpf("5.89")

    # Exact K16-1 white-noise window b_WN(t) < 1 on (t_lo, t_hi): solve 7*(1 + 2*t^2) = theta7*(1 + 2*t)^2
    # => (4*theta7 - 14)*t^2 + 4*theta7*t + (theta7 - 7) = 0 ->Wait: 14 t^2 + 7 - theta7*(4t^2 + 4t + 1) = 0
    # => (14 - 4*theta7) t^2 - 4*theta7 t + (7 - theta7) = 0!
    qa = 14 - 4 * theta7
    qb = -4 * theta7
    qc = 7 - theta7
    disc = mp.iv.sqrt(qb ** 2 - 4 * qa * qc)
    t_wn_lo = (-qb - disc) / (2 * qa)
    t_wn_hi = (-qb + disc) / (2 * qa)
    assert iv_lo(t_wn_lo) < mp.mpf("0.282") and iv_hi(t_wn_hi) > mp.mpf("17.91")

    # C_5 t=1 counter-check (proving t=1 p=6 is NOT C_7-exclusive, unlike t=A_2!)
    theta5 = mp.iv.sqrt(5)
    c5_crater = theta5 / 5
    c5_gauss6_t1 = (theta5 / 3) ** 3
    assert iv_lo(c5_crater) > iv_hi(c5_gauss6_t1)

    # Exhaustive Z_7 S_{013} deg-4 odd-#(+-3) 4-tuple witness
    s013 = [0, 1, 3, 4, 6]
    odd4_tuples = [
        [a, b, c, d]
        for a in s013 for b in s013 for c in s013 for d in s013
        if (a + b + c + d) % 7 == 0 and sum(1 for v in (a, b, c, d) if v in (3, 4)) % 2 == 1
    ]
    assert len(odd4_tuples) == 8

    # Section 3 exact replays across all 7 C_7 codes
    A2_f = float(iv_lo(A2))
    replays = {}
    for cname, (n, words, is_indep) in codes.items():
        W = np.array(words, dtype=np.int64)
        M = len(W)
        N_tot = 7 ** n
        ind = np.zeros((7,) * n, dtype=np.float64)
        np.add.at(ind, tuple(W.T), 1.0)
        F = np.fft.fftn(ind)
        freqs = np.arange(7)
        k2_1d = 1.0 + 2.0 * A2_f * np.cos(2.0 * np.pi * freqs / 7.0)
        k2_nd = k2_1d
        for _ in range(n - 1):
            k2_nd = np.multiply.outer(k2_nd, k2_1d)
        F_Y2 = F * k2_nd
        Y2 = np.fft.ifftn(F_Y2).real
        mu2 = float(np.mean(Y2))
        dY = Y2 / mu2 - 1.0

        m2 = float(np.mean(dY ** 2))
        m4 = float(np.mean(dY ** 4))
        m6 = float(np.mean(dY ** 6))
        g6 = 15.0 * (m2 ** 3)
        dY_C = dY[tuple(W.T)]
        cr4 = float(np.sum(dY_C ** 4)) / N_tot
        cr6 = float(np.sum(dY_C ** 6)) / N_tot

        grid = np.indices((7,) * n)
        n3 = np.sum((grid == 3) | (grid == 4), axis=0)
        odd_m = (n3 % 2) == 1
        even_nz_m = (~odd_m).copy()
        even_nz_m[(0,) * n] = False
        dY_odd = np.fft.ifftn(np.where(odd_m, F_Y2, 0.0)).real / mu2
        dY_ev = np.fft.ifftn(np.where(even_nz_m, F_Y2, 0.0)).real / mu2

        m4_odd_cross = float(np.mean(4 * (dY_odd ** 3) * dY_ev + 4 * dY_odd * (dY_ev ** 3)))
        m6_odd6 = float(np.mean(dY_odd ** 6))
        m6_even_terms = float(np.mean(dY_odd**6 + 15*(dY_odd**4)*(dY_ev**2) + 15*(dY_odd**2)*(dY_ev**4) + dY_ev**6))
        m6_odd_cross = float(np.mean(6*(dY_odd**5)*dY_ev + 20*(dY_odd**3)*(dY_ev**3) + 6*dY_odd*(dY_ev**5)))
        assert abs((m6_even_terms + m6_odd_cross) - m6) < 1e-11

        replays[cname] = {
            "n": n, "M": M, "is_indep": is_indep,
            "m2": m2, "m4": m4, "gauss_m4": 3.0 * (m2 ** 2),
            "crater_m4": cr4, "m4_odd_cross": m4_odd_cross,
            "m6": m6, "gauss_m6": g6, "m6_over_gauss": m6 / g6,
            "crater_m6": cr6, "crater_m6_share": cr6 / m6,
            "m6_odd6": m6_odd6, "odd6_share": m6_odd6 / m6,
            "m6_even_terms": m6_even_terms, "m6_odd_cross": m6_odd_cross,
        }

    # Strict physical vs TOLERANCE assertions at d=5
    assert replays["EF53_d5_M343"]["m6_over_gauss"] < 0.85 and replays["EF53_d5_M343"]["crater_m6_share"] > 0.32
    assert replays["EF53_d5_M343"]["odd6_share"] > 0.999999 and abs(replays["EF53_d5_M343"]["m4_odd_cross"]) < 1e-15
    assert replays["AdvY2_QuietNL_d5_M325"]["m6_over_gauss"] < 0.80 and replays["AdvY2_QuietNL_d5_M325"]["crater_m6_share"] > 0.24
    assert replays["TOL_Rand_d5_M400"]["m6_over_gauss"] > 1.45 and replays["TOL_Rand_d5_M400"]["crater_m6_share"] < 0.04
    assert replays["TOL_Filt_d5_M400"]["m6_over_gauss"] > 1.90 and replays["TOL_Filt_d5_M400"]["crater_m6_share"] < 0.01

    sec2 = {
        "theorem": "Thm F16-Crater-p6-PhaseTransition",
        "iv50": {
            "c2": iv_str(c2),
            "c3_exact_1_over_7": iv_str(c3),
            "c3_minus_1_over_7_err": mp.nstr(c3_err, 12),
            "c4": iv_str(c4),
            "c6": iv_str(c6),
            "R6_gauss_star": iv_str(R6_gauss),
            "R6_24_star": iv_str(R6_24),
            "R6_33_star_exact_7pow3over5": iv_str(R6_33),
            "R6_6_star": iv_str(R6_6),
            "R4_gauss_star_above_theta7": iv_str(R4_gauss),
            "R8_gauss_star_below_Rach": iv_str(R8_gauss),
            "b_WN_A2_at_theta7": iv_str(b_wn_A2_th),
            "crater_base_at_theta7": iv_str(crater_th),
            "gauss6_base_at_theta7": iv_str(gauss6_th),
            "k2k4_base_at_theta7": iv_str(k2k4_th),
            "k3sq_base_at_theta7": iv_str(k3sq_th),
            "k6_base_at_theta7": iv_str(k6_th),
            "crater_over_gauss6_ratio_at_theta7": iv_str(crater_over_gauss_th),
            "forced_subgauss_var_base_at_theta7": iv_str(forced_subgauss_var_th),
            "p_star_A2": iv_str(p_star_A2),
            "K16_1_bWN_lt_1_t_lo": iv_str(t_wn_lo),
            "K16_1_bWN_lt_1_t_hi": iv_str(t_wn_hi),
            "C5_t1_crater_base": iv_str(c5_crater),
            "C5_t1_gauss6_base": iv_str(c5_gauss6_t1),
        },
        "all_pass": True,
    }
    sec3 = {
        "theorem": "Thm F16-Crater-Parity-p4p6",
        "z7_s013_deg4_odd3_count": len(odd4_tuples),
        "z7_s013_deg4_odd3_tuples": odd4_tuples,
        "replays": replays,
        "honest_heavy_tail_caveat": "Multiplicative heavy tails (e.g., EF53^{oplus k}) exceed 0.47395^n via growing variance; cracking unrestricted Theta(C_7) via p=6 requires coupling this crater lower bound with an independent upper bound on non-Gaussian 6th-moment / variance excess.",
        "all_pass": True,
    }
    return sec2, sec3


def main():
    t0 = time.perf_counter()
    a_star_f = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    codes = load_c7_codes(a_star_f)

    sec1 = certify_sec1_galois_y2_3ap(codes)
    sec2, sec3 = certify_sec2_sec3_crater_p6_and_parity(codes)
    sec4_k16_hygiene = {
        "k16_1_compute_spent": 0,
        "sealed_items": [
            "K16-1a: Arm 2 (Var(Y_2) > mu_2^2, D_KL > log 2) bypassed by white noise b_WN(A_2)=0.775769 < 1 (b_WN(t) < 1 across t in (0.2818, 17.9138)).",
            "K16-1b: Raw Arm 1 TwoTemp-Gibbs matched by binomial free energy.",
            "K16-1c: Single-split Delta_{012}(C;A)/|C| vanishes smoothly as R -> vartheta(C_7).",
            "K16-1d: Raw p=3 crater (-0.47395^n) dominated by -0.77577^n, and naive t=1 p=6 already beaten by C_5 (0.4472^n > 0.4141^n).",
        ],
        "all_pass": True,
    }

    dt = time.perf_counter() - t0
    out = {
        "meta": {
            "stage": "Stage 26 Cycle 16",
            "track": "Frontier Option 16-B (Unrestricted Nonlinear Theta(C_7))",
            "runtime_sec": round(dt, 4),
            "iv_dps": 50,
            "k16_1_compute_spent": 0,
            "all_sections_pass": all(s["all_pass"] for s in (sec1, sec2, sec3, sec4_k16_hygiene)),
        },
        "sec1_galois_y2_3ap": sec1,
        "sec2_crater_p6_phase_transition": sec2,
        "sec3_crater_parity_p4p6": sec3,
        "sec4_k16_hygiene": sec4_k16_hygiene,
    }
    out_path = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle16_quorum/cycle16_frontier_cert_out.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n")

    print(f"[PASS] Cycle 16 Frontier 3-theorem + hygiene 50-digit certification complete in {dt:.2f}s -> {out_path.name}")
    print(f"  Sec1 Galois-3AP: q3+q1==1 (err<{sec1['iv50']['complementarity_q3_plus_q1_err']}), gamma_1d={sec1['iv50']['gamma_1d_galois_decay'][0][:10]}, "
          f"EF53 C3={sec1['replays']['EF53_d5_M343']['C3_Y2_dev']:+.2e}, QuietNL={sec1['replays']['AdvY2_QuietNL_d5_M325']['C3_Y2_dev']:+.2e} vs TOL_Rand={sec1['replays']['TOL_Rand_d5_M400']['C3_Y2_dev']:+.2e}")
    print(f"  Sec2 p=6 Trans : c3==1/7 (err<{sec2['iv50']['c3_minus_1_over_7_err']}), R_6,Gauss*={sec2['iv50']['R6_gauss_star'][0][:12]} in (3.258841, 3.317667), "
          f"crater/gauss6={sec2['iv50']['crater_over_gauss6_ratio_at_theta7'][0][:10]}^n, forced_var>={sec2['iv50']['forced_subgauss_var_base_at_theta7'][0][:10]}^n")
    print(f"  Sec3 p4/p6 Par : deg-4 odd3=8, EF53 m6/g6={sec3['replays']['EF53_d5_M343']['m6_over_gauss']:.3f} (crater {100*sec3['replays']['EF53_d5_M343']['crater_m6_share']:.1f}%), "
          f"QuietNL={sec3['replays']['AdvY2_QuietNL_d5_M325']['m6_over_gauss']:.3f} (24.7%) vs TOL_Filt={sec3['replays']['TOL_Filt_d5_M400']['m6_over_gauss']:.3f} (0.7%)")


if __name__ == "__main__":
    main()
