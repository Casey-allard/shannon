"""
Stage 26 Cycle 11 Quorum Phase B — 100% Zero-Shared-Code Independent Audit of Frontier (`frontier/cycle11_quorum/`).
NEVER reads or imports any `.py`/`.cpp` from `frontier/`, `dual/`, `primal/`, or `integration/`.
Reads ONLY pure data JSONs (`frontier/cycle11_quorum/cycle11_frontier_cert_out.json` and
`primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json`) and independently certifies all 6 theorems:
  1. Block 1 (`Thm F11-Helmholtz`): 50-digit algebraic triad, C_5 Gate G1, all 8 benchmark C_7 codes from raw coords
     (7-pt axis wave eqs, Galois Tr/Norm integrality, min |Norm|_cov == 1, C+-3e_j amplification, r=1 off-C halo).
  2. Block 2 (`Thm F11-Krawtchouk-Halo`): 50-digit zero-rate-loss L_p (p=2,4,6,8,10) & L_inf halo (delta=0.08),
     independent 65-digit Gram-Schmidt Bin(n,2/7) Krawtchouk orthogonalization (n=1..10), unconstrained ceiling,
     and {0,3} regression.
  3. Block 3 (`Thm F11-Cubic-Dissect` & `Thm F11-3Wave-Exact`): 1D h_2 convolution, Z_3 variance/weight/knapsack,
     exact 2-body/3-body dissection & Probe 1C 3-wave stop-band identity across all 8 codes.
  4. Block 4 (`Thm F11-Q4a` & `Thm F11-Q4b`): Exact integer Bose-Mesner H_27 SRG(27,10,1,5) primal/dual certs
     + exact Fraction Q-rank(A-I)==7 + independent bitmask clique numbers on {C_5, C_7, C_7^c, H_27, C_7 x C_7^c}.
  5. Block 5 (Hygiene): 0 pyc/pycache/ELF/scratch, ALL_PASS == True.
"""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
FRONTIER_DIR = ROOT / "frontier" / "cycle11_quorum"
OUT_PATH = ROOT / "synth" / "cycle11_quorum" / "audit_cycle11_frontier_out.json"


def iv_lo(x) -> float:
    return float(x.a)


def iv_hi(x) -> float:
    return float(x.b)


def iv_mid(x):
    return (mp.mpf(x.a) + mp.mpf(x.b)) / 2


def assert_iv_close(iv_val, ref_pair, tol: float, label: str) -> float:
    ref_lo = mp.mpf(ref_pair[0])
    ref_hi = mp.mpf(ref_pair[1])
    diff = max(abs(mp.mpf(iv_val.a) - ref_lo), abs(mp.mpf(iv_val.b) - ref_hi))
    assert float(diff) < tol, f"{label}: iv={iv_val} vs ref={ref_pair}, diff={float(diff)}"
    return float(diff)


def conv_nd(arr: np.ndarray, ker: np.ndarray) -> np.ndarray:
    m = len(ker)
    out = arr.copy()
    for ax in range(arr.ndim):
        nxt = np.zeros_like(out)
        for s in range(m):
            if ker[s] != 0.0:
                nxt += ker[s] * np.roll(out, s, axis=ax)
        out = nxt
    return out


def build_c7_iv() -> dict:
    mp.mp.dps = 65
    mp.iv.dps = 50
    pi = mp.iv.pi
    c = [mp.iv.cos(2 * pi * k / 7) for k in range(7)]
    cp = mp.iv.cos(pi / 7)
    vartheta = 7 * cp / (1 + cp)
    a_star = 1 / (2 * cp)
    A2 = -1 / (2 * c[2])
    sig3 = -1 / (2 * c[1])
    mu_2 = (1 + 2 * A2) / (1 + 2 * a_star)
    mu_3 = (1 + 2 * sig3) / (1 + 2 * a_star)
    phi = [(1 + 2 * a_star * c[k]) / (1 + 2 * a_star) for k in range(7)]
    phi[3] = phi[4] = mp.iv.mpf(0)
    lam = [(1 + 2 * A2 * c[k]) / (1 + 2 * A2) for k in range(7)]
    lam[2] = lam[5] = mp.iv.mpf(0)
    return dict(c=c, cp=cp, vartheta=vartheta, a_star=a_star, A2=A2, sig3=sig3, mu_2=mu_2, mu_3=mu_3, phi=phi, lam=lam)


def load_8_benchmark_codes() -> list[tuple[str, int, np.ndarray]]:
    G = np.array([[-1, -2, 1, 0, 0], [-1, -4, 0, 1, 0], [-3, -1, 0, 0, 1]], dtype=int) % 7
    C_ef = (np.indices((7, 7, 7)).reshape(3, -1).T @ G) % 7
    f10a = json.loads((ROOT / "primal" / "cycle10_endgame" / "forge10a_nonlinear_y2_cumulant_xray.json").read_text())
    codes = [("EF53_d5_M343", 5, C_ef)]
    for rec in f10a["adversarial_y2_forged"]:
        codes.append((rec["name"], rec["d"], np.array(rec["coords"], dtype=int) % 7))
    assert len(codes) == 8
    return codes


# ---------------------------------------------------------------------------
# Block 1: Thm F11-Helmholtz
# ---------------------------------------------------------------------------
def audit_block1_helmholtz(cert: dict, C7: dict, codes: list) -> dict:
    h = cert["Thm_F11_Helmholtz"]
    alg = h["algebraic_iv50"]
    c = C7["c"]
    a_star, A2, sig3, v, mu_2, mu_3 = C7["a_star"], C7["A2"], C7["sig3"], C7["vartheta"], C7["mu_2"], C7["mu_3"]
    max_diff = 0.0

    # Verify cubic t^3 - 2 t^2 - t + 1 == 0, product == -1, sum 1 + mu_2 + mu_3 == vartheta
    for root in (a_star, A2, sig3):
        res = root**3 - 2 * root**2 - root + 1
        assert max(abs(iv_lo(res)), abs(iv_hi(res))) < 1e-47
    prod_res = a_star * A2 * sig3 + 1
    assert max(abs(iv_lo(prod_res)), abs(iv_hi(prod_res))) < 1e-47
    sum_res = (1 + mu_2 + mu_3) - v
    assert max(abs(iv_lo(sum_res)), abs(iv_hi(sum_res))) < 1e-47

    t_star_amp = -c[2] / c[1]
    amp_2 = -c[3] / c[1]
    thresh_r1 = abs(sig3) / (1 + t_star_amp + amp_2)
    assert max(abs(iv_lo(thresh_r1 - abs(mu_3))), abs(iv_hi(thresh_r1 - abs(mu_3)))) < 1e-47
    C2_sum_sq = 2 * (c[2] ** 2 + c[3] ** 2 + c[1] ** 2)
    assert max(abs(iv_lo(C2_sum_sq - mp.iv.mpf("2.5"))), abs(iv_hi(C2_sum_sq - mp.iv.mpf("2.5")))) < 1e-47

    for k, val in (
        ("a_star", a_star), ("A2", A2), ("sig3", sig3), ("theta_C7", v),
        ("mu_2", mu_2), ("mu_3", mu_3), ("t_star_amp", t_star_amp),
        ("amp_2", amp_2), ("thresh_r1", thresh_r1), ("C2_sum_sq", C2_sum_sq),
    ):
        max_diff = max(max_diff, assert_iv_close(val, alg[k], 1e-45, f"helm.{k}"))

    # C_5 Gate G1: Y_3(I_5) === 1 and Y_3(I_5^2) === 1!
    a5 = 1 / (2 * mp.iv.cos(mp.iv.pi / 5))
    sig5 = -1 / (2 * mp.iv.cos(2 * mp.iv.pi / 5))
    max_diff = max(max_diff, assert_iv_close(a5, h["gate_G1_C5"]["a_star_C5"], 1e-45, "a5"))
    max_diff = max(max_diff, assert_iv_close(sig5, h["gate_G1_C5"]["sig_C5_neg"], 1e-45, "sig5"))
    I5_2 = np.array([(t1, (2 * t1) % 5, t2, (2 * t2) % 5) for t1 in range(5) for t2 in range(5)], dtype=int)
    ind5 = np.zeros((5, 5, 5, 5))
    ind5[tuple(I5_2.T)] = 1.0
    Y3_c5 = conv_nd(ind5, np.array([1.0, float(iv_mid(sig5)), 0.0, 0.0, float(iv_mid(sig5))]))
    assert float(np.max(np.abs(Y3_c5 - 1.0))) < 1e-13

    # Replay ALL 8 C_7 benchmark codes!
    a_f, A2_f, s3_f = float(iv_mid(a_star)), float(iv_mid(A2)), float(iv_mid(sig3))
    t_amp_f, amp2_f = float(iv_mid(t_star_amp)), float(iv_mid(amp_2))
    thr_f = float(iv_mid(thresh_r1))
    k_a = np.array([1.0, a_f, 0.0, 0.0, 0.0, 0.0, a_f])
    k_A2 = np.array([1.0, A2_f, 0.0, 0.0, 0.0, 0.0, A2_f])
    k_s3 = np.array([1.0, s3_f, 0.0, 0.0, 0.0, 0.0, s3_f])
    k_1 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    c6 = [math.cos(6 * math.pi * s / 7) for s in range(7)]
    c4 = [math.cos(4 * math.pi * s / 7) for s in range(7)]
    s4 = [math.sin(4 * math.pi * s / 7) for s in range(7)]
    c2 = [math.cos(2 * math.pi * s / 7) for s in range(7)]

    ref_by_name = {row["name"]: row for row in h["codes"]}
    max_wave = 0.0
    for name, d, coords in codes:
        ref = ref_by_name[name]
        ind = np.zeros((7,) * d)
        ind[tuple(coords.T)] = 1.0
        on_C = ind == 1.0
        L1 = conv_nd(ind, k_1)
        cov = L1 > 0.5
        Qa = conv_nd(ind, k_a)
        QA2 = conv_nd(ind, k_A2)
        Y2 = QA2 / float(np.mean(QA2))
        Y3 = conv_nd(ind, k_s3)

        # 4 exact 7-pt axis wave equations (U1 cos6, Y2 cos4, Y2 sin4, Y3 cos2)
        for ax in range(d):
            for field, wts in ((Qa, c6), (Y2, c4), (Y2, s4), (Y3, c2)):
                res = float(np.max(np.abs(sum(wts[s] * np.roll(field, -s, axis=ax) for s in range(7)))))
                max_wave = max(max_wave, res)
        assert max_wave < 1e-13

        # Galois Trace & Norm integrality + |Norm|_cov >= 1
        Tr = Qa + QA2 + Y3
        Nm = Qa * QA2 * Y3
        assert float(np.max(np.abs(Tr - np.round(Tr)))) < 1e-11
        assert float(np.max(np.abs(Nm - np.round(Nm)))) < 1e-11
        assert abs(float(np.min(np.abs(Nm[cov]))) - 1.0) < 1e-11

        # Exact C +- 3 e_j amplification identity + r1, r2, r3 + W3_s3 + halo
        r_vals = {}
        max_s3 = 0.0
        w3_3_list = []
        for s in (1, 2, 3):
            rl = []
            for ax in range(d):
                yp = np.roll(Y2, -s, axis=ax)
                ym = np.roll(Y2, +s, axis=ax)
                rl.append(float(np.mean(yp[on_C])))
                if s == 3:
                    max_s3 = max(max_s3, float(np.max(yp[on_C])), float(np.max(ym[on_C])))
                    w3_3_list.append(float(np.mean((yp * ym)[on_C])))
            r_vals[s] = sum(rl) / d
        gamma_n = float(Y2[on_C][0])
        amp_lhs = (r_vals[3] - 1.0) - t_amp_f * (r_vals[1] - 1.0) - amp2_f * (r_vals[2] - 1.0)
        assert abs(amp_lhs - abs(s3_f) * (1.0 - gamma_n)) < 1e-13
        assert abs(r_vals[1] - ref["r1"]) < 1e-5
        assert abs(r_vals[2] - ref["r2"]) < 1e-5
        assert abs(r_vals[3] - ref["r3"]) < 1e-5
        assert abs(sum(w3_3_list) / d - ref["W3_s3"]) < 1e-5
        assert abs(max_s3 / float(np.max(Y2)) - ref["max_s3_over_max_Y2"]) < 1e-5
        halo_cnt = int(np.sum((~on_C) & (np.abs(Y2 - 1.0) >= thr_f * (1.0 - gamma_n) - 1e-12)))
        assert halo_cnt == ref["offC_macro_ge_0286"] and halo_cnt >= d * len(coords)

    return {"PASS": True, "max_iv_diff": max_diff, "max_wave_err": max_wave, "codes_verified": 8}


# ---------------------------------------------------------------------------
# Block 2: Thm F11-Krawtchouk-Halo (Zero-Rate-Loss L_p / L_inf + 65-digit Gram-Schmidt)
# ---------------------------------------------------------------------------
def audit_block2_krawtchouk_halo(cert: dict, C7: dict) -> dict:
    kh = cert["Thm_F11_Krawtchouk_Halo"]
    c = C7["c"]
    v, a_star, lam = C7["vartheta"], C7["a_star"], C7["lam"]
    ln7 = mp.iv.log(7)
    max_diff = 0.0

    t_ham = (7 / v - 1) / 6
    assert max(abs(iv_lo(t_ham - a_star / 3)), abs(iv_hi(t_ham - a_star / 3))) < 1e-48
    on_c_exp = mp.iv.log(v / 7) / ln7
    R_crit = 1 + 2 * (lam[1] ** 2) + 2 * (lam[3] ** 2)
    wn_var_exp = mp.iv.log(R_crit / v) / ln7
    wn_rms_exp = wn_var_exp / 2
    cs = [c[2], c[3], c[1]]  # cos(4pi s / 7) for s=1,2,3
    C1 = 2 * sum(abs(x) for x in cs)

    for k, val in (
        ("t_star_ham_eq_astar_over_3", t_ham), ("on_c_exp_log7", on_c_exp),
        ("wn_var_exp_log7", wn_var_exp), ("wn_rms_exp_log7", wn_rms_exp), ("C1_l1_norm", C1),
    ):
        max_diff = max(max_diff, assert_iv_close(val, kh[k], 1e-45, f"kh.{k}"))

    # Verify ALL 5 zero-rate-loss L_p floors (p = 2, 4, 6, 8, 10)
    for p_str in ("2", "4", "6", "8", "10"):
        row = kh["Lp_offC_zero_rate_loss"][p_str]
        p_iv = mp.iv.mpf(p_str)
        q_iv = p_iv / (p_iv - 1)
        Cq = 2 * sum(abs(x) ** q_iv for x in cs)
        beta_p = t_ham / (Cq ** (p_iv - 1))
        delta_opt = beta_p / (1 + beta_p)
        halo_gain = mp.iv.log(1 + beta_p) / ln7
        exp_off = on_c_exp + halo_gain
        max_diff = max(max_diff, assert_iv_close(Cq, row["Cq"], 1e-44, f"Cq_{p_str}"))
        max_diff = max(max_diff, assert_iv_close(delta_opt, row["delta_opt"], 1e-44, f"dopt_{p_str}"))
        max_diff = max(max_diff, assert_iv_close(halo_gain, row["halo_gain_log7"], 1e-44, f"gain_{p_str}"))
        max_diff = max(max_diff, assert_iv_close(exp_off, row["exp_off_log7"], 1e-44, f"expoff_{p_str}"))
        if int(p_str) >= 6:
            assert row["beats_4atom_strictly"] is True
            assert iv_lo(exp_off) > iv_hi(on_c_exp)

    # Verify L_inf white-noise-violator halo (delta = 0.08)
    linf = kh["Linf_halo_zero_rate_loss"]
    delta_max = -wn_rms_exp / (mp.iv.log(C1) / ln7)
    d_cert = mp.iv.mpf("0.08")
    h2_d = -d_cert * mp.iv.log(d_cert) - (1 - d_cert) * mp.iv.log(1 - d_cert)
    card_gain = (h2_d + d_cert * mp.iv.log(t_ham)) / ln7
    tot_off = mp.iv.log(v) / ln7 + card_gain
    amp_floor = -d_cert * mp.iv.log(C1) / ln7
    margin_wn = amp_floor - wn_rms_exp
    for k, val in (
        ("delta_max_wn", delta_max), ("card_gain_above_C_log7", card_gain),
        ("total_offC_pts_exp_log7", tot_off), ("amp_floor_exp_log7", amp_floor),
        ("margin_above_wn_rms_log7", margin_wn),
    ):
        max_diff = max(max_diff, assert_iv_close(val, linf[k], 1e-44, f"linf.{k}"))
    assert iv_lo(card_gain) > 0.0738 and iv_lo(margin_wn) > 0.0138

    # Independent 65-digit Gram-Schmidt orthogonalization of Bin(n, 2/7) Krawtchouk polynomials for n = 1..10!
    mp.mp.dps = 65
    p_b = mp.mpf(2) / 7
    q_b = mp.mpf(5) / 7
    gs_max_err = mp.mpf(0)
    for n in range(1, 11):
        wts = [mp.binomial(n, j) * (p_b**j) * (q_b ** (n - j)) for j in range(n + 1)]
        # Gram-Schmidt on monomials 1, j, j^2, ..., j^n w.r.t. wts
        basis = []
        for deg in range(n + 1):
            vec = [mp.mpf(j) ** deg for j in range(n + 1)]
            for b in basis:
                dot_vb = sum(wts[j] * vec[j] * b[j] for j in range(n + 1))
                vec = [vec[j] - dot_vb * b[j] for j in range(n + 1)]
            norm_v = mp.sqrt(sum(wts[j] * vec[j] * vec[j] for j in range(n + 1)))
            vec = [x / norm_v for x in vec]
            basis.append(vec)
            # Orthonormal Krawtchouk satisfies K_deg(0)^2 == C(n, deg) * (2/5)^deg!
            expected = mp.binomial(n, deg) * ((mp.mpf(2) / 5) ** deg)
            gs_max_err = max(gs_max_err, abs(vec[0] ** 2 - expected))
    assert float(gs_max_err) < 1e-55

    # Unconstrained Krawtchouk ceiling: on_c_exp + log_7(1 + 2/5) = on_c_exp + log_7(7/5)
    uncon = on_c_exp + mp.iv.log(mp.iv.mpf(7) / 5) / ln7
    gap_wn = wn_var_exp - uncon
    max_diff = max(max_diff, assert_iv_close(uncon, kh["krawtchouk_unconstrained_ceil_log7"], 1e-44, "uncon"))
    max_diff = max(max_diff, assert_iv_close(gap_wn, kh["krawtchouk_gap_below_wn_var_log7"], 1e-44, "gap_wn"))

    return {"PASS": True, "max_iv_diff": max_diff, "gs_krawtchouk_err": float(gs_max_err)}


# ---------------------------------------------------------------------------
# Block 3: Thm F11-Cubic-Dissect & Thm F11-3Wave-Exact
# ---------------------------------------------------------------------------
def audit_block3_cubic_z3_3wave(cert: dict, C7: dict, codes: list) -> dict:
    cz = cert["Thm_F11_Cubic_Z3_and_3Wave"]
    a_star, A2, sig3, v, phi, lam, mu_2 = C7["a_star"], C7["A2"], C7["sig3"], C7["vartheta"], C7["phi"], C7["lam"], C7["mu_2"]
    max_diff = 0.0

    # 1) 1D h_2 = k_{Y2} * (k_{Y3}^2)
    kY2 = [mp.iv.mpf(1), A2, mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), A2]
    kY3_sq = [mp.iv.mpf(1), sig3**2, mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), sig3**2]
    h2 = [sum(kY2[x] * kY3_sq[(z - x) % 7] for x in range(7)) for z in range(7)]
    assert iv_hi(abs(h2[3])) < 1e-48
    fe_share = 2 * h2[1] / sum(h2)
    for k, val in (("h2_0", h2[0]), ("h2_pm1_forbidden", h2[1]), ("h2_pm2", h2[2]), ("forbidden_edge_mass_share", fe_share)):
        max_diff = max(max_diff, assert_iv_close(val, cz["h2_conv_iv50"][k], 1e-45, f"h2.{k}"))

    # 2) Dual Z_3 iv(50) constants
    psi_mix = [(phi[u] + phi[(3 * u) % 7]) / 2 for u in range(7)]
    r_pm1 = (lam[3] ** 2) / psi_mix[1]
    r_pm2 = (lam[1] ** 2) / psi_mix[2]
    # Forced min weight frac: (A2 / a_star)^x_min == mu_2 => x_min = ln(mu_2) / ln(A2 / a_star)
    x_min = mp.iv.log(mu_2) / mp.iv.log(A2 / a_star)
    # Single-z knapsack peak x_star: H_2(x) + x ln(a_star) == 0
    mp.mp.dps = 65
    lo, hi = mp.mpf("0.5"), mp.mpf("0.999")
    a_m = iv_mid(a_star)
    for _ in range(250):
        mid = (lo + hi) / 2
        if -mid * mp.log(mid) - (1 - mid) * mp.log(1 - mid) + mid * mp.log(a_m) > 0:
            lo = mid
        else:
            hi = mid
    x_star = mp.iv.mpf([lo, hi])
    knap_ceil = (A2 / a_star) ** x_star
    knap_slack = knap_ceil / mu_2
    z3_ref = cz["Z3_dual_iv50"]
    for k, val in (
        ("w_mix_ratio_pm1", r_pm1), ("w_mix_ratio_pm2", r_pm2),
        ("forced_weight_min_frac", x_min), ("single_z_knapsack_x_star", x_star),
        ("single_z_knapsack_ceil", knap_ceil), ("single_z_slack_over_mu2", knap_slack),
    ):
        max_diff = max(max_diff, assert_iv_close(val, z3_ref[k], 1e-40, f"z3.{k}"))

    # 3) Exact 2-body/3-body dissection AND Probe 1C 3-wave stop-band identity on all 8 codes!
    A2_f, s3_f = float(iv_mid(A2)), float(iv_mid(sig3))
    k_A2_f = np.array([1.0, A2_f, 0.0, 0.0, 0.0, 0.0, A2_f])
    k_s3_f = np.array([1.0, s3_f, 0.0, 0.0, 0.0, 0.0, s3_f])
    h2_f = np.array([float(iv_mid(x)) for x in h2])
    # 1D bandpass kernel k_B = ifft(1_{xi in {0,+-1,+-2}}) = 1 - 2/7 * cos(6pi x / 7)
    kB_1d_iv = [(mp.iv.mpf(5) - 2 * C7["c"][(3 * x) % 7]) / 7 if x != 0 else mp.iv.mpf(5) / 7 for x in range(7)]
    # Wait: ifft(1_{xi != +-3})(x) = (1 + 2 cos(2pi x/7) + 2 cos(4pi x/7))/7 = (0 - 2 cos(6pi x/7))/7 for x!=0, 5/7 for x=0!
    kB_1d_iv = [mp.iv.mpf(5) / 7 if x == 0 else (-2 * C7["c"][(3 * x) % 7]) / 7 for x in range(7)]
    for k, idx_k in (("kB_0", 0), ("kB_pm1", 1), ("kB_pm2", 2), ("kB_pm3", 3)):
        max_diff = max(max_diff, assert_iv_close(kB_1d_iv[idx_k], cz["kB_bandpass_1d_iv50"][k], 1e-45, f"kB.{k}"))

    cd_ref = {r["name"]: r for r in cz["cubic_dissection"]}
    tw_ref = {r["name"]: r for r in cz["three_wave_quiet_codes"]}
    max_3w_err = 0.0
    for name, d, coords in codes:
        M = len(coords)
        N = 7 ** d
        ind = np.zeros((7,) * d)
        ind[tuple(coords.T)] = 1.0
        QA2 = conv_nd(ind, k_A2_f)
        mean_QA2 = float(np.mean(QA2))
        Y2 = QA2 / mean_QA2
        Y3 = conv_nd(ind, k_s3_f)
        EY3sq = float(np.mean(Y3**2))
        tot_ratio = float(np.mean(Y2 * (Y3**2)) / EY3sq)
        # 2-body term (x_2 == x_3): E_y[Y2(y) * sum_{x in C} k_Y3(y - x)^2] = (1/N) * (1/mean_QA2) * sum_{x1, x2 in C} h2^{\otimes d}(x1 - x2)
        H2_ind = conv_nd(ind, h2_f)
        two_body = float(np.sum(ind * H2_ind)) / (N * mean_QA2 * EY3sq)
        three_body = tot_ratio - two_body
        assert abs(tot_ratio - cd_ref[name]["tot_over_EY3sq"]) < 1e-5
        assert abs(two_body - cd_ref[name]["two_body_share"]) < 1e-5
        assert abs(three_body - cd_ref[name]["three_body_share"]) < 1e-5

        # Probe 1C 3-wave stop-band identity:
        # Let f_hat = fftn(ind), Z = {xi : c_3(xi) == 0} = {0,+-1,+-2}^d (stop-band B = Z \ {0})
        # Wait: B = active cone {0,+-1,+-2}^d \ {0}, Z^c = {c_3(xi) > 0}
        # ind - M/N = x_B + x_{Zc}; since (ind - M/N)^2 = (1 - 2M/N)(ind - M/N) + M/N(1 - M/N),
        # projecting onto B gives: (1 - 2M/N) f_B = P_B(x_{Zc}^2) [W_3wave] + P_B(2 x_B x_{Zc}) [C_cross] + P_B(x_B^2) [Q_BB]!
        F_hat = np.fft.fftn(ind)
        idx = np.indices((7,) * d)
        in_A = np.ones((7,) * d, dtype=bool)
        for ax in range(d):
            in_A &= (idx[ax] != 3) & (idx[ax] != 4)
        mask_B = in_A.copy()
        mask_B[(0,) * d] = False
        mask_Zc = ~in_A

        f_B = np.where(mask_B, F_hat, 0.0)
        f_Zc = np.where(mask_Zc, F_hat, 0.0)
        x_B = np.fft.ifftn(f_B).real
        x_Zc = np.fft.ifftn(f_Zc).real
        W_3w = np.where(mask_B, np.fft.fftn(x_Zc * x_Zc), 0.0)
        C_cr = np.where(mask_B, np.fft.fftn(2.0 * x_B * x_Zc), 0.0)
        Q_BB = np.where(mask_B, np.fft.fftn(x_B * x_B), 0.0)
        lhs_3w = (1.0 - 2.0 * M / N) * f_B
        id_err = float(np.max(np.abs(lhs_3w - (W_3w + C_cr + Q_BB))))
        max_3w_err = max(max_3w_err, id_err)
        assert id_err < 1e-11
        nW = float(np.linalg.norm(W_3w))
        nC = float(np.linalg.norm(C_cr))
        cos_wc = float(np.vdot(W_3w, C_cr).real / (nW * nC))
        assert abs(cos_wc - tw_ref[name]["cos_W_C"]) < 1e-5

    return {"PASS": True, "max_iv_diff": max_diff, "max_3wave_err": max_3w_err}


# ---------------------------------------------------------------------------
# Block 4: Thm F11-Q4a & Thm F11-Q4b (Exact Integer H_27 Certs + Bitmask Cliques)
# ---------------------------------------------------------------------------
def build_h27_int() -> np.ndarray:
    labels = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", (i, j)) for i in range(6) for j in range(i + 1, 6)]
    A = np.zeros((27, 27), dtype=int)
    for u in range(27):
        t1, v1 = labels[u]
        for w in range(u + 1, 27):
            t2, v2 = labels[w]
            meet = (t1 == "a" and t2 == "b" and v1 != v2) or (t1 in ("a", "b") and t2 == "c" and v1 in v2) or (t1 == "c" and t2 == "c" and not (set(v1) & set(v2)))
            if meet:
                A[u, w] = A[w, u] = 1
    return A


def exact_Q_rank(M_int: np.ndarray) -> int:
    r, c = M_int.shape
    M = [[Fraction(int(M_int[i, j])) for j in range(c)] for i in range(r)]
    rk = 0
    for col in range(c):
        piv = next((row for row in range(rk, r) if M[row][col] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        pv = M[rk][col]
        M[rk] = [x / pv for x in M[rk]]
        for row in range(rk + 1, r):
            if M[row][col] != 0:
                fac = M[row][col]
                M[row] = [M[row][j] - fac * M[rk][j] for j in range(c)]
        rk += 1
    return rk


def max_clique_bitmask(A: np.ndarray) -> int:
    n = A.shape[0]
    adj = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        adj[i] = m
    best = [0]

    def dfs(cand: int, size: int) -> None:
        if cand == 0:
            if size > best[0]:
                best[0] = size
            return
        if size + cand.bit_count() <= best[0]:
            return
        while cand:
            if size + cand.bit_count() <= best[0]:
                return
            v_bit = cand & -cand
            v_idx = v_bit.bit_length() - 1
            cand ^= v_bit
            dfs(cand & adj[v_idx], size + 1)

    dfs((1 << n) - 1, 0)
    return best[0]


def audit_block4_q4a_q4b(cert: dict) -> dict:
    q4 = cert["Thm_F11_Q4a_Q4b_Seals"]
    A = build_h27_int()
    I27 = np.eye(27, dtype=int)
    J27 = np.ones((27, 27), dtype=int)
    Abar = J27 - I27 - A

    # 1) Exact SRG(27, 10, 1, 5) + Haemers polynomial + exact Fraction Q-rank(A - I) == 7
    assert np.array_equal(A @ A, 10 * I27 + A + 5 * Abar)
    assert np.array_equal((A - I27) @ (A + 5 * I27), 5 * J27)
    rk_Q = exact_Q_rank(A - I27)
    assert rk_Q == 7

    # 2) Exact integer primal 54*X = 2*I + Abar & dual 5*Z = 45*I + 9*A - 5*J certificates
    M_primal = 2 * I27 + Abar
    assert np.all(M_primal >= 0) and np.all(M_primal[A == 1] == 0)
    assert int(np.trace(M_primal)) == 54 and int(np.sum(M_primal)) == 54 * 9
    assert np.array_equal(M_primal @ (M_primal - 6 * I27) @ (M_primal - 18 * I27), np.zeros((27, 27), dtype=int))

    Z5 = 45 * I27 + 9 * A - 5 * J27
    assert np.array_equal(Z5 @ (Z5 - 54 * I27), np.zeros((27, 27), dtype=int))
    assert np.all(np.diag(Z5) == 40)  # Z_ii = 8 => 9 - 1
    assert np.all(Z5[Abar == 1] == -5)  # Z_nonedge = -1
    assert np.all(Z5[A == 1] == 4)  # Z_edge = +4/5 > 0 (valid for theta+ too!)

    # 3) Exact bitmask clique numbers for Thm F11-Q4b Auslander-Buchsbaum floor |V| - omega + 1
    def cycle_adj(n: int) -> np.ndarray:
        M = np.zeros((n, n), dtype=int)
        for i in range(n):
            M[i, (i + 1) % n] = M[(i + 1) % n, i] = 1
        return M

    C5 = cycle_adj(5)
    C7 = cycle_adj(7)
    C7c = np.ones((7, 7), dtype=int) - np.eye(7, dtype=int) - C7
    C7_x_C7c = np.kron(C7 + np.eye(7, dtype=int), C7c + np.eye(7, dtype=int)) - np.eye(49, dtype=int)
    graphs = {"C_5": C5, "C_7": C7, "C_7^c": C7c, "H_27": A, "C_7 x C_7^c": C7_x_C7c}
    cliques = {}
    for row in q4["Q4b_Stanley_Reisner_AB_floor"]:
        G = graphs[row["graph"]]
        om = max_clique_bitmask(G)
        assert om == row["omega"]
        assert G.shape[0] - om + 1 == row["AB_floor_pdim_plus_1"]
        cliques[row["graph"]] = om

    return {"PASS": True, "H27_Q_rank": rk_Q, "H27_theta_eq_thetaprime_eq_thetaplus": 9, "cliques": cliques}


# ---------------------------------------------------------------------------
# Block 5: Frontier Cycle 11 Hygiene
# ---------------------------------------------------------------------------
def audit_block5_hygiene(cert: dict) -> dict:
    assert cert.get("ALL_PASS") is True
    pyc = list(FRONTIER_DIR.rglob("*.pyc"))
    pycache = [p for p in FRONTIER_DIR.rglob("__pycache__") if p.is_dir()]
    elfs = []
    for p in FRONTIER_DIR.rglob("*"):
        if p.is_file():
            with p.open("rb") as fh:
                if fh.read(4) == b"\x7fELF":
                    elfs.append(str(p))
    scratch_f = list((ROOT / "scratch").glob("frontier*")) if (ROOT / "scratch").exists() else []
    assert not pyc and not pycache and not elfs and not scratch_f
    return {
        "PASS": True,
        "files_in_frontier_c11": len([p for p in FRONTIER_DIR.iterdir() if p.is_file()]),
        "pyc": 0, "pycache": 0, "elf": 0, "scratch_frontier": 0,
    }


def main() -> None:
    t0 = time.time()
    print("=== Stage 26 Cycle 11 Phase B: Zero-Shared-Code Independent Audit of Frontier ===", flush=True)
    cert = json.loads((FRONTIER_DIR / "cycle11_frontier_cert_out.json").read_text())
    C7 = build_c7_iv()
    codes = load_8_benchmark_codes()

    b1 = audit_block1_helmholtz(cert, C7, codes)
    print(f"  [PASS 1/5] Thm F11-Helmholtz: iv50 diff={b1['max_iv_diff']:.2e}, wave_err={b1['max_wave_err']:.2e}, 8/8 codes + C_5 G1 PASS", flush=True)

    b2 = audit_block2_krawtchouk_halo(cert, C7)
    print(f"  [PASS 2/5] Thm F11-Krawtchouk-Halo: iv50 diff={b2['max_iv_diff']:.2e}, 65-digit Gram-Schmidt n=1..10 err={b2['gs_krawtchouk_err']:.2e}", flush=True)

    b3 = audit_block3_cubic_z3_3wave(cert, C7, codes)
    print(f"  [PASS 3/5] Thm F11-Cubic-Dissect & 3Wave: iv50 diff={b3['max_iv_diff']:.2e}, 8/8 3-wave err={b3['max_3wave_err']:.2e}", flush=True)

    b4 = audit_block4_q4a_q4b(cert)
    print(f"  [PASS 4/5] Thm F11-Q4a & Q4b: exact integer H_27 certs (rk={b4['H27_Q_rank']}, theta=theta'=theta+=9), 5/5 bitmask cliques={b4['cliques']}", flush=True)

    b5 = audit_block5_hygiene(cert)
    print(f"  [PASS 5/5] Hygiene: {b5['files_in_frontier_c11']} clean files, 0 pyc/pycache/ELF/scratch", flush=True)

    elapsed = round(time.time() - t0, 3)
    out = {
        "ALL_PASS": True,
        "blocks_passed": "5/5",
        "elapsed_sec": elapsed,
        "block1_helmholtz": b1,
        "block2_krawtchouk_halo": b2,
        "block3_cubic_z3_3wave": b3,
        "block4_q4a_q4b": b4,
        "block5_hygiene": b5,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"=== FRONTIER CYCLE 11 AUDIT COMPLETE: ALL_PASS=True (5/5) in {elapsed:.2f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
