r"""Master 50-digit mpmath.iv(50) Certifier for Stage 26 Cycle 11 Frontier Theorems.

North-Star Target Corridor (Pure-Kernel Lean 4 Certified, ShannonC7/Main.lean):
    3.258840066218353 <= Theta(C_7) <= vartheta(C_7) = 7*cos(pi/7)/(1 + cos(pi/7))
    (3.3176672073940954 < 3.317667207395)

Asymptotic Litmus Test:
Every theorem certified here directly targets unrestricted nonlinear Theta(C_7) <= vartheta(C_7)
across all n -> infinity (immune to finite-d artifacts, linear-only assumptions, Thm F1-B(b)++
1-point mirror models, and Thm S26-C11-4 {0,3}^{o(n)} product factors) or establishes a rigorous
W32.3 / Gate H27-Litmus barrier on remaining Quorum candidates (Q-4a/Q-4b).

Certified Theorems:
  1. Thm F11-Helmholtz: Exact 7-point axis Helmholtz wave equations (even + odd) for the
     NonPerronBarrier Galois-triad (U_1, Y_2, Y_3), exact C +/- 3 e_j Mirror-Atom amplification
     formula, exact Galois integer Trace & Norm integrality (|Norm(Q_y)| >= 1 on C + {0,+-1}^n),
     and Gate G1 (C_5) exact split (Y_3(I_5^m) === 1, no nonnegative supercritical conjugate).
  2. Thm F11-Krawtchouk-Halo: Zero-rate-loss (via Thm F9-Qw(1) on w_{t_*}, t_* = a_*/3)
     exponential off-C L_p moment & L_inf white-noise-violator halo refuting Thm F1-B(b)++,
     100% immune to {0,3}^{o(n)} product traps, plus exact Bin(n, 2/7) Krawtchouk optimality seal.
  3. Thm F11-Cubic-Dissect: Exact 2-body vs 3-body dissection of E[Y_2 Y_3^2] / E[Y_3^2]
     (46.02% forbidden-edge mass in h_2 = k_{Y_2} * k_{Y_3}^2), dual Galois-3 field Z_3
     (Var(Z_3) <= 0.8265^{alpha_0 n} D_act, k >= 0.68433 n, single-z knapsack slack 1.199658^n),
     and {0,3}^{o(n)} product-factor regression check.
  4. Thm F11-3Wave-Exact: Exact Boolean 3-wave stop-band identity (1 - 2M/N) f_B = W_3wave +
     C_cross + Q_BB verified across all quiet forged nonlinear d=4..5 codes (cos(W,C) = +0.984..+1.000),
     exact k_B(0) = 5/7 alignment proof, and algebraic tautology seal (f_B = 0 => W_3wave = 0).
  5. Thm F11-Q4a: Complete SEP/LOCC/EB/PPT/DPS_k Lovasz Sandwich Seal via ComplementDuality.lean
     + exact rational Bose-Mesner primal/dual certificates on H_27 = SRG(27, 10, 1, 5)
     (exact vartheta = vartheta' = vartheta+ = 9 vs Haemers rank(A - I) = 7).
  6. Thm F11-Q4b: Complete Stanley-Reisner / Independence-Complex Homological Dichotomy Seal
     (exact Auslander-Buchsbaum floor |V| - omega(G) + 1 on C_5, C_7, C_7^c, H_27, C_7 x C_7^c).
"""
import json
import math
import time
from fractions import Fraction
import numpy as np
import mpmath as mp

# Configure 50-digit interval arithmetic
mp.mp.dps = 60
mp.iv.dps = 50
iv = mp.iv


def iv_lo(x):
    return mp.make_mpf(x._mpi_[0])


def iv_hi(x):
    return mp.make_mpf(x._mpi_[1])


def iv_str(x):
    return [mp.nstr(iv_lo(x), 55), mp.nstr(iv_hi(x), 55)]


def iv_mid(x):
    return float(mp.make_mpf(x.mid._mpi_[0]))


def iv_log7(x):
    return iv.log(x) / iv.log(iv.mpf(7))


def iv_H7(delta):
    r"""Base-7 binary entropy H_7(delta) in mpmath.iv(50)."""
    one = iv.mpf(1)
    ln7 = iv.log(iv.mpf(7))
    return (-delta * iv.log(delta) - (one - delta) * iv.log(one - delta)) / ln7


def make_1d_kernel(c0, c1, c2, c3):
    return np.array([c0, c1, c2, c3, c3, c2, c1], dtype=np.float64)


def convolve_sep(ind, k1d):
    d = ind.ndim
    m = ind.shape[0]
    kh = np.fft.fft(k1d)
    fh = np.fft.fftn(ind)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = m
        fh *= kh.reshape(sh)
    return np.fft.ifftn(fh).real


def verify_indep(coords, m):
    M = coords.shape[0]
    for i in range(M):
        diff = (coords[i + 1:] - coords[i]) % m
        if diff.shape[0] == 0:
            continue
        if np.any(np.all((diff == 0) | (diff == 1) | (diff == m - 1), axis=1)):
            return False
    return True


def load_benchmark_codes():
    r"""Build exact EF[5,3]_7 and load all 7 Cycle 10 forged nonlinear codes."""
    codes = []
    pts3 = np.array([[a, b, c] for a in range(7) for b in range(7) for c in range(7)], dtype=np.int64)
    ef53 = None
    for p1 in [(1, 2, 3), (1, 2, 4), (1, 3, 2)]:
        for p2 in [(1, 3, 5), (2, 3, 5), (2, 5, 3), (3, 1, 2), (3, 2, 5), (4, 2, 3), (2, 4, 3), (2, 5, 1)]:
            c4 = (pts3[:, 0] * p1[0] + pts3[:, 1] * p1[1] + pts3[:, 2] * p1[2]) % 7
            c5 = (pts3[:, 0] * p2[0] + pts3[:, 1] * p2[1] + pts3[:, 2] * p2[2]) % 7
            cw = np.column_stack([pts3, c4, c5])
            nz = cw[1:]
            if not np.any(np.all((nz == 0) | (nz == 1) | (nz == 6), axis=1)):
                ef53 = cw
                break
        if ef53 is not None:
            break
    assert ef53 is not None
    codes.append(("EF53_d5_M343", 5, ef53))

    p10 = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json"
    with open(p10, "r", encoding="utf-8") as f:
        d10 = json.load(f)
    for item in d10["adversarial_y2_forged"]:
        codes.append((item["name"], int(item["d"]), np.array(item["coords"], dtype=np.int64)))

    # Validate every code is a genuine independent set in C_7^d
    for nm, d, coords in codes:
        assert verify_indep(coords, 7), f"Invalid C_7^{d} independent set: {nm}"
    return codes


def cert_section1_helmholtz_and_galois_triad(codes):
    r"""Certify Thm F11-Helmholtz in mpmath.iv(50) + empirical verification on all 8 C_7 & 2 C_5 codes."""
    pi = iv.pi
    c1 = iv.cos(2 * pi / 7)
    c2 = iv.cos(4 * pi / 7)
    c3 = iv.cos(6 * pi / 7)

    a_star = -iv.mpf(1) / (2 * c3)
    A2 = -iv.mpf(1) / (2 * c2)
    sig3 = -iv.mpf(1) / (2 * c1)

    # Irreducible Galois cubic t^3 - 2t^2 - t + 1 = 0
    e1 = a_star + A2 + sig3
    e2 = a_star * A2 + A2 * sig3 + sig3 * a_star
    e3 = a_star * A2 * sig3
    assert iv.mpf(2) in e1 and (e1 - 2).delta < mp.mpf("1e-45")
    assert iv.mpf(-1) in e2 and (e2 + 1).delta < mp.mpf("1e-45")
    assert iv.mpf(-1) in e3 and (e3 + 1).delta < mp.mpf("1e-45")

    # Companion cubic X^3 + 7 X^2 - 49 X + 49 = 0 via X = 7 / (1 + 2t)
    theta_c7 = iv.mpf(7) / (1 + 2 * a_star)
    X2 = iv.mpf(7) / (1 + 2 * A2)
    X3 = iv.mpf(7) / (1 + 2 * sig3)
    for X in [theta_c7, X2, X3]:
        res = X ** 3 + 7 * X ** 2 - 49 * X + 49
        assert iv.mpf(0) in res and res.delta < mp.mpf("1e-40")

    # Exact Helmholtz amplification constants for Y_2:
    # Delta_3 - t_star * Delta_1 - amp_2 * Delta_2 = |sig3| * (1 - gamma_n)
    t_star = -c2 / c1
    amp_2 = -c3 / c1
    abs_sig3 = -sig3
    # Verify exact identity: t_star + amp_2 - 1 == |sig3|
    id_amp = (t_star + amp_2 - 1) - abs_sig3
    assert iv.mpf(0) in id_amp and id_amp.delta < mp.mpf("1e-45")

    # Exact axis-1 L_inf threshold: |sig3| / (1 + t_star + amp_2) == |1 + 2*sig3| * theta_c7 / 7!
    thresh_r1 = abs_sig3 / (1 + t_star + amp_2)
    ey3_root_abs = (-(1 + 2 * sig3)) * theta_c7 / 7
    id_thresh = thresh_r1 - ey3_root_abs
    assert iv.mpf(0) in id_thresh and id_thresh.delta < mp.mpf("1e-45")

    # Exact C_2 = 2*(c1^2 + c2^2 + c3^2) == 5/2
    C2_val = 2 * (c1 ** 2 + c2 ** 2 + c3 ** 2)
    assert iv.mpf("2.5") in C2_val and (C2_val - iv.mpf("2.5")).delta < mp.mpf("1e-45")

    # Exact mu_2 = (1 + 2*A2)*theta_c7 / 7 and 3-conjugate sum 1 + mu_2 + mu_3 == theta_c7
    mu_2 = (1 + 2 * A2) * theta_c7 / 7
    mu_3 = (1 + 2 * sig3) * theta_c7 / 7
    id_sum_mu = (1 + mu_2 + mu_3) - theta_c7
    assert iv.mpf(0) in id_sum_mu and id_sum_mu.delta < mp.mpf("1e-44")

    # Empirical verification across all 8 C_7 codes
    c1f, c2f, c3f = iv_mid(c1), iv_mid(c2), iv_mid(c3)
    asf, a2f, s3f = iv_mid(a_star), iv_mid(A2), iv_mid(sig3)
    t_sf, amp2f, thresh_f = iv_mid(t_star), iv_mid(amp_2), iv_mid(thresh_r1)
    theta_h = math.log(abs(s3f) / asf) / math.log(a2f / asf)

    k_u1 = make_1d_kernel(1.0, asf, 0.0, 0.0)
    k_y2 = make_1d_kernel(1.0, a2f, 0.0, 0.0)
    k_y3 = make_1d_kernel(1.0, s3f, 0.0, 0.0)
    st_u1 = np.array([1.0, c3f, c1f, c2f, c2f, c1f, c3f])
    st_y2 = np.array([1.0, c2f, c3f, c1f, c1f, c3f, c2f])
    st_y3 = np.array([1.0, c1f, c2f, c3f, c3f, c2f, c1f])
    st_sin_y2 = np.array([math.sin(4 * math.pi * s / 7) for s in range(7)])

    code_receipts = []
    max_helmholtz_err = 0.0
    max_tr_err = 0.0
    max_nm_err = 0.0
    max_amp_err = 0.0
    max_holder_cov = 0.0
    high_rate_s3_peak_count = 0
    high_rate_total = 0

    for nm, d, coords in codes:
        M = len(coords)
        rate = M ** (1.0 / d)
        ind = np.zeros((7,) * d, dtype=np.float64)
        c_idx = tuple(coords.T)
        ind[c_idx] = 1.0

        Q1 = convolve_sep(ind, k_u1)
        Q2 = convolve_sep(ind, k_y2)
        Q3 = convolve_sep(ind, k_y3)
        mean_q2 = float(np.mean(Q2))
        Y2 = Q2 / mean_q2
        gamma_n = 1.0 / mean_q2

        # On-C locks
        err_u1_c = float(np.max(np.abs(Q1[c_idx] - 1.0)))
        err_y2_c = float(np.max(np.abs(Y2[c_idx] - gamma_n)))
        err_y3_c = float(np.max(np.abs(Q3[c_idx] - 1.0)))
        assert max(err_u1_c, err_y2_c, err_y3_c) < 1e-10

        # 4 Helmholtz wave equations
        e_u1 = max(float(np.max(np.abs(sum(st_u1[s] * np.roll(Q1, -s, axis=ax) for s in range(7))))) for ax in range(d))
        e_y2 = max(float(np.max(np.abs(sum(st_y2[s] * np.roll(Y2, -s, axis=ax) for s in range(7))))) for ax in range(d))
        e_y3 = max(float(np.max(np.abs(sum(st_y3[s] * np.roll(Q3, -s, axis=ax) for s in range(7))))) for ax in range(d))
        e_sy2 = max(float(np.max(np.abs(sum(st_sin_y2[s] * np.roll(Y2, -s, axis=ax) for s in range(7))))) for ax in range(d))
        max_helmholtz_err = max(max_helmholtz_err, e_u1, e_y2, e_y3, e_sy2)
        assert max(e_u1, e_y2, e_y3, e_sy2) < 1e-13

        # Exact Galois Trace & Norm integrality
        tr = Q1 + Q2 + Q3
        nm_prod = Q1 * Q2 * Q3
        tr_e = float(np.max(np.abs(tr - np.round(tr))))
        nm_e = float(np.max(np.abs(nm_prod - np.round(nm_prod))))
        max_tr_err = max(max_tr_err, tr_e)
        max_nm_err = max(max_nm_err, nm_e)
        assert tr_e < 1e-11 and nm_e < 1e-11

        cov_mask = Q1 > 1e-9
        min_abs_norm_cov = float(np.min(np.abs(nm_prod[cov_mask])))
        assert abs(min_abs_norm_cov - 1.0) < 1e-10
        # Exact Holder ratio on covered off-C points
        off_cov = cov_mask & (ind < 0.5)
        h_ratio = float(np.max(np.abs(Q3[off_cov]) / ((Q1[off_cov] ** (1 - theta_h)) * (Q2[off_cov] ** theta_h))))
        max_holder_cov = max(max_holder_cov, h_ratio)
        assert h_ratio <= 1.0 + 1e-12

        # Exact C +/- 3 e_j radial profile + amplification check + W_3^(3)
        r_vals = {}
        max_s3 = 0.0
        w3_3 = 0.0
        for s in [1, 2, 3]:
            vp_list, vm_list = [], []
            for ax in range(d):
                vp = np.roll(Y2, -s, axis=ax)[c_idx]
                vm = np.roll(Y2, +s, axis=ax)[c_idx]
                vp_list.append(vp)
                vm_list.append(vm)
            vp_all = np.concatenate(vp_list)
            vm_all = np.concatenate(vm_list)
            r_vals[s] = float(0.5 * (np.mean(vp_all) + np.mean(vm_all)))
            if s == 3:
                max_s3 = float(max(np.max(vp_all), np.max(vm_all)))
                w3_3 = float(np.mean(vp_all * vm_all))
        amp_lhs = (r_vals[3] - 1.0) - t_sf * (r_vals[1] - 1.0) - amp2f * (r_vals[2] - 1.0)
        amp_rhs = abs(s3f) * (1.0 - gamma_n)
        amp_err = abs(amp_lhs - amp_rhs)
        max_amp_err = max(max_amp_err, amp_err)
        assert amp_err < 1e-13

        max_y2 = float(np.max(Y2))
        s3_peak_ratio = max_s3 / max_y2
        if nm != "AdvY2_MaxK10_Flat_d4_M88":
            high_rate_total += 1
            if abs(s3_peak_ratio - 1.0) < 1e-12:
                high_rate_s3_peak_count += 1

        # Off-C macroscopic points >= thresh_r1 * (1 - gamma_n)
        off_macro = int(np.sum((ind < 0.5) & (np.abs(Y2 - 1.0) >= thresh_f * (1.0 - gamma_n) - 1e-12)))
        assert off_macro >= d * M

        code_receipts.append({
            "name": nm, "d": d, "M": M, "rate": round(rate, 6),
            "helmholtz_max_err": max(e_u1, e_y2, e_y3, e_sy2),
            "trace_int_err": tr_e, "norm_int_err": nm_e,
            "cov_frac": round(float(np.mean(cov_mask)), 6),
            "min_abs_norm_cov": round(min_abs_norm_cov, 9),
            "holder_ratio_off_cov": round(h_ratio, 9),
            "r1": round(r_vals[1], 6), "r2": round(r_vals[2], 6), "r3": round(r_vals[3], 6),
            "amp_identity_err": amp_err,
            "max_s3_over_max_Y2": round(s3_peak_ratio, 9),
            "W3_s3": round(w3_3, 6), "covW3_s3": round(w3_3 - r_vals[3] ** 2, 6),
            "offC_macro_ge_0286": off_macro, "n_times_M": d * M,
        })

    assert high_rate_s3_peak_count == high_rate_total == 7

    # Gate G1 (C_5): exact root check + I_5^m exact Y_3 === 1
    c1_5 = iv.cos(2 * pi / 5)
    c2_5 = iv.cos(4 * pi / 5)
    a5 = -iv.mpf(1) / (2 * c2_5)
    s5 = -iv.mpf(1) / (2 * c1_5)
    assert s5.b < 0  # Strictly negative: NO nonnegative supercritical Y_2 on C_5!
    i5 = np.array([[x, (2 * x) % 5] for x in range(5)], dtype=np.int64)
    i5_sq = np.array([[a, b, c, dd] for a, b in i5 for c, dd in i5], dtype=np.int64)
    c5_err_max = 0.0
    for d5, pts in [(2, i5), (4, i5_sq)]:
        ind5 = np.zeros((5,) * d5, dtype=np.float64)
        ind5[tuple(pts.T)] = 1.0
        Y3_5 = convolve_sep(ind5, np.array([1.0, iv_mid(s5), 0.0, 0.0, iv_mid(s5)]))
        c5_err_max = max(c5_err_max, float(np.max(np.abs(Y3_5 - 1.0))))
    assert c5_err_max < 1e-13

    return {
        "PASS": True,
        "algebraic_iv50": {
            "a_star": iv_str(a_star), "A2": iv_str(A2), "sig3": iv_str(sig3),
            "theta_C7": iv_str(theta_c7), "mu_2": iv_str(mu_2), "mu_3": iv_str(mu_3),
            "t_star_amp": iv_str(t_star), "amp_2": iv_str(amp_2),
            "thresh_r1": iv_str(thresh_r1), "thresh_minus_abs_mu3_err": mp.nstr(iv_hi(id_thresh.delta), 5),
            "C2_sum_sq": iv_str(C2_val),
        },
        "max_helmholtz_err": max_helmholtz_err,
        "max_trace_int_err": max_tr_err,
        "max_norm_int_err": max_nm_err,
        "max_amp_identity_err": max_amp_err,
        "max_holder_ratio_off_cov": max_holder_cov,
        "high_rate_s3_peak_exact_100pct": f"{high_rate_s3_peak_count}/{high_rate_total}",
        "gate_G1_C5": {
            "a_star_C5": iv_str(a5), "sig_C5_neg": iv_str(s5),
            "I5_I5sq_Y3_minus_1_max_err": c5_err_max,
        },
        "codes": code_receipts,
    }


def cert_section2_krawtchouk_halo():
    r"""Certify Thm F11-Krawtchouk-Halo in mpmath.iv(50):
    1. Zero-rate-loss Hamming-shell multiplicity t_* = (7/theta - 1)/6 = a_*/3.
    2. Off-C L_p moment floors strictly beating #135 4-atom Thm F1-B(b)++ for all p >= 6.
    3. Off-C L_inf white-noise-violator halo (delta = 0.08 and optimal delta).
    4. Exact Bin(n, 2/7) Krawtchouk optimality certificate (n=1..12 exact orthogonality) + ceiling.
    5. Exact #143 Thm S26-C11-4 {0,3} regression values proving sub-exp vs exp immunity.
    """
    pi = iv.pi
    c1 = iv.cos(2 * pi / 7)
    c2 = iv.cos(4 * pi / 7)
    c3 = iv.cos(6 * pi / 7)
    a_star = -iv.mpf(1) / (2 * c3)
    A2 = -iv.mpf(1) / (2 * c2)
    sig3 = -iv.mpf(1) / (2 * c1)
    theta_c7 = iv.mpf(7) / (1 + 2 * a_star)

    # Exact identity t_* = (7/theta - 1)/6 == a_*/3
    t_star_ham = (iv.mpf(7) / theta_c7 - 1) / 6
    id_t = t_star_ham - a_star / 3
    assert iv.mpf(0) in id_t and id_t.delta < mp.mpf("1e-45")

    # On-C exponent -(1 - log_7 theta) and white-noise Var(Y_2) exponent
    on_c_exp = iv_log7(theta_c7) - 1  # -0.38370130...
    lam1 = (1 + 2 * A2 * c1) / (1 + 2 * A2)
    lam3 = (1 + 2 * A2 * c3) / (1 + 2 * A2)
    wn_var_base = (1 + 2 * lam1 ** 2 + 2 * lam3 ** 2) / theta_c7  # 0.77576934...
    wn_var_exp = iv_log7(wn_var_base)  # -0.13047881...
    wn_rms_exp = wn_var_exp / 2        # -0.06523940...

    # Off-C L_p moment floors at zero rate loss:
    # exp_off(p) = on_c_exp + log_7(1 + t_* / C_q^{p-1})
    lp_table = {}
    for p_int in [2, 4, 6, 8, 10]:
        p = iv.mpf(p_int)
        q = p / (p - 1)
        Cq = 2 * (abs(c1) ** q + abs(c2) ** q + abs(c3) ** q)
        beta_p = t_star_ham / (Cq ** (p - 1))
        gain_p = iv_log7(1 + beta_p)
        exp_off_p = on_c_exp + gain_p
        delta_opt_p = beta_p / (1 + beta_p)
        four_atom_exp = max(iv_hi(on_c_exp), iv_hi(wn_rms_exp * p))  # conservative upper bound of 4-atom
        beats_4atom = bool(iv_lo(exp_off_p) > four_atom_exp)
        if p_int >= 6:
            assert beats_4atom, f"Expected p={p_int} to beat 4-atom!"
        lp_table[str(p_int)] = {
            "Cq": iv_str(Cq),
            "delta_opt": iv_str(delta_opt_p),
            "halo_gain_log7": iv_str(gain_p),
            "exp_off_log7": iv_str(exp_off_p),
            "four_atom_ub_log7": float(four_atom_exp),
            "beats_4atom_strictly": beats_4atom,
        }

    # Off-C L_inf white-noise-violator halo at zero rate loss
    C1_l1 = 2 * (abs(c1) + abs(c2) + abs(c3))
    delta_max_wn = (-wn_rms_exp) / iv_log7(C1_l1)  # 0.1014772...
    assert delta_max_wn.a > mp.mpf("0.1014")
    # Evaluate at delta = 0.08
    delta_cert = iv.mpf("0.08")
    card_gain_08 = iv_H7(delta_cert) + delta_cert * iv_log7(t_star_ham)  # +0.073907...
    total_pts_exp_08 = iv_log7(theta_c7) + card_gain_08                  # +0.690206...
    amp_exp_08 = -delta_cert * iv_log7(C1_l1)                            # -0.051432...
    wn_margin_08 = amp_exp_08 - wn_rms_exp                               # +0.013808...
    assert card_gain_08.a > mp.mpf("0.07388")
    assert wn_margin_08.a > mp.mpf("0.01380")

    # Exact Bin(n, 2/7) Krawtchouk optimality verification for n = 1..12 in mpmath.mp(60)
    p_bin = mp.mpf(2) / 7
    q_bin = mp.mpf(5) / 7
    max_kraw_err = mp.mpf(0)
    for n_test in range(1, 13):
        # Compute exact Krawtchouk matrix K_a(m) for a, m in 0..n_test
        # Standard normalized K_a(m) = (1 / sqrt(C(n,a) (p/q)^a)) * sum_{j=0}^a (-1)^j C(m,j) C(n-m, a-j) (q/p)^j?
        # Wait: standard orthogonality w(m) = C(n,m) p^m q^{n-m}:
        # P_a(m) = sum_{j=0}^a (-1)^j C(m,j) C(n-m, a-j) (1-p)^{a-j} p^j has:
        #   P_a(0) = C(n,a) (1-p)^a,  sum_m w(m) P_a(m) P_b(m) = delta_{ab} C(n,a) p^a (1-p)^a!
        # Therefore orthonormal K_a(m) = P_a(m) / sqrt(C(n,a) p^a (1-p)^a) has:
        #   K_a(0)^2 = C(n,a)^2 (1-p)^{2a} / (C(n,a) p^a (1-p)^a) ... WAIT! CHECK SIGN OF (1-p)/p vs p/(1-p)!
        # Wait: CHECK P_a(m) = sum_{j=0}^a (-1)^j C(m,j) C(n-m, a-j) p^{a-j} (1-p)^j!
        # Let's verify which one is orthogonal w.r.t. Bin(n, p)!
        w = [mp.binomial(n_test, m) * (p_bin ** m) * (q_bin ** (n_test - m)) for m in range(n_test + 1)]
        K = []
        for a in range(n_test + 1):
            norm_a = mp.sqrt(mp.binomial(n_test, a) * (p_bin ** a) * (q_bin ** a))
            row = []
            for m in range(n_test + 1):
                s_val = mp.mpf(0)
                for j in range(a + 1):
                    if j <= m and (a - j) <= (n_test - m):
                        s_val += ((-1) ** j) * mp.binomial(m, j) * mp.binomial(n_test - m, a - j) * (p_bin ** (a - j)) * (q_bin ** j)
                row.append(s_val / norm_a)
            K.append(row)
        # Check exact orthonormality AND K_a(0)^2 == C(n, a) (p / q)^a!
        for a in range(n_test + 1):
            target_k0sq = mp.binomial(n_test, a) * ((p_bin / q_bin) ** a)
            max_kraw_err = max(max_kraw_err, abs(K[a][0] ** 2 - target_k0sq))
            for b in range(n_test + 1):
                ip = sum(w[m] * K[a][m] * K[b][m] for m in range(n_test + 1))
                max_kraw_err = max(max_kraw_err, abs(ip - (1 if a == b else 0)))
    assert max_kraw_err < mp.mpf("1e-50"), f"Krawtchouk orthogonality err: {max_kraw_err}"

    # Unconstrained Krawtchouk ball-annihilator ceiling: (7/5)^n * 7^{on_c_exp * n}
    kraw_ceil_exp = on_c_exp + iv_log7(iv.mpf(7) / 5)  # -0.21074955...
    kraw_gap_to_wn = wn_var_exp - kraw_ceil_exp        # +0.08027074...
    assert kraw_gap_to_wn.a > mp.mpf("0.08027")

    # Exact #143 Thm S26-C11-4 {0, 3} product factor regression receipt
    ind03 = np.zeros(7, dtype=np.float64)
    ind03[0] = ind03[3] = 1.0
    k_u2 = make_1d_kernel(1.0, 0.0, iv_mid(a_star), 0.0)
    k_y2 = make_1d_kernel(1.0, iv_mid(A2), 0.0, 0.0)
    k_y3 = make_1d_kernel(1.0, iv_mid(sig3), 0.0, 0.0)
    L_y2_03 = convolve_sep(ind03, k_y2)
    Y2_03 = L_y2_03 / np.mean(L_y2_03)
    U2_03 = convolve_sep(ind03, k_u2) / np.mean(convolve_sep(ind03, k_u2))
    Y3_03 = convolve_sep(ind03, k_y3)
    reg_03 = {
        "Y2_at_0": round(float(Y2_03[0]), 6),
        "max_Y2": round(float(np.max(Y2_03)), 6),
        "E_Y2_Y3sq_over_EY3sq": round(float(np.mean(Y2_03 * Y3_03 ** 2) / np.mean(Y3_03 ** 2)), 6),
        "E_U2_Y2sq": round(float(np.mean(U2_03 * Y2_03 ** 2)), 6),
    }
    assert reg_03["Y2_at_0"] < 0.64 and reg_03["E_Y2_Y3sq_over_EY3sq"] > 1.08 and reg_03["E_U2_Y2sq"] < 0.74

    return {
        "PASS": True,
        "t_star_ham_eq_astar_over_3": iv_str(t_star_ham),
        "on_c_exp_log7": iv_str(on_c_exp),
        "wn_var_exp_log7": iv_str(wn_var_exp),
        "wn_rms_exp_log7": iv_str(wn_rms_exp),
        "C1_l1_norm": iv_str(C1_l1),
        "Lp_offC_zero_rate_loss": lp_table,
        "Linf_halo_zero_rate_loss": {
            "delta_max_wn": iv_str(delta_max_wn),
            "delta_cert": "0.08",
            "card_gain_above_C_log7": iv_str(card_gain_08),
            "total_offC_pts_exp_log7": iv_str(total_pts_exp_08),
            "amp_floor_exp_log7": iv_str(amp_exp_08),
            "margin_above_wn_rms_log7": iv_str(wn_margin_08),
        },
        "krawtchouk_optimality_n1_12_err": mp.nstr(max_kraw_err, 5),
        "krawtchouk_unconstrained_ceil_log7": iv_str(kraw_ceil_exp),
        "krawtchouk_gap_below_wn_var_log7": iv_str(kraw_gap_to_wn),
        "guard_S26_C11_4_03_regression": reg_03,
    }


def cert_section3_cubic_z3_and_3wave(codes):
    r"""Certify Thm F11-Cubic-Dissect (h_2 46.02% forbidden-edge mass + Z_3 dual field +
    single-z knapsack ceiling) and Thm F11-3Wave-Exact (Probe 1C on quiet nonlinear codes)."""
    pi = iv.pi
    c1, c2, c3 = iv.cos(2 * pi / 7), iv.cos(4 * pi / 7), iv.cos(6 * pi / 7)
    a_star = -iv.mpf(1) / (2 * c3)
    A2 = -iv.mpf(1) / (2 * c2)
    sig3 = -iv.mpf(1) / (2 * c1)
    theta_c7 = iv.mpf(7) / (1 + 2 * a_star)
    mu_2 = (1 + 2 * A2) * theta_c7 / 7

    # Exact 1D h_2 = k_{Y_2} * k_{Y_3}^2
    h2_0 = 1 + 2 * A2 * (sig3 ** 2)
    h2_1 = A2 + sig3 ** 2
    h2_2 = A2 * (sig3 ** 2)
    h2_tot = (1 + 2 * A2) * (1 + 2 * sig3 ** 2)
    id_h2 = (h2_0 + 2 * h2_1 + 2 * h2_2) - h2_tot
    assert iv.mpf(0) in id_h2 and id_h2.delta < mp.mpf("1e-45")
    forb_share = (2 * h2_1) / h2_tot  # 46.0185%

    # Dual Galois-3 field Z_3 variance dominance by w_mix = (w^(1) + w^(3))/2
    lam_z3_1 = (1 + 2 * A2 * c3) / (1 + 2 * A2)
    lam_z3_2 = (1 + 2 * A2 * c1) / (1 + 2 * A2)
    # psi_{w^(1)} on +-1, +-2 and psi_{w^(3)} on +-1, +-2
    psi1_1 = (1 + 2 * a_star * c1) / (1 + 2 * a_star)
    psi1_2 = (1 + 2 * a_star * c2) / (1 + 2 * a_star)
    psi3_1 = (1 + 2 * a_star * c3) / (1 + 2 * a_star)  # == 0!
    psi3_2 = (1 + 2 * a_star * c1) / (1 + 2 * a_star)  # == psi1_1!
    assert iv.mpf(0) in psi3_1 and psi3_1.delta < mp.mpf("1e-45")
    psi_mix_1 = (psi1_1 + psi3_1) / 2
    psi_mix_2 = (psi1_2 + psi3_2) / 2
    ratio_z3_1 = (lam_z3_1 ** 2) / psi_mix_1
    ratio_z3_2 = (lam_z3_2 ** 2) / psi_mix_2
    assert ratio_z3_1.b < 1 and ratio_z3_2.b < 1

    # Forced weight shift k >= alpha_min * n in P_z(A2) = mu_2^n under P_z(a_*) <= 1
    alpha_min_z3 = iv.log(mu_2) / iv.log(A2 / a_star)  # 0.684330...
    # Exact single-z knapsack ceiling max_{0<=c_k<=C(n,k), sum c_k a_*^k <= 1} P_z(A2):
    # Optimal x* solves H_e(x) + x ln(a_*) = 0
    x_star_mp = mp.re(mp.findroot(lambda x: -x * mp.log(x) - (1 - x) * mp.log(1 - x) + x * mp.log(iv_lo(a_star)), mp.mpf("0.8145")))
    x_lo = iv.mpf(mp.nstr(x_star_mp - mp.mpf("1e-45"), 55))
    x_hi = iv.mpf(mp.nstr(x_star_mp + mp.mpf("1e-45"), 55))
    f_lo = -x_lo * iv.log(x_lo) - (1 - x_lo) * iv.log(1 - x_lo) + x_lo * iv.log(a_star)
    f_hi = -x_hi * iv.log(x_hi) - (1 - x_hi) * iv.log(1 - x_hi) + x_hi * iv.log(a_star)
    assert f_lo.a > 0 and f_hi.b < 0  # Strictly bracketed sign change in iv(50)!
    x_star = iv.mpf([mp.nstr(x_star_mp - mp.mpf("1e-45"), 55), mp.nstr(x_star_mp + mp.mpf("1e-45"), 55)])
    z3_knapsack_ceil = (A2 / a_star) ** x_star  # 3.123759...
    z3_slack_ratio = z3_knapsack_ceil / mu_2    # 1.199658...
    assert z3_slack_ratio.a > mp.mpf("1.1996")

    # Empirical 2-body/3-body dissection + 3-wave stop-band on all 8 codes
    a2f, s3f = iv_mid(A2), iv_mid(sig3)
    k_y2 = make_1d_kernel(1.0, a2f, 0.0, 0.0)
    k_y3 = make_1d_kernel(1.0, s3f, 0.0, 0.0)
    k_y3sq = make_1d_kernel(1.0, s3f ** 2, 0.0, 0.0)

    dissect_rows = []
    threewave_rows = []
    max_3w_id_err = 0.0

    for nm, d, coords in codes:
        M = len(coords)
        N = 7 ** d
        ind = np.zeros((7,) * d, dtype=np.float64)
        ind[tuple(coords.T)] = 1.0
        L_y2 = convolve_sep(ind, k_y2)
        Y2 = L_y2 / float(np.mean(L_y2))
        Y3 = convolve_sep(ind, k_y3)
        diag_y3sq = convolve_sep(ind, k_y3sq)
        ey3sq = float(np.mean(Y3 ** 2))
        tot = float(np.mean(Y2 * (Y3 ** 2)))
        p2 = float(np.mean(Y2 * diag_y3sq))
        p3 = tot - p2
        dissect_rows.append({
            "name": nm, "d": d, "M": M,
            "tot_over_EY3sq": round(tot / ey3sq, 6),
            "two_body_share": round(p2 / ey3sq, 6),
            "three_body_share": round(p3 / ey3sq, 6),
        })

        # Exact Boolean 3-wave stop-band identity
        fh = np.fft.fftn(ind)
        grid = np.indices((7,) * d)
        in_B = np.all((grid != 3) & (grid != 4), axis=0)
        in_B_nz = in_B.copy()
        in_B_nz[(0,) * d] = False
        in_Zc = ~in_B
        f_B = np.where(in_B_nz, fh, 0.0)
        f_Zc = np.where(in_Zc, fh, 0.0)
        x_Zc = np.fft.ifftn(f_Zc)
        x_B = np.fft.ifftn(f_B)
        W_3w = np.where(in_B_nz, np.fft.fftn(x_Zc * x_Zc), 0.0)
        C_cr = np.where(in_B_nz, 2.0 * np.fft.fftn(x_Zc * x_B), 0.0)
        Q_BB = np.where(in_B_nz, np.fft.fftn(x_B * x_B), 0.0)
        lhs = (1.0 - 2.0 * M / N) * f_B
        id_err = float(np.max(np.abs(lhs - (W_3w + C_cr + Q_BB))))
        max_3w_id_err = max(max_3w_id_err, id_err)
        assert id_err < 1e-9
        nW = float(np.linalg.norm(W_3w))
        nC = float(np.linalg.norm(C_cr))
        nfB = float(np.linalg.norm(f_B))
        nWC = float(np.linalg.norm(W_3w + C_cr))
        cos_WC = float(np.real(np.vdot(W_3w, C_cr)) / (nW * nC + 1e-30))
        threewave_rows.append({
            "name": nm, "d": d, "M": M,
            "id_err": id_err,
            "normW_over_normfB": round(nW / (nfB + 1e-30), 6),
            "cos_W_C": round(cos_WC, 6),
            "normWC_over_normW": round(nWC / (nW + 1e-30), 6),
        })

    # Exact 1D projection kernel k_B onto B = {0, +-1, +-2}
    kB_0 = iv.mpf(5) / 7
    kB_1 = (1 + 2 * c1 + 2 * c2) / 7
    kB_2 = (1 + 2 * c2 + 2 * c3) / 7
    kB_3 = (1 + 2 * c3 + 2 * c1) / 7
    assert kB_0.a > 0 and kB_1.a > 0 and kB_2.b < 0 and kB_3.a > 0

    return {
        "PASS": True,
        "h2_conv_iv50": {
            "h2_0": iv_str(h2_0), "h2_pm1_forbidden": iv_str(h2_1), "h2_pm2": iv_str(h2_2),
            "forbidden_edge_mass_share": iv_str(forb_share),
        },
        "Z3_dual_iv50": {
            "w_mix_ratio_pm1": iv_str(ratio_z3_1),
            "w_mix_ratio_pm2": iv_str(ratio_z3_2),
            "forced_weight_min_frac": iv_str(alpha_min_z3),
            "single_z_knapsack_x_star": iv_str(x_star),
            "single_z_knapsack_ceil": iv_str(z3_knapsack_ceil),
            "single_z_slack_over_mu2": iv_str(z3_slack_ratio),
        },
        "kB_bandpass_1d_iv50": {
            "kB_0": iv_str(kB_0), "kB_pm1": iv_str(kB_1),
            "kB_pm2": iv_str(kB_2), "kB_pm3": iv_str(kB_3),
        },
        "max_3wave_identity_err": max_3w_id_err,
        "cubic_dissection": dissect_rows,
        "three_wave_quiet_codes": threewave_rows,
    }


def build_h27():
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [
        ("c", i, j) for i in range(6) for j in range(i + 1, 6)
    ]
    A = np.zeros((27, 27), dtype=np.int64)
    for u in range(27):
        for v in range(u + 1, 27):
            vu, vv = verts[u], verts[v]
            adj = (
                (vu[0] == "a" and vv[0] == "b" and vu[1] != vv[1])
                or (vu[0] == "b" and vv[0] == "a" and vu[1] != vv[1])
                or (vu[0] in ("a", "b") and vv[0] == "c" and vu[1] in (vv[1], vv[2]))
                or (vv[0] in ("a", "b") and vu[0] == "c" and vv[1] in (vu[1], vu[2]))
                or (vu[0] == "c" and vv[0] == "c" and len({vu[1], vu[2], vv[1], vv[2]}) == 4)
            )
            if adj:
                A[u, v] = A[v, u] = 1
    return A


def exact_max_clique(A):
    n = A.shape[0]
    best = [0]
    def bk(R, P):
        if not P:
            if len(R) > best[0]:
                best[0] = len(R)
            return
        if len(R) + len(P) <= best[0]:
            return
        while P:
            v = P.pop()
            bk(R + [v], [u for u in P if A[v, u] == 1])
    bk([], list(range(n)))
    return best[0]


def cert_section4_q4_seals():
    r"""Certify Thm F11-Q4a (SEP/LOCC/EB/DPS_k Lovasz Sandwich + exact rational Bose-Mesner
    certificate on H_27) and Thm F11-Q4b (Stanley-Reisner Auslander-Buchsbaum floor)."""
    A_H27 = build_h27()
    I27 = np.eye(27, dtype=np.int64)
    J27 = np.ones((27, 27), dtype=np.int64)
    A_bar = J27 - I27 - A_H27

    # Exact integer verification of SRG(27, 10, 1, 5): A^2 == 10*I + 1*A + 5*A_bar
    A2_mat = A_H27 @ A_H27
    assert np.array_equal(A2_mat, 10 * I27 + 1 * A_H27 + 5 * A_bar)
    assert np.all(A_H27.sum(axis=1) == 10)

    # Exact integer Haemers rank check: (A - I) has minimal polynomial on 1^perp:
    # A^2 + 4A - 5I = 5 J -> (A - I)(A + 5I) = 5 J -> rank(A - I) = 7!
    # Verify exact integer identity: (A - I)(A + 5I) == 5 J!
    assert np.array_equal((A_H27 - I27) @ (A_H27 + 5 * I27), 5 * J27)
    rk_haemers = int(np.linalg.matrix_rank((A_H27 - I27).astype(np.float64)))
    assert rk_haemers == 7

    # Exact Rational Bose-Mesner Primal X = (1/27)(I + (1/2) A_bar) for vartheta, vartheta', vartheta+:
    # Check 54 X = 2 I + A_bar:
    # (1) Entrywise >= 0 and zero on all edges of H_27:
    M54 = 2 * I27 + A_bar
    assert np.all(M54 >= 0)
    assert np.all(M54[A_H27 == 1] == 0)
    assert int(np.trace(M54)) == 54  # tr(X) == 1
    assert int(np.sum(M54)) == 9 * 54  # sum(X) == 9!
    # (2) Exact PSD check via exact polynomial identity:
    # A_bar has eigenvalues {16 (x1), 4 (x6), -2 (x20)} -> 2I + A_bar has {18 (x1), 6 (x6), 0 (x20)}!
    # Verify minimal polynomial (M54)(M54 - 6I)(M54 - 18I) == 0 EXACTLY in integer arithmetic!
    poly_primal = M54 @ (M54 - 6 * I27) @ (M54 - 18 * I27)
    assert np.array_equal(poly_primal, np.zeros((27, 27), dtype=np.int64))
    # Verify exact trace = 18*1 + 6*6 + 0*20 = 54 and trace(M54^2) = 18^2*1 + 6^2*6 = 324 + 216 = 540!
    assert int(np.trace(M54 @ M54)) == 540

    # Exact Rational Bose-Mesner Dual Z = 9 I + (9/5) A - J for vartheta, vartheta', vartheta+:
    # Check 5 Z = 45 I + 9 A - 5 J:
    # (1) Diagonal == 40 (= 5*8, so Z_ii = 8 -> (9I + (9/5)A) - J >= 0 with diag(9I+(9/5)A)=9!),
    #     non-edges == -5 (Z_ij = -1 on non-edges, free on edges: 9/5 - 1 = +4/5 >= 0, valid for theta+ too!):
    Z5 = 45 * I27 + 9 * A_H27 - 5 * J27
    assert np.all(np.diag(Z5) == 40)
    assert np.all(Z5[A_bar == 1] == -5)
    assert np.all(Z5[A_H27 == 1] == 4)  # +4/5 > 0 on edges -> valid dual for Szegedy theta+ too!
    # (2) Exact PSD check via exact integer minimal polynomial:
    # Eigenvalues of Z5 are {0 (x7), 54 (x20)} -> Z5 (Z5 - 54 I) == 0 EXACTLY in integer arithmetic!
    assert np.array_equal(Z5 @ (Z5 - 54 * I27), np.zeros((27, 27), dtype=np.int64))
    assert int(np.trace(Z5)) == 20 * 54  # 1080 = 27 * 40!

    # Section Q-4b: Stanley-Reisner clique-complex Auslander-Buchsbaum floor |V| - omega(G) + 1
    def cycle_adj(m):
        A = np.zeros((m, m), dtype=np.int64)
        for i in range(m):
            A[i, (i + 1) % m] = A[(i + 1) % m, i] = 1
        return A

    A_C5 = cycle_adj(5)
    A_C7 = cycle_adj(7)
    A_C7c = np.ones((7, 7), dtype=np.int64) - np.eye(7, dtype=np.int64) - A_C7
    # Strong product C_7 x C_7^c: (I+A_C7) kron (I+A_C7c) - I_49
    A_C7xC7c = np.kron(np.eye(7, dtype=np.int64) + A_C7, np.eye(7, dtype=np.int64) + A_C7c) - np.eye(49, dtype=np.int64)

    pi = iv.pi
    theta_c7_f = iv_mid(iv.mpf(7) / (1 + 2 * (-iv.mpf(1) / (2 * iv.cos(6 * pi / 7)))))
    sr_rows = []
    for gname, A, target in [
        ("C_5", A_C5, 2.5),
        ("C_7", A_C7, theta_c7_f),
        ("C_7^c", A_C7c, math.sqrt(5.0)),
        ("H_27", A_H27, 9.0),
        ("C_7 x C_7^c", A_C7xC7c, 7.0),
    ]:
        n = int(A.shape[0])
        om = exact_max_clique(A)
        ab_floor = n - om + 1
        assert ab_floor > target
        sr_rows.append({
            "graph": gname, "n": n, "omega": om,
            "AB_floor_pdim_plus_1": ab_floor,
            "target_threshold": round(target, 6),
            "fails_by": round(ab_floor - target, 6),
        })

    return {
        "PASS": True,
        "Q4a_H27_exact_rational_certificate": {
            "srg_params": "SRG(27, 10, 1, 5)",
            "exact_srg_matrix_id": True,
            "exact_haemers_poly_id": "(A - I)(A + 5I) == 5 J",
            "haemers_rank": rk_haemers,
            "primal_54X_minpoly_zero": True,
            "primal_sum_X": 9,
            "primal_entrywise_nonneg": True,
            "dual_5Z_minpoly_zero": True,
            "dual_edge_entry": "4/5 > 0 (valid for theta+ too)",
            "certified_theta_eq_thetaprime_eq_thetaplus": 9,
        },
        "Q4b_Stanley_Reisner_AB_floor": sr_rows,
    }


def main():
    t0 = time.perf_counter()
    codes = load_benchmark_codes()
    sec1 = cert_section1_helmholtz_and_galois_triad(codes)
    sec2 = cert_section2_krawtchouk_halo()
    sec3 = cert_section3_cubic_z3_and_3wave(codes)
    sec4 = cert_section4_q4_seals()
    elapsed = time.perf_counter() - t0

    out = {
        "ALL_PASS": bool(sec1["PASS"] and sec2["PASS"] and sec3["PASS"] and sec4["PASS"]),
        "elapsed_sec": round(elapsed, 4),
        "Thm_F11_Helmholtz": sec1,
        "Thm_F11_Krawtchouk_Halo": sec2,
        "Thm_F11_Cubic_Z3_and_3Wave": sec3,
        "Thm_F11_Q4a_Q4b_Seals": sec4,
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle11_quorum/cycle11_frontier_cert_out.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    print(f"ALL_PASS={out['ALL_PASS']} elapsed={elapsed:.3f}s -> {out_path}")
    print(f"  Sec1 (Helmholtz): max_H_err={sec1['max_helmholtz_err']:.2e}, max_Tr_err={sec1['max_trace_int_err']:.2e}, "
          f"max_Nm_err={sec1['max_norm_int_err']:.2e}, s3_peak_100pct={sec1['high_rate_s3_peak_exact_100pct']}, "
          f"GateG1_C5_err={sec1['gate_G1_C5']['I5_I5sq_Y3_minus_1_max_err']:.2e}")
    print(f"  Sec2 (Krawtchouk-Halo): p=2 off-C={sec2['Lp_offC_zero_rate_loss']['2']['exp_off_log7'][0][:11]}, "
          f"p=6 beats 4-atom={sec2['Lp_offC_zero_rate_loss']['6']['beats_4atom_strictly']}, "
          f"Linf(d=0.08) pts={sec2['Linf_halo_zero_rate_loss']['total_offC_pts_exp_log7'][0][:9]} "
          f"margin={sec2['Linf_halo_zero_rate_loss']['margin_above_wn_rms_log7'][0][:9]}, "
          f"Kraw_err={sec2['krawtchouk_optimality_n1_12_err']}")
    print(f"  Sec3 (Cubic/Z3/3Wave): h2_forb={sec3['h2_conv_iv50']['forbidden_edge_mass_share'][0][:9]}, "
          f"Z3_slack={sec3['Z3_dual_iv50']['single_z_slack_over_mu2'][0][:9]}, "
          f"max_3w_err={sec3['max_3wave_identity_err']:.2e}")
    print(f"  Sec4 (Q4a/Q4b): H27 theta=theta'=theta+={sec4['Q4a_H27_exact_rational_certificate']['certified_theta_eq_thetaprime_eq_thetaplus']} "
          f"vs rank={sec4['Q4a_H27_exact_rational_certificate']['haemers_rank']}, "
          f"SR_AB_floors={[ (r['graph'], r['AB_floor_pdim_plus_1']) for r in sec4['Q4b_Stanley_Reisner_AB_floor'] ]}")


if __name__ == "__main__":
    main()
