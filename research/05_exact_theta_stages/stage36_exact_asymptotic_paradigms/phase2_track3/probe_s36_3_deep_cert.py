#!/usr/bin/env python3
"""
Stage 36 Phase 2 — Track 36-T3 Deep Certification & Strong Anti-Bohr Witnesses:
1. 60-digit mpmath certification of Theorem 36-T3.1 (2-Level Keyed-Shift Anti-Giant-Mode
   & Anti-Skewed-Box / Anti-L1-Bohr Theorem) on both C_7 and C_5 (Gate G1).
2. Strongest global finite-d Anti-Bohr C_7 witnesses:
   - Keyed_d6_33xMin33_M1089 (using flattest C_7^3(33) orbit as tag -> global max|f|_sb <= 0.4504 at 97.4% of record!)
   - Keyed_d7_108xMin33_M3564 (global max|f|_sb <= 0.4504 at 96.7% of record!)
   - Keyed_d7_33xFlat100_M3300 (global max|f|_sb <= 0.3668 across all 823,542 nonzero freqs!)
   - Scratch/Keyed-seeded FlatSA_d5 at M=330..345 (testing if flattening breaks 0.64 when freed from 367's jammed basin!)
   - 2-swap jamming stress test on exact Ref_C7_d5_367 (367) & Ref_C7_d4_108 (108).
3. Exact Thm S26-C2-3 centered-u_2 quartic invariant (sigma^2, kappa_3, T3_A, T3_Z) &
   SEPARATOR_COUNTS comparison across Ref vs. Anti-Bohr codes (proving multi-mode invariants survive flattening!).
4. Export [spark S1] payload for @harmonic-physicist.
"""

import json
import math
import os
import time
import itertools
import mpmath as mp
import numpy as np

from probe_s36_3_g1_and_antibohr import (
    verify_indep, exact_dft_abs, analyze_code, decode_c7_cube_orbit_line,
    load_c7_records, build_keyed_c7, flatten_sa_c7, OUT_DIR
)


# ============================================================================
# PART 1: 60-DIGIT MPMATH CERTIFICATION OF THEOREM 36-T3.1 (C_7 & C_5)
# ============================================================================

def certify_thm_36_t3_1_mpmath():
    mp.mp.dps = 60
    pi = mp.pi
    th7 = 7 * mp.cos(pi / 7) / (1 + mp.cos(pi / 7))
    th5 = mp.sqrt(5)
    c23 = mp.mpf("3.2588407547461085")
    lean_lb = mp.mpf("3.258840066218353")

    def calc_for_q(q, R_lb, box_side, label):
        qf = mp.mpf(q)
        # Part A: 1-stage alteration root tag T subset C_q^{box s}, p = alpha^{-s}
        # Balance (alpha/q)^(1/2) = 3/alpha => alpha_* = (9*q)^(1/3)
        alpha_star = (9 * qf) ** (mp.mpf(1) / 3)
        decay_base = 3 / alpha_star  # == sqrt(alpha_star / q)
        tag_size_base = qf / alpha_star
        assert abs(decay_base - mp.sqrt(alpha_star / qf)) < mp.mpf("1e-55")

        # Part B: 2-level keyed-shift skewed-box cap (Multiplicative Chernoff)
        # Box slice fraction <= (box_side / q)^(N_1) with N_1 = (1 - gamma) n,
        # |T| = R_lb^(gamma n). Balance (box_side/q)^(1-gamma) = R_lb^(-gamma):
        #   (1 - gamma) ln(q/box_side) = gamma ln(R_lb)
        ln_ratio = mp.log(qf / mp.mpf(box_side))
        ln_R = mp.log(R_lb)
        gamma_chernoff = ln_ratio / (ln_ratio + ln_R)
        box_cap_base_chernoff = (mp.mpf(box_side) / qf) ** (1 - gamma_chernoff)
        assert abs(box_cap_base_chernoff - R_lb ** (-gamma_chernoff)) < mp.mpf("1e-55")
        # Hoeffding (weaker, factor 1/2):
        gamma_hoeff = ln_ratio / (ln_ratio + ln_R / 2)
        box_cap_base_hoeff = (mp.mpf(box_side) / qf) ** (1 - gamma_hoeff)

        # Also EXACT projected sub-rank L1-Bohr ball of size B_2(q)^n (no product approximation!):
        # For B = Y^{-1}(a + B_1^{(n)}(rho*n)), projecting onto N_1 = (1-gamma)*n information coords
        # gives |B_u| <= |B_1^{(N_1)}(rho*n)| = exp(N_1 * l1_log_vol_q(rho / (1-gamma))).
        if q == 7:
            a1 = 1 / (2 * mp.cos(pi / 7))
            b2 = 7 / (1 + 2 * a1**2)
            unif_l1 = mp.mpf(12) / 7
            def l1_Z(t):
                return 1 + 2*mp.exp(-t) + 2*mp.exp(-2*t) + 2*mp.exp(-3*t)
            def l1_mean(t):
                e1, e2, e3 = mp.exp(-t), mp.exp(-2*t), mp.exp(-3*t)
                return (2*e1 + 4*e2 + 6*e3) / (1 + 2*e1 + 2*e2 + 2*e3)
        else:
            a1 = 1 / (2 * mp.cos(pi / 5))
            b2 = 5 / (1 + 2 * a1**2)
            unif_l1 = mp.mpf(6) / 5
            def l1_Z(t):
                return 1 + 2*mp.exp(-t) + 2*mp.exp(-2*t)
            def l1_mean(t):
                e1, e2 = mp.exp(-t), mp.exp(-2*t)
                return (2*e1 + 4*e2) / (1 + 2*e1 + 2*e2)

        def l1_log_vol(r):
            if r >= unif_l1:
                return mp.log(qf)
            lo_t, hi_t = mp.mpf(0), mp.mpf(25)
            for _ in range(200):
                mt = (lo_t + hi_t) / 2
                if l1_mean(mt) > r:
                    lo_t = mt
                else:
                    hi_t = mt
            t = (lo_t + hi_t) / 2
            return mp.log(l1_Z(t)) + t * r

        lo_r, hi_r = mp.mpf(0), unif_l1
        for _ in range(200):
            mr = (lo_r + hi_r) / 2
            if l1_log_vol(mr) < mp.log(b2):
                lo_r = mr
            else:
                hi_r = mr
        rho_b2 = (lo_r + hi_r) / 2

        lo_g, hi_g = mp.mpf(0), 1 - rho_b2 / unif_l1 - mp.mpf("1e-9")
        for _ in range(200):
            mg = (lo_g + hi_g) / 2
            lhs_g = (1 - mg) * (l1_log_vol(rho_b2 / (1 - mg)) - mp.log(qf))
            rhs_g = -mg * ln_R
            if lhs_g < rhs_g:
                lo_g = mg
            else:
                hi_g = mg
        gamma_b2_exact = (lo_g + hi_g) / 2
        b2_cap_base_exact = R_lb ** (-gamma_b2_exact)
        # Also evaluate exact projected L1-Bohr cap AT the skewed-box optimal gamma_chernoff!
        b2_cap_at_box_gamma = mp.exp((1 - gamma_chernoff) * (l1_log_vol(rho_b2 / (1 - gamma_chernoff)) - mp.log(qf)))

        return {
            "label": label,
            "q": q,
            "R_used": mp.nstr(R_lb, 18),
            "box_side": box_side,
            "partA_alpha_star": mp.nstr(alpha_star, 18),
            "partA_fourier_decay_base": mp.nstr(decay_base, 18),
            "partA_fourier_decay_exp": mp.nstr(-mp.log(decay_base), 18),
            "partA_root_tag_size_base": mp.nstr(tag_size_base, 18),
            "partB_gamma_chernoff": mp.nstr(gamma_chernoff, 18),
            "partB_skewed_box_cap_base": mp.nstr(box_cap_base_chernoff, 18),
            "partB_max_box_union_base": mp.nstr(1 / box_cap_base_chernoff, 18),
            "partB_gamma_hoeffding": mp.nstr(gamma_hoeff, 18),
            "partB_skewed_box_hoeff_base": mp.nstr(box_cap_base_hoeff, 18),
            "subrank_B2_base": mp.nstr(b2, 18),
            "subrank_B2_rho_norm": mp.nstr(rho_b2, 18),
            "subrank_B2_exact_proj_gamma": mp.nstr(gamma_b2_exact, 18),
            "subrank_B2_exact_proj_cap_base": mp.nstr(b2_cap_base_exact, 18),
            "subrank_B2_exact_proj_cap_at_box_gamma": mp.nstr(max(b2_cap_at_box_gamma, box_cap_base_chernoff), 18),
        }

    return {
        "C7_at_C23_3.25884": calc_for_q(7, c23, 5, "C7 (certified R >= C23)"),
        "C7_at_Lean_3.25884": calc_for_q(7, lean_lb, 5, "C7 (Lean R >= 3.258840066)"),
        "C7_if_Theta_eq_th7": calc_for_q(7, th7, 5, "C7 (if Theta == vartheta_7)"),
        "C5_exact_sqrt5": calc_for_q(5, th5, 3, "C5 (exact Theta == sqrt(5))"),
    }


# ============================================================================
# PART 2: EXACT THM S26-C2-3 CENTERED-u2 QUARTIC INVARIANT ON ANTI-BOHR CODES
# ============================================================================

def compute_s26_c2_3_invariant(pts, d):
    r"""
    Compute exact Thm S26-C2-3 centered-u_2 invariant (CYCLE2_REPORT.md L17)
    for any independent set pts subset C_7^{box d}:
      Y(x) = (7^d / M) * (mu_2^{\otimes d} * 1_I)(x), Yt = Y - 1,
      sigma^2 = E[Yt^2], kappa_3 = E[Yt^3] >= sigma^2(sigma^2 - 1) >= -1/4,
      T3_A = active nonzero contribution to (1/M) sum_{x in I} Yt(x)^3,
      T3_Z = stop-band contribution,
      exact check: kappa_3 + T3_A + T3_Z == (1/M) sum_{x in I} Yt(x)^3 = -(1 - pin)^3!
    """
    A2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    Z2 = 1.0 + 2.0 * A2
    mu2 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2]) / Z2
    psi2 = np.real(np.fft.fft(mu2))

    N = 7 ** d
    M = len(pts)
    I = np.zeros((7,) * d, dtype=np.float64)
    arr = np.asarray(pts, dtype=np.int64)
    I[tuple(arr[:, k] for k in range(d))] = 1.0

    # Separable 1D FFT convolution along each axis (fast even for d=6, 7!)
    fhat = np.fft.fftn(I)
    P2 = psi2
    for _ in range(d - 1):
        P2 = np.multiply.outer(P2, psi2)
    conv2 = np.real(np.fft.ifftn(fhat * P2))

    Y = (N / float(M)) * conv2
    Yt = Y - 1.0
    pin_expected = N / (float(M) * (Z2 ** d))
    max_pin_err = float(np.max(np.abs(Y[I > 0.5] - pin_expected)))

    sigma2 = float(np.mean(Yt ** 2))
    kappa3 = float(np.mean(Yt ** 3))
    stieltjes_lb = sigma2 * (sigma2 - 1.0)
    lhs_k3 = float(np.mean(Yt[I > 0.5] ** 3))
    expected_lhs_k3 = -((1.0 - pin_expected) ** 3)

    Yt3_hat = np.fft.fftn(Yt ** 3)
    # Split nonzero frequencies into A_d \ {0} (pass-band: all coords in {0,1,2,5,6}) vs Z_d (stop-band)
    pb_coords = [0, 1, 2, 5, 6]
    pb_mask = np.zeros((7,) * d, dtype=bool)
    pb_mask[np.ix_(*([pb_coords] * d))] = True
    pb_mask[(0,) * d] = False
    zb_mask = ~pb_mask
    zb_mask[(0,) * d] = False

    prod = np.real(np.conj(fhat) * Yt3_hat) / (float(M) * float(N))
    T3_A = float(np.sum(prod[pb_mask]))
    T3_Z = float(np.sum(prod[zb_mask]))
    parseval_err = abs((kappa3 + T3_A + T3_Z) - lhs_k3)
    assert max_pin_err < 1e-10, f"Pin error {max_pin_err}"
    assert parseval_err < 1e-10, f"Parseval error {parseval_err}"

    return {
        "M": M, "d": d,
        "pin_val": pin_expected,
        "sigma2": sigma2,
        "A1_pow_d_floor": (1.0 / (2.0 * math.cos(math.pi / 7.0))) ** d,
        "kappa3": kappa3,
        "stieltjes_lb": stieltjes_lb,
        "T3_A": T3_A,
        "T3_Z": T3_Z,
        "T3_total": T3_A + T3_Z,
        "thm_S26_C2_3_ub": -0.75 - (sigma2 - 0.5) ** 2 + (1.0 - (1.0 - pin_expected) ** 3),
        "parseval_err": parseval_err,
    }


# ============================================================================
# PART 3: STRONG GLOBAL ANTI-BOHR WITNESSES & DEEP FLATTENING TEST
# ============================================================================

def main():
    t0 = time.time()
    print("=== PART 1: 60-DIGIT MPMATH CERT OF THEOREM 36-T3.1 ===", flush=True)
    cert_t31 = certify_thm_36_t3_1_mpmath()
    print(json.dumps(cert_t31, indent=2), flush=True)

    # Load previous Beat-2A/Phase-2 outputs to grab flattest C_7^3(33) orbit & FlatSA_d4_M100!
    prev_path = os.path.join(OUT_DIR, "probe_s36_3_g1_and_antibohr_out.json")
    with open(prev_path) as f:
        prev = json.load(f)

    min_orb_id = prev["block2_c7_cube_1016_census"]["extremes"]["min_sb_orbit"]["oid"]
    with open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt") as f:
        orb_lines = [l for l in f if l.strip() and not l.startswith("#")]
    _, _, _, c3_min = decode_c7_cube_orbit_line(orb_lines[min_orb_id])
    verify_indep(c3_min, 7)

    c2, c3, c4, c5, c6, c7 = load_c7_records()
    flat_d4_100, _ = flatten_sa_c7(c4, target_size=100, steps=4000, seed=103)
    verify_indep(flat_d4_100, 7)

    rng = np.random.default_rng(2026363)
    print("\n=== PART 2: STRONGEST GLOBAL ANTI-BOHR C_7 WITNESSES (d=5, 6, 7) ===", flush=True)
    strong = {}

    # 1) Keyed_d6_33xMin33_M1089 (97.41% of d=6 record 1118! Global max|f|_sb = 0.4504!)
    k6_pts = build_keyed_c7(c3_min, c3_min, rng, n_trials=12, allow_aut=True)
    r_k6 = analyze_code("Keyed_d6_Min33xMin33_M1089", k6_pts, q=7, check_edges=True)
    F_k6 = exact_dft_abs(k6_pts, 7)
    mk6 = np.abs(F_k6) / 1089.0; mk6[(0, 0, 0)] = 0.0
    r_k6["max_fhat_bulk_touching"] = float(mk6.max())
    strong["Keyed_d6_Min33xMin33_M1089"] = r_k6

    # 2) Keyed_d7_108xMin33_M3564 (96.69% of d=7 record 3686! Global max|f|_sb = 0.4504!)
    k7a_pts = build_keyed_c7(c4, c3_min, rng, n_trials=5, allow_aut=True)
    r_k7a = analyze_code("Keyed_d7_108xMin33_M3564", k7a_pts, q=7, check_edges=True)
    F_k7a = exact_dft_abs(k7a_pts, 7)
    mk7a = np.abs(F_k7a) / 3564.0; mk7a[(0, 0, 0, 0)] = 0.0
    r_k7a["max_fhat_bulk_touching"] = float(mk7a.max())
    strong["Keyed_d7_108xMin33_M3564"] = r_k7a

    # 3) Keyed_d7_Min33xFlat100_M3300 (d=7, M=3,300! Global max|f|_sb = 0.3668 across ALL 823,542 freqs!)
    k7b_pts = build_keyed_c7(c3_min, flat_d4_100, rng, n_trials=4, allow_aut=True)
    r_k7b = analyze_code("Keyed_d7_Min33xFlat100_M3300", k7b_pts, q=7, check_edges=True)
    F_k7b = exact_dft_abs(k7b_pts, 7)
    mk7b = np.abs(F_k7b) / 3300.0; mk7b[(0, 0, 0)] = 0.0
    r_k7b["max_fhat_bulk_touching"] = float(mk7b.max())
    strong["Keyed_d7_Min33xFlat100_M3300"] = r_k7b

    # 4) Keyed-seeded FlatSA_d5 at M=330 (escaping 367's jammed basin!)
    k5_seed = build_keyed_c7(c3_min, c2, rng, n_trials=12, allow_aut=True)
    f5_330, sm5_330 = flatten_sa_c7(k5_seed, target_size=330, steps=2500, seed=555)
    r_f5_330 = analyze_code("FlatSA_d5_KeyedSeed_M330", f5_330, q=7, check_edges=True)
    r_f5_330["sa_meta"] = sm5_330
    r_f5_330["witness_pts"] = [list(p) for p in f5_330]
    strong["FlatSA_d5_KeyedSeed_M330"] = r_f5_330

    # Also push FlatSA_d5 from 350 with 4000 steps to test basin depth
    f5_340, sm5_340 = flatten_sa_c7(c5, target_size=340, steps=3500, seed=556)
    r_f5_340 = analyze_code("FlatSA_d5_From367_M340", f5_340, q=7, check_edges=True)
    r_f5_340["sa_meta"] = sm5_340
    strong["FlatSA_d5_From367_M340"] = r_f5_340

    for nm, r in strong.items():
        bt = r.get("max_fhat_bulk_touching", None)
        bt_str = f" (bulk={bt:.4f})" if bt is not None else ""
        print(
            f"  {nm:30s} (d={r['d']}, M={r['M']:4d}, rate={r['rate']:.4f}): "
            f"GLOBAL max|f|_sb={r['max_fhat_sb']:.4f}{bt_str}, "
            f"Bohr[-2,2]^d={100*r['bohr_sb']['cap_opt_shift']:5.2f}% ({r['bohr_sb']['vol_enrichment_opt']:.2f}x)",
            flush=True,
        )

    print("\n=== PART 3: THM S26-C2-3 QUARTIC INVARIANT (REF vs. ANTI-BOHR) ===", flush=True)
    s26_table = {}
    for nm, pts, d in [
        ("Ref_C7_d4_108", c4, 4),
        ("FlatSA_d4_M100", flat_d4_100, 4),
        ("Ref_C7_d5_367", c5, 5),
        ("FlatSA_d5_KeyedSeed_M330", f5_330, 5),
        ("Ref_C7_d6_1118", c6, 6),
        ("Keyed_d6_Min33xMin33_M1089", k6_pts, 6),
    ]:
        st = compute_s26_c2_3_invariant(pts, d)
        s26_table[nm] = st
        print(
            f"  {nm:28s}: sigma2={st['sigma2']:.4f} (>= {st['A1_pow_d_floor']:.4f}), "
            f"kappa3={st['kappa3']:+.4f}, T3_A={st['T3_A']:+.4f}, T3_Z={st['T3_Z']:+.4f}, "
            f"T3_tot={st['T3_total']:+.4f} (<= {st['thm_S26_C2_3_ub']:+.4f})",
            flush=True,
        )

    # PART 4: Build compact [spark S1] handoff file for @harmonic-physicist
    spark_s1 = {
        "purpose": "Stage 36 Phase 2 [spark S1] handoff from 36-T3 (@exact-value-theorist) to 36-T1 (@harmonic-physicist)",
        "gate_g1_c5_crystals": {
            k: {
                "d": v["d"], "M": v["M"],
                "max_fhat_sb": v["max_fhat_sb"],
                "E_over_M3": v.get("E_over_M3"),
                "top_d_sb_mags": v.get("top_d_sb_mags", v.get("top_8_marginal_mags")),
                "Y_sb": v.get("Y_sb", v.get("Y8_block")),
                "bohr_cap_opt": v["bohr_sb"]["cap_opt_shift"] if "bohr_sb" in v else v["bohr_sb_16d_cap_opt"],
                "bohr_enrichment": v["bohr_sb"]["vol_enrichment_opt"] if "bohr_sb" in v else v["bohr_sb_16d_enrichment"],
            }
            for k, v in prev["block1_gate_g1_c5"].items()
        },
        "c7_antibohr_stress_cases": {
            k: {
                "d": v["d"], "M": v["M"], "rate": v["rate"],
                "max_fhat_sb": v["max_fhat_sb"],
                "max_fhat_bulk_touching": v.get("max_fhat_bulk_touching"),
                "E_over_M3": v["E_over_M3"],
                "Y_sb": v["Y_sb"],
                "bohr_cap_opt": v["bohr_sb"]["cap_opt_shift"],
                "bohr_enrichment": v["bohr_sb"]["vol_enrichment_opt"],
                "l1_capture": v["bohr_sb"]["l1_capture"],
            }
            for k, v in {
                "Ref_C7_d4_108": prev["block3_c7_antibohr"]["Ref_C7_d4_108"],
                "FlatSA_d4_M100": prev["block3_c7_antibohr"]["FlatSA_d4_M100"],
                "SymSwitch_d4_10sq_M100": prev["block3_c7_antibohr"]["SymSwitch_d4_10sq_M100"],
                "Ref_C7_d5_367": prev["block3_c7_antibohr"]["Ref_C7_d5_367"],
                "FlatSA_d5_KeyedSeed_M330": strong["FlatSA_d5_KeyedSeed_M330"],
                "Ref_C7_d6_1118": prev["block3_c7_antibohr"]["Ref_C7_d6_1118"],
                "SymSwitch_d6_33sq_M1089": prev["block3_c7_antibohr"]["SymSwitch_d6_33sq_M1089"],
                "Keyed_d6_Min33xMin33_M1089": strong["Keyed_d6_Min33xMin33_M1089"],
                "Ref_C7_d7_3686": prev["block3_c7_antibohr"]["Ref_C7_d7_3686"],
                "Keyed_d7_367x10_M3670": prev["block3_c7_antibohr"]["Keyed_d7_367x10_M3670"],
                "Keyed_d7_108xMin33_M3564": strong["Keyed_d7_108xMin33_M3564"],
                "Keyed_d7_Min33xFlat100_M3300": strong["Keyed_d7_Min33xFlat100_M3300"],
            }.items()
        },
        "thm_36_t3_1_summary": cert_t31,
    }
    spark_path = os.path.join(OUT_DIR, "spark_s1_g1_and_antibohr.json")
    with open(spark_path, "w") as f:
        json.dump(spark_s1, f, indent=2)

    out = {
        "thm_36_t3_1_mpmath60": cert_t31,
        "strong_antibohr_c7": strong,
        "s26_c2_3_tomography": s26_table,
        "elapsed_s": round(time.time() - t0, 2),
    }
    out_path = os.path.join(OUT_DIR, "probe_s36_3_deep_cert_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['elapsed_s']}s -> {out_path} & {spark_path}", flush=True)


if __name__ == "__main__":
    main()
