r"""
Stage 26 Cycle 16 — Stage 2 Pre-Flight Referee Suite (`cross-field-synth`).
Guards ALL Phase-3 tracks (Option 16-A & Option 16-B1/B2) with 55-digit `mpmath.iv(55)` exact gates!
Constraints: CUDA_VISIBLE_DEVICES="", <= 4T, PYTHONDONTWRITEBYTECODE=1, -B -W error, ZERO shared code.

  Gate 16-1 (Option 16-A): Exact 55-digit `m_3/d` capacity threshold & `(2k+3)^{m_3/d}` (k=1,2,3) 3-AP/k-AP bounds.
  Gate 16-2 (Option 16-B1): Exact Z_7 Galois-doubling S_{013} \cap (-2)^{-1}(S_{013}) = {0, +-3} -> NO3 annihilation
                            + exact EF[5,3]_7 3-AP identity E[Y2(x-u)Y2(x)Y2(x+u)] == mu_2^3!
  Gate 16-3 (Option 16-B2): Exact 55-digit `R_6^* = (7 a_2^3)^{1/4} = 3.30520638` Trap-R325-G10-immune phase transition
                            + ALL 4 random-set p=6 cumulants strictly below crater vartheta(C_7)/7 = 0.47395246!
  Gate 16-4 (Anti-Drift & K16-1): Exact `K16-1` white-noise seal + corridor `[3.258840066218353, 3.317667207395]`.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
OUT_PATH = ROOT / "synth" / "cycle16_quorum" / "cycle16_preflight_suite_out.json"


def gate_16_1_ap_cube_thresholds_iv55() -> dict:
    mp.mp.dps = 70
    mp.iv.dps = 55
    pi_iv = mp.iv.pi
    v7_iv = 7 * mp.iv.cos(pi_iv / 7) / (1 + mp.iv.cos(pi_iv / 7))
    v7c_iv = 7 / v7_iv
    f0_iv = (v7_iv**2) / 7
    # At R_theta = log_7(vartheta(C_7)): R = (1 + m3/d)/(2 + m3/d) => m3/d = (2R - 1)/(1 - R) = log(f0) / log(v7c)!
    m3_d_iv = mp.iv.log(f0_iv) / mp.iv.log(v7c_iv)
    k_bounds = {}
    for k in (1, 2, 3):
        b_iv = (2 * k + 3) ** m3_d_iv
        k_bounds[f"k={k}_base_{2*k+3}"] = {
            "mid": mp.nstr(b_iv.mid, 18),
            "iv": [mp.nstr(b_iv.a, 24), mp.nstr(b_iv.b, 24)],
        }
    # Verify exact check: k=1 -> 2.6528419..., k=2 -> 3.253069..., k=3 -> 3.788401...
    assert mp.mpf("2.652841") < (5**m3_d_iv).a and (5**m3_d_iv).b < mp.mpf("2.652843")
    assert mp.mpf("3.253068") < (7**m3_d_iv).a and (7**m3_d_iv).b < mp.mpf("3.253070")
    assert mp.mpf("3.788400") < (9**m3_d_iv).a and (9**m3_d_iv).b < mp.mpf("3.788402")
    return {
        "passed": True,
        "F0_BASE": mp.nstr(f0_iv.mid, 18),
        "m3_over_d_at_R_theta": mp.nstr(m3_d_iv.mid, 18),
        "k_step_cube_count_bases": k_bounds,
    }


def gate_16_2_galois_doubling_y2_3ap() -> dict:
    # 1. Exhaustive Z_7 check of S_{013} \cap (-2)^{-1}(S_{013}):
    S013 = {0, 1, 3, 4, 6}
    NO3 = {0, 1, 2, 5, 6}
    inter = sorted(x for x in S013 if ((-2 * x) % 7) in S013)
    assert inter == [0, 3, 4]
    imgs_nz = sorted((-2 * x) % 7 for x in inter if x != 0)
    assert imgs_nz == [1, 6] and all(y in NO3 for y in imgs_nz)

    # 2. Exact check on EF[5,3]_7 dual code: ZERO nonzero dual words in {0, 3, 4}^5!
    H_ef = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=np.int64)
    dual_ef = (np.indices((7, 7)).reshape(2, -1).T @ H_ef) % 7
    in_034_nz = [w for w in dual_ef if np.any(w != 0) and np.all((w == 0) | (w == 3) | (w == 4))]
    assert len(in_034_nz) == 0

    # 3. Direct numerical 3-AP correlation check on EF[5,3]_7 via 7^5 FFT identity:
    # E_{x,u}[Y2(x-u)Y2(x)Y2(x+u)] = (1/7^{3n}) sum_xi Y2_hat(xi)^2 Y2_hat(-2xi) == mu_2^3!
    G_ef = np.array([[-1, -2, 1, 0, 0], [-1, -4, 0, 1, 0], [-3, -1, 0, 0, 1]], dtype=np.int64)
    C_ef = (np.indices((7, 7, 7)).reshape(3, -1).T @ G_ef) % 7
    ind = np.zeros((7,) * 5, dtype=np.float64)
    ind[tuple(C_ef.T)] = 1.0
    A2 = float(1 / (2 * mp.cos(3 * mp.pi / 7)))
    k1 = np.array([1.0 + 2.0 * A2 * float(mp.cos(2 * mp.pi * r / 7)) for r in range(7)], dtype=np.float64)
    grids = np.indices((7,) * 5)
    Khat = np.ones((7,) * 5, dtype=np.float64)
    for j in range(5):
        Khat *= k1[grids[j]]
    Y2_hat = np.fft.fftn(ind) * Khat
    mu2 = float(Y2_hat[0, 0, 0, 0, 0].real) / (7.0**5)
    # Index -2*xi mod 7 on every axis:
    idx_m2 = (-2 * grids) % 7
    Y2_hat_m2 = Y2_hat[tuple(idx_m2)]
    e_3ap = float(np.sum((Y2_hat**2) * Y2_hat_m2).real) / (7.0**15)
    rel_err = abs(e_3ap - mu2**3) / (mu2**3)
    assert rel_err < 1e-13, f"EF53 3-AP non-zero deviation: rel_err={rel_err}"

    return {
        "passed": True,
        "S013_inter_m2inv_S013": inter,
        "nz_images_under_m2": imgs_nz,
        "ef53_nz_dual_words_in_034": len(in_034_nz),
        "ef53_E_Y2_3ap_rel_err_vs_mu2_cube": rel_err,
    }


def gate_16_3_p6_crater_vs_all_4_cumulants_iv55() -> dict:
    mp.mp.dps = 70
    mp.iv.dps = 55
    pi_iv = mp.iv.pi
    v7_iv = 7 * mp.iv.cos(pi_iv / 7) / (1 + mp.iv.cos(pi_iv / 7))
    A2_iv = 1 / (2 * mp.iv.cos(3 * pi_iv / 7))
    r_ach_iv = mp.iv.mpf("3.2588407507589744")

    # Random-set (i.i.d. density R/7) cumulant bases for Y2/mu2 - 1:
    # Exact m-th factorial/Poisson cumulant of sum_{c in C} k(u - c) / mu2:
    #   kappa_m(Y2) / mu2^m = |C| * (1 + 2 A2^m)^n / (7^n * (|C| (1 + 2 A2)^n / 7^n)^m)
    #                       = ( (7 / R)^{m-1} * (1 + 2 A2^m) / (1 + 2 A2)^m )^n
    #                       = ( a_m / R^{m-1} )^n, where a_m = 7^{m-1} (1 + 2 A2^m) / (1 + 2 A2)^m!
    def a_m(m: int) -> mp.iv.mpf:
        return (7 ** (m - 1)) * (1 + 2 * (A2_iv**m)) / ((1 + 2 * A2_iv) ** m)

    a2 = a_m(2)
    a3 = a_m(3)
    a4 = a_m(4)
    a6 = a_m(6)

    # Exact crater-vs-Gaussian crossover R_6^*: R/7 == (a2/R)^3 => R^4 == 7 * a2^3!
    R6_star = (7 * (a2**3)) ** (mp.iv.mpf("0.25"))
    assert r_ach_iv.b < R6_star.a and R6_star.b < v7_iv.a

    # Evaluate ALL 4 random-set p=6 cumulant bases vs crater R/7 at BOTH R = vartheta(C_7) AND R = 3.2588407508!
    def eval_at(R_iv: mp.iv.mpf) -> dict:
        crater = R_iv / 7
        k2_cube = (a2 / R_iv) ** 3
        k2_k4 = (a2 / R_iv) * (a4 / (R_iv**3))
        k3_sq = (a3 / (R_iv**2)) ** 2
        k6 = a6 / (R_iv**5)
        return {
            "crater": float(crater.mid),
            "k2_cube_Gaussian": float(k2_cube.mid),
            "k2_k4": float(k2_k4.mid),
            "k3_sq": float(k3_sq.mid),
            "k6": float(k6.mid),
            "crater_beats_all_4": bool(
                crater.a > k2_cube.b and crater.a > k2_k4.b and crater.a > k3_sq.b and crater.a > k6.b
            ),
            "crater_sub_gaussian": bool(crater.b < k2_cube.a),
        }

    at_v7 = eval_at(v7_iv)
    at_ach = eval_at(r_ach_iv)
    assert at_v7["crater_beats_all_4"] is True
    assert at_ach["crater_sub_gaussian"] is True

    return {
        "passed": True,
        "a2": mp.nstr(a2.mid, 16),
        "R6_star_iv55": [mp.nstr(R6_star.a, 24), mp.nstr(R6_star.b, 24)],
        "R6_star_mid": mp.nstr(R6_star.mid, 16),
        "at_vartheta_C7": at_v7,
        "at_achievable_3_25884075": at_ach,
    }


def gate_16_4_k16_1_and_corridor() -> dict:
    mp.mp.dps = 70
    mp.iv.dps = 55
    pi_iv = mp.iv.pi
    v7_iv = 7 * mp.iv.cos(pi_iv / 7) / (1 + mp.iv.cos(pi_iv / 7))
    A2_iv = 1 / (2 * mp.iv.cos(3 * pi_iv / 7))
    b_wn_A2 = 7 * (1 + 2 * A2_iv**2) / (v7_iv * (1 + 2 * A2_iv) ** 2)
    assert b_wn_A2.b < 1
    assert mp.mpf("3.258840066218353") < v7_iv.a and v7_iv.b < mp.mpf("3.317667207395")
    return {
        "passed": True,
        "b_WN_A2": float(b_wn_A2.mid),
        "K16_1_sealed": True,
        "lean_corridor": ["3.258840066218353", mp.nstr(v7_iv.mid, 18)],
    }


def main() -> None:
    t0 = time.time()
    g1 = gate_16_1_ap_cube_thresholds_iv55()
    g2 = gate_16_2_galois_doubling_y2_3ap()
    g3 = gate_16_3_p6_crater_vs_all_4_cumulants_iv55()
    g4 = gate_16_4_k16_1_and_corridor()
    elapsed = round(time.time() - t0, 3)

    out = {
        "cycle": 16,
        "status": "4/4 ALL_PASS",
        "elapsed_sec": elapsed,
        "gate_16_1_ap_cube_iv55": g1,
        "gate_16_2_galois_y2_3ap": g2,
        "gate_16_3_p6_crater_R6star_iv55": g3,
        "gate_16_4_k16_1_corridor": g4,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"=== Stage 26 Cycle 16 Pre-Flight Referee Suite: 4/4 ALL_PASS in {elapsed:.3f}s ===", flush=True)
    print(f"  [Gate 16-1] m3/d={g1['m3_over_d_at_R_theta']} | k=1,2,3 bases: {g1['k_step_cube_count_bases']['k=1_base_5']['mid']}, {g1['k_step_cube_count_bases']['k=2_base_7']['mid']}, {g1['k_step_cube_count_bases']['k=3_base_9']['mid']}", flush=True)
    print(f"  [Gate 16-2] Galois S013 cap (-2)^-1(S013)={g2['S013_inter_m2inv_S013']} -> {g2['nz_images_under_m2']} in NO3 | EF53 3-AP rel_err={g2['ef53_E_Y2_3ap_rel_err_vs_mu2_cube']:.2e}", flush=True)
    print(f"  [Gate 16-3] R6*={g3['R6_star_mid']} in (3.25884075, 3.31766721) | at_v7 beats all 4={g3['at_vartheta_C7']['crater_beats_all_4']} | at_ach sub-Gaussian={g3['at_achievable_3_25884075']['crater_sub_gaussian']}", flush=True)
    print(f"  [Gate 16-4] K16-1 sealed (b_WN(A2)={g4['b_WN_A2']:.8f} < 1) | corridor={g4['lean_corridor']}", flush=True)


if __name__ == "__main__":
    main()
