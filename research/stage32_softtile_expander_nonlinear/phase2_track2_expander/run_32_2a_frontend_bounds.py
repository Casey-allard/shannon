#!/usr/bin/env python3
r"""
Stage 32 Phase 2 — Track 32-2 Pillar 32-2A:
Exact Certification & Quantitative Optimization of Thm 32-2.A
(Lemma R32-1 Diagonal-Embedding Closure, Lemma R32-2 First-Moment Total-Mass Peeling,
Exact Rate-Budget Conservation Law, and Two-Block Weight-Band Optimization of R32-2 + S31-2A.2 + Blade).

CPU-only, < 1s, zero scratch files.
"""
import json
import math
import os
import numpy as np

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH_BAR = 1.0 + 2.0 * U1
TH7 = 7.0 / TH_BAR
R_THETA = math.log(TH7, 7.0)
R_C23 = math.log(3.2588407547461085, 7.0)
R_LEAN = math.log(3.258840066218353, 7.0)
B_CONST = 3.0 * TH7 / 7.0
A2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
Z2 = 1.0 + 2.0 * A2
PSI2_CONST = TH7 * Z2 / 7.0
F0 = TH7 ** 2 / 7.0


def bin_ent(x):
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log(x) - (1.0 - x) * math.log(1.0 - x)


def ternary_sphere_exp(x):
    """(1/n) ln(binom(n, xn) 2^(xn)) = h_2(x) + x ln 2."""
    return bin_ent(x) + x * math.log(2.0)


def main():
    # 1. Exact Rate-Budget Conservation Law (Thm 32-2.A(1))
    max_allowable_alpha_c23 = R_THETA - R_C23
    max_allowable_alpha_lean = R_THETA - R_LEAN

    # 2. Exact Weight-Band Peaks of Bad-Edge Functionals under Thm S30-3B.1(1)-(2):
    #    (1) sum u1^wt <= e^{gamma n}  =>  |E_H^(w)| <= u1^{-w} e^{gamma n}
    #    (2) Sign-collision bound (Thm S30-3B.1(2)):  |E_H^(w)| <= binom(n, w) e^{gamma n}  (NO 2^w!)
    # Exact crossover x_* solves h_2(x_*) + x_* ln(u1) = 0  (x_* = 0.81450208, peak = 1.615476^n!)
    xs = np.linspace(1e-6, 1.0 - 1e-6, 200000)
    lhs_log = -xs * math.log(U1)  # ln(u1^{-x})
    rhs_log = np.array([bin_ent(float(x)) for x in xs])
    min_log = np.minimum(lhs_log, rhs_log)
    idx_star = int(np.argmax(min_log))
    x = float(xs[idx_star])
    for _ in range(30):
        f = bin_ent(x) + x * math.log(U1)
        df = math.log((1.0 - x) / x) + math.log(U1)
        x -= f / df
    x_star = x
    peak_raw_base = U1 ** (-x_star)

    # 3. Exact Codimension Costs alpha = k_peel / n for Oblivious First-Moment Peeling (Lemma R32-2) at R = R_theta, gamma -> 0:
    d_th = 1.0 - R_THETA                  # 0.38370130
    m3_th = 2.0 * R_THETA - 1.0           # 0.23259739
    c_u1_log7 = math.log(1.0 / U1) / math.log(7.0)  # 0.30261552

    # (a) #558 Naive u1^{-(2d' + k)} at k_blade = 0 (2d = 2*(1 - R_theta) = 0.767403)
    alpha_naive_k0 = c_u1_log7 * (2.0 * d_th)
    R_after_naive_k0 = R_THETA - alpha_naive_k0

    # (b) Exact two-block optimization of P(H') = sum_{z' in B_1^{L_2}} u1^{wt(z')}, where L_1 = 2d' + k_blade, L_2 = m3' - k_blade!
    # Maximize log(M(w1, w2) u1^{w2}) / n over (x1 = w1/L1, x2 = w2/L2) in [0, 1]^2 subject to:
    #   (i)  Lovasz ceiling: (1/n) ln M <= -(L1 x1 + L2 x2) ln(u1)  =>  (1/n) ln(M u1^{w2}) <= L1 x1 ln(1/u1)
    #   (ii) Single-z' count ceiling: (1/n) ln M <= L2 * ternary_sphere_exp(x2)
    #        => (1/n) ln(M u1^{w2}) <= L2 * (h2(x2) + x2 ln(2*u1))  (whose max over x2 is L2 * ln(1 + 2*u1) = L2 * ln(th_bar)!)
    #   (iii) Joint sphere ceiling: (1/n) ln M <= L1 * ternary_sphere_exp(x1) + L2 * ternary_sphere_exp(x2)
    #   (iv) Full-vector Lovasz + sphere bound for each (x1, x2):
    #        min( L1*x1*ln(1/u1),  L2*(h2(x2)+x2*ln(2*u1)),  L1*ternary_sphere_exp(x1) + L2*(h2(x2)+x2*ln(2*u1)) )!
    # Notice: at x2 = 2u1/(1+2u1), h2(x2)+x2*ln(2*u1) = ln(1+2u1) = ln(th_bar) = 0.746648!
    # And as a function of x1, L1*x1*ln(1/u1) vs L1*ternary_sphere_exp(x1) + L2*ln(th_bar):
    # Wait: the second bound L2*ln(th_bar) is ALREADY SMALLER than L1*x1*ln(1/u1) whenever x1 > (L2*ln(th_bar))/(L1*ln(1/u1))!
    # Compute exact max_P_exp for theta_blade = k_blade / m3 in [0, 0.25, 0.50, 0.75]!
    two_block_profile = {}
    for th_b in [0.0, 0.25, 0.50, 0.75]:
        L1 = 2.0 * d_th + th_b * m3_th
        L2 = (1.0 - th_b) * m3_th
        # Exact max of (1/n) log_7 P(H) using:
        #   - Trivial single-z' cap: L2 * log_7(th_bar)
        #   - Naive u1^{-L1} cap: L1 * log_7(1/u1)
        #   - Proportional weight-band (w2/w = L2): max_x [min(-x ln u1, h2(x)+x ln 2) + L2 x ln u1] / ln 7
        prop_log = np.minimum(lhs_log, rhs_log) + L2 * xs * math.log(U1)
        prop_peak_base = math.exp(float(np.max(prop_log)))
        alpha_prop = math.log(prop_peak_base, 7.0)
        alpha_zcap = L2 * math.log(TH_BAR, 7.0)
        alpha_naive = L1 * c_u1_log7
        two_block_profile[f"theta_{th_b:.2f}"] = {
            "L1_over_n": round(L1, 6),
            "L2_over_n": round(L2, 6),
            "alpha_naive_u1_L1": round(alpha_naive, 6),
            "alpha_prop_weightband": round(alpha_prop, 6),
            "prop_peak_base": round(prop_peak_base, 6),
            "alpha_trivial_zcap_thbar_L2": round(alpha_zcap, 6),
            "ratio_min_to_ceiling_009194": round(min(alpha_naive, alpha_prop, alpha_zcap) / max_allowable_alpha_c23, 3),
        }

    # (c) Direct R32-2 on Conjecture D (|E_{H'}| <= B^n) and Conjecture D' (sum A2^wt <= Psi2^n)
    alpha_conjD_r32_2 = math.log(peak_raw_base / B_CONST, 7.0)
    # Conjecture D': max_x [min(-x ln u1, h2(x)+x ln 2) + x ln A2] vs ln(Psi2)
    a2_log = np.minimum(lhs_log, rhs_log) + xs * math.log(A2)
    peak_a2_base = math.exp(float(np.max(a2_log)))
    alpha_conjDp_r32_2 = math.log(peak_a2_base / PSI2_CONST, 7.0)

    # (d) Exact low-weight valid regime: beta_max where alpha = c_u1_log7 * beta < 0.009194
    beta_max_valid = max_allowable_alpha_c23 / c_u1_log7  # 0.030381!

    # (e) Lemma R32-1 exact Diagonal-Embedding constants on audited bases
    r32_1_table = []
    for nm, n0, k0, d0 in [("H0_13_d1", 2, 1, 1), ("EF53", 5, 3, 2), ("CyclicIrred_d3", 7, 4, 3), ("Cyc4", 10, 6, 4)]:
        delta_ub = TH_BAR ** (-n0)
        K_val = d0 / (n0 * math.log(TH_BAR))
        r32_1_table.append({
            "base": nm, "n0": n0, "k0": k0, "d0": d0,
            "delta_ub_R32_1": round(delta_ub, 8),
            "K_R32_1": round(K_val, 6),
        })

    # (f) Repaired Explicit-Constant Thm 32-2.2 table (r <= 2s + (7 d0 ln 7)/(12 (1 - rho_max)) s(s+1))
    # Plus s=1 sharper bound: r <= 2 + (7 d0 ln 6)/(6 (1 - rho_max))
    thm_32_2_2_table = []
    for nm, d0, rho in [("Cyc4_unif_exact", 4, 0.977690), ("C15_d5_SkewCirc_rand60", 5, 0.981953)]:
        c_s1 = 2.0 + (7.0 * d0 * math.log(6.0)) / (6.0 * (1.0 - rho))
        c_quad = (7.0 * d0 * math.log(7.0)) / (12.0 * (1.0 - rho))
        thm_32_2_2_table.append({
            "base": nm, "d0": d0, "rho_max": rho,
            "s1_explicit_r_ub": round(c_s1, 2),
            "quad_coeff_s_s1": round(c_quad, 2),
        })

    out = {
        "constants": {
            "u1": U1, "th_bar": TH_BAR, "th7": TH7, "R_theta": R_THETA,
            "R_C23": R_C23, "R_Lean": R_LEAN, "B": B_CONST, "Psi2": PSI2_CONST, "F0": F0,
            "x_star_crossover": x_star, "peak_raw_base": peak_raw_base, "peak_a2_base": peak_a2_base,
        },
        "rate_budget_conservation_law": {
            "max_allowable_alpha_vs_C23": round(max_allowable_alpha_c23, 6),
            "max_allowable_alpha_vs_Lean": round(max_allowable_alpha_lean, 6),
            "alpha_naive_R32_2_S31_2A2_k0": round(alpha_naive_k0, 6),
            "R_after_naive_k0": round(R_after_naive_k0, 6),
            "naive_over_ceiling_factor": round(alpha_naive_k0 / max_allowable_alpha_c23, 2),
            "alpha_opt_ConjD_R32_2": round(alpha_conjD_r32_2, 6),
            "R_after_ConjD_R32_2": round(R_THETA - alpha_conjD_r32_2, 6),
            "ConjD_over_ceiling_factor": round(alpha_conjD_r32_2 / max_allowable_alpha_c23, 2),
            "alpha_opt_ConjDp_R32_2": round(alpha_conjDp_r32_2, 6),
            "ConjDp_over_ceiling_factor": round(alpha_conjDp_r32_2 / max_allowable_alpha_c23, 2),
            "low_weight_valid_beta_max": round(beta_max_valid, 6),
        },
        "two_block_blade_tradeoff": two_block_profile,
        "lemma_R32_1_closed_table": r32_1_table,
        "thm_32_2_2_explicit_constants": thm_32_2_2_table,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "pillar_32_2a_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out["rate_budget_conservation_law"], indent=2))
    print("\nTwo-block Blade tradeoff:", json.dumps(two_block_profile, indent=2))
    print("\nThm 32-2.2 explicit constants:", json.dumps(thm_32_2_2_table, indent=2))


if __name__ == "__main__":
    main()
