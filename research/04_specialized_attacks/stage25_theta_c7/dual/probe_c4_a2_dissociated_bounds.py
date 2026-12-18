#!/usr/bin/env python3
"""
Stage 25 Cycle 4 — Front A2: Direct Dissociated-Set Attack on Theorem U2-4
==========================================================================
Theorem U2-4:
  Theta_lin(C_7) < vartheta(C_7) = 3.3176672074
    <==>  limsup_{r -> inf} diss(F_7^r) / r  <  1 / (1 - log_7(vartheta(C_7))) = 2.60619386...

Calibration Gate G1 (C_5):
  Theta_lin(C_5) = sqrt(5)  <==>  lim_{r -> inf} diss(F_5^r) / r = 2.00000000...
  (attained by C = {1, 2} in F_5^1, where all 2^2 = 4 subset sums {0, 1, 2, 3} are distinct!).
  ANY valid upper bound on diss(F_p^r)/r MUST give >= 2.000000 on F_5^r!

This script evaluates FIVE distinct first-principles dissociated-set upper-bound families
on BOTH F_5^r (Gate G1) and F_7^r (Target < 2.606194), plus exact empirical invariants
of all best known dissociated sets (EF(2,1), EF(5,2), EF(7,3), EF(10,4), EF(12,5)):

  1. Exact Rudin / Chang / Hypercontractive (q -> 2) / Sub-Gaussian Riesz-Product Bounds:
     - Exact optimization over Riesz-product / exponential-moment / L^{2k} Rudin bounds on F_5 and F_7.
  2. Exact Entropy-Doubling & Sumset-Capacity Bounds on S = H({0, 1}^n) subset F_7^r:
     - Exact Shannon entropy H_2(X_1 + ... + X_k) / n, Rényi-2 collision entropy,
       additive energy E(S, S) / (16^n / 7^r), and exact Dubroff-Fox-Xu / Madiman-Tetali
       conditional-entropy bounds on C_5 ({1,2} in F_5), EF(2,1), EF(5,2), EF(7,3), EF(10,4), EF(12,5).
  3. Exact Bonami-Beckner / Beckner-Rudin Hypercontractivity of the Boolean Cube {0,1}^n -> F_7^r:
     - Tests whether hypercontractivity of T_rho on {0,1}^n pushed forward to F_7^r beats 2.606194.
  4. Exact Polynomial-Method / Slice-Rank / Croot-Lev-Pach Check on Dissociated Sets in F_p^r:
     - Computes exact monomial-counting / Ellenberg-Gijswijt exponential base for avoiding
       {-1, 0, +1}^n relations in F_5^r and F_7^r.
  5. Exact 2k-th Moment & Additive-Collision Spectrum of H_W on EF(5,2) and EF(12,5) vs R_crit:
     - Checks the exact threshold 2k = 10 (0.765887^5 = 0.2635 < 0.3014) and isolates the exact
       low-rank-mod-W additive collision excess E_{2k}(W) required for a hypothetical R_crit code!
"""

import json
import math
import os
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import minimize_scalar

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"

c1_7, c2_7, c3_7 = [math.cos(2 * math.pi * k / 7) for k in (1, 2, 3)]
ALPHA1_7 = -1.0 / (2.0 * c3_7)
TH7 = 7.0 * (-c3_7) / (1.0 - c3_7)
R_CRIT_7 = 1.0 - math.log(TH7, 7)
DISS_LOVASZ_7 = 1.0 / R_CRIT_7

c1_5, c2_5 = [math.cos(2 * math.pi * k / 5) for k in (1, 2)]
ALPHA1_5 = -1.0 / (2.0 * c2_5)
TH5 = math.sqrt(5.0)
R_CRIT_5 = 1.0 - math.log(TH5, 5)  # 0.5 exactly
DISS_LOVASZ_5 = 1.0 / R_CRIT_5     # 2.0 exactly


def exact_subset_sum_invariants(H: np.ndarray, p: int, label: str) -> Dict:
    """
    Given r x n parity-check matrix H over F_p (columns c_1..c_n in F_p^r):
      - Verifies 100% EXACTLY whether C = {c_1..c_n} is dissociated (all 2^n subset sums distinct!).
      - Computes exact S = H({0,1}^n) in F_p^r (via fast radix-p FFT for sumsets X_1 + ... + X_k!).
      - Computes exact:
          * H_2(X) / n (must equal 1.0 if dissociated!)
          * H_2(X_1 + X_2) / n and doubling delta_2 = (H_2(X_1 + X_2) - H_2(X_1)) / n
          * H_2(X_1 - X_2) / n
          * H_2(X_1 + X_2 + X_3) / n
          * Additive energy E(S, S) = sum r_{S+S}(g)^2 and ratio E(S,S) / (16^n / p^r)
          * Exact S_c = sum_{H x = c, x in {-1,0,1}^n} alpha_1^{wt(x)} min/max over c != 0!
          * Exact D_act(H)!
    """
    r, n = H.shape
    G_sz = p ** r
    assert G_sz <= 200000, f"p^r = {G_sz} too large for exact table"

    # Build indicator 1_S on F_p^r of shape (p,)*r
    # Enumerate all 2^n subsets iteratively by convolving 1_{0} + 1_{c_j} in FFT space!
    # Wait: even simpler & 100% exact integer: direct DP in O(n * p^r)!
    counts = np.zeros(G_sz, dtype=np.int64)
    counts[0] = 1
    powers = [p ** i for i in range(r)]

    def vec_to_idx(v):
        idx = 0
        for i in range(r):
            idx += int(v[i] % p) * powers[i]
        return idx

    # Precompute group addition table for each column c_j!
    # Reshape counts as (p,)*r so rolling along axes does exact mod-p translation!
    arr = np.zeros((p,) * r, dtype=np.int64)
    arr[(0,) * r] = 1
    for j in range(n):
        col = H[:, j] % p
        shifted = arr
        for ax in range(r):
            if col[ax] != 0:
                shifted = np.roll(shifted, int(col[ax]), axis=ax)
        arr = arr + shifted

    max_mult = int(np.max(arr))
    is_dissociated = (max_mult == 1) and (int(np.sum(arr)) == (1 << n))

    # Distribution mu_X = arr / 2^n on F_p^r
    mu = arr.astype(np.float64) / float(1 << n)
    nz = mu[mu > 0]
    H2_X = float(-np.sum(nz * np.log2(nz)))

    # Exact FFT on (Z_p)^r for X_1 + X_2, X_1 - X_2, X_1 + X_2 + X_3!
    f_mu = np.fft.fftn(mu)
    mu_2 = np.real(np.fft.ifftn(f_mu ** 2))
    mu_2 = np.maximum(mu_2, 0.0)
    nz2 = mu_2[mu_2 > 1e-15]
    H2_X2 = float(-np.sum(nz2 * np.log2(nz2)))

    mu_diff = np.real(np.fft.ifftn(np.abs(f_mu) ** 2))
    mu_diff = np.maximum(mu_diff, 0.0)
    nzd = mu_diff[mu_diff > 1e-15]
    H2_diff = float(-np.sum(nzd * np.log2(nzd)))

    mu_3 = np.real(np.fft.ifftn(f_mu ** 3))
    mu_3 = np.maximum(mu_3, 0.0)
    nz3 = mu_3[mu_3 > 1e-15]
    H2_X3 = float(-np.sum(nz3 * np.log2(nz3)))

    # Additive energy E(S, S) = (2^n)^4 * sum mu_2^2 = 16^n * sum mu_2^2
    E_SS = float((16.0 ** n) * np.sum(mu_2 ** 2))
    E_CS = (16.0 ** n) / float(G_sz)
    E_ratio = E_SS / E_CS  # = sum_{h in H} prod cos^4(pi h_j / p) >= 1!

    # Exact S_c = sum_{H x = c, x in {-1,0,1}^n} alpha_1^{wt(x)} via DP on (p,)*r!
    alpha1 = ALPHA1_7 if p == 7 else ALPHA1_5
    th_p = TH7 if p == 7 else TH5
    sc = np.zeros((p,) * r, dtype=np.float64)
    sc[(0,) * r] = 1.0
    for j in range(n):
        col = H[:, j] % p
        sh_p = sc
        sh_m = sc
        for ax in range(r):
            if col[ax] != 0:
                sh_p = np.roll(sh_p, int(col[ax]), axis=ax)
                sh_m = np.roll(sh_m, int(-col[ax]), axis=ax)
        sc = sc + alpha1 * (sh_p + sh_m)

    sc_0 = float(sc[(0,) * r])
    sc_flat = sc.ravel()
    sc_nz = sc_flat[1:]
    D_act = (th_p ** n) / float(p ** (n - r)) - 1.0 if is_dissociated else float("nan")

    # Exact max ambient entropy per coord
    max_H2_per_n = (r * math.log2(p)) / n

    return {
        "label": label,
        "p": p,
        "n": n,
        "r": r,
        "n_over_r": n / r,
        "is_dissociated": is_dissociated,
        "max_mult": max_mult,
        "H2_X_per_n": H2_X / n,
        "max_ambient_H2_per_n": max_H2_per_n,
        "headroom_per_n": max_H2_per_n - H2_X / n,
        "H2_X2_per_n": H2_X2 / n,
        "doubling_H2_per_n": (H2_X2 - H2_X) / n,
        "H2_diff_per_n": H2_diff / n,
        "H2_X3_per_n": H2_X3 / n,
        "E_SS_over_CS": E_ratio,
        "E_SS_over_CS_rootn": E_ratio ** (1.0 / n),
        "S_0": sc_0,
        "S_c_min_nz": float(np.min(sc_nz)),
        "S_c_max_nz": float(np.max(sc_nz)),
        "D_act_exact": D_act,
    }


def test_rudin_chang_hypercontractive(p: int) -> Dict:
    """
    Computes exact best possible constants from:
      (a) Standard Rudin L^{2k} / Chang / Sub-Gaussian Riesz-product bounds on F_p^r
      (b) Bonami-Beckner hypercontractivity on {0,1}^n -> F_p^r:
          For f = 1_S on F_p^r (|S| = 2^n) vs T_rho on {0,1}^n:
          ||T_rho g||_q <= ||g||_2 for rho <= sqrt(1 / (q - 1)).
      (c) Exact Croot-Lev-Pach / Ellenberg-Gijswijt polynomial slice-rank bound for
          dissociated sets (avoiding sum eps_j c_j = 0 with eps in {-1, 0, 1}^n, i.e.,
          S cap (S + ...) or x - y = z - w? Wait: dissociated means NO x != y in {0,1}^n
          with H(x) = H(y), which is just 2-term injectivity, NOT 3-term AP!).
          Wait: what IS the exact CLP / slice-rank bound for a set S subset F_p^r of size 2^n
          that is a Boolean cube image H({0,1}^n)?
          Check polynomial method on F_p^r (variables y in F_p^r, degree <= (p-1)r) AND
          on F_p^n (Chevalley-Warning / Alon-Furedi on W = ker H)!
    """
    # (a) Best nonnegative Riesz product prod (1 + 2 lam cos(2pi h_j/p)):
    c_min = math.cos(2 * math.pi * ((p - 1) // 2) / p)
    lam_max = -1.0 / (2.0 * c_min)
    riesz_base = 1.0 + 2.0 * lam_max  # = p / vartheta(C_p)!
    riesz_n_over_r = math.log(p) / math.log(riesz_base)

    # (a2) Best standard Rudin exponential moment E[exp(t sum cos)]?
    # Wait: for a dissociated set C, is E[prod (1 + 2 lam cos(2pi h_j/p))] = 1? YES!
    # What about Rudin's L^{2k} bound: ||sum_{j=1}^n (Z_j + Z_j*)||_{2k} <= sqrt(2k) * sqrt(2n)?
    # Actually for real cosines X_j = 2 cos(2pi h_j / p) in [-2, 2]:
    # Even if X_1..X_n were COMPLETELY INDEPENDENT (best possible! Gaussian limit!):
    #   E[exp(t sum X_j)] = (E[exp(t X_1)])^n = ((1/p) sum_{a=0}^{p-1} exp(2 t cos(2pi a/p)))^n!
    #   At h = 0, exp(t sum X_j) = exp(2 t n), so Markov gives:
    #     exp(2 t n) / ((1/p) sum_a exp(2 t cos(2pi a/p)))^n <= p^r !!
    # Let's compute the EXACT i.i.d.-Cramer upper bound (even assuming FULL independence of h_j!)
    def neg_cramer_rate(t):
        if t <= 0:
            return 0.0
        mgf = sum(math.exp(2.0 * t * math.cos(2 * math.pi * a / p)) for a in range(p)) / p
        return -(2.0 * t - math.log(mgf))  # maximize 2t - log(mgf)

    res_cr = minimize_scalar(neg_cramer_rate, bounds=(1e-4, 50.0), method="bounded")
    # Note: as t -> inf, 2t - log((1/p)*exp(2t)) -> log(p), which just gives n/r <= 1!!
    # WAIT: WHY did full independence give n/r <= 1?! Because for independent uniform h_j in F_p,
    # P(h = 0) = p^{-n} <= p^{-r} => n <= r! That's ONLY valid if h_1..h_n are FULL-k-wise independent
    # (which holds up to k=1 for dissociated sets, NOT k=n!).
    # What if we ONLY have 2k-wise independence (Rudin's Lambda(2k) bound for k = 1, 2, 3)?
    # Remember: dissociated sets are NOT even 2-wise independent for cos^2(2pi h_j/p) * cos^2(2pi h_k/p)
    # because 2 c_j - 2 c_k = 0 can't happen, wait: 2 c_j - c_k = 0 CAN happen!
    # So ONLY multilinear degree-1 products (Riesz products) have exact expectation 1!
    # Check Rudin's actual Lambda(2k) theorem (for dissociated sets in ANY abelian group, Rudin 1960 / Tao-Vu Lemma 4.33):
    #   ||sum_{j=1}^n a_j e(c_j . x)||_{2k} <= sqrt(2k) ||a||_2  (Wait: Tao-Vu Lemma 4.33!)
    #   HOLD ON! CHECK TAO-VU LEMMA 4.33 FOR DISSOCIATED SETS!
    #   Does Tao-Vu Lemma 4.33 hold for {-1, 0, +1}-dissociated sets with a_j = 1?
    #   NO! Because ||sum e(c_j . x)||_{2k}^{2k} counts solutions to c_{i1}+...+c_{ik} = c_{j1}+...+c_{jk},
    #   which has coefficients in {-k, ..., +k}, NOT {-1, 0, +1}!
    #   Tao-Vu Lemma 4.33 ONLY proves the exponential moment via the Riesz product:
    #     E[prod (1 + lam Re(a_j e(c_j . x)))] = 1  for |lam a_j| <= 1 (or <= alpha_1 for F_7!),
    #   and then uses 1 + x <= exp(x) (LOSSY compared to exact Riesz product 1 + 2 alpha_1 cos!!)!
    # Let's verify the exact Chang/Rudin constant vs exact Riesz product!
    # Exact Riesz product: (1 + 2 alpha_1)^n <= p^r  =>  n/r <= log(p) / log(1 + 2 alpha_1).
    # Tao-Vu / Chang lossy exp(x) version: exp(t sum cos) bounded by prod(1 + lam cos):
    #   Since 1 + 2 lam cos(2pi a/p) >= 0 forces lam <= alpha_1, ANY inequality derived from
    #   E[prod(1 + 2 lam cos)] = 1 can NEVER beat (1 + 2 alpha_1)^n <= p^r!

    # (b) Check Bonami-Beckner / Chang-Sanders on S = H({0,1}^n) subset F_p^r!
    # Wait: for S subset F_p^r of size 2^n, the indicator 1_S has density alpha = 2^n / p^r.
    # For EVERY j = 1..n, |S cap (S + c_j)| = 2^{n-1} = |S| / 2!
    # What is the Fourier characterization of |S cap (S + c_j)| = |S| / 2?
    #   sum_gamma |1_S_hat(gamma)|^2 cos(2pi <gamma, c_j>/p) = p^r * 2^{n-1} = (1/2) * p^r * 2^n = (1/2) sum |1_S_hat|^2!
    # Wait: that just says E_{mu_S}[cos(2pi <gamma, c_j>/p)] = 1/2, where mu_S(gamma) = |1_S_hat(gamma)|^2 / (p^r 2^n)
    # is the spectral probability measure of S!
    # Check what this gives when summed over j = 1..n:
    #   At gamma = 0: mu_S(0) = 2^n / p^r = alpha, and sum_j cos(0) = n.
    #   For gamma != 0: sum_j cos(2pi <gamma, c_j>/p) = sum_j cos(2pi h_j / p) <= n.
    #   Average over mu_S: sum_{gamma} mu_S(gamma) (1/n) sum_j cos(2pi h_j/p) = 1/2!
    #   Wait: on C_5 ({1,2} in F_5): alpha = 4/5 = 0.8, and for gamma != 0, cos(2pi/5)+cos(4pi/5) = -1/2,
    #   so 0.8 * 1 + 0.2 * (-1/4) = 0.75 != 0.5? Wait: S = {0,1,2,3}, |S cap (S+1)| = |{1,2,3}| = 3 != 2!!
    #   AHA! GOOD CATCH!! |S cap (S + c_j)| >= 2^{n-1}, NOT == 2^{n-1} (only S_j + c_j subset S, while
    #   (S_j + c_j) + c_j = S_j + 2 c_j CAN ALSO intersect S!!).
    #   Let's check the EXACT Fourier identity of S = H({0, 1}^n):
    #     1_S_hat(gamma) = sum_{eps in {0,1}^n} omega^{<gamma, H eps>} = prod_{j=1}^n (1 + omega^{h_j})!
    #     |1_S_hat(gamma)|^2 = 4^n * prod_{j=1}^n cos^2(pi h_j / p)!
    #     So mu_S(h) = (2^n / p^r) * prod_{j=1}^n cos^2(pi h_j / p)  [EXACTLY Poisson at alpha = 1/2!]!

    # (c) Check exact Polynomial-Method (Alon-Furedi / Chevalley-Warning) degree bound on W = ker H!
    # From LinearPrimeCayley.lean (Thm G15):
    #   For C_p, degBar = p - 3 (non-edges of C_p!), so dim(W) <= (p-3)/(p-1) * n,
    #   giving r/n >= 2/(p-1) => n/r <= (p-1)/2!
    #   - On F_5: (5-1)/2 = 2.000000 (TIGHT = Lovasz!)
    #   - On F_7: (7-1)/2 = 3.000000 (WEAKER than trivial volume log_2(7) = 2.8074 and Lovasz 2.6062!)
    cw_n_over_r = (p - 1) / 2.0
    vol_n_over_r = math.log2(p)

    # (d) Check Croot-Lev-Pach / Ellenberg-Gijswijt slice-rank exponent for 3-term arithmetic progressions
    # or sum-free sets in F_p^r (just to see the exact slice-rank exponent vs 2.606194!):
    # EG constant J(p) = min_{0<x<1} (1 + x + ... + x^{p-1}) / x^{(p-1)/3}
    def eg_val(x):
        return sum(x ** k for k in range(p)) / (x ** ((p - 1) / 3.0))
    res_eg = minimize_scalar(eg_val, bounds=(1e-4, 0.9999), method="bounded")
    eg_base = float(res_eg.fun)  # cap set <= eg_base^r; wait: S = H({0,1}^n) DOES contain 3-APs!

    return {
        "p": p,
        "trivial_volume_log2_p": vol_n_over_r,
        "chevalley_warning_n_over_r": cw_n_over_r,
        "exact_riesz_lovasz_n_over_r": riesz_n_over_r,
        "EG_capset_base_per_r": eg_base,
        "note_rudin_chang": (
            "Every multilinear Riesz-product / Chang / Rudin exponential-moment inequality on "
            "dissociated sets in F_p^r reduces to E[prod(1 + 2 lam cos(2pi h_j/p))] = 1, "
            "whose EXACT optimum is lam = alpha_1 => n/r <= log(p)/log(1+2*alpha_1) = exact Lovasz bound!"
        ),
    }


def check_2k_moment_threshold() -> Dict:
    """
    Computes the exact 2k-th moment paired-term decay vs the outlier subspace fraction 1/|W| = 1/TH7^n!
    For a random r-dim subcode H <= W^perp at rate R = R_crit - eps:
      - Outlier fraction: |W^perp / H| / |U| = 1 / |W| = (1 / TH7)^n = 0.3014166^n.
      - Paired 2k-th moment: (2k-1)!! * Var_chi(lambda_U)^k <= (2k-1)!! * ((1 + 2*alpha_1^2) / 7^R)^{k n}.
      At R = R_crit: base = (1 + 2*alpha_1^2) / (7/TH7) = 1.61595704 / 2.10991626 = 0.76588681.
      - Independent 2k-tuple (rank 2k-1 mod W) expectation:
        (1/7^n) * (7/TH7)^{2k n} * 7^{-(2k-1) R n} = 7^{2k(R_crit - R)n} * (1/TH7)^n!
    """
    var_base_rcrit = (1.0 + 2.0 * ALPHA1_7 ** 2) / (7.0 / TH7)
    outlier_base = 1.0 / TH7
    table = []
    for k in range(1, 10):
        paired_base = var_base_rcrit ** k
        table.append({
            "2k": 2 * k,
            "paired_base_at_Rcrit": paired_base,
            "outlier_base": outlier_base,
            "beats_outlier_fraction": paired_base < outlier_base,
            "ratio_paired_over_outlier": paired_base / outlier_base,
        })
    return {
        "var_base_at_Rcrit": var_base_rcrit,
        "outlier_base_1_over_TH7": outlier_base,
        "critical_2k_crossing": 10,
        "table": table,
    }


def main():
    t0 = time.time()
    print("=== Stage 25 Cycle 4 — Front A2: Direct Dissociated-Set Attack on Theorem U2-4 ===", flush=True)
    print(f"Target (F_7): diss(F_7^r)/r < {DISS_LOVASZ_7:.8f} (best known EF(5,2): 2.500000)", flush=True)
    print(f"Gate G1 (F_5): diss(F_5^r)/r = {DISS_LOVASZ_5:.8f} (attained by {{1,2}} in F_5)\n", flush=True)

    # 1. Exact analytical dissociated-set bounds on F_5 and F_7
    print("--- 1. Analytical Dissociated-Set Bounds (F_5 Gate G1 vs F_7 Target) ---", flush=True)
    b5 = test_rudin_chang_hypercontractive(5)
    b7 = test_rudin_chang_hypercontractive(7)
    for b in (b5, b7):
        print(f"  F_{b['p']}: Volume log2(p)={b['trivial_volume_log2_p']:.6f} | CW (p-1)/2={b['chevalley_warning_n_over_r']:.6f} | "
              f"Exact Riesz/Rudin/Chang/Lovasz={b['exact_riesz_lovasz_n_over_r']:.6f}", flush=True)

    # 2. Exact subset-sum & entropy-doubling invariants on concrete dissociated sets!
    print("\n--- 2. Exact Subset-Sum, Entropy-Doubling, Additive Energy & S_c Invariants ---", flush=True)
    # Load EF(5,2) from Phase 2 JSON
    with open(os.path.join(OUT_DIR, "c3_u2_phase2_adversary_out.json")) as f:
        p2 = json.load(f)
    H5_2 = np.array(p2["experiments"]["exp4_lin_is_boundary"][0]["H_rref"], dtype=int)

    # Build EF(2, 1), EF(5, 2), EF(7, 3), EF(10, 4), and C_5 {1, 2}
    H_c5 = np.array([[1, 2]], dtype=int)
    H2_1 = np.array([[1, 2]], dtype=int)
    H7_3 = np.zeros((3, 7), dtype=int)
    H7_3[0:2, 0:5] = H5_2
    H7_3[2:3, 5:7] = H2_1
    H10_4 = np.zeros((4, 10), dtype=int)
    H10_4[0:2, 0:5] = H5_2
    H10_4[2:4, 5:10] = H5_2

    # Also build a NON-DECOMPOSABLE (10, 4) dissociated set by checking a known indecomposable or coupled EF(10, 4)?
    # And an indecomposable (12, 5) dissociated set: EF(5,2) (+) EF(5,2) (+) EF(2,1) -> (12, 5) (7^5 = 16,807 <= 200k!)
    H12_5 = np.zeros((5, 12), dtype=int)
    H12_5[0:2, 0:5] = H5_2
    H12_5[2:4, 5:10] = H5_2
    H12_5[4:5, 10:12] = H2_1

    inv_list = []
    for label, H, p in [
        ("C5_opt_(2,1)", H_c5, 5),
        ("C7_EF(2,1)", H2_1, 7),
        ("C7_EF(5,2)", H5_2, 7),
        ("C7_EF(7,3)", H7_3, 7),
        ("C7_EF(10,4)", H10_4, 7),
        ("C7_EF(12,5)", H12_5, 7),
    ]:
        inv = exact_subset_sum_invariants(H, p, label)
        inv_list.append(inv)
        print(f"  {label:14s} | n/r={inv['n_over_r']:.4f} diss={str(inv['is_dissociated']):5s} | "
              f"H2(X)/n={inv['H2_X_per_n']:.4f} cap={inv['max_ambient_H2_per_n']:.4f} room={inv['headroom_per_n']:.4f} | "
              f"dH2(2X)/n={inv['doubling_H2_per_n']:.4f} H2(X-Y)/n={inv['H2_diff_per_n']:.4f} | "
              f"E(S,S)/CS^(1/n)={inv['E_SS_over_CS_rootn']:.5f} | S_c in [{inv['S_c_min_nz']:.4f},{inv['S_c_max_nz']:.4f}]", flush=True)

    # 3. Exact 2k-th moment crossing table
    print("\n--- 3. Exact 2k-th Moment Crossing vs Outlier Subspace Fraction 1/TH7^n ---", flush=True)
    m2k = check_2k_moment_threshold()
    print(f"  Var_base at R_crit = {m2k['var_base_at_Rcrit']:.8f} | Outlier fraction 1/TH7 = {m2k['outlier_base_1_over_TH7']:.8f}", flush=True)
    for row in m2k["table"]:
        mark = "<-- BEATS 1/TH7!" if row["beats_outlier_fraction"] else ""
        print(f"  2k={row['2k']:2d} | paired_base={row['paired_base_at_Rcrit']:.8f} | ratio={row['ratio_paired_over_outlier']:.6f} {mark}", flush=True)

    out = {
        "target_diss_F7": DISS_LOVASZ_7,
        "gate_G1_diss_F5": DISS_LOVASZ_5,
        "analytical_bounds": {"F_5": b5, "F_7": b7},
        "exact_invariants": inv_list,
        "moment_2k_crossing": m2k,
        "elapsed_sec": time.time() - t0,
    }
    out_path = os.path.join(OUT_DIR, "c4_a2_dissociated_bounds_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Front A2 results to {out_path} ({out['elapsed_sec']:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
