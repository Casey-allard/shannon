#!/usr/bin/env python3
"""
Gen 5 Phase B — Probes G5-F1, G5-F2, G5-F3 for `@theorist-fourier`:
  - G5-F1: (a) Verify Thm G16(a)-(b) (sigma_3 weight/n2 floors, sigma_2 odd-n1 count) AND
               Thm G17(a) (k=1 AND k=2 exact derivatives P_S'(alpha_i)=0, P_S''(alpha_i)=0
               for all 3 Galois conjugates i=1,2,3!) on S2..S5, S5_lin, AND exact 7^10 S10!
           (b) Exact bigint v_p(1 + c(W)) histograms on 200 random subspaces each of
               (8,3), (11,4), (13,5), (14,5) (testing Corollary G13b excess frequency!).
  - G5-F2: Test sharpness of Theorem G15 on dense prime circulants:
           (a) G_{19, 7} (p=19, s=7, m=2, Theta_lin <= 19^{2/9} = 1.9234 < 2 <= alpha):
               search/CP-SAT for a 2D subspace of F_{19}^9 avoiding {+-1..+-7}^9 (attaining 19^2=361)!
           (b) G_{11, 3} (p=11, s=3, m=2, Theta_lin <= 11^{2/5} = 2.6085 vs Lovasz theta = 2.4082):
               exact 2D subspace check in F_{11}^5 (attaining 11^2=121)!
  - G5-F3: Full Lee-type (unmerged n1 parity!) linear MacWilliams Delsarte LP at d = 5, 8, 10, 13
           augmented with explicit Thm G16(b) odd-n1 sigma_2 inequality + P_W'(alpha_i)=0 (i=1,2,3):
           test whether continuous relaxation tightens strictly below theta(C_7)^d!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh
sys.path.insert(0, str(Path(__file__).parent))
import probe_gen5_baseline as g5b


PI = math.pi
THETA7 = lh.THETA_C7_EXACT
A_ROOTS = g5b.ALPHA_ROOTS  # [a1=0.554958, a2=2.246980, a3=-0.801938]
G1 = lh.C7_W1
G2 = lh.C7_W2
C_MOD = [2.0 * math.cos(2.0 * PI * r / 7.0) for r in range(7)]
# C_MOD[0]=2, C_MOD[1,6]=1.24698, C_MOD[2,5]=-0.44504, C_MOD[3,4]=-1.80194


# =============================================================================
# Probe G5-F1(a): Exact G16 & G17(a) (k=1, 2 derivatives & 3 conjugates) on S2..S5, S5_lin, S10
# =============================================================================

def verify_g16_g17_small(name: str, S: np.ndarray) -> Dict[str, Any]:
    m, d = S.shape
    ind = lh.indicator_tensor_zn(S, 7)
    p = (np.abs(np.fft.fftn(ind)) ** 2) / (float(7 ** d) * float(m))
    pf = p.ravel()
    grid = np.indices((7,) * d).reshape(d, -1).T

    n0 = np.sum(grid == 0, axis=1)
    n1 = np.sum((grid == 1) | (grid == 6), axis=1)
    n2 = np.sum((grid == 2) | (grid == 5), axis=1)
    n3 = np.sum((grid == 3) | (grid == 4), axis=1)

    # 1. Theorem G16(a) sigma_3 active expectation & max n2, max wt among active nonzero modes
    act_nz = (n3 == 0) & (n0 < d) & (pf > 1e-13)
    w_act = (G1 ** n1) * (G2 ** n2)
    act_mass = float(np.sum(w_act[act_nz] * pf[act_nz]))
    # Exact active probability measure mu_act on A_d \ {0}
    c_sig3 = ((2.0 * math.cos(PI / 7.0) + 1.0) ** n1[act_nz]) * ((11.3448142829) ** n2[act_nz])
    # Exact formula: sigma_3(gamma_1)/gamma_1 = 2.8019377358, sigma_3(gamma_2)/gamma_2 = 11.3448142829!
    a1, a2, a3 = A_ROOTS
    g1_r = [2 * a - a * a for a in A_ROOTS]
    g2_r = [1.0 - g * g for g in g1_r]
    # Check ratios for sigma_3 (a3 = -0.801938):
    r1_s3 = abs(g1_r[2] / g1_r[0])  # 2.801938
    r2_s3 = abs(g2_r[2] / g2_r[0])  # 11.344814
    exp_s3 = float(np.sum((w_act[act_nz] * pf[act_nz] / act_mass) * (r1_s3 ** n1[act_nz]) * (r2_s3 ** n2[act_nz]))) if act_mass > 0 else 0.0
    max_n2_act = int(np.max(n2[act_nz])) if np.any(act_nz) else 0
    max_wt_act = int(np.max((d - n0)[act_nz])) if np.any(act_nz) else 0

    # 2. Theorem G16(b) sigma_2 odd-n1 sum:
    #    (i) Literal G16(b) on A_n (n3==0, n1 odd) — exact for linear / F_7^*-invariant sets!
    odd_n1 = act_nz & ((n1 % 2) == 1)
    s2_odd_lhs = float(np.sum((abs(g1_r[1]) ** n1[odd_n1]) * (abs(g2_r[1]) ** n2[odd_n1]) * pf[odd_n1] / pf[0]))
    rho_d = float(m) / (THETA7 ** d)
    s2_odd_rhs = 1.0 - (0.38404294 ** d) / rho_d
    #    (ii) True Galois-shifted sigma_2 on Z_2 (n2==0, n3 odd) — exact for ALL (linear & nonlinear) S!
    z2_odd_n3 = (n2 == 0) & (n0 < d) & ((n3 % 2) == 1)
    s2_true_lhs = float(np.sum((abs(g1_r[1]) ** n3[z2_odd_n3]) * (abs(g2_r[1]) ** n1[z2_odd_n3]) * pf[z2_odd_n3] / pf[0]))
    #    (iii) True Galois-shifted sigma_3 on Z_3 (n1==0, w!=0) vs (3.493959^d / rho_d) - 1!
    z3_nz = (n1 == 0) & (n0 < d)
    s3_true_lhs = float(np.sum((abs(g1_r[2]) ** n2[z3_nz]) * (abs(g2_r[2]) ** n3[z3_nz]) * pf[z3_nz] / pf[0]))
    s3_true_rhs = (3.4939592074 ** d) / rho_d - 1.0

    # 3. Theorem G17(a): EXACT k=1 and k=2 derivatives of P_S(t) = sum_w prod_j (1 + 2t cos(2pi w_j/7)) p_S(w) == 1
    #    at ALL THREE Galois roots t = a1, a2, a3!
    #    For f(t) = prod_{j=1}^d (1 + t * c_j) where c_j = 2 cos(2pi w_j / 7):
    #    Let z_j(t) = 1 + t * c_j.
    #    f'(t) = sum_j c_j prod_{i!=j} z_i(t)
    #    f''(t) = 2 sum_{j<l} c_j c_l prod_{i!=j,l} z_i(t)
    #    Compute exact P_S'(a_r) and P_S''(a_r) (must be 0 to 1e-12!) AND n_3=1 shell mass!
    c_mat = np.array(C_MOD, dtype=np.float64)[grid]  # (7^d, d)
    deriv_errs = {}
    n3_1_shell_lhs = 0.0
    n3_1_shell_rhs = 0.0
    for ri, a_r in enumerate(A_ROOTS):
        z = 1.0 + a_r * c_mat  # (7^d, d)
        # Careful: z can be 0 when c_j == -1/a_r! Compute elementary symmetric derivatives cleanly via DP over j=0..d-1!
        e0 = np.ones(len(pf), dtype=np.float64)
        e1 = np.zeros(len(pf), dtype=np.float64)
        e2 = np.zeros(len(pf), dtype=np.float64)
        for j in range(d):
            zj = z[:, j]
            cj = c_mat[:, j]
            new_e2 = e2 * zj + 2.0 * e1 * cj
            new_e1 = e1 * zj + e0 * cj
            new_e0 = e0 * zj
            e0, e1, e2 = new_e0, new_e1, new_e2
        p0_val = float(np.sum(e0 * pf))
        p1_val = float(np.sum(e1 * pf))
        p2_val = float(np.sum(e2 * pf))
        deriv_errs[f"s{ri+1}_P"] = abs(p0_val - 1.0)
        deriv_errs[f"s{ri+1}_P1"] = abs(p1_val)
        deriv_errs[f"s{ri+1}_P2"] = abs(p2_val)
        if ri == 0:
            # Theorem G17(a) explicit n_3 == 1 shell mass check:
            # LHS = sum_{n3 == 1} g1^n1 g2^n2 p_S(w) / p_S(0)
            m3_1 = (n3 == 1)
            n3_1_shell_lhs = float(np.sum((G1 ** n1[m3_1]) * (G2 ** n2[m3_1]) * pf[m3_1] / pf[0]))
            act_all = (n3 == 0) & (n0 < d)
            inner = 2.0 * n0[act_all] + 1.5549581320873712 * n1[act_all] - 1.2469796037174672 * n2[act_all]
            n3_1_shell_rhs = a1 * (2.0 * d + float(np.sum((G1 ** n1[act_all]) * (G2 ** n2[act_all]) * inner * pf[act_all] / pf[0])))

    return {
        "name": name, "d": d, "size": m, "rho": rho_d,
        "G16a_max_n2_over_d": max_n2_act / d, "G16a_max_wt_over_d": max_wt_act / d,
        "G16a_exp_s3": exp_s3, "G16a_s3_lb": 3.4939592074 ** d,
        "G16a_true_z3_lhs": s3_true_lhs, "G16a_true_z3_rhs": s3_true_rhs,
        "G16b_odd_lhs": s2_odd_lhs, "G16b_true_z2_odd_n3_lhs": s2_true_lhs, "G16b_odd_rhs": s2_odd_rhs,
        "G17a_n3_1_lhs": n3_1_shell_lhs, "G17a_n3_1_rhs": n3_1_shell_rhs,
        "G17a_n3_1_over_d": n3_1_shell_lhs / d,
        "G17a_shell_err": abs(n3_1_shell_lhs - n3_1_shell_rhs),
        "deriv_errs": deriv_errs,
    }


def verify_g16_g17_s10() -> Dict[str, Any]:
    """Exact verification over ALL 7^10 = 282,475,249 modes of S10 (|S10|=134,753) via rank-K trace!"""
    t0 = time.perf_counter()
    s10 = lh.load_witnesses(verify=False)["S10_blocks"]
    m = s10.size  # 134753
    N5 = 7 ** 5
    pairs = s10.active_pairs
    unique_q = sorted(set(int(q) for _, q in pairs))
    q_to_idx = {q: i for i, q in enumerate(unique_q)}
    K = len(unique_q)

    # Build 5D FFT factors F_A (N5 x K) and F_B (K x N5) so F_hat(w1, w2) = (F_A @ F_B)[w1, w2]!
    f_p_cache = {}
    for p, _ in pairs:
        p = int(p)
        if p not in f_p_cache:
            f_p_cache[p] = np.fft.fftn(lh.indicator_tensor_zn(s10.sg5_19[p], 7)).ravel()
    F_A = np.zeros((N5, K), dtype=np.complex128)
    for p, q in pairs:
        F_A[:, q_to_idx[int(q)]] += f_p_cache[int(p)]
    F_B = np.zeros((K, N5), dtype=np.complex128)
    for idx, q in enumerate(unique_q):
        F_B[idx, :] = np.fft.fftn(lh.indicator_tensor_zn(s10.g5_19[q], 7)).ravel()

    # Exact bilinear trace helper: sum_{w1, w2} f1(w1) f2(w2) |F_hat(w1, w2)|^2 / (7^10 * m)
    # = Re( Tr( (F_A^H diag(f1) F_A) @ (F_B diag(f2) F_B^H)^T ) ) / (7^10 * m)!
    # Check: |sum_k A_{w1,k} B_{k,w2}|^2 = sum_{j,k} A_{w1,j} conj(A_{w1,k}) B_{j,w2} conj(B_{k,w2})
    # Summing over w1, w2: sum_{j,k} (sum_{w1} f1 A_{w1,j} conj(A_{w1,k})) * (sum_{w2} f2 B_{j,w2} conj(B_{k,w2}))
    # = sum_{j,k} G1[j,k] * G2[j,k] where G1 = (F_A.T * f1) @ F_A.conj(), G2 = (F_B * f2) @ F_B.conj().T!
    norm_fac = float(N5 * N5) * float(m)

    def sum_sep(f1: np.ndarray, f2: np.ndarray) -> float:
        G1_m = (F_A.T * f1[None, :]) @ F_A.conj()
        G2_m = (F_B * f2[None, :]) @ F_B.conj().T
        return float(np.real(np.sum(G1_m * G2_m))) / norm_fac

    # Sanity check: sum_{w1,w2} p_S = 1.0!
    ones5 = np.ones(N5, dtype=np.float64)
    tot_p = sum_sep(ones5, ones5)
    assert abs(tot_p - 1.0) < 1e-11, f"S10 Parseval err: {tot_p}"

    grid5 = np.indices((7,) * 5).reshape(5, -1).T
    c_mat5 = np.array(C_MOD, dtype=np.float64)[grid5]
    n0_5 = np.sum(grid5 == 0, axis=1)
    n1_5 = np.sum((grid5 == 1) | (grid5 == 6), axis=1)
    n2_5 = np.sum((grid5 == 2) | (grid5 == 5), axis=1)
    n3_5 = np.sum((grid5 == 3) | (grid5 == 4), axis=1)

    # Exact k=1 and k=2 derivatives of P_S(t) = sum_w f_5(w1; t) f_5(w2; t) p_S(w1, w2) at a1, a2, a3!
    # By Leibniz: P' = <f', f> + <f, f'>; P'' = <f'', f> + 2 <f', f'> + <f, f''>!
    deriv_errs = {}
    for ri, a_r in enumerate(A_ROOTS):
        z = 1.0 + a_r * c_mat5
        e0 = np.ones(N5); e1 = np.zeros(N5); e2 = np.zeros(N5)
        for j in range(5):
            zj, cj = z[:, j], c_mat5[:, j]
            e2, e1, e0 = e2 * zj + 2.0 * e1 * cj, e1 * zj + e0 * cj, e0 * zj
        p0_v = sum_sep(e0, e0)
        p1_v = sum_sep(e1, e0) + sum_sep(e0, e1)
        p2_v = sum_sep(e2, e0) + 2.0 * sum_sep(e1, e1) + sum_sep(e0, e2)
        deriv_errs[f"s{ri+1}_P"] = abs(p0_v - 1.0)
        deriv_errs[f"s{ri+1}_P1"] = abs(p1_v)
        deriv_errs[f"s{ri+1}_P2"] = abs(p2_v)

    # Exact n_3 == 1 shell mass on S10 (divided by p_S(0) = m / 7^10):
    # n_3(w1, w2) == 1 iff (n3_5(w1)==1 & n3_5(w2)==0) OR (n3_5(w1)==0 & n3_5(w2)==1)!
    w_act5 = np.where(n3_5 == 0, (G1 ** n1_5) * (G2 ** n2_5), 0.0)
    w_m31_5 = np.where(n3_5 == 1, (G1 ** n1_5) * (G2 ** n2_5), 0.0)
    p0_10 = float(m) / float(N5 * N5)
    n3_1_lhs = (sum_sep(w_m31_5, w_act5) + sum_sep(w_act5, w_m31_5)) / p0_10

    # Exact sigma_2 odd-n1 sum on S10:
    # n1(w1,w2) odd iff (n1(w1) odd & n1(w2) even) OR (n1(w1) even & n1(w2) odd)!
    g1_r = [2 * a - a * a for a in A_ROOTS]
    g2_r = [1.0 - g * g for g in g1_r]
    s2_w5 = np.where(n3_5 == 0, (abs(g1_r[1]) ** n1_5) * (abs(g2_r[1]) ** n2_5), 0.0)
    s2_odd5 = np.where((n1_5 % 2) == 1, s2_w5, 0.0)
    s2_evn5 = np.where((n1_5 % 2) == 0, s2_w5, 0.0)
    s2_odd_lhs = (sum_sep(s2_odd5, s2_evn5) + sum_sep(s2_evn5, s2_odd5)) / p0_10
    # True Galois-shifted sigma_2 on Z_2 (n2==0, n3 odd) for nonlinear S10:
    s2t_w5 = np.where(n2_5 == 0, (abs(g1_r[1]) ** n3_5) * (abs(g2_r[1]) ** n1_5), 0.0)
    s2t_odd5 = np.where((n3_5 % 2) == 1, s2t_w5, 0.0)
    s2t_evn5 = np.where((n3_5 % 2) == 0, s2t_w5, 0.0)
    s2_true_lhs = (sum_sep(s2t_odd5, s2t_evn5) + sum_sep(s2t_evn5, s2t_odd5)) / p0_10
    rho_10 = float(m) / (THETA7 ** 10)
    s2_odd_rhs = 1.0 - (0.38404294 ** 10) / rho_10

    return {
        "name": "S10 (exact 7^10)", "d": 10, "size": m, "rho": rho_10,
        "G16b_odd_lhs": s2_odd_lhs, "G16b_true_z2_odd_n3_lhs": s2_true_lhs, "G16b_odd_rhs": s2_odd_rhs,
        "G17a_n3_1_lhs": n3_1_lhs, "G17a_n3_1_over_d": n3_1_lhs / 10.0,
        "deriv_errs": deriv_errs,
        "elapsed_s": time.perf_counter() - t0,
    }


def run_vp_histograms(rng: np.random.Generator) -> List[Dict[str, Any]]:
    print("\n=== Probe G5-F1(b): Exact bigint v_p(1 + c(W)) Histograms (200 random subspaces each) ===")
    out = []
    for n, r, n_samp in [(8, 3, 200), (11, 4, 200), (13, 5, 100), (14, 5, 100)]:
        tc = time.perf_counter()
        lb = max(0, 3 * r - n)
        hist: Dict[int, int] = {}
        for _ in range(n_samp):
            P = rng.integers(0, 7, size=(r, n - r), dtype=np.int64)
            W = np.hstack([np.eye(r, dtype=np.int64), P])
            # Vectorized active-vector enumeration over 7^r vectors!
            # For r=5, 7^5=16,807 -> vectorized filter to A_n leaves only ~200 active vectors -> 0.002s!
            coeffs = np.indices((7,) * r).reshape(r, -1).T
            vecs = (coeffs @ W) % 7
            act = vecs[~np.any((vecs == 3) | (vecs == 4), axis=1)]
            n1 = np.sum((act == 1) | (act == 6), axis=1)
            n2 = np.sum((act == 2) | (act == 5), axis=1)
            g1_p = [g5b.pow_za(g5b.G1_ZA, j) for j in range(n + 1)]
            g2_p = [g5b.pow_za(g5b.G2_ZA, j) for j in range(n + 1)]
            # Group by (n1, n2) counts!
            tot = (0, 0, 0)
            uniq, cnts = np.unique(np.column_stack([n1, n2]), axis=0, return_counts=True)
            for (a1, a2), cnt in zip(uniq, cnts):
                tot = g5b.add_za(tot, g5b.scale_za(int(cnt), g5b.mul_za(g1_p[int(a1)], g2_p[int(a2)])))
            vp = g5b.v_p_za(tot)
            assert vp >= lb
            hist[vp] = hist.get(vp, 0) + 1
        n_strict = sum(cnt for v, cnt in hist.items() if v > lb)
        rec = {
            "n": n, "r": r, "lb_3r_minus_n": lb, "n_samp": n_samp,
            "hist": {str(k): v for k, v in sorted(hist.items())},
            "frac_strictly_above_lb": n_strict / n_samp,
            "elapsed_s": time.perf_counter() - tc,
        }
        out.append(rec)
        print(f"  rand({n:2d},{r}) (3r-n={lb}): hist={rec['hist']}, strict>{lb}: {100*rec['frac_strictly_above_lb']:.1f}% ({rec['elapsed_s']:.2f}s)")
    return out


# =============================================================================
# Probe G5-F2: Sharpness of Theorem G15 on G_{19, 7} (n=9, r=2) & G_{11, 3} (n=5, r=2)
# =============================================================================

def run_g5_f2() -> Dict[str, Any]:
    print("\n=== Probe G5-F2: Theorem G15 Sharpness on G_{19,7} (n=9, r=2) & G_{11,3} (n=5, r=2) ===")
    t0 = time.perf_counter()
    results = []
    # For G_{p, s} = Cay(F_p, {+-1..+-s}), a 2D linear independent set W <= F_p^n avoids {0, +-1..+-s}^n \ {0}:
    # i.e., EVERY projective line in W (p+1 lines: (1, 0), (0, 1), (1, c) for c=1..p-1)
    # must have AT LEAST ONE coordinate in {+-(s+1), ..., +-e}!
    for name, p, s, n, r in [("G_{11,3} (n=5,r=2)", 11, 3, 5, 2), ("G_{19,7} (n=9,r=2)", 19, 7, 9, 2)]:
        tc = time.perf_counter()
        e = (p - 1) // 2
        good_vals = set(range(s + 1, p - s))  # {s+1, ..., p-1-s}, size 2*(e-s) = 4!
        good_arr = np.array([1 if x in good_vals else 0 for x in range(p)], dtype=np.int8)
        k = n - r
        pairs_ab = [(0, b) for b in range(1, e + 1)] + [(a, b) for a in range(1, e + 1) for b in range(p)]
        ab_mat = np.array(pairs_ab, dtype=np.int64)
        # Filter pairs not already covered by I_2 pivot columns
        uncov_ab = ab_mat[(good_arr[ab_mat[:, 0]] == 0) & (good_arr[ab_mat[:, 1]] == 0)]

        # Fast vectorized local-search witness finder before CP-SAT (0.3s)!
        wit = None
        st_name = ""
        rng_loc = np.random.default_rng(777 + p)
        best_bad = 10**9
        for restart in range(25):
            P_cur = rng_loc.integers(0, p, size=(r, k), dtype=np.int64)
            vals = (uncov_ab @ P_cur) % p
            bad = int(np.sum(np.all(good_arr[vals] == 0, axis=1)))
            for _ in range(120):
                if bad == 0:
                    break
                improved = False
                for ii in range(r):
                    for jj in range(k):
                        old_v = P_cur[ii, jj]
                        best_val, best_b = old_v, bad
                        for cand in range(p):
                            if cand == old_v: continue
                            P_cur[ii, jj] = cand
                            v2 = (uncov_ab @ P_cur) % p
                            b2 = int(np.sum(np.all(good_arr[v2] == 0, axis=1)))
                            if b2 < best_b:
                                best_b, best_val = b2, cand
                        P_cur[ii, jj] = best_val
                        if best_b < bad:
                            bad = best_b
                            improved = True
                            if bad == 0:
                                break
                    if bad == 0:
                        break
                if not improved:
                    break
            if bad < best_bad:
                best_bad = bad
            if bad == 0:
                W_sol = np.hstack([np.eye(r, dtype=np.int64), P_cur])
                for a in range(p):
                    for b in range(p):
                        if (a, b) == (0, 0): continue
                        v = (a * W_sol[0] + b * W_sol[1]) % p
                        assert any(int(x) in good_vals for x in v), "Witness failed!"
                wit = W_sol.tolist()
                st_name = "FEASIBLE_LOCALSEARCH"
                break

        if wit is None:
            mod = cp_model.CpModel()
            P = [[mod.NewIntVar(0, p - 1, f"p_{i}_{j}") for j in range(k)] for i in range(r)]
            for j in range(k):
                mod.Add(P[0][j] <= e)
                if j > 0:
                    mod.Add(P[0][j - 1] <= P[0][j])
            for li, (c0, c1) in enumerate(uncov_ab.tolist()):
                b_list = []
                for j in range(k):
                    vj = mod.NewIntVar(0, p - 1, f"v_{li}_{j}")
                    q = mod.NewIntVar(0, p * p, f"q_{li}_{j}")
                    mod.Add(c0 * P[0][j] + c1 * P[1][j] == p * q + vj)
                    b = mod.NewBoolVar(f"b_{li}_{j}")
                    mod.AddAllowedAssignments([vj, b], [(x, 1 if x in good_vals else 0) for x in range(p)])
                    b_list.append(b)
                mod.Add(sum(b_list) >= 1)
            sol = cp_model.CpSolver()
            sol.parameters.num_search_workers = 1
            sol.parameters.max_time_in_seconds = 10.0
            st = sol.Solve(mod)
            st_name = sol.StatusName(st)
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                P_sol = np.array([[sol.Value(P[i][j]) for j in range(k)] for i in range(r)], dtype=np.int64)
                W_sol = np.hstack([np.eye(r, dtype=np.int64), P_sol])
                for a in range(p):
                    for b in range(p):
                        if (a, b) == (0, 0): continue
                        v = (a * W_sol[0] + b * W_sol[1]) % p
                        assert any(int(x) in good_vals for x in v), "Witness failed!"
                wit = W_sol.tolist()
        dt = time.perf_counter() - tc
        # Exact Lovasz theta of G_{p, s} via 1D circulant LP
        eigs = [sum(2 * math.cos(2 * PI * a * w / p) for a in range(1, s + 1)) for w in range(p)]
        # Exact Lovasz SDP for G_{p,s} is a tiny s-variable LP: max 1 + 2 sum_{a=1}^s y_a s.t. 1 + sum 2 cos y_a >= 0
        # Wait: theta(G_{p,s}) = p / (1 + 2 sum y_a)
        C_p = np.array([[2 * math.cos(2 * PI * a * w / p) for a in range(1, s + 1)] for w in range(p)])
        res_th = linprog(-2.0 * np.ones(s), A_ub=-C_p, b_ub=np.ones(p), bounds=(None, None), method="highs")
        th_exact = float(p) / (1.0 + 2.0 * float(np.sum(res_th.x)))
        padic_ub = p ** ((e - s) / e)
        rec = {
            "name": name, "p": p, "s": s, "n": n, "r": r,
            "padic_Theta_lin_ub": padic_ub, "exact_lovasz_theta": th_exact,
            "status": st_name, "attains_G15_bound": wit is not None,
            "witness_W": wit, "elapsed_s": dt,
        }
        results.append(rec)
        print(
            f"  {name}: p-adic Theta_lin <= {padic_ub:.6f} (vs Lovasz th={th_exact:.6f}) | "
            f"CP-SAT: {st_name} ({dt:.2f}s) {'ATTAINS EXACT BOUND!' if wit else ''}"
        )
    return {"cases": results, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe G5-F3: Full Lee-Type (Unmerged n1 Parity) Linear MacWilliams LP + G16(b)/G17(a) Cuts
# =============================================================================

def build_full_lee_krawtchouk(d: int) -> Tuple[List[Tuple[int, int, int, int]], np.ndarray, np.ndarray]:
    """Full unmerged Lee-type Krawtchouk matrix K_lee (preserving n1 parity!)."""
    orbs = []
    for n0 in range(d + 1):
        for n1 in range(d - n0 + 1):
            for n2 in range(d - n0 - n1 + 1):
                orbs.append((n0, n1, n2, d - n0 - n1 - n2))
    L = len(orbs)
    fact = [math.factorial(i) for i in range(d + 1)]
    sizes = np.array([(fact[d] // (fact[n0] * fact[n1] * fact[n2] * fact[n3])) * (1 << (n1 + n2 + n3))
                      for (n0, n1, n2, n3) in orbs], dtype=np.float64)
    K1 = np.zeros((4, 4))
    for w in range(4):
        for x in range(4):
            K1[w, x] = 1.0 if x == 0 else 2.0 * math.cos(2.0 * PI * w * x / 7.0)

    def poly_mul(poly, coeffs, cur_deg):
        nd = cur_deg + 1
        out = np.zeros((nd + 1, nd + 1, nd + 1), dtype=np.float64)
        out[:nd, :nd, :nd] += coeffs[0] * poly
        out[1:nd+1, :nd, :nd] += coeffs[1] * poly
        out[:nd, 1:nd+1, :nd] += coeffs[2] * poly
        out[:nd, :nd, 1:nd+1] += coeffs[3] * poly
        return out

    K_lee = np.zeros((L, L), dtype=np.float64)
    for wi, (m0, m1, m2, m3) in enumerate(orbs):
        poly = np.array([[[1.0]]])
        deg = 0
        for a, cnt in enumerate([m0, m1, m2, m3]):
            for _ in range(cnt):
                poly = poly_mul(poly, K1[a], deg)
                deg += 1
        for xi, (_, n1, n2, n3) in enumerate(orbs):
            K_lee[wi, xi] = poly[n1, n2, n3]
    return orbs, sizes, K_lee


def run_g5_f3() -> Dict[str, Any]:
    print("\n=== Probe G5-F3: Full Lee-Type (Parity-Split) Linear Delsarte LP + G16(b)/G17(a) Cuts (d=5,8,10,13) ===")
    t0 = time.perf_counter()
    rows = []
    # Variables: normalized dual distribution a_tau = A_tau / |W| >= 0 (with a_0 = 1/|W|? No: fix a_0 = 1,
    # A_tau = |W \cap O_tau| >= 0, maximize |V| = 7^d / |W| <=> MINIMIZE |W| = 1 + sum_{tau != 0} A_tau
    # s.t. B_sigma = (1/|W|) (|O_sigma| + sum_{tau != 0} K_lee[tau, sigma] A_tau) >= 0 (and == 0 on pure-edge types!)
    # Wait: for a linear code W, scaling by 2 or 3 permutes (n1,n2,n3) cyclically -> A_{(n0,n1,n2,n3)} == A_{(n0,n3,n1,n2)} == A_{(n0,n2,n3,n1)}!
    # So we test BOTH: (i) cyclic-invariant linear Delsarte LP (standard), AND (ii) full Lee-type LP WITH
    # cyclic invariance + explicit G16(b) odd-n1 sigma_2 cut + P_W'(alpha_i)=0 (i=1,2,3)!)
    g1_r = [2 * a - a * a for a in A_ROOTS]
    g2_r = [1.0 - g * g for g in g1_r]

    for d in [5, 8, 10, 13]:
        tc = time.perf_counter()
        orbs, sizes, K_lee = build_full_lee_krawtchouk(d)
        L = len(orbs)
        idx_map = {o: i for i, o in enumerate(orbs)}
        zero_idx = idx_map[(d, 0, 0, 0)]

        # Pure-edge primal types: only Lee weights 0 and 1 (n2 == 0 and n3 == 0, n1 > 0)
        # Note: in a linear code V, scaling by 2, 3 forces B_sigma == 0 on ALL 3 cyclic images of pure-edge!
        # Wait: even more: V is an independent set in C_7^d => B_sigma == 0 ONLY on n2==0 & n3==0 (edges of C_7^d)!
        # By F_7^* linearity of V, B_{(n0, n1, 0, 0)} == B_{(n0, 0, n1, 0)} == B_{(n0, 0, 0, n1)} == 0!
        # Let's enforce:
        #   - A_tau >= 0, A_{zero} == 1
        #   - Cyclic symmetry of A_tau: A_{(n0,n1,n2,n3)} == A_{(n0,n3,n1,n2)} (for linear code W!)
        #   - Primal MacWilliams: sum_tau K_lee[tau, sigma] A_tau >= 0 (== 0 for pure-edge sigma!)
        #   - Minimize sum_tau A_tau = |W| => max |V| = 7^d / min |W|!
        A_eq_rows, b_eq_vals = [], []
        A_ub_rows, b_ub_vals = [], []

        # A_zero == 1
        r0 = np.zeros(L); r0[zero_idx] = 1.0
        A_eq_rows.append(r0); b_eq_vals.append(1.0)

        # Full cyclic symmetry A_o == A_{cyc(o)} (connect EVERY 3-cycle to its canonical rep!)
        for i, (n0, n1, n2, n3) in enumerate(orbs):
            canon = min((n0, n1, n2, n3), (n0, n3, n1, n2), (n0, n2, n3, n1))
            j = idx_map[canon]
            if i != j:
                row = np.zeros(L); row[i] = 1.0; row[j] = -1.0
                A_eq_rows.append(row); b_eq_vals.append(0.0)

        # Primal MacWilliams
        for xi, (n0, n1, n2, n3) in enumerate(orbs):
            if xi == zero_idx: continue
            is_pure_edge = (n2 == 0 and n3 == 0)
            if is_pure_edge:
                A_eq_rows.append(K_lee[:, xi].copy()); b_eq_vals.append(0.0)
            else:
                A_ub_rows.append(-K_lee[:, xi].copy()); b_ub_vals.append(0.0)

        c_obj = np.ones(L)
        res_base = linprog(c_obj, A_ub=np.array(A_ub_rows), b_ub=np.array(b_ub_vals),
                           A_eq=np.array(A_eq_rows), b_eq=np.array(b_eq_vals), bounds=(0.0, None), method="highs")
        assert res_base.success
        max_V_base = float(7 ** d) / float(res_base.fun)

        # Now add explicit Theorem G16(b) odd-n1 sigma_2 inequality + P_W'(alpha_i) = 0 (i=1,2,3)!
        # Check residual of P_W'(alpha_i) = 0 and G16(b) on res_base.x FIRST!
        A_sol = res_base.x
        W_sz = float(res_base.fun)
        p_norm = A_sol / W_sz  # wait: p_S(w) = 1/|V| for w in W, so p_S(w)/p_S(0) = 1 for each w in W!
        # So sum_{n1 odd, n3==0} |sigma_2(g1)|^n1 |sigma_2(g2)|^n2 A_tau >= 1 - (0.384043)^d * (|W| / (7^d / th^d))!
        g16b_row = np.zeros(L)
        for i, (n0, n1, n2, n3) in enumerate(orbs):
            if i != zero_idx and n3 == 0 and (n1 % 2 == 1):
                g16b_row[i] = (abs(g1_r[1]) ** n1) * (abs(g2_r[1]) ** n2)
        # Note: RHS = 1 - (0.384043^d / (7^d/th^d)) * W_sz = 1 - (th7 * 0.38404294 / 7)^d * sum(A)
        # Wait: exact (0.38404294)^d / rho_d = (0.38404294)^d * (th^d / (7^d / |W|)) = (0.38404294 * th / 7)^d * |W|!
        c_rhs = (0.38404294 * THETA7 / 7.0) ** d
        # Constraint: sum g16b_row * A + c_rhs * sum(A) >= 1  <=>  -(g16b_row + c_rhs) . A <= -1
        g16b_slack = float(np.dot(g16b_row, A_sol) + c_rhs * W_sz - 1.0)

        # P_W'(a_i) = 0 for i = 0, 1, 2 (normalized by (1 + 2*|a_r|)^d for numerical stability at d=13):
        p1_rows = []
        p1_res = []
        for a_r in A_ROOTS:
            scale_r = (1.0 + 2.0 * abs(a_r)) ** d
            row_p1 = np.zeros(L)
            for i, (n0, n1, n2, n3) in enumerate(orbs):
                cs = [2.0] * n0 + [C_MOD[1]] * n1 + [C_MOD[2]] * n2 + [C_MOD[3]] * n3
                e0, e1 = 1.0, 0.0
                for c in cs:
                    e1 = e1 * (1.0 + a_r * c) + e0 * c
                    e0 = e0 * (1.0 + a_r * c)
                row_p1[i] = e1 / scale_r
            p1_rows.append(row_p1)
            p1_res.append(float(abs(np.dot(row_p1, A_sol))))

        A_ub_aug = np.vstack([np.array(A_ub_rows), -(g16b_row + c_rhs)[None, :]])
        b_ub_aug = np.concatenate([np.array(b_ub_vals), [-1.0]])
        A_eq_aug = np.vstack([np.array(A_eq_rows)] + [r[None, :] for r in p1_rows])
        b_eq_aug = np.concatenate([np.array(b_eq_vals), [0.0, 0.0, 0.0]])

        res_aug = linprog(c_obj, A_ub=A_ub_aug, b_ub=b_ub_aug, A_eq=A_eq_aug, b_eq=b_eq_aug, bounds=(0.0, None), method="highs")
        assert res_aug.success, f"d={d} aug LP failed: {res_aug.message}"
        max_V_aug = float(7 ** d) / float(res_aug.fun)

        rec = {
            "d": d, "n_lee_orbs": L, "th7_pow_d": THETA7 ** d,
            "max_V_base": max_V_base, "max_V_aug": max_V_aug,
            "tightening": max_V_base - max_V_aug,
            "base_g16b_slack": g16b_slack,
            "base_P1_residuals": [round(x, 12) for x in p1_res],
            "elapsed_s": time.perf_counter() - tc,
        }
        rows.append(rec)
        print(
            f"  d={d:2d} (L={L:3d}): th^d={THETA7**d:11.4f} | base_LP={max_V_base:11.4f} | "
            f"aug_LP={max_V_aug:11.4f} (diff={rec['tightening']:.2e}) | "
            f"base_G16b_slack={g16b_slack:.4f}, max|P'(a_i)|={max(p1_res):.2e} ({rec['elapsed_s']:.2f}s)"
        )
    return {"rows": rows, "elapsed_s": time.perf_counter() - t0}


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(5353)
    wits = lh.load_witnesses(verify=False)

    print("=== Probe G5-F1(a): Thms G16 & G17(a) (k=1,2 Derivatives + sigma_2,3) on S2..S5, S5_lin, S10 ===")
    f1a = []
    for name in ["S2", "S3", "S4", "S5", "S5_lin"]:
        r = verify_g16_g17_small(name, wits[name])
        f1a.append(r)
        max_de = max(r["deriv_errs"].values())
        print(
            f"  [{name:10s} d={r['d']}, |S|={r['size']:3d}] s3_lit={r['G16a_exp_s3']:.2f} (vs {r['G16a_s3_lb']:.2f}) | "
            f"s2_lit={r['G16b_odd_lhs']:.4f}, s2_true(n2=0,n3odd)={r['G16b_true_z2_odd_n3_lhs']:.4f} (>={r['G16b_odd_rhs']:.4f}) | "
            f"n3=1/d={r['G17a_n3_1_over_d']:.5f} (err={r['G17a_shell_err']:.1e}) | max|P^(0,1,2)(a_i)|={max_de:.1e}"
        )
    r_s10 = verify_g16_g17_s10()
    f1a.append(r_s10)
    max_de10 = max(r_s10["deriv_errs"].values())
    print(
        f"  [{r_s10['name']:16s} |S|={r_s10['size']}] s2_lit={r_s10['G16b_odd_lhs']:.4f}, "
        f"s2_true={r_s10['G16b_true_z2_odd_n3_lhs']:.4f} (>={r_s10['G16b_odd_rhs']:.4f}) | "
        f"n3=1/d={r_s10['G17a_n3_1_over_d']:.5f} (vs 1.10992) | max|P^(0,1,2)(a_i)|={max_de10:.1e} ({r_s10['elapsed_s']:.2f}s)"
    )

    f1b = run_vp_histograms(rng)
    f2 = run_g5_f2()
    f3 = run_g5_f3()

    out = {"elapsed_s": time.perf_counter() - t0, "G5_F1a": f1a, "G5_F1b_vp": f1b, "G5_F2": f2, "G5_F3": f3}
    out_path = Path(__file__).with_name("probe_fourier_g5_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all G5-F1/F2/F3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
