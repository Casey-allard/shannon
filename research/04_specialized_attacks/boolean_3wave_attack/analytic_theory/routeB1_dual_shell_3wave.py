#!/usr/bin/env python3
"""
Route B1: Dual (sigma, S) Shell Large Deviations & 3-Wave Fusion on F_7^d vs F_5^d
==================================================================================
1. Exact Cramér-Chernoff / saddle-point large-deviation analysis over the 4-type simplex
   p = (p_0, p_1, p_2, p_3) on F_7^d with b_1(k) = |B_1_hat(k)|^2 / 2 = 1 + cos(2*pi*k/7).
   - Exact admissible region R_S for S-space spectral mass mu_S under sigma-Parseval,
     S-Parseval, and Fourier L^inf capacity |sigma_hat(k)| <= M.
   - Exact max average n_3 / d in S-space vs sigma-space for Delta_Lov = 0.
   - Side-by-side calibration on F_5^d (C_5^d).
2. Exact 7-state mod-7 3-wave fusion transition matrix T_fuse(k1, k2) = 1[k1+k2 in {0,+-1,+-2}]
   and orbit-averaged 4x4 matrix P_fuse vs mod-5 on C_5.
3. Exact large-deviation rates of W_3wave(S) vs W_3wave(sigma) under random-phase /
   low-energy stop-band ensembles vs structured subspace ensembles (C_5^{2m} and [5,3]_7).
"""

import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

OUT_PATH = Path("/home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/analytic_theory/routeB1_out.json")

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C5 = math.sqrt(5.0)


def b1_vec(p_prime: int) -> np.ndarray:
    k = (p_prime + 1) // 2
    return np.array([1.0 + math.cos(2.0 * math.pi * j / p_prime) for j in range(k)], dtype=np.float64)


def orbit_mult(p_prime: int) -> np.ndarray:
    k = (p_prime + 1) // 2
    return np.array([1.0] + [2.0] * (k - 1), dtype=np.float64)


def entropy_H(p: np.ndarray, v: np.ndarray) -> float:
    """Orbit size rate H(p) = sum_j p_j ln(v_j / p_j)."""
    val = 0.0
    for pj, vj in zip(p, v):
        if pj > 1e-15:
            val += pj * math.log(vj / pj)
    return val


def phi_gain(p: np.ndarray, b1: np.ndarray) -> float:
    """Log-gain per coordinate phi(p) = sum_j p_j ln b_1(j)."""
    return float(np.dot(p, np.log(b1)))


def solve_simplex_max_last(b1: np.ndarray, v: np.ndarray, cap_thresh: float, mode: str):
    """
    Maximize p_{k-1} over the simplex p >= 0, sum(p) = 1 subject to:
      mode == 'phi_eq_0_no_cap':     phi(p) == 0
      mode == 'R_S':                 phi(p) >= 0 and phi(p) + H(p) >= cap_thresh
      mode == 'single_shell_cap':    phi(p) == 0 and H(p) >= cap_thresh
      mode == 'sigma_space_cap':     H(p) >= cap_thresh  (max n_3/d in sigma-space via mixture)
    """
    k = len(b1)
    log_b1 = np.log(b1)

    def obj(p):
        return -p[-1]

    constraints = [{"type": "eq", "fun": lambda p: np.sum(p) - 1.0}]
    if mode == "phi_eq_0_no_cap":
        constraints.append({"type": "eq", "fun": lambda p: float(np.dot(p, log_b1))})
    elif mode == "single_shell_cap":
        constraints.append({"type": "eq", "fun": lambda p: float(np.dot(p, log_b1))})
        constraints.append({"type": "ineq", "fun": lambda p: entropy_H(p, v) - cap_thresh})
    elif mode == "R_S":
        constraints.append({"type": "ineq", "fun": lambda p: float(np.dot(p, log_b1))})
        constraints.append({"type": "ineq", "fun": lambda p: float(np.dot(p, log_b1)) + entropy_H(p, v) - cap_thresh})
    elif mode == "sigma_space_cap":
        constraints.append({"type": "ineq", "fun": lambda p: entropy_H(p, v) - cap_thresh})
    else:
        raise ValueError(mode)

    bounds = [(1e-12, 1.0) for _ in range(k)]
    best = None
    # Multi-start to guarantee global optimum of convex program
    starts = [np.ones(k) / k]
    rng = np.random.default_rng(42)
    for _ in range(15):
        s = rng.dirichlet(np.ones(k))
        starts.append(s)

    for p0 in starts:
        res = minimize(
            obj,
            p0,
            method="SLSQP",
            bounds=bounds,
            constraints=constraints,
            options={"ftol": 1e-14, "maxiter": 500},
        )
        if res.success:
            p_sol = np.maximum(res.x, 0.0)
            p_sol /= np.sum(p_sol)
            # Verify feasibility
            ok = True
            if mode in ("phi_eq_0_no_cap", "single_shell_cap") and abs(phi_gain(p_sol, b1)) > 1e-7:
                ok = False
            if mode == "R_S" and (phi_gain(p_sol, b1) < -1e-7 or phi_gain(p_sol, b1) + entropy_H(p_sol, v) < cap_thresh - 1e-7):
                ok = False
            if mode in ("single_shell_cap", "sigma_space_cap") and entropy_H(p_sol, v) < cap_thresh - 1e-7:
                ok = False
            if ok and (best is None or p_sol[-1] > best["p_last"]):
                best = {
                    "p_last": float(p_sol[-1]),
                    "p_opt": [float(x) for x in p_sol],
                    "phi": float(phi_gain(p_sol, b1)),
                    "H": float(entropy_H(p_sol, v)),
                    "phi_plus_H": float(phi_gain(p_sol, b1) + entropy_H(p_sol, v)),
                }
    return best


def build_fusion_matrices(p_prime: int):
    """
    Build exact p_prime x p_prime 3-wave fusion transition matrix:
      T_fuse(a, b) = 1[ (a + b) mod p_prime is in pass-band (not +-(p_prime-1)/2) ]
    and orbit-averaged k x k matrix P_fuse(i, j).
    """
    stop_val = (p_prime - 1) // 2
    stop_set = {stop_val, p_prime - stop_val}
    T = np.zeros((p_prime, p_prime), dtype=np.int32)
    for a in range(p_prime):
        for b in range(p_prime):
            s = (a + b) % p_prime
            if s not in stop_set:
                T[a, b] = 1

    # Orbits: 0 -> {0}, j -> {j, p_prime - j}
    k = (p_prime + 1) // 2
    orbs = [[0]] + [[j, p_prime - j] for j in range(1, k)]
    P = np.zeros((k, k), dtype=np.float64)
    for i in range(k):
        for j in range(k):
            cnt = sum(T[a, b] for a in orbs[i] for b in orbs[j])
            P[i, j] = cnt / (len(orbs[i]) * len(orbs[j]))
    return T, P


def analyze_linear_code_5_3():
    """
    Exact Fourier and 3-wave analysis of the [5, 3]_7 linear code H_5 (size 343) in C_7^5
    and comparison with C_5^2 linear code (size 5).
    """
    # Parity check matrix H (2x5) for [5,3]_7 edge-free linear code in C_7^5
    H = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=np.int64)
    # Dual code H^perp is the row space of H (49 vectors in F_7^5)
    dual_vecs = []
    for a in range(7):
        for b in range(7):
            v = (a * H[0] + b * H[1]) % 7
            dual_vecs.append(v)
    dual_vecs = np.array(dual_vecs, dtype=np.int64)  # 49 x 5

    # Check how many nonzero dual vectors lie in the pass-band {0, +-1, +-2}^5 (i.e. n_3 == 0)!
    # Recall stop-band is n_3 >= 1, pass-band is n_3 == 0 (excluding 0).
    def cls7(x):
        return np.minimum(x % 7, 7 - (x % 7))

    C = cls7(dual_vecs)
    n3_counts = np.sum(C == 3, axis=1)
    passband_nonzero = int(np.sum((n3_counts == 0) & (np.sum(C, axis=1) > 0)))
    stopband_count = int(np.sum(n3_counts >= 1))

    # For a linear code I = H_5 of size 343, |sigma_hat(k)| = 343 for k in H^perp and 0 otherwise!
    # Wait: S_hat(k) = B_d_hat(k) * sigma_hat(k) is ALSO supported ONLY on H^perp!
    b1_7 = b1_vec(7)
    b_d_vals = np.prod(b1_7[C], axis=1)
    # Check S-Parseval: sum_{k in H^perp} b_d(k) * 343^2 should equal 7^5 * 343!
    # Wait: sum_{k in H^perp} b_d(k) = 7^5 / 343 = 49!
    sum_bd = float(np.sum(b_d_vals))
    avg_n3_sigma = float(np.mean(n3_counts[1:]) / 5.0)
    # S-weighted average n_3 / d over nonzero k in H^perp:
    w_S = b_d_vals[1:]
    avg_n3_S = float(np.dot(w_S, n3_counts[1:]) / (5.0 * np.sum(w_S)))

    # Lovasz slack Delta_Lov = 1 - 343 / theta(C_7)^5
    delta_lov = 1.0 - 343.0 / (THETA_C7 ** 5)

    # 3-wave fusion leakage of H_5: since sigma_hat is supported on H^perp (a subgroup!),
    # (sigma_hat * sigma_hat) is ALSO supported ONLY on H^perp.
    # Its pass-band energy fraction is just the pass-band fraction of H^perp!
    pass_frac_sigma = float(passband_nonzero / 48.0)
    pass_mask = (n3_counts == 0) & (np.sum(C, axis=1) > 0)
    pass_frac_S = float(np.sum(b_d_vals[pass_mask]) / np.sum(b_d_vals[1:]))

    return {
        "code_size": 343,
        "dual_size": 49,
        "theta_C7_pow5": float(THETA_C7 ** 5),
        "delta_Lov": float(delta_lov),
        "sum_bd_on_dual_check_49": sum_bd,
        "dual_passband_nonzero_count": passband_nonzero,
        "dual_stopband_count": stopband_count,
        "avg_n3_over_d_sigma": avg_n3_sigma,
        "avg_n3_over_d_S": avg_n3_S,
        "passband_energy_frac_sigma": pass_frac_sigma,
        "passband_energy_frac_S": pass_frac_S,
    }


def main():
    b1_7 = b1_vec(7)
    v_7 = orbit_mult(7)
    cap_7 = math.log(7.0 / THETA_C7)

    b1_5 = b1_vec(5)
    v_5 = orbit_mult(5)
    cap_5 = math.log(5.0 / THETA_C5)

    # Gibbs S-typical distribution p*_S(j) = v_j * b1(j) / p_prime
    p_gibbs_7 = (v_7 * b1_7) / 7.0
    p_gibbs_5 = (v_5 * b1_5) / 5.0
    p_unif_7 = v_7 / 7.0
    p_unif_5 = v_5 / 5.0

    # Solve exact saddle-point / large-deviation optimization problems for F_7^d
    f7_no_cap = solve_simplex_max_last(b1_7, v_7, cap_7, "phi_eq_0_no_cap")
    f7_single_cap = solve_simplex_max_last(b1_7, v_7, cap_7, "single_shell_cap")
    f7_R_S = solve_simplex_max_last(b1_7, v_7, cap_7, "R_S")
    f7_sigma_cap = solve_simplex_max_last(b1_7, v_7, cap_7, "sigma_space_cap")

    # Calibration on F_5^d
    f5_no_cap = solve_simplex_max_last(b1_5, v_5, cap_5, "phi_eq_0_no_cap")
    f5_R_S = solve_simplex_max_last(b1_5, v_5, cap_5, "R_S")
    f5_sigma_cap = solve_simplex_max_last(b1_5, v_5, cap_5, "sigma_space_cap")

    # Exact 3-wave fusion matrices
    T7, P7 = build_fusion_matrices(7)
    T5, P5 = build_fusion_matrices(5)

    # Verify 5/7 destruction rate for k1 = +-3 on F_7 vs 3/5 for k1 = +-2 on F_5
    destroy_rate_7 = float(np.sum(T7[3, :]) / 7.0)
    destroy_rate_5 = float(np.sum(T5[2, :]) / 5.0)

    # Evaluate quadratic form p^T P_fuse p and large-deviation rates
    def ld_rates(p_vec, P_mat, p_prime, theta_val):
        q_fuse = float(p_vec @ P_mat @ p_vec)
        # Random-phase 3-wave fusion energy normalized by Parseval energy:
        # sigma-space: (M^{1/d} / p) * (p^T P_fuse p)
        # S-space:     (2 M^{1/d} / p) * (p^T P_fuse p)
        base_sigma = (theta_val / p_prime) * q_fuse
        base_S = (2.0 * theta_val / p_prime) * q_fuse
        return {
            "p": [float(x) for x in p_vec],
            "p_T_P_p": q_fuse,
            "sigma_3wave_over_parseval_base": base_sigma,
            "sigma_3wave_ld_rate": math.log(base_sigma),
            "S_3wave_over_parseval_base": base_S,
            "S_3wave_ld_rate": math.log(base_S),
            "S_vs_sigma_amplification_base": base_S / base_sigma,
        }

    ensembles_7 = {
        "uniform_F7": ld_rates(p_unif_7, P7, 7, THETA_C7),
        "S_typical_Gibbs": ld_rates(p_gibbs_7, P7, 7, THETA_C7),
        "S_max_p3_boundary_R_S": ld_rates(np.array(f7_R_S["p_opt"]), P7, 7, THETA_C7),
        "sigma_max_p3_cap": ld_rates(np.array(f7_sigma_cap["p_opt"]), P7, 7, THETA_C7),
        "pure_stopband_p3_eq_1": ld_rates(np.array([0.0, 0.0, 0.0, 1.0]), P7, 7, THETA_C7),
    }

    ensembles_5 = {
        "uniform_F5": ld_rates(p_unif_5, P5, 5, THETA_C5),
        "S_typical_Gibbs": ld_rates(p_gibbs_5, P5, 5, THETA_C5),
        "S_max_p2_boundary_R_S": ld_rates(np.array(f5_R_S["p_opt"]), P5, 5, THETA_C5),
        "C5_2m_linear_subspace_dual": {
            "note": "Dual I^perp = {(2y, -y)}^m is a subgroup disjoint from pass-band {0,+-1}^{2m}\\{0}; BOTH coherent and random-phase W_3wave are identically 0!",
            "p_dual_marginal": [1.0 / 5.0, 2.0 / 5.0, 2.0 / 5.0],
            "coherent_W_3wave": 0.0,
            "incoherent_W_3wave_on_subgroup": 0.0,
        },
    }

    code_5_3 = analyze_linear_code_5_3()

    out = {
        "constants": {
            "theta_C7": THETA_C7,
            "b1_F7": [float(x) for x in b1_7],
            "ln_b1_F7": [float(math.log(x)) for x in b1_7],
            "cap_thresh_F7_ln_7_over_theta": cap_7,
            "rho_S_base_2theta_over_7": 2.0 * THETA_C7 / 7.0,
            "theta_C5": THETA_C5,
            "b1_F5": [float(x) for x in b1_5],
            "cap_thresh_F5_ln_5_over_theta": cap_5,
            "rho_S_base_2theta_over_5": 2.0 * THETA_C5 / 5.0,
        },
        "F7_shell_large_deviations": {
            "S_typical_Gibbs": {
                "p": [float(x) for x in p_gibbs_7],
                "phi": phi_gain(p_gibbs_7, b1_7),
                "H": entropy_H(p_gibbs_7, v_7),
                "phi_plus_H": phi_gain(p_gibbs_7, b1_7) + entropy_H(p_gibbs_7, v_7),
            },
            "single_shell_phi_eq_0_no_cap": f7_no_cap,
            "single_shell_phi_eq_0_with_cap": f7_single_cap,
            "R_S_max_p3_for_all_mixtures": f7_R_S,
            "sigma_space_max_p3_with_cap": f7_sigma_cap,
            "pure_p3_eq_1_H_vs_cap": {
                "H_at_0001": math.log(2.0),
                "cap_thresh": cap_7,
                "feasible": math.log(2.0) >= cap_7,
            },
        },
        "F5_shell_large_deviations": {
            "S_typical_Gibbs": {
                "p": [float(x) for x in p_gibbs_5],
                "phi": phi_gain(p_gibbs_5, b1_5),
                "H": entropy_H(p_gibbs_5, v_5),
            },
            "single_shell_phi_eq_0_no_cap": f5_no_cap,
            "R_S_max_p2_for_all_mixtures": f5_R_S,
            "sigma_space_max_p2_with_cap": f5_sigma_cap,
        },
        "fusion_matrices": {
            "F7_T_fuse_7x7": T7.tolist(),
            "F7_P_fuse_4x4": P7.tolist(),
            "F7_stop_destroy_frac": destroy_rate_7,
            "F7_P_fuse_eigs": [float(x) for x in np.linalg.eigvalsh(P7)],
            "F5_T_fuse_5x5": T5.tolist(),
            "F5_P_fuse_3x3": P5.tolist(),
            "F5_stop_destroy_frac": destroy_rate_5,
            "F5_P_fuse_eigs": [float(x) for x in np.linalg.eigvalsh(P5)],
        },
        "random_phase_3wave_large_deviations_F7": ensembles_7,
        "random_phase_3wave_large_deviations_F5": ensembles_5,
        "structured_F7_linear_code_5_3": code_5_3,
    }

    OUT_PATH.write_text(json.dumps(out, indent=2))
    print("=" * 78)
    print("ROUTE B1: DUAL (sigma, S) SHELL LARGE DEVIATIONS & 3-WAVE FUSION")
    print("=" * 78)
    print(f"F_7 b_1 = {np.round(b1_7, 8)}")
    print(f"F_7 capacity threshold ln(7/theta) = {cap_7:.8f} (vs ln(2) = {math.log(2):.8f})")
    print(f"F_7 S-typical Gibbs p*_S = {np.round(p_gibbs_7, 6)} (p_3 = {p_gibbs_7[3]:.6f})")
    print(f"F_7 max p_3 (phi=0, no cap)      = {f7_no_cap['p_last']:.8f} at {np.round(f7_no_cap['p_opt'], 5)} (H={f7_no_cap['H']:.5f} < cap!)")
    print(f"F_7 max p_3 on R_S (ALL mixtures)= {f7_R_S['p_last']:.8f} at {np.round(f7_R_S['p_opt'], 5)} (phi={f7_R_S['phi']:.2e}, H={f7_R_S['H']:.5f})")
    print(f"F_7 max p_3 in sigma-space (cap) = {f7_sigma_cap['p_last']:.8f} at {np.round(f7_sigma_cap['p_opt'], 5)} (H={f7_sigma_cap['H']:.5f})")
    print(f"F_7 stop-band destruction fraction = {destroy_rate_7:.6f} (exact 5/7) vs F_5 = {destroy_rate_5:.6f} (exact 3/5)")
    print("\nF_7 Orbit-averaged 4x4 P_fuse:")
    print(np.round(P7, 4))
    print("\nRandom-phase 3-wave / Parseval exponential bases on F_7:")
    for name, d_en in ensembles_7.items():
        print(f"  {name:24s} | p^T P p = {d_en['p_T_P_p']:.5f} | sigma_base = {d_en['sigma_3wave_over_parseval_base']:.5f} | S_base = {d_en['S_3wave_over_parseval_base']:.5f}")
    print("\nStructured [5,3]_7 linear code H_5 (size 343):")
    print(f"  Delta_Lov = {code_5_3['delta_Lov']:.6f}, pass-band dual modes = {code_5_3['dual_passband_nonzero_count']}/48")
    print(f"  avg n_3/d: sigma-space = {code_5_3['avg_n3_over_d_sigma']:.5f}, S-space = {code_5_3['avg_n3_over_d_S']:.5f}")
    print(f"\nSaved {OUT_PATH}")


if __name__ == "__main__":
    main()
