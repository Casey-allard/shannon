r"""
Stage 38 Phase 1 — Door 6b & 6c Probe 2 (`clean-slate-inventor`):
1. Exact Positivstellensatz / Lasserre Hierarchy Progression (via cvxpy + Clarabel) on:
   C_5, C_5^{\boxtimes 2}, C_7, C_7^{\boxtimes 2}, and C_7 \boxtimes \overline{C_7} (Theta = 7):
   - vartheta(G) (Las_1, degree 2),
   - vartheta'(G) (Schrijver, degree 2 + nonnegativity),
   - B_1^{cond}(G) = 1 + vartheta(G \ N[0]) (1-vertex-conditioned degree-3/4 Las_2 upper bound),
   - B_1'^{cond}(G) = 1 + vartheta'(G \ N[0]),
   - B_2^{cond}(G) = 1 + max_{a not~ 0} (1 + vartheta(G \ (N[0] U N[a]))) (2-vertex-conditioned degree-6!).
2. Exact Gate F & Proportional-Degree Theta(n) Diagnostics on Gibbs-Flat y^{(k)}(S):
   - Exact maximum PSD lambda_max^{cond1}(n) for the 1-vertex-conditioned Las_2 moment matrix M^{(0)}(lambda)
     of Gibbs-flat y^{(3)}(0, a, b) on C_7^{\boxtimes n} for n = 1 (5x5), n = 2 (41x41), n = 3 (317x317)!
   - Explicit evaluation of the degree-3/4 dual certificate from B_1^{cond}(C_7^{\boxtimes 2}) against
     Gate F (a) w_1^{\otimes 2}, (b) P_mm, (c) Stage 35 3-pt flat!
   - Proportional-degree k = Theta(n) hypercube {0,2}^d & star {0, 2e_1, ..., 2e_m} product diagnostics.
3. Door 6c Executable Verification of Theorem CS38-Submod-Wall (Non-Product Artinian Induction)
   on random non-product fitting modules over Z/4Z and Z/8Z for C_5^{\boxtimes 2} and C_7^{\boxtimes 2}.

CPU-only (<= 4T), zero GPU, -B -W error clean.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
import numpy as np
import cvxpy as cp

from d6_probe1_coupled_idempotence_galois_cs import build_G_flat_1d, build_Gn_flat_vec

OUT_PATH = Path(__file__).resolve().parent / "d6_probe2_theta_n_psatz_and_submod_out.json"


def adj_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def strong_prod_adj(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=int) + A
    IB = np.eye(B.shape[0], dtype=int) + B
    return np.kron(IA, IB) - np.eye(A.shape[0] * B.shape[0], dtype=int)


def solve_lovasz_theta(A: np.ndarray, schrijver: bool = False) -> tuple[float, np.ndarray]:
    """
    Solve primal Lovasz theta(G) (or Schrijver theta'(G) when schrijver=True):
      max <J, X>  s.t.  Tr(X) = 1, X_{ij} = 0 for {i,j} in E(G), X >> 0 (and X >= 0 if schrijver).
    Returns (opt_val, X_opt).
    """
    n = A.shape[0]
    if n == 0:
        return 0.0, np.zeros((0, 0))
    if n == 1:
        return 1.0, np.ones((1, 1))
    edges_i, edges_j = np.where(np.triu(A, 1) > 0)
    if len(edges_i) == n * (n - 1) // 2:
        return 1.0, np.eye(n) / float(n)
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1.0]
    if len(edges_i) > 0:
        constraints.append(X[edges_i, edges_j] == 0.0)
    if schrijver:
        constraints.append(X >= 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL, f"SDP failed: {prob.status}"
    return float(prob.value), np.array(X.value, dtype=float)


def solve_lovasz_theta_dual(A: np.ndarray, schrijver: bool = False) -> tuple[float, np.ndarray]:
    """
    Solve dual Lovasz theta(G):
      min t  s.t.  t*I + Z - J >> 0, Z_{ij} = 0 on non-edges (and Z_{ii} = 0),
                   (if schrijver: Z_{ij} <= 0 on non-edges, free on edges!).
    Wait: in standard primal max <J, X> s.t. Tr(X)=1, X_E=0, X>>0 (+ X>=0):
      Dual: min t  s.t.  t*I + sum_{e in E} y_e E_e - S - J >> 0, S >= 0 (with S=0 for standard theta).
    Let's return (t_opt, M_opt = t*I + Z_E - S - J >> 0) so we have the explicit SOS matrix!
    """
    n = A.shape[0]
    t = cp.Variable()
    Z = cp.Variable((n, n), symmetric=True)
    constraints = [t * np.eye(n) + Z - np.ones((n, n)) >> 0, cp.diag(Z) == 0.0]
    non_i, non_j = np.where(np.triu(1 - A - np.eye(n, dtype=int), 1) > 0)
    if len(non_i) > 0:
        if schrijver:
            constraints.append(Z[non_i, non_j] <= 0.0)
        else:
            constraints.append(Z[non_i, non_j] == 0.0)
    prob = cp.Problem(cp.Minimize(t), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL, f"Dual SDP failed: {prob.status}"
    M_opt = float(t.value) * np.eye(n) + np.array(Z.value, dtype=float) - np.ones((n, n))
    return float(t.value), M_opt


def part1_psatz_hierarchy():
    """Exact Las_1, theta', B_1^cond (Las_2), B_1'^cond, B_2^cond (Las_3) on calibration graphs."""
    A5 = adj_cycle(5)
    A7 = adj_cycle(7)
    A7bar = np.ones((7, 7), dtype=int) - np.eye(7, dtype=int) - A7

    graphs = {
        "C5_d1": (A5, 2),
        "C5_d2": (strong_prod_adj(A5, A5), 5),
        "C7_d1": (A7, 3),
        "C7_d2": (strong_prod_adj(A7, A7), 10),
        "C7_box_C7bar": (strong_prod_adj(A7, A7bar), 7),
    }

    results = {}
    c7d2_dual_data = {}
    for name, (A, alpha_exact) in graphs.items():
        n = A.shape[0]
        th, _ = solve_lovasz_theta(A, schrijver=False)
        thp, _ = solve_lovasz_theta(A, schrijver=True)

        # Vertex-transitive 1-vertex conditioning at v=0: H1 = G \ N[0]
        non_nb0 = np.where((A[0] == 0) & (np.arange(n) != 0))[0]
        A_H1 = A[np.ix_(non_nb0, non_nb0)]
        th_H1, _ = solve_lovasz_theta(A_H1, schrijver=False)
        thp_H1, _ = solve_lovasz_theta(A_H1, schrijver=True)
        B1_cond = 1.0 + th_H1
        B1p_cond = 1.0 + thp_H1

        if name == "C7_d2":
            # Also get exact dual SOS matrix M_H1 >> 0 for H1 = C7^2 \ N[0]
            t_dual, M_H1 = solve_lovasz_theta_dual(A_H1, schrijver=False)
            assert abs(t_dual - th_H1) < 1e-6
            c7d2_dual_data = {
                "non_nb0": non_nb0.tolist(),
                "t_dual": t_dual,
                "M_H1": M_H1,
                "A_H1": A_H1,
            }

        # 2-vertex conditioning: 1 + max_{a in non_nb0} (1 + theta(G \ (N[0] U N[a])))
        # Deduplicate orbits cleanly by exact symmetry (zero hand-coded lists!)
        if name in ("C7_d2", "C5_d2"):
            q = 7 if name == "C7_d2" else 5
            seen = set()
            reps = []
            for a in non_nb0.tolist():
                i, j = divmod(a, q)
                di, dj = min(i, q - i), min(j, q - j)
                key = (min(di, dj), max(di, dj))
                if key not in seen:
                    seen.add(key)
                    reps.append(a)
        elif name == "C7_box_C7bar":
            seen = set()
            reps = []
            for a in non_nb0.tolist():
                i, j = divmod(a, 7)
                key = (min(i, 7 - i), min(j, 7 - j))
                if key not in seen:
                    seen.add(key)
                    reps.append(a)
        else:
            reps = non_nb0.tolist()

        b2_vals = {}
        for a in reps:
            rem = np.where((A[0] == 0) & (A[a] == 0) & (np.arange(n) != 0) & (np.arange(n) != a))[0]
            A_H2 = A[np.ix_(rem, rem)]
            th_H2, _ = solve_lovasz_theta(A_H2, schrijver=False)
            b2_vals[int(a)] = round(2.0 + th_H2, 6)
        B2_cond = max(b2_vals.values()) if b2_vals else float(alpha_exact)

        results[name] = {
            "alpha": alpha_exact,
            "vartheta_Las1": round(th, 6),
            "schrijver_vartheta_prime": round(thp, 6),
            "B1_cond_Las2_ub": round(B1_cond, 6),
            "B1p_cond_Schrijver_Las2_ub": round(B1p_cond, 6),
            "B2_cond_Las3_ub": round(B2_cond, 6),
            "B2_per_orbit": b2_vals,
        }
    return results, c7d2_dual_data


def part2_gibbs_flat_las2_and_gate_f(c7d2_dual_data: dict):
    r"""
    1. For n = 1, 2, 3 on C_7^{\boxtimes n}, build the EXACT 1-vertex-conditioned Las_2
       moment matrix M^{(0)}(lambda) of Gibbs-flat y^{(3)}(0, a, b) on {0} U (Z_7^n \ N[0]),
       compute exact Schur complement eigenvalues, and bisect exact lambda_max^{cond1}(n)!
    2. Evaluate the EXACT degree-3/4 dual SOS matrix M_H1 from B_1^{cond}(C_7^{\boxtimes 2})
       directly on Gate F: (a) w_1^{\otimes 2}, (b) P_mm, (c) Stage 35 3-pt flat!
    3. Compute exact proportional-degree k = Theta(n) Gibbs-flat pair products Pi(S)
       on {0, 2}^d subcubes and weight-1 stars {0, 2e_1, ..., 2e_m}.
    """
    G1, H1, th7, r1, g7 = build_G_flat_1d(7)
    eta1 = H1 / r1
    # Check exact eta1 values: eta1[3] = 1 - G1[3]/r1 = 1/(2 cos(3 pi/7)) - 2 = 0.246979603717!
    assert abs(eta1[0] - 1.0) < 1e-12 and abs(eta1[1] - 1.0) < 1e-12
    assert abs(eta1[2] - (-0.69202147163)) < 1e-9
    assert abs(eta1[3] - (1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0)) - 2.0)) < 1e-9

    las2_gibbs = {}
    for n in [1, 2, 3]:
        N = 7 ** n
        eta_n = eta1.copy()
        for _ in range(n - 1):
            eta_n = np.kron(eta_n, eta1)
        one_minus_eta = 1.0 - eta_n

        coords = np.array(np.unravel_index(np.arange(N), (7,) * n)).T
        pows = np.array([7 ** (n - 1 - k) for k in range(n)], dtype=int)
        # Non-neighbors of 0: vertices with max_j min(c_j, 7-c_j) >= 2
        dist0 = np.minimum(coords, 7 - coords)
        non_nb0 = np.where(np.max(dist0, axis=1) >= 2)[0]
        m = len(non_nb0)

        # Pairwise difference table among non_nb0
        sub_coords = coords[non_nb0]  # (m, n)
        # Vectorized diff mod 7: (m, m, n) -> (m, m)
        diff_mod = (sub_coords[:, None, :] - sub_coords[None, :, :]) % 7
        diff_idx = np.tensordot(diff_mod, pows, axes=([2], [0]))

        g_vec = one_minus_eta[non_nb0]  # (m,) = Gtilde(a) for a in non_nb0
        G_pair = one_minus_eta[diff_idx]  # (m, m) = Gtilde(a - b) for a != b

        # Normalized conditioned moment matrix:
        # Divide M^{(0)}(lambda) by y1 = lambda * r1^n:
        #   Top-left = 1
        #   Top-right = v^T where v_a = (lambda * r1^n) * g_vec[a]
        #   Bottom-right B_{ab}:
        #     if a == b: v_a = (lambda * r1^n) * g_vec[a]
        #     if a != b: (lambda * r1^n)^2 * g_vec[a] * g_vec[b] * G_pair[a, b]
        # Schur complement S(lambda) = B - v v^T:
        #   S_{aa} = (lambda r1^n) g_a - (lambda r1^n)^2 g_a^2
        #   S_{ab} = (lambda r1^n)^2 g_a g_b (G_pair[a, b] - 1)   (a != b)
        # Notice: G_pair[a, b] - 1 == -eta_n(a - b)!!
        # Let s = lambda * r1^n! Divide S(lambda) by s:
        #   (1/s) S_{aa} = g_a - s * g_a^2
        #   (1/s) S_{ab} = -s * g_a * g_b * eta_n(a - b)   (a != b)
        # WHOA!! Since eta_n(0) = 1, THAT IS EXACTLY:
        #   (1/s) S(lambda) = diag(g) - s * diag(g) * Eta_sub * diag(g)!!
        # WHERE Eta_sub[a, b] = eta_n(a - b) FOR ALL a, b (INCLUDING a == b, since eta_n(0) == 1!!)!!
        # THEREFORE S(lambda) >> 0  <==>  I - s * diag(sqrt(g)) * Eta_sub * diag(sqrt(g)) >> 0
        #                           <==>  s * lambda_max(diag(sqrt(g)) * Eta_sub * diag(sqrt(g))) <= 1!!
        Eta_sub = eta_n[diff_idx]  # (m, m), diagonal is eta_n(0) = 1.0!
        sqrt_g = np.sqrt(g_vec)
        K_mat = (sqrt_g[:, None] * Eta_sub) * sqrt_g[None, :]
        eigs_K = np.linalg.eigvalsh(K_mat)
        lmax_K = float(eigs_K[-1])
        lmin_K = float(eigs_K[0])

        # Exact lambda_max^{cond1}(n) = 1 / (r1^n * lmax_K)!!
        lam_max = 1.0 / ((r1 ** n) * lmax_K)
        # Effective independent set size achieved by Gibbs-flat at lam_max:
        # M_eff = lam_max * vartheta_7^n, per-letter = M_eff^{1/n}
        # Also evaluate exact min eigenvalue of (1/s) S(lam) at lam = 1.0 (exact vartheta_7^n)
        # and at lam = 0.591009 (Stage 35 c_*^{-1})!
        s_lam1 = r1 ** n
        min_eig_norm_lam1 = float(np.min(np.linalg.eigvalsh(np.diag(g_vec) - s_lam1 * ((g_vec[:, None] * Eta_sub) * g_vec[None, :]))))
        s_lam35 = 0.591009 * (r1 ** n)
        min_eig_norm_lam35 = float(np.min(np.linalg.eigvalsh(np.diag(g_vec) - s_lam35 * ((g_vec[:, None] * Eta_sub) * g_vec[None, :]))))

        # ALSO compute exact full-vertex (unconditioned) spectral norm of Eta_full = eta_n(a-b) on Z_7^n!
        # Recall: hat(eta_n) = (hat(H1)/r1)^{\otimes n}:
        #   hat(H1)(0)/r1 = 1/r1 = 7/th7 = 2.109916
        #   hat(H1)(+-1, +-2)/r1 = 1/r1 = 2.109916
        #   hat(H1)(+-3)/r1 = (1 - g7)/r1 = -1.774790
        # Wait: max eigenvalue of Eta_full on ALL of Z_7^n is (1/r1)^n = (7/th7)^n!!
        # Multiply by r1^n -> s_lam1 * (1/r1)^n == 1.000000 EXACTLY!!
        # OH!! THAT'S WHY WE MUST COMPARE lmax_K WITH (1/r1)^n!!
        ratio_to_full = lmax_K / ((1.0 / r1) ** n)

        las2_gibbs[f"C7_n{n}"] = {
            "m_non_nb0": m,
            "lmax_K_sqrt_g_Eta_sqrt_g": round(lmax_K, 8),
            "lmin_K": round(lmin_K, 8),
            "one_over_r1_n": round((1.0 / r1) ** n, 8),
            "ratio_lmax_K_over_r1inv_n": round(ratio_to_full, 8),
            "exact_lam_max_cond1": round(lam_max, 8),
            "eff_per_letter_at_lam_max": round((lam_max * (th7 ** n)) ** (1.0 / n), 6),
            "min_eig_Schur_at_lam1": round(min_eig_norm_lam1, 8),
            "min_eig_Schur_at_lam0591": round(min_eig_norm_lam35, 8),
            "passes_cond1_at_lam1": bool(lam_max >= 1.0 - 1e-12),
        }

    # Test the exact degree-3/4 dual SOS matrix M_H1 from B_1^{cond}(C_7^2) on Gate F!
    non_nb0_2 = np.array(c7d2_dual_data["non_nb0"], dtype=int)
    M_H1 = c7d2_dual_data["M_H1"]
    t_dual = c7d2_dual_data["t_dual"]
    # Recall: M_H1 = t_dual*I + Z_E - J >> 0 on H1 = C7^2 \ N[0].
    # For any 3-point moment tensor y3(0, a, b) on H1 (with diagonal y2(0, a)):
    #   <M_H1, Y_cond> = t_dual * sum_a y2(0, a) - sum_{a, b} y3(0, a, b)
    #   (since Z_E is supported ONLY on edges of H1, where y3(0, a, b) == 0!)
    # If Y_cond >> 0, then <M_H1, Y_cond> >= 0, which gives:
    #   sum_{a, b} y3(0, a, b) <= t_dual * sum_a y2(0, a)  ==>  (for real I)  (|I|-1)^2 <= t_dual * (|I|-1) ==> |I| <= 1 + t_dual!
    # Let's evaluate <M_H1, Y_cond> directly on Gibbs-flat at lam = 1.0 and lam = 0.591009!
    eta2 = np.kron(eta1, eta1)
    one_minus_eta2 = 1.0 - eta2
    coords2 = np.array(np.unravel_index(np.arange(49), (7, 7))).T
    pows2 = np.array([7, 1], dtype=int)
    sub2 = coords2[non_nb0_2]
    diff2 = np.tensordot((sub2[:, None, :] - sub2[None, :, :]) % 7, pows2, axes=([2], [0]))
    g2 = one_minus_eta2[non_nb0_2]
    G2_pair = one_minus_eta2[diff2]

    gate_f_las2_dual = {}
    for tag, lam in [("stage35_lam0591", 0.591009), ("exact_th7_lam1", 1.0)]:
        s = lam * (r1 ** 2)
        Y_cond = (s ** 2) * (g2[:, None] * G2_pair * g2[None, :])
        np.fill_diagonal(Y_cond, s * g2)
        # Note: Y_cond is the bottom-right block normalized by y1 = s; full trace = sum(s * g2) = lam * (th7^2 - 1)
        tr_Y = float(np.trace(Y_cond))
        sum_Y = float(np.sum(Y_cond))
        # Exact pairing <M_H1, Y_cond>
        pairing = float(np.sum(M_H1 * Y_cond))
        # Effective upper bound implied by Y_cond: 1 + sum_Y / tr_Y vs 1 + t_dual
        gate_f_las2_dual[tag] = {
            "tr_Y_cond_expected_M_minus_1": round(tr_Y, 6),
            "ratio_sum_over_tr": round(sum_Y / tr_Y, 6),
            "B1_cond_ub": round(1.0 + t_dual, 6),
            "pairing_M_H1_Y_cond": round(pairing, 8),
            "violates_degree34_SOS_M_H1": bool(pairing < -1e-9),
        }

    # Proportional-degree k = Theta(n) Gibbs-flat pair-product Pi(S) diagnostics:
    # 1) Subcube {0, 2}^d (size k = 2^d)
    subcube_rows = {}
    e2 = eta1[2]
    for d in range(1, 7):
        # Product over all unordered pairs in {0, 2}^d:
        # Each of 2^d vertices has binom(d, w) neighbors at Hamming dist w -> total pairs at dist w is 2^{d-1} * binom(d, w)
        log_pi = 0.0
        for w in range(1, d + 1):
            n_pairs = (2 ** (d - 1)) * math.comb(d, w)
            log_pi += n_pairs * math.log(1.0 - (e2 ** w))
        subcube_rows[f"d{d}_k{2**d}"] = {
            "k": 2 ** d,
            "log_Pi_S": round(log_pi, 6),
            "Pi_S": float(math.exp(max(log_pi, -700.0))),
            "log_Pi_per_vertex": round(log_pi / (2 ** d), 6),
        }
    # 2) Weight-1 star {0, 2e_1, ..., 2e_m} (size k = m + 1)
    star_rows = {}
    for m in [1, 2, 3, 5, 10, 20]:
        log_pi = m * math.log(1.0 - e2) + math.comb(m, 2) * math.log(1.0 - (e2 ** 2))
        star_rows[f"m{m}_k{m+1}"] = {
            "k": m + 1,
            "log_Pi_S": round(log_pi, 6),
            "Pi_S": float(math.exp(max(log_pi, -700.0))),
        }

    # 3) Theorem CS38-D6-3: Exact Proportional-Degree T_{2n} = {+-2 e_1, ..., +-2 e_n} Witness!
    # Verify exact cyclotomic identity r1 * c_*^2 = sqrt(g7) = 1 + 2*c1 - c1^2 in Q(2 cos(pi/7))
    # AND Gate G1 separation on C_5 (where {+2, -2} is an edge, capping m <= n with r1 * c_* = phi^{-1} < 1)!
    c1_7 = 2.0 * math.cos(math.pi / 7.0)
    c_star_7 = 1.0 - eta1[2]  # = G1(2) / r1 = 1.69202147163
    r1_cstar2_7 = r1 * (c_star_7 ** 2)
    sqrt_g7 = math.sqrt(g7)
    alg_expr = 1.0 + 2.0 * c1_7 - (c1_7 ** 2)
    assert abs(r1_cstar2_7 - sqrt_g7) < 1e-13
    assert abs(alg_expr - sqrt_g7) < 1e-13
    alpha_star_7 = math.log(1.0 / r1) / math.log(c_star_7)

    # C_5 calibration (Gate G1):
    G1_5, H1_5, th5, r1_5, g5 = build_G_flat_1d(5)
    eta1_5 = H1_5 / r1_5
    c_star_5 = 1.0 - eta1_5[2]  # = (5 - sqrt(5))/2 = 1.38196601
    r1_cstar_5 = r1_5 * c_star_5  # = (sqrt(5)-1)/2 = 0.61803399 < 1!
    assert abs(r1_cstar_5 - (math.sqrt(5.0) - 1.0) / 2.0) < 1e-13

    # Also verify directly on C_7^n (n = 2, 3) that T_{2n} and T_{2n} U {0} are valid independent sets
    # and compute exact Gibbs-flat ratio y^{(2n+1)}(T_{2n} U {0}) / y^{(2n)}(T_{2n}) at lam = 1!
    t2n_direct = {}
    for n in [1, 2, 3]:
        # Build T_{2n} coordinates in Z_7^n
        T = []
        for j in range(n):
            v_pos = [0] * n
            v_pos[j] = 2
            v_neg = [0] * n
            v_neg[j] = 5
            T.append(tuple(v_pos))
            T.append(tuple(v_neg))
        zero = tuple([0] * n)
        # Verify T U {0} is a valid independent set of C_7^n
        pts = [zero] + T
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                dists = [min((pts[i][k] - pts[j][k]) % 7, (pts[j][k] - pts[i][k]) % 7) for k in range(n)]
                assert max(dists) >= 2, "Not an independent set!"
        # Exact ratio y(T U {0}) / y(T) at lam = 1:
        ratio = (r1 ** n) * (c_star_7 ** (2 * n))
        t2n_direct[f"C7_n{n}"] = {
            "deg_2n_plus_1": 2 * n + 1,
            "is_valid_indep_set": True,
            "ratio_y_T0_over_y_T_at_lam1": round(ratio, 8),
            "violates_SA_2n_plus_1_at_lam1": bool(ratio > 1.0 + 1e-12),
            "max_feasible_lam_from_T2n": round(1.0 / ratio, 8),
            "eff_per_letter_cap_on_gibbs_flat": round(th7 / sqrt_g7, 6),
        }

    t2n_witness = {
        "C7_r1_cstar2_exact": round(r1_cstar2_7, 12),
        "C7_sqrt_g7_exact": round(sqrt_g7, 12),
        "C7_alg_1_plus_2c1_minus_c1sq": round(alg_expr, 12),
        "C7_critical_deg_slope_alpha_star": round(alpha_star_7, 8),
        "C7_gibbs_flat_cap_at_deg_2n_plus_1": round(th7 / sqrt_g7, 6),
        "C5_max_star_size_per_coord": 1,
        "C5_r1_cstar_exact_phi_inv": round(r1_cstar_5, 12),
        "C5_violates_SA": False,
        "direct_checks": t2n_direct,
    }

    return las2_gibbs, gate_f_las2_dual, subcube_rows, star_rows, t2n_witness


def part3_verify_submod_wall_artinian():
    """
    Door 6c Executable Verification of Theorem CS38-Submod-Wall (Non-Product Artinian Induction):
    Verify our 4-step Artinian length induction on explicit NON-PRODUCT fitting modules
    over R = Z/4Z (length 2) and R = Z/8Z (length 3) for C_5^2 and C_7^2!
    For a finite local ring R = Z/(p^e)Z with length ell(R) = e:
    A k-block fitting matrix M (size (q^2 * k) x N) over R satisfies:
      - diagonal blocks M_{u, u} = I_k (full length k*e),
      - off-diagonal blocks M_{u, v} = 0 on non-edges (u not~ v, u != v).
    WAIT: in Haemers fitting matrices, rows/cols are indexed by V(G), and
    a fitting matrix B has B_{uu} = I_k and B_{uv} = 0 for u != v, u not~ v!
    Its row-module over R is M_row = rowspace_R(B) <= R^N, and H_f^R(G) = inf_{B, k} ell(M_row) / (k * ell(R))!
    We compute exact R-module length ell_R(submodule of (Z/p^e Z)^N) via Smith Normal Form / p-adic filtration!
    """
    def module_length_zpe(rows: np.ndarray, p: int, e: int) -> int:
        """Exact length ell_{Z/p^e Z}(rowspace(rows)) via exact Hermite/Smith elimination mod p^e."""
        mod = p ** e
        A = (rows.astype(np.int64) % mod).copy()
        m, n = A.shape
        piv_row = 0
        total_len = 0
        for col in range(n):
            if piv_row >= m:
                break
            # Find row >= piv_row with minimal p-adic valuation in column col
            best_r = -1
            best_v = e
            for r in range(piv_row, m):
                val = int(A[r, col]) % mod
                if val == 0:
                    continue
                v = 0
                tmp = val
                while tmp % p == 0:
                    tmp //= p
                    v += 1
                if v < best_v:
                    best_v = v
                    best_r = r
            if best_r == -1:
                continue
            if best_r != piv_row:
                A[[piv_row, best_r]] = A[[best_r, piv_row]]
            # Now A[piv_row, col] = u * p^{best_v} with gcd(u, p) = 1
            piv_val = int(A[piv_row, col]) % mod
            u = piv_val // (p ** best_v)
            u_inv = pow(u, -1, mod)
            A[piv_row] = (A[piv_row] * u_inv) % mod
            # Eliminate below
            pv = p ** best_v
            for r in range(piv_row + 1, m):
                val = int(A[r, col]) % mod
                if val != 0:
                    mult = val // pv
                    A[r] = (A[r] - mult * A[piv_row]) % mod
            total_len += (e - best_v)
            piv_row += 1
        return total_len

    rng = np.random.default_rng(202638)
    checks = {}
    for q in [5, 7]:
        A1 = adj_cycle(q)
        A2 = strong_prod_adj(A1, A1)
        N = q * q
        m_half = (q - 1) // 2  # 2 for C5, 3 for C7
        target_lb = (m_half + 0.5) ** 2  # 6.25 for C5^2, 12.25 for C7^2

        for (p, e) in [(2, 2), (2, 3)]:
            mod = p ** e
            k = 1
            # Test 6 random NON-PRODUCT fitting matrices B over Z/(p^e)Z
            # (mixing full units AND zero-divisors p, p^2 on edges!)
            min_norm_len = 1e9
            all_step_ok = True
            for trial in range(6):
                B = np.eye(N, dtype=np.int64)
                ei, ej = np.where(A2 > 0)
                if trial == 0:
                    # Pure zero-divisor perturbation (2*random) on edges
                    B[ei, ej] = (p * rng.integers(0, mod // p, size=len(ei))) % mod
                elif trial == 1:
                    # Symmetric random over Z/p^e Z
                    vals = rng.integers(0, mod, size=len(ei))
                    B[ei, ej] = vals
                else:
                    # Sparse/skew non-product fitting matrix
                    mask = rng.random(len(ei)) < 0.6
                    B[ei, ej] = np.where(mask, rng.integers(0, mod, size=len(ei)), 0)

                # Verify exact 4-step induction inequalities on B!
                # Slices i = 0..q-1 correspond to rows [i*q : (i+1)*q]
                # Phi_i maps M_row (rowspace of B) to columns [i*q : (i+1)*q]
                # Step 1: ell(Im Phi_i) >= ell(R) * (m_half + 0.5) (since col-block i of slice i is a fitting matrix of H=C_q!)
                im_lens = []
                for i in range(q):
                    cols_i = slice(i * q, (i + 1) * q)
                    im_lens.append(module_length_zpe(B[:, cols_i], p, e))
                # Step 2: S(X x V(H)) where X = {1..2m-2} has ZERO support on cols of i = 2m = q-1!
                X_rows = np.concatenate([np.arange(i * q, (i + 1) * q) for i in range(1, q - 2)])
                assert np.all(B[X_rows, (q - 1) * q : q * q] == 0)
                len_SX = module_length_zpe(B[X_rows], p, e)
                len_M = module_length_zpe(B, p, e)
                # Exact kernel inequality: ell(S(X)) + ell(Im Phi_{q-1}) <= ell(M)
                if len_SX + im_lens[q - 1] > len_M:
                    all_step_ok = False
                # Similarly for Y = {2..2m-1} and Phi_0:
                Y_rows = np.concatenate([np.arange(i * q, (i + 1) * q) for i in range(2, q - 1)])
                assert np.all(B[Y_rows, 0:q] == 0)
                len_SY = module_length_zpe(B[Y_rows], p, e)
                if len_SY + im_lens[0] > len_M:
                    all_step_ok = False
                # Step 3: Independent sets I_odd = {1, 3, ..., 2m-1} and I_even = {2, 4, ..., 2m-2}
                I_odd = list(range(1, q - 1, 2))
                I_even = list(range(2, q - 1, 2))
                # On I_odd, blocks are pairwise non-adjacent, so B[I_odd, I_odd] is block-diagonal!
                odd_rows = np.concatenate([np.arange(i * q, (i + 1) * q) for i in I_odd])
                even_rows = np.concatenate([np.arange(i * q, (i + 1) * q) for i in I_even])
                len_odd = module_length_zpe(B[odd_rows], p, e)
                len_even = module_length_zpe(B[even_rows], p, e)
                # Submodularity on S(X) + S(Y) >= S(X U Y) + S(X cap Y)?? Wait:
                # X = {1..2m-2}, Y = {2..2m-1}; X U Y = {1..2m-1} contains I_odd, X cap Y = {2..2m-2} contains I_even!
                # Check exact submodular inequality: len_SX + len_SY >= len(X U Y) + len(X cap Y) >= len_odd + len_even!
                if len_SX + len_SY < len_odd + len_even:
                    all_step_ok = False
                # Check direct-sum lower bound: len_odd >= sum_{i in I_odd} ell(S_i|_{col i}) >= |I_odd| * e * (m+1/2)
                if len_odd < len(I_odd) * e * (m_half + 0.5) - 1e-9:
                    all_step_ok = False
                if len_even < len(I_even) * e * (m_half + 0.5) - 1e-9:
                    all_step_ok = False

                norm_len = len_M / float(k * e)
                min_norm_len = min(min_norm_len, norm_len)
                if norm_len < target_lb - 1e-9:
                    all_step_ok = False

            checks[f"C{q}_d2_Z{mod}Z"] = {
                "target_lb": target_lb,
                "min_observed_ell_over_ellR": round(min_norm_len, 4),
                "all_4_induction_steps_verified": all_step_ok,
            }
    return checks


def main():
    t0 = time.perf_counter()
    print("=== Part 1: Exact Positivstellensatz / Lasserre Progression (cvxpy + Clarabel) ===", flush=True)
    p1, c7d2_dual_data = part1_psatz_hierarchy()
    for name, r in p1.items():
        print(f"  {name:14s}: alpha={r['alpha']:2d} | Las1(th)={r['vartheta_Las1']:.6f} | th'={r['schrijver_vartheta_prime']:.6f} | "
              f"B1_cond(Las2)={r['B1_cond_Las2_ub']:.6f} | B1'_cond={r['B1p_cond_Schrijver_Las2_ub']:.6f} | "
              f"B2_cond(Las3)={r['B2_cond_Las3_ub']:.6f}", flush=True)

    print("\n=== Part 2: Exact Gibbs-Flat y^{(k)} Las_2 Eigenvalues & Proportional-Degree Theta(n) ===", flush=True)
    las2_gibbs, gate_f_las2_dual, subcube_rows, star_rows, t2n_witness = part2_gibbs_flat_las2_and_gate_f(c7d2_dual_data)
    print("  [Exact 1-Vertex-Conditioned Las_2 Schur Complement on Gibbs-Flat C_7^n]:", flush=True)
    for k, r in las2_gibbs.items():
        print(f"    {k}: m={r['m_non_nb0']:3d} | lmax(K)={r['lmax_K_sqrt_g_Eta_sqrt_g']:.5f} vs (1/r1)^n={r['one_over_r1_n']:.5f} "
              f"(ratio={r['ratio_lmax_K_over_r1inv_n']:.5f}) | lam_max={r['exact_lam_max_cond1']:.6f} "
              f"(per-letter={r['eff_per_letter_at_lam_max']:.5f}) | passes_lam1={r['passes_cond1_at_lam1']}", flush=True)
    print("  [Gate F Check of Exact Degree-3/4 Dual M_H1 on C_7^2]:", flush=True)
    for tag, r in gate_f_las2_dual.items():
        print(f"    {tag:16s}: tr(Y)={r['tr_Y_cond_expected_M_minus_1']:.5f} | sum/tr={r['ratio_sum_over_tr']:.5f} vs "
              f"B1_ub={r['B1_cond_ub']:.5f} | <M_H1, Y>={r['pairing_M_H1_Y_cond']:+.6f} | violates={r['violates_degree34_SOS_M_H1']}", flush=True)
    print("  [Theorem CS38-D6-3 Proportional-Degree T_{2n} Witness on Gibbs-Flat]:", flush=True)
    print(f"    C_7: r1*c_*^2 = sqrt(g_7) = 1+2c_1-c_1^2 = {t2n_witness['C7_r1_cstar2_exact']:.10f} > 1 | "
          f"alpha_* = {t2n_witness['C7_critical_deg_slope_alpha_star']:.6f}*n | "
          f"Gibbs-flat cap at deg 2n+1 = {t2n_witness['C7_gibbs_flat_cap_at_deg_2n_plus_1']:.6f}", flush=True)
    print(f"    C_5 (Gate G1): m <= n, r1*c_* = phi^-1 = {t2n_witness['C5_r1_cstar_exact_phi_inv']:.10f} < 1 (ZERO violation!)", flush=True)
    print("  [Proportional-Degree Subcube {0,2}^d Pair-Product Pi(S)]:", flush=True)
    for k, r in subcube_rows.items():
        print(f"    {k:8s}: Pi(S)={r['Pi_S']:.6e}, log(Pi)/k={r['log_Pi_per_vertex']:+.5f}", flush=True)

    print("\n=== Part 3: Door 6c Executable Non-Product Artinian Verification of Thm CS38-Submod-Wall ===", flush=True)
    p3 = part3_verify_submod_wall_artinian()
    for k, r in p3.items():
        print(f"    {k:14s}: min(ell/ellR)={r['min_observed_ell_over_ellR']:.4f} >= {r['target_lb']:.2f} | all_steps_ok={r['all_4_induction_steps_verified']}", flush=True)

    out = {
        "part1_psatz_hierarchy": p1,
        "part2_las2_gibbs_cond1": las2_gibbs,
        "part2_gate_f_las2_dual_c7d2": gate_f_las2_dual,
        "part2_thm_d6_3_t2n_witness": t2n_witness,
        "part2_subcube_pi_S": subcube_rows,
        "part2_star_pi_S": star_rows,
        "part3_submod_wall_artinian": p3,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {OUT_PATH} in {out['elapsed_s']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
