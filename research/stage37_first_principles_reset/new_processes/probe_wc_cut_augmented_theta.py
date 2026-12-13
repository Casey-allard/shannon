"""
Stage 37 — Half I BREAKTHROUGH CHECK:
Test the RIGOROUS Indefinite-Whole-Cube-Cut-Augmented Lovasz/Schrijver Bound:
  WC*(C_q^n) := max { q^n p(0) : p >= 0, sum p = 1,
                      p_hat(x) = 0 on edges, p_hat(x) >= 0 on non-edges,
                      AND sum_u beta_F(u) p(u) >= (1/|B|) p(0)  for indefinite star/shell kernels F }

Wait:
1. First check whether the SINGLE cut WC-Cut(B_n) already drops theta'(C_q^n) below theta(C_q)^n!
2. Even better: what is the MAXIMUM of q^n p(0) over the orbit-reduced theta'(C_q^n) cone
   when we enforce WC-Cut(F) over ALL 2-orbit / multi-orbit stars B = {0^n} U orb(u_0)
   (and subsets of orbits!) simultaneously?!
3. Gate G1 check: on C_5^2, C_5^4, WC* MUST stay >= alpha(C_5^{2k}) = 5^k = theta(C_5)^{2k}!
   On C_5^3, alpha(C_5^3) = 10 < 11.18034 = theta(C_5)^3! Let's see if WC*(C_5^3) beats 11.18034!!
"""
import numpy as np
from math import factorial
from scipy.optimize import linprog
from probe_wc_indefinite_star_high_n import list_orbits, orbit_character_matrix

def build_star_cut_beta(q, n, orbits, sizes, orb_to_idx, M, target_orb, F0):
    """
    Build the exact orbit-averaged beta(u) for the star B = {0^n} U (target_orb),
    with weight F0 at 0^n and F1 = (1 - F0) / |target_orb| at every S in target_orb.
    WAIT: how do we compute beta(u) = sum_{S in B} F(S) F(S - u) cleanly for ANY orbit-invariant F?
    BY PARSEVAL / FOURIER TRANSFORM!!
    If F[S_orb] is orbit-invariant on Z_q^n, then:
      f(x) = sum_{S} F(S) chi_S(x) = sum_{S_orb} F[S_orb] * M[S_orb, x_orb] = (M^T @ F)[x_orb]!!
      K(x) = |f(x)|^2 = f(x)^2  (real, since F is even!)
      beta(u) = (1/q^n) sum_x K(x) chi_u(x) = (1/q^n) sum_{x_orb} K[x_orb] * M[x_orb, u_orb] = (M^T @ K)[u_orb] / q^n!!
    Wait: check M[a, b] = sum_{x in orb_a} chi_{u_b}(x).
    Then for any orbit-invariant func g[orb]:
      sum_{x in Z_q^n} g(x) chi_{u_b}(x) = sum_a g[a] M[a, b] = (M^T @ g)[b]!
    Let's double check! YES! Because sum_{x in orb_a} chi_u(x) = M[a, u_orb]!
    """
    qn = float(q ** n)
    h = (q - 1) // 2
    orb0_idx = orb_to_idx[(n,) + (0,) * h]
    tgt_idx = orb_to_idx[target_orb]
    k = sizes[tgt_idx]
    B_size = 1.0 + k
    F_orb = np.zeros(len(orbits))
    F_orb[orb0_idx] = F0
    F_orb[tgt_idx] = (1.0 - F0) / k
    # f[x_orb] = sum_S F(S) chi_S(x) = (M^T @ F_orb)[x_orb]
    f = M.T @ F_orb
    K = f * f
    # beta[u_orb] = (1/q^n) sum_x K(x) chi_u(x) = (M^T @ K)[u_orb] / q^n
    beta = (M.T @ K) / qn
    return beta, B_size

def test_wc_augmented_theta_prime(q, n_list, use_schrijver=True):
    h = (q - 1) // 2
    th1 = q * np.cos(np.pi / q) / (1.0 + np.cos(np.pi / q))
    label = "Schrijver theta'" if use_schrijver else "Lovasz theta"
    print(f"\n================ WC-CUT AUGMENTED {label} ON C_{q}^n ================")

    for n in n_list:
        orbits, sizes = list_orbits(q, n)
        n_orb = len(orbits)
        orb_to_idx = {o: i for i, o in enumerate(orbits)}
        M = orbit_character_matrix(q, n, orbits, sizes)
        qn = float(q ** n)
        orb0_idx = orb_to_idx[(n,) + (0,) * h]

        # Variable in LP: P[u_orb] = sizes[u_orb] * p[u_orb] >= 0  (total probability mass on orbit u_orb!)
        # Normalization: sum_u P[u_orb] = 1
        # Objective: maximize q^n * P[orb0_idx]  (since sizes[orb0_idx] = 1!)
        # Primal p_hat(x) = sum_u p(u) chi_u(x) = sum_{u_orb} p[u_orb] M[u_orb, x_orb]
        #                 = sum_{u_orb} P[u_orb] * (M[u_orb, x_orb] / sizes[u_orb])
        # Edge constraints: p_hat(x) = 0 for all edge orbits x != 0 (i.e. all d>=2 have orb[d]==0, orb != orb0)
        # Non-edge constraints (if Schrijver): p_hat(x) >= 0 for all non-edge orbits x!
        A_eq_list = [np.ones(n_orb)]
        b_eq_list = [1.0]
        A_ub_list = []
        b_ub_list = []

        for x_idx, orb in enumerate(orbits):
            if x_idx == orb0_idx:
                continue
            row = M[:, x_idx] / sizes  # coeff of P[u_orb] in p_hat(x)
            is_non_edge = any(orb[d] > 0 for d in range(2, h + 1))
            if not is_non_edge:
                # Edge: p_hat(x) == 0
                A_eq_list.append(row)
                b_eq_list.append(0.0)
            elif use_schrijver:
                # Non-edge: -p_hat(x) <= 0
                A_ub_list.append(-row)
                b_ub_list.append(0.0)

        c_obj = np.zeros(n_orb)
        c_obj[orb0_idx] = -qn  # maximize q^n P[0]
        bounds = [(0.0, None)] * n_orb

        # Baseline (no WC cuts)
        res0 = linprog(c_obj,
                       A_ub=np.array(A_ub_list) if A_ub_list else None,
                       b_ub=np.array(b_ub_list) if b_ub_list else None,
                       A_eq=np.array(A_eq_list), b_eq=np.array(b_eq_list),
                       bounds=bounds, method="highs")
        base_val = -res0.fun

        # Iteratively add violated WC-Cuts!
        # Start with cuts from ALL single-orbit stars B = {0} U orb, for a grid of signed F0!
        # PLUS general 2-orbit / arbitrary signed F supported on subsets of orbits (Wait:
        # for ANY orbit-invariant signed F supported on subset of orbits U with sum |orb| = |B|,
        # we can optimize F to MOST VIOLATE sum_u beta(u) p(u) >= (1/|B|) p(0) at the current LP optimum P*!!).
        cuts_A = list(A_ub_list)
        cuts_b = list(b_ub_list)
        n_cuts_added = 0

        # Pass 1: Add all violated single-orbit star cuts + greedy multi-orbit cuts in a cutting-plane loop!
        cur_P = res0.x
        cur_val = base_val
        for round_idx in range(8):
            added_this_round = 0
            # Reconstruct current p_hat(x) = (M^T @ (cur_P / sizes))[x]
            p_cur = cur_P / sizes
            p_hat_cur = M.T @ p_cur
            # Check all single-orbit stars B = {0} U orb (exact optimal F0 for current p_cur!)
            for tgt_idx, tgt_orb in enumerate(orbits):
                if tgt_idx == orb0_idx:
                    continue
                # For B = {0} U tgt_orb, F = F0 * e_0 + (1 - F0) * e_tgt_avg
                # Wait: sum_u beta(u) p(u) = (1/q^n) sum_x p_hat(x) f(x)^2!
                # Let f0(x) = 1, f1(x) = (1/k) sum_{S in tgt_orb} chi_S(x) = M[tgt_idx, x] / sizes[tgt_idx]!
                # Then f(x) = F0 * 1 + (1 - F0) * f1(x) = f1(x) + F0 * (1 - f1(x))!
                # Minimize Q(F0) = (1/q^n) sum_x sizes[x] p_hat(x) f(x)^2 over F0 in R!
                f1 = M[tgt_idx, :] / sizes[tgt_idx]
                d = 1.0 - f1
                w_x = sizes * p_hat_cur / qn
                A_q = float(np.dot(w_x, d * d))
                B_q = float(np.dot(w_x, f1 * d))
                C_q = float(np.dot(w_x, f1 * f1))
                if A_q > 1e-14:
                    F0_star = -B_q / A_q
                    min_val = C_q - (B_q * B_q) / A_q
                else:
                    F0_star = 0.0
                    min_val = C_q
                B_size = 1.0 + sizes[tgt_idx]
                rhs = cur_P[orb0_idx] / B_size
                if min_val < rhs - 1e-10:
                    # VIOLATED CUT!!
                    beta, _ = build_star_cut_beta(q, n, orbits, sizes, orb_to_idx, M, tgt_orb, F0_star)
                    # Cut: sum_u beta[u_orb] * P[u_orb] >= (1/B_size) * P[orb0_idx]
                    # i.e. -beta . P + (1/B_size) P[orb0_idx] <= 0
                    row = -beta.copy()
                    row[orb0_idx] += 1.0 / B_size
                    cuts_A.append(row)
                    cuts_b.append(0.0)
                    added_this_round += 1
                    n_cuts_added += 1

            # ALSO check 2-orbit subsets B = orb_a U orb_b (including orb0 or not!) by exact 2x2 quadratic opt!
            # Wait: for ANY subset of orbits S_set, |B| = sum_{a in S_set} sizes[a],
            # f(x) = sum_{a in S_set} c_a f_a(x) with sum c_a = 1 (here c_a = total mass on orbit a!).
            # Minimizing (1/q^n) sum_x sizes[x] p_hat(x) f(x)^2 s.t. sum c_a = 1 is an exact small linear system!
            # Let's test pairs of orbits (a, b) with sizes[a] + sizes[b] < base_val * 2!
            if n_orb <= 90:
                f_basis = M / sizes[:, None]  # f_basis[a, x] = avg_{S in orb_a} chi_S(x)
                w_x = sizes * p_hat_cur / qn
                # Gram matrix G[a, b] = sum_x w_x[x] f_basis[a, x] f_basis[b, x]
                G = (f_basis * w_x[None, :]) @ f_basis.T
                # Check all pairs (a, b)
                for a in range(n_orb):
                    for b in range(a + 1, n_orb):
                        B_size = sizes[a] + sizes[b]
                        # 2x2 opt
                        G2 = G[np.ix_([a, b], [a, b])]
                        det = G2[0,0]*G2[1,1] - G2[0,1]*G2[1,0]
                        if det < 1e-18:
                            continue
                        # inv(G2) @ [1, 1]
                        v0 = (G2[1,1] - G2[0,1]) / det
                        v1 = (G2[0,0] - G2[1,0]) / det
                        if v0 + v1 <= 1e-14:
                            continue
                        min_val = 1.0 / (v0 + v1)
                        rhs = cur_P[orb0_idx] / B_size
                        if min_val < rhs - 1e-9:
                            c0, c1 = v0 / (v0 + v1), v1 / (v0 + v1)
                            f_opt = c0 * f_basis[a] + c1 * f_basis[b]
                            K_opt = f_opt * f_opt
                            beta = (M.T @ K_opt) / qn
                            row = -beta.copy()
                            row[orb0_idx] += 1.0 / B_size
                            cuts_A.append(row)
                            cuts_b.append(0.0)
                            added_this_round += 1
                            n_cuts_added += 1

            if added_this_round == 0:
                break
            res_new = linprog(c_obj, A_ub=np.array(cuts_A), b_ub=np.array(cuts_b),
                              A_eq=np.array(A_eq_list), b_eq=np.array(b_eq_list),
                              bounds=bounds, method="highs")
            if not res_new.success:
                print(f"    [round {round_idx}] LP failed: {res_new.message}")
                break
            cur_val = -res_new.fun
            cur_P = res_new.x
            if abs(cur_val - base_val) < 1e-11 and round_idx >= 2 and added_this_round == 0:
                break

        thn = th1 ** n
        print(f"  n={n} (#orb={n_orb:3d}): base={base_val:.6f}, WC*={cur_val:.6f} (vs th^n={thn:.6f}, ratio={cur_val/thn:.6f}, cuts={n_cuts_added})")

if __name__ == "__main__":
    test_wc_augmented_theta_prime(5, [1, 2, 3, 4, 5], use_schrijver=True)
    test_wc_augmented_theta_prime(7, [1, 2, 3, 4, 5, 6, 7], use_schrijver=True)
