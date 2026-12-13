"""
Stage 37 — Half I Deep Probe:
Tests whether INDEFINITE matrix-valued Whole-Cube (F: B -> Herm_m, F(S) NOT PSD!)
can break Theorem WC-LP-Collapse on C_7^1 and C_7^2!

Specifically checks two sharpest mathematical questions:
Q1: Can sum_u beta(u) w_u < (m^2 / r) * w_0 for the Lovasz primal X on C_7^1,
    where beta(u) = sum_{S in B} Tr(F(S) F(S - u)), sum_{S in B} F(S) = I_m,
    r = sum_{S in B} rank(F(S))?
    (Necessary condition for indefinite Whole-Cube to beat theta(C_7)!)
Q2: Direct optimization of the exact indefinite Whole-Cube bound:
    N <= ((g(0) - tau_ne) / (gamma - tau_ne)) * (r / m)
    over (F, g) subject to:
      - F(S) in Herm_m, sum F(S) = I_m, sum rank(F(S)) <= r
      - (g_hat * beta)(u) >= gamma * beta(u)  for all u in Z_q^n
      - g(x) <= tau_ne  for all non-edges x != 0
      - gamma > tau_ne
    Note: for any fixed F (giving beta), maximizing (gamma - tau_ne) / (g(0) - tau_ne)
    over ALL real g: G -> R is a pure LINEAR PROGRAM!
"""
import numpy as np
from scipy.optimize import linprog, minimize

def lovasz_primal_C7():
    th = 7.0 * np.cos(np.pi / 7.0) / (1.0 + np.cos(np.pi / 7.0))
    w = np.zeros(7)
    w[0] = th / 7.0
    w[3] = (1.0 - w[0]) / 2.0
    w[4] = (1.0 - w[0]) / 2.0
    return th, w

def lovasz_primal_Cq(q):
    th = q * np.cos(np.pi / q) / (1.0 + np.cos(np.pi / q))
    w = np.zeros(q)
    w[0] = th / q
    k = (q - 1) // 2
    w[k] = (1.0 - w[0]) / 2.0
    w[q - k] = (1.0 - w[0]) / 2.0
    return th, w

def solve_best_g_LP(q, beta):
    """
    Given beta(u) on Z_q (real, symmetric beta(-u)=beta(u)),
    we want to MINIMIZE (g(0) - tau) / (gamma - tau) over real symmetric g(x), gamma, tau
    subject to:
      1) g(x) <= tau  for all non-edges x in {2, ..., q-2}
      2) (g_hat * beta)(u) >= gamma * beta(u)  for all u in Z_q
      3) gamma > tau
    By shift invariance (g -> g + c, tau -> tau + c, gamma -> gamma + c leaves everything invariant)
    and scale invariance (g -> s g, tau -> s tau, gamma -> s gamma),
    fix tau = 0 and gamma = 1!
    Then we simply MINIMIZE g(0) over real symmetric g(x) subject to:
      - g(x) <= 0  for non-edges x in {2, ..., q-2}
      - sum_x g(x) K(x) cos(2pi u x / q) / q >= beta(u)  for all u
    WAIT: (g_hat * beta)(u) is the Fourier transform of g(x) * K(x)!
    Check: K(x) = sum_u beta(u) exp(2pi i u x / q),
           H(x) = g(x) K(x),
           H_hat(u) = (1/q) sum_x g(x) K(x) exp(-2pi i u x / q) = (g_hat * beta)(u).
    So condition (2) is: (1/q) sum_x g(x) K(x) cos(2pi u x / q) >= beta(u) for all u!
    And bound is: N <= g(0) * (r / m)!
    """
    # Reconstruct K(x) = sum_u beta(u) cos(2pi u x / q)
    xs = np.arange(q)
    us = np.arange(q)
    C = np.cos(2.0 * np.pi * np.outer(xs, us) / q)  # C[x, u]
    K = C @ beta
    assert np.min(K) >= -1e-9, f"K negative! min={np.min(K)}"

    # Variables: g(0), g(1), ..., g((q-1)//2) (since symmetric)
    half = (q - 1) // 2
    nvars = half + 1
    c_obj = np.zeros(nvars)
    c_obj[0] = 1.0  # minimize g(0)

    # Bounds: g(0) free, g(1) free (edge!), g(d) <= 0 for d >= 2 (non-edge!)
    bounds = [(None, None), (None, None)] + [(None, 0.0)] * (half - 1)

    # Constraints: -(1/q) sum_x g(x) K(x) cos(2pi u x / q) <= -beta(u)  for u = 0..half
    A_ub = np.zeros((half + 1, nvars))
    b_ub = np.zeros(half + 1)
    for u in range(half + 1):
        b_ub[u] = -beta[u]
        # x = 0
        A_ub[u, 0] = -K[0] / q
        for d in range(1, half + 1):
            # x = d and x = q - d
            A_ub[u, d] = -(K[d] * C[d, u] + K[q - d] * C[q - d, u]) / q

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if res.success:
        return res.fun, res.x
    return np.inf, None

def test_scalar_indefinite(q=7):
    th, w = lovasz_primal_Cq(q)
    print(f"\n=== Q1 & Q2 on C_{q}^1 (theta={th:.6f}, alpha={(q-1)//2}) ===")

    # Test 1: Scalar signed F: B -> R (m=1, r=|B|), all subsets B of size 2..q
    best_ratio_Q1 = np.inf
    best_WC_Q2 = np.inf
    rng = np.random.default_rng(42)

    from itertools import combinations
    for r in range(2, q + 1):
        for B in combinations(range(q), r):
            B = list(B)
            # Quick random search + Nelder-Mead for both Q1 and Q2
            for trial in range(40):
                vals = rng.normal(size=r)
                s = np.sum(vals)
                if abs(s) < 1e-6:
                    continue
                vals = vals / s  # sum F(S) = 1
                F = np.zeros(q)
                for idx, S in enumerate(B):
                    F[S] = vals[idx]
                beta = np.array([sum(F[S] * F[(S - u) % q] for S in range(q)) for u in range(q)])
                # Check Q1: (sum beta * w) / ((1/r) * w[0])
                lhs = float(np.dot(beta, w))
                rhs = (1.0 / r) * w[0]
                ratio = lhs / rhs
                if ratio < best_ratio_Q1:
                    best_ratio_Q1 = ratio
                    best_Q1_info = (r, B, vals.copy(), lhs, rhs, beta.copy())
                # Check Q2: exact LP over g!
                g0, gvec = solve_best_g_LP(q, beta)
                wc = g0 * r
                if wc < best_WC_Q2:
                    best_WC_Q2 = wc
                    best_Q2_info = (r, B, vals.copy(), g0, wc, beta.copy(), gvec)

        # Also directly optimize Q1 over vals for B = {0, ..., r-1} and other key B's
    print(f"  [Scalar m=1 random] Best Q1 ratio (sum beta*w) / ((1/r)*w0) = {best_ratio_Q1:.6f}")
    r, B, vals, lhs, rhs, beta = best_Q1_info
    print(f"    r={r}, B={B}, F={np.round(vals,3)}, beta={np.round(beta,3)}")
    print(f"  [Scalar m=1 random] Best Q2 WC bound = {best_WC_Q2:.6f} (vs theta={th:.6f})")
    r, B, vals, g0, wc, beta, gvec = best_Q2_info
    print(f"    r={r}, B={B}, F={np.round(vals,3)}, g0={g0:.4f}, beta={np.round(beta,3)}")

    # Now optimize Q1 directly for every subset B of size 2..q using exact quadratic minimization!
    # Minimize F^T M_w F subject to 1^T F = 1, where (M_w)_{S, T} = w_{(S - T) mod q}!
    # WAIT A SECOND!
    # beta(u) = sum_S F(S) F(S - u) => sum_u w_u beta(u) = sum_{S, T in B} w_{(S-T) mod q} F(S) F(T) = F^T W_B F!
    # Since W = Circ(w) is PSD (its eigenvalues are X_{0, x} >= 0!!),
    # min_{1^T F = 1} F^T W_B F = 1 / (1^T W_B^{-1} 1)!!
    W = np.array([[w[(S - T) % q] for T in range(q)] for S in range(q)])
    print(f"\n  --- EXACT QUADRATIC OPTIMUM FOR Q1 (m=1, ALL subsets B of Z_{q}) ---")
    min_q1 = np.inf
    for r in range(1, q + 1):
        best_r_val = np.inf
        best_r_B = None
        best_r_F = None
        for B in combinations(range(q), r):
            WB = W[np.ix_(B, B)]
            # Solve min F^T WB F s.t. 1^T F = 1 using pseudoinverse (or exact check if singular!)
            evals, evecs = np.linalg.eigh(WB)
            ones = np.ones(r)
            # Check if 1 is orthogonal to nullspace of WB
            null_mask = evals < 1e-12
            if np.any(null_mask):
                proj_null = evecs[:, null_mask].T @ ones
                if np.linalg.norm(proj_null) > 1e-10:
                    # Wait: if 1 has nonzero component in nullspace, we can make F^T WB F = 0!
                    val = 0.0
                    # pick F in nullspace with 1^T F = 1
                    v = evecs[:, null_mask] @ proj_null
                    F_opt = v / np.sum(v)
                else:
                    invWB = evecs[:, ~null_mask] @ np.diag(1.0 / evals[~null_mask]) @ evecs[:, ~null_mask].T
                    F_opt = invWB @ ones
                    F_opt /= np.sum(F_opt)
                    val = float(F_opt @ WB @ F_opt)
            else:
                F_opt = np.linalg.solve(WB, ones)
                F_opt /= np.sum(F_opt)
                val = float(F_opt @ WB @ F_opt)
            ratio = val / ((1.0 / r) * w[0])
            if ratio < best_r_val:
                best_r_val = ratio
                best_r_B = B
                best_r_F = F_opt
        # Also evaluate exact LP Q2 at best_r_F!
        F_full = np.zeros(q)
        for idx, S in enumerate(best_r_B):
            F_full[S] = best_r_F[idx]
        beta = np.array([sum(F_full[S] * F_full[(S - u) % q] for S in range(q)) for u in range(q)])
        g0, gvec = solve_best_g_LP(q, beta)
        wc = g0 * r
        print(f"    |B|={r}: min_Q1_ratio={best_r_val:.6f} at B={best_r_B}, F={np.round(best_r_F,3)} | LP_WC={wc:.6f} (vs theta={th:.6f})")

    # ALSO test matrix-valued INDEFINITE F: B -> Herm_m (m=2, 3) with rank-1 indefinite matrices (+v v^T or -v v^T)!
    print(f"\n  --- MATRIX-VALUED INDEFINITE F (m=2, 3, signed rank-1 matrices) on C_{q}^1 ---")
    for m in [2, 3]:
        best_m_wc = np.inf
        best_m_q1 = np.inf
        for trial in range(500):
            # Pick B of size r = m+1 .. q
            r = int(rng.integers(m, q + 1))
            B = sorted(rng.choice(q, size=r, replace=False))
            # Build random signed rank-1 matrices F_S = s_S v_S v_S^T such that sum F_S is invertible,
            # then conjugate by A^{-1/2}?? Wait: if sum F_S is NOT PSD, we can't make it I_m by congruence,
            # so build M_S = s_S u_S u_S^T and instead enforce sum_{S in B} F_S = I_m by solving for weights!
            # Easier: pick r vectors u_S in R^m, solve for real (signed!) weights c_S such that sum c_S u_S u_S^T = I_m
            U = rng.normal(size=(r, m))
            # Sym(m) has dimension m(m+1)/2
            dim_sym = m * (m + 1) // 2
            if r < dim_sym:
                continue
            A_eq = np.zeros((dim_sym, r))
            b_eq = np.zeros(dim_sym)
            row = 0
            for i in range(m):
                for j in range(i, m):
                    for idx in range(r):
                        A_eq[row, idx] = U[idx, i] * U[idx, j]
                    b_eq[row] = 1.0 if i == j else 0.0
                    row += 1
            c_sol, _, _, _ = np.linalg.lstsq(A_eq, b_eq, rcond=None)
            if np.linalg.norm(A_eq @ c_sol - b_eq) > 1e-8:
                continue
            # Also perturb in nullspace of A_eq to get genuinely indefinite F_S!
            F_mats = [np.zeros((m, m)) for _ in range(q)]
            for idx, S in enumerate(B):
                F_mats[S] = c_sol[idx] * np.outer(U[idx], U[idx])
            # Compute beta(u) = sum_S Tr(F_S F_{S-u})
            beta = np.zeros(q)
            for u in range(q):
                beta[u] = sum(np.sum(F_mats[S] * F_mats[(S - u) % q]) for S in range(q))
            lhs = float(np.dot(beta, w))
            rhs = (m * m / r) * w[0]
            q1 = lhs / rhs
            if q1 < best_m_q1:
                best_m_q1 = q1
            g0, gvec = solve_best_g_LP(q, beta)
            wc = g0 * (r / m)
            if wc < best_m_wc:
                best_m_wc = wc
                best_m_info = (r, B, c_sol.copy(), q1, g0, wc, beta.copy())
        if best_m_wc < np.inf:
            r, B, c_sol, q1, g0, wc, beta = best_m_info
            print(f"    m={m}: best_Q1={best_m_q1:.6f}, best_WC={best_m_wc:.6f} (vs theta={th:.6f}) at r={r}, B={B}, signs={np.sign(c_sol).astype(int)}")

if __name__ == "__main__":
    test_scalar_indefinite(5)
    test_scalar_indefinite(7)
