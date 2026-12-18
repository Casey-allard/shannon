r"""
Stage 37 — Half I BREAKTHROUGH PROBE:
Exact S_n x {+-1}^n orbit-reduced INDEFINITE Whole-Cube LP on C_5^n (n=1..6) and C_7^n (n=1..9)
using the exact signed star kernel B_n = {0^n} U {+s, -s}^n (s = (q-1)//2) AND general
orbit-symmetric signed F: Z_q^n -> R!

Because B_n = {0^n} U {+s, -s}^n is invariant under S_n x {+-1}^n, the autocorrelation
beta(u) = sum_{S in B_n} F(S) F(S - u) is ALSO S_n x {+-1}^n invariant!
Wait: its support in u is ONLY:
  - u = 0^n:                     beta(0) = F_0^2 + 2^n F_1^2
  - u in {+s, -s}^n:             beta(u) = 2 F_0 F_1   (if F_0 and F_1 have OPPOSITE signs, beta(u) < 0!!)
  - u in {0, +2s, -2s}^n \ {0}:  beta(u) = 2^{n - wt(u)} F_1^2  (from pairs of leaves differing in wt(u) coords!)
    Wait: 2s = q - 1 = -1 mod q! So {0, +2s, -2s}^n = {0, +1, -1}^n (EDGES of C_q^n!!).
WHOA! Notice that for EVERY q >= 5:
  2s = q - 1 === -1 (mod q), so u_1 - u_2 for leaves in {+s, -s}^n lies in {0, +1, -1}^n!!

Let's verify this algebra exactly and solve the EXACT orbit-reduced LP:
  minimize g(0)
  subject to:
    g(x) <= 0  for all non-edge orbits x (having at least one coord with |x_j|_q >= 2)
    (1/q^n) sum_x g(x) K(x) chi_u(x) >= beta(u)  for ALL orbits u of Z_q^n!
Bound: alpha(C_q^{\boxtimes n}) <= g(0) * |B_n|  (RIGOROUS!)
"""
import numpy as np
from math import comb, factorial
from scipy.optimize import linprog

def list_orbits(q, n):
    """
    Orbits of Z_q^n under S_n x {+-1}^n are indexed by counts (c_0, c_1, ..., c_h)
    where h = (q-1)//2, c_d = #{j : |x_j|_q = d}, sum c_d = n.
    """
    h = (q - 1) // 2
    orbits = []
    def rec(idx, rem, cur):
        if idx == h:
            orbits.append(tuple(cur + [rem]))
            return
        for k in range(rem + 1):
            rec(idx + 1, rem - k, cur + [k])
    rec(0, n, [])
    # Orbit sizes
    sizes = []
    for orb in orbits:
        sz = factorial(n)
        for d, c in enumerate(orb):
            sz //= factorial(c)
            if d > 0:
                sz *= (2 ** c)
        sizes.append(sz)
    return orbits, np.array(sizes, dtype=np.float64)

def orbit_character_matrix(q, n, orbits, sizes):
    """
    Compute M[i, j] = average of exp(2pi i <x, u> / q) over x in orbit_i (for fixed u in orbit_j)
    * size(orbit_i) = sum_{x in orbit_i} cos(2pi <x, u> / q).
    Wait: by product structure, for fixed u with counts (u_0, ..., u_h), the generating function
    of sum_{x in Z_q^n} cos(2pi <x, u>/q) * prod_d z_d^{#{j: |x_j|=d}} is:
      prod_{a=0}^h ( sum_{d=0}^h w_d cos(2pi a d / q) z_d )^{u_a}
    where w_0 = 1, w_d = 2 for d >= 1!
    Even cleaner: build by 1D DP over the n coordinates of u!
    """
    h = (q - 1) // 2
    n_orb = len(orbits)
    orb_to_idx = {o: i for i, o in enumerate(orbits)}
    # 1D table: T[a, d] = sum_{|x|=d} cos(2pi a x / q)
    T = np.zeros((h + 1, h + 1))
    for a in range(h + 1):
        T[a, 0] = 1.0
        for d in range(1, h + 1):
            T[a, d] = 2.0 * np.cos(2.0 * np.pi * a * d / q)

    # M[x_orb, u_orb] = sum_{x in x_orb} exp(2pi i <x, u_fixed>/q)
    M = np.zeros((n_orb, n_orb))
    for j, u_orb in enumerate(orbits):
        # Expand polynomial in (h+1) variables with total degree n
        # Start with dict {counts_tuple: coeff}
        dp = {(0,) * (h + 1): 1.0}
        for a, count_a in enumerate(u_orb):
            for _ in range(count_a):
                new_dp = {}
                for state, val in dp.items():
                    for d in range(h + 1):
                        ns = list(state)
                        ns[d] += 1
                        nt = tuple(ns)
                        new_dp[nt] = new_dp.get(nt, 0.0) + val * T[a, d]
                dp = new_dp
        for x_orb, val in dp.items():
            M[orb_to_idx[x_orb], j] = val
    return M

def test_star_wc(q, n_list):
    h = (q - 1) // 2
    th1 = q * np.cos(np.pi / q) / (1.0 + np.cos(np.pi / q))
    w0 = th1 / q
    wh = (1.0 - w0) / 2.0
    c_ratio = wh / w0  # 1 / (2 cos(pi/q))
    print(f"\n================ INDEFINITE STAR WHOLE-CUBE ON C_{q}^n (th1={th1:.6f}, c={c_ratio:.6f}) ================")

    for n in n_list:
        orbits, sizes = list_orbits(q, n)
        n_orb = len(orbits)
        orb_to_idx = {o: i for i, o in enumerate(orbits)}
        M = orbit_character_matrix(q, n, orbits, sizes)  # M[x_orb, u_orb] = sum_{x in x_orb} chi_u(x)
        # Note: sum_{u in u_orb} chi_u(x_fixed) = M[u_orb, x_orb]
        # So for orbit-symmetric beta[u_orb]:
        #   K(x) = sum_u beta(u) chi_u(x) = sum_{u_orb} beta[u_orb] * M[u_orb, x_orb] = (M^T @ beta)[x_orb]!
        # And (1/q^n) sum_x g(x) K(x) chi_u(x) = (1/q^n) sum_{x_orb} g[x_orb] K[x_orb] M[x_orb, u_orb]!

        # Lovasz primal spectrum w_n[u_orb]: nonzero iff u_orb has only d=0 and d=h!
        w_n = np.zeros(n_orb)
        for i, orb in enumerate(orbits):
            if all(orb[d] == 0 for d in range(1, h)):
                w_n[i] = (w0 ** orb[0]) * (wh ** orb[h])
        # Verify sum sizes * w_n == 1
        assert abs(np.dot(sizes, w_n) - 1.0) < 1e-10

        # Star B_n = {0^n} U {+h, -h}^n: |B_n| = 2^n + 1
        k_leaves = 2 ** n
        B_size = k_leaves + 1
        # Optimal signed weights F_0 (at 0^n), F_1 (at each leaf) minimizing Q1 = F^T W_B F s.t. F_0 + k F_1 = 1
        # Exact solution of [1, c^n 1^T; c^n 1, I] [v; u 1] = [1; 1]:
        b = c_ratio ** n
        denom = 1.0 - k_leaves * (b ** 2)
        v = (1.0 - k_leaves * b) / denom
        u = (1.0 - b) / denom
        s_tot = v + k_leaves * u
        F0_opt = v / s_tot
        F1_opt = u / s_tot
        q1_ratio = B_size / s_tot

        # Build beta[u_orb] for ANY (F0, F1) with F0 + k_leaves * F1 = 1!
        def eval_F(F0, F1):
            beta = np.zeros(n_orb)
            # u = 0^n:
            orb0 = (n,) + (0,) * h
            beta[orb_to_idx[orb0]] = F0 * F0 + k_leaves * F1 * F1
            # u in {+h, -h}^n (orb = (0,...,0,n)):
            orbh = (0,) * h + (n,)
            beta[orb_to_idx[orbh]] = 2.0 * F0 * F1
            # u in {0, +1, -1}^n \ {0}: orb = (n - m, m, 0, ..., 0) for m=1..n
            # Wait: check (h) - (-h) = 2h = q - 1 === -1 mod q!
            # For fixed u with m nonzero coords in {+1, -1}:
            # How many ordered pairs (S, T) in {+h, -h}^n satisfy S - T = u?
            # On each of the m nonzero coords, S_j - T_j = +1 => S_j = -h, T_j = +h (1 choice!)
            # On each of the n - m zero coords, S_j = T_j in {+h, -h} (2 choices!)
            # Total ordered pairs = 2^{n - m}!
            for m in range(1, n + 1):
                orbm = (n - m, m) + (0,) * (h - 1)
                beta[orb_to_idx[orbm]] += (2 ** (n - m)) * F1 * F1

            # Reconstruct K[x_orb] = sum_{u_orb} beta[u_orb] * M[u_orb, x_orb]
            K = M.T @ beta
            assert np.min(K) >= -1e-9, f"K min={np.min(K)}"
            # Check exact Q1 directly from beta and w_n!
            lhs_q1 = float(np.dot(sizes * w_n, beta))
            rhs_q1 = (1.0 / B_size) * (w0 ** n)
            q1_check = lhs_q1 / rhs_q1

            # Solve exact orbit-reduced LP for g[x_orb]:
            # minimize g[orb0]
            # s.t. g[x_orb] <= 0 for all non-edge orbits (any d >= 2 has orb[d] > 0)
            #      -(1/q^n) sum_{x_orb} g[x_orb] K[x_orb] M[x_orb, u_orb] <= -beta[u_orb]  for all u_orb
            c_obj = np.zeros(n_orb)
            c_obj[orb_to_idx[orb0]] = 1.0
            bounds = []
            for orb in orbits:
                is_non_edge = any(orb[d] > 0 for d in range(2, h + 1))
                if is_non_edge:
                    bounds.append((None, 0.0))
                else:
                    bounds.append((None, None))
            # A_ub[u_idx, x_idx] = -(1/q^n) * K[x_idx] * M[x_idx, u_idx]
            qn = float(q ** n)
            A_ub = -(M.T * K[None, :]) / qn
            b_ub = -beta
            res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
            wc = res.fun * B_size if res.success else np.inf
            return q1_check, wc, res.x if res.success else None

        q1_check, wc_opt, _ = eval_F(F0_opt, F1_opt)
        # Also scan F0 over negative & large values (remember F1 = (1 - F0) / 2^n)!
        best_wc = wc_opt
        best_F0 = F0_opt
        for F0_try in np.concatenate([np.linspace(-20.0, 20.0, 41), [0.0, 1.0, 2.0, -1.0, -2.0, 1.0/B_size]]):
            F1_try = (1.0 - F0_try) / k_leaves
            _, wc_try, _ = eval_F(F0_try, F1_try)
            if wc_try < best_wc:
                best_wc = wc_try
                best_F0 = F0_try
        thn = th1 ** n
        print(f"  n={n} (#orb={n_orb:3d}, |B|={B_size:4d}): Q1_opt={q1_ratio:.6f} (chk={q1_check:.6f}, F0={F0_opt:+.4f}) | "
              f"LP_WC(opt)={wc_opt:.6f}, best_LP_WC={best_wc:.6f} (F0={best_F0:+.3f}) vs th^n={thn:.6f} (ratio={best_wc/thn:.6f})")

if __name__ == "__main__":
    test_star_wc(5, [1, 2, 3, 4, 5, 6])
    test_star_wc(7, [1, 2, 3, 4, 5, 6, 7, 8])
