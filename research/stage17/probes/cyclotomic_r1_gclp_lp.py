import numpy as np
from scipy.optimize import linprog
from math import comb

t1 = 2 * np.cos(np.pi / 7)
u1 = 1.0 / t1
theta7 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))

# Generate all Kraft-feasible integer profiles c = (c_1, ..., c_d) for x not in I:
# Note: Exact sign-separated codes C subset {-1,0,1}^d satisfy:
#   1) sum_{h=1}^d c_h * 2^{-h} <= 1   (Kraft)
#   2) c_h <= comb(d, h) * 2^h         (max possible at shell h)
#   3) Stronger exact feasibility: at d=1..4 we can even check exact max c_h or just Kraft first!
# Wait: for maximal IS, sum c_h >= 1 (cannot be all-zero profile!).
# Let's test BOTH (a) Kraft-only profiles (exact sound relaxation for ALL d!) and (b) exact realizable sign-separated profiles for d=1..3!

def gen_kraft_profiles(d, allow_zero=False):
    # Enumerate integer tuples (c_1, ..., c_d) with sum c_h * 2^{d-h} <= 2^d
    # and c_h <= comb(d, h) * 2^h
    cap = 1 << d
    weights = [1 << (d - h) for h in range(1, d + 1)]
    max_c = [min(cap // weights[h - 1], comb(d, h) * (1 << h)) for h in range(1, d + 1)]
    # Further exact 1-step tightening: if c_1 == 2, then all other c_h == 0 (since (+1,0..) and (-1,0..) cover {-1,1}^d!)
    # Wait: Kraft ALREADY enforces that! Because weight of c_1 is 2^{d-1}, so c_1 = 2 uses cap = 2^d!
    profiles = []
    def rec(idx, rem, cur):
        if idx == d:
            if allow_zero or any(x > 0 for x in cur):
                profiles.append(tuple(cur))
            return
        w = weights[idx]
        ub = min(max_c[idx], rem // w)
        for v in range(ub + 1):
            cur.append(v)
            rec(idx + 1, rem - v * w, cur)
            cur.pop()
    rec(0, cap, [])
    return profiles

def solve_gclp_lp(d, allow_zero=False):
    profiles = gen_kraft_profiles(d, allow_zero=allow_zero)
    P_arr = np.array(profiles, dtype=float) # shape (N, d)
    N = len(profiles)
    # Add the x in I profile c = (1, 0, ..., 0) separately: weight p0 = M / 7^d
    # Variables: x = [pi_0, ..., pi_{N-1}, M_norm] where M_norm = M / 7^d
    # Constraints:
    #   sum_i pi_i + M_norm = 1
    #   For each h=1..d: sum_i pi_i * c_{i,h} - comb(d,h)*2^h * M_norm = 0
    #   GCLP variance: sum_i pi_i * (psi1(c_i) - 1)^2 + (7^d / theta7^d) * M_norm <= 1
    #     Wait: check! E[(psi1 - 1)^2] = sum_{x not in I} (1/7^d)(psi1-1)^2 <= 1 - M / theta7^d
    #     <=> sum_i pi_i * (psi1(c_i) - 1)^2 + (7 / theta7)^d * M_norm <= 1 !!
    # Objective: MAXIMIZE M_norm (so minimize -M_norm)!
    u_pows = np.array([u1 ** h for h in range(1, d + 1)])
    psi1 = P_arr @ u_pows
    def_sq = (psi1 - 1.0) ** 2

    c_obj = np.zeros(N + 1)
    c_obj[N] = -1.0

    # Equality constraints: d + 1 rows
    A_eq = np.zeros((d + 1, N + 1))
    b_eq = np.zeros(d + 1)
    # Row 0: sum pi_i + M_norm = 1
    A_eq[0, :N] = 1.0
    A_eq[0, N] = 1.0
    b_eq[0] = 1.0
    # Rows 1..d: shell marginals
    for h in range(1, d + 1):
        A_eq[h, :N] = P_arr[:, h - 1]
        A_eq[h, N] = -comb(d, h) * (2 ** h)
        b_eq[h] = 0.0

    # Inequality constraint: GCLP variance
    A_ub = np.zeros((1, N + 1))
    A_ub[0, :N] = def_sq
    A_ub[0, N] = (7.0 / theta7) ** d
    b_ub = np.array([1.0])

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method='highs')
    M_max = (-res.fun) * (7 ** d)
    # Also find the active profiles
    pi = res.x[:N]
    act = [(profiles[i], pi[i], psi1[i]) for i in range(N) if pi[i] > 1e-6]
    return N, M_max, M_max ** (1.0 / d), theta7 ** d, act

print("=== GCLP Profile-Transport LP Bound on alpha(C_7^d) ===")
for allow_zero in [False, True]:
    tag = "All IS (allow empty N_I)" if allow_zero else "Maximal IS (N_I != empty)"
    print(f"\n--- {tag} ---")
    for d in range(1, 7):
        N, M_max, root, thd, act = solve_gclp_lp(d, allow_zero=allow_zero)
        print(f"  d={d} (|C_d|={N:5d}): M_GCLP <= {M_max:10.4f} (theta^d={thd:10.4f}, M^(1/d)={root:.6f} vs theta={theta7:.6f})")
        if d <= 4:
            for prof, w, pval in act[:5]:
                print(f"       active prof {prof}: pi={w:.4f}, psi1={pval:.5f}, |psi1-1|={abs(pval-1):.5f}")
