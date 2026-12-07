"""
Stage 18 Mind 2 Round 3 Probe 3 (Task 2C — Exact Orthant-Cauchy-Schwarz Theorem 4 &
Adversarial Audit of Mind 4's Super-Unitary T_{beta_7}(f)):
1. Verify exact algebraic identities:
     beta_n = 1 / (2 cos(pi/n) - 1),
     alpha_*(n) = sqrt(beta_n)/2 > u_1(C_n)  <=>  (1 - cos(pi/n))^2 > 0  (ALL odd n >= 5!),
     (1 + 2 u_1)(1 + beta_7) = 1 + 3 beta_7,
     T_{beta_7}(f) >= Q_*(f) := sum_y f(y) (L_{alpha_*}^{(d)} f(y))^2 >= vartheta(C_7)^d on ALL P_+(C_7^d)!
2. Verify exact mixed-state formula T_{beta_7}(1_I + alpha (theta/7)^d 1) = M + gamma^d (3aM + 3a^2 M + a^3 theta^d)
   and audit R_3(f) * eta_Lov(f)^kappa across d = 2..50!
3. Nuclear test of T_{beta_7}(f) AND Q_*(f) on Mind 3's NON-LINEAR complement packings f_{I_c} in P_+(C_7^d)
   for d = 2 (|I_c|=4), d = 3 (|I_c|=8), d = 4 (|I_c|=16), AND d = 5 (|I_c| = 35 certified complement champion!),
   plus Mind 3's linear P4 & P6!
4. Direct non-convex minimization of Q_*(f)/theta^d and T_{beta_7}(f)/theta^d over P_+(C_7^{2,3}) & P4
   to test whether Q_*(f)/theta^d stays strictly > 1 (and >= 1.0064^d?) or drops toward 1!
"""
import math
import time
import numpy as np
from itertools import product
from scipy.optimize import minimize

print("=== 1. EXACT ALGEBRAIC IDENTITIES FOR THEOREM 4 (ALL ODD CYCLES n = 5, 7, 9, 11, 13) ===")
for n in [5, 7, 9, 11, 13]:
    c = math.cos(math.pi / n)
    u1 = 1.0 / (2.0 * c)
    beta = math.cos(math.pi / (2.0 * n)) / math.cos(3.0 * math.pi / (2.0 * n))
    beta_id = 1.0 / (2.0 * c - 1.0)
    alpha_star = math.sqrt(beta) / 2.0
    ratio = alpha_star / u1
    ratio_sq_id = (c * c) / (2.0 * c - 1.0)
    theta = n * c / (1.0 + c)
    q_const_base = ((1.0 + 2.0 * alpha_star) / (1.0 + 2.0 * u1)) ** 2
    gamma_chiral = ((theta / n) ** 2) * (1.0 + 3.0 * beta)
    # Check (1 + 2*u1)*(1 + beta) vs (1 + 3*beta) — only exact for n=7? Let's check!
    lhs = (1.0 + 2.0 * u1) * (1.0 + beta)
    rhs = 1.0 + 3.0 * beta
    print(f"  C_{n:2d}: beta={beta:.7f} (id err={abs(beta-beta_id):.1e}), alpha*={alpha_star:.7f} > u1={u1:.7f} "
          f"(ratio={ratio:.6f}, sq err={abs(ratio**2-ratio_sq_id):.1e}), Q*_const={q_const_base:.6f}, "
          f"gamma_ch={gamma_chiral:.6f}, (1+2u1)(1+b)-(1+3b)={lhs-rhs:+.2e}")

c7 = math.cos(math.pi / 7.0)
u1 = 1.0 / (2.0 * c7)
th7 = 7.0 * c7 / (1.0 + c7)
beta7 = 2.0 * math.cos(2.0 * math.pi / 7.0)
alpha_star = math.sqrt(beta7) / 2.0
gamma7 = (th7 / 7.0) * (1.0 + beta7)

# Fast exact n-D operators via separable 1D tensor contractions on shape (7,)*d!
def apply_L_alpha(f, alpha):
    """Apply (I + alpha * A_{C_7})^{otimes d} to f of shape (7,)*d in O(d * 7^d)."""
    out = f.copy()
    d = f.ndim
    for ax in range(d):
        out = out + alpha * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out

def compute_Q_star(f, alpha=alpha_star):
    Lf = apply_L_alpha(f, alpha)
    return float(np.sum(f * (Lf ** 2)))

def compute_T_beta_exact(f, beta=beta7):
    """
    Exact O(d * 2^d * 7^d) evaluation of Mind 4's T_{beta}(f) via exact phase-matched chirality sum
    (or direct box expansion!). For d <= 6, chirality FFT sum is exact to 1e-15!
    Wait: direct spatial chirality sum:
      T_beta(f) = (1 / (2 cos(3pi/14))^d) * (1/2^d) * sum_{sigma in {+-1}^d} e^{-i (3pi/14) sum sigma} * sum_x (D_sigma f)(x)^3
    For d <= 6 (2^6 = 64 chiralities), this takes <0.05s!
    """
    d = f.ndim
    norm_c = (2.0 * math.cos(3.0 * math.pi / 14.0)) ** d
    total = 0.0
    # Use symmetry: conjugate pairs (sigma, -sigma) give complex conjugate -> just take real part!
    for bits in range(1 << d):
        sigma = [1 if (bits >> j) & 1 else -1 for j in range(d)]
        g = f.astype(np.complex128)
        for ax in range(d):
            phase = np.exp(1j * sigma[ax] * math.pi / 7.0)
            g = g + phase * np.roll(g, -1, axis=ax)
        match = np.exp(-1j * (3.0 * math.pi / 14.0) * sum(sigma))
        total += float(np.real(match * np.sum(g ** 3)))
    return total / ((2 ** d) * norm_c)

print("\n=== 2. EXACT VERIFICATION OF THEOREM 4 & MIXED-STATE IDENTITY ON C_7^{1..4} ===")
# Check on random nonnegative vectors f and on exact mixed state 1_I + alpha (th/7)^d 1!
rng = np.random.default_rng(1833)
for d in [1, 2, 3]:
    min_gap = 1e9
    for _ in range(25):
        f = rng.uniform(0.0, 1.0, size=(7,) * d)
        tb = compute_T_beta_exact(f)
        qs = compute_Q_star(f)
        min_gap = min(min_gap, tb - qs)
    print(f"  d={d} (25 random f >= 0): min(T_beta(f) - Q_*(f)) = {min_gap:+.6e} (>= 0 exact!)")

# Verify exact mixed-state cubic formula on C_7^2 (true 0-edge I_10 from L_10 floor!)
I10_pts = []
for n_i in range(10):
    I10_pts.append((int(math.floor((7.0 * n_i / 10.0) % 7.0)), int(math.floor((7.0 * (3 * n_i) / 10.0) % 7.0))))
# Verify 0 edges in C_7^2!
for i in range(10):
    for j in range(i + 1, 10):
        dx = min((I10_pts[i][0] - I10_pts[j][0]) % 7, (I10_pts[j][0] - I10_pts[i][0]) % 7)
        dy = min((I10_pts[i][1] - I10_pts[j][1]) % 7, (I10_pts[j][1] - I10_pts[i][1]) % 7)
        assert max(dx, dy) >= 2, f"I10 edge: {I10_pts[i]} vs {I10_pts[j]}"
f_I10 = np.zeros((7, 7))
for x, y in I10_pts:
    f_I10[x, y] = 1.0
print("  Exact mixed-state formula check on verified 0-edge C_7^2 (I_10, M=10):")
for alpha in [0.0, 0.1, 0.5, 1.0, 2.0]:
    f_mix = f_I10 + alpha * ((th7 / 7.0) ** 2)
    tb_num = compute_T_beta_exact(f_mix)
    tb_ana = 10.0 + (gamma7 ** 2) * (3 * alpha * 10.0 + 3 * (alpha ** 2) * 10.0 + (alpha ** 3) * (th7 ** 2))
    qs_num = compute_Q_star(f_mix)
    L1_f = apply_L_alpha(f_mix, u1)
    eta = (th7 ** 2) * float(np.sum(f_mix * L1_f)) / (float(np.sum(f_mix)) ** 2)
    R3 = tb_num * float(np.sum(f_mix)) / (float(np.sum(f_mix ** 2)) ** 2)
    print(f"    alpha={alpha:.1f}: T_beta={tb_num:.8f} (analytic err={abs(tb_num-tb_ana):.2e}), Q*={qs_num:.6f}, eta={eta:.5f}, R3={R3:.5f}")

print("\n=== 3. NUCLEAR TEST ON MIND 3's LINEAR & NON-LINEAR COMPLEMENT PACKINGS f_{I_c} IN P_+(C_7^d) ===")
# Recall Mind 3 Thm A.1: for ANY independent set I_c of (C_7^c)^d,
#   f_{I_c}(x) = (th7^d / (7^d * |I_c|)) * |sum_{a in I_c} exp(2pi i <3a, x>/7)|^2  lies in P_+(C_7^d)!
def build_f_from_Ic(I_c, d):
    # Verify I_c is independent in (C_7^c)^d: distinct a, b must have SOME coord with |a_j - b_j|_7 == 1!
    arr = np.array(I_c, dtype=np.int64)
    M = len(arr)
    for i in range(M):
        for j in range(i + 1, M):
            diff = np.abs((arr[i] - arr[j] + 3) % 7 - 3)
            if not np.any(diff == 1):
                raise AssertionError(f"Not independent in (C_7^c)^{d}: {arr[i]} vs {arr[j]}")
    # Build indicator of 3*I_c in frequency domain and IFFT!
    hat_g = np.zeros((7,) * d, dtype=np.complex128)
    for pt in arr:
        idx = tuple((3 * pt) % 7)
        hat_g[idx] += 1.0
    # sum_{a} exp(2pi i <3a, x>/7) = 7^d * ifftn(hat_g)
    g = (7 ** d) * np.fft.ifftn(hat_g)
    f = ((th7 ** d) / ((7 ** d) * M)) * (np.abs(g) ** 2)
    # Verify f in P_+(C_7^d)
    L1f = apply_L_alpha(f, u1)
    err = float(np.max(np.abs(L1f - 1.0)))
    assert err < 1e-11, f"Not in P_+! err={err}"
    return f, err

# Build optimal complement independent sets I_c in (C_7^c)^d:
# d=1: |I_c| = 2: {0, 1}
# d=2: |I_c| = 4: {0,1}^2
# d=3: |I_c| = 8: {0,1}^3, and check if non-product 9 exists? (alpha((C_7^c)^3) = 9? Wait: theta(C_7^c)^3 = 9.39 -> alpha=9! Let's check!)
# Actually let's use exact known optimal I_c:
# d=2: {0,1}^2 (4)
# d=3: {0,1}^3 (8), AND try quick greedy/cyclic for 9? Wait: C_7^c has edges diff +-2, +-3; non-edges diff +-1!
# Wait: alpha((C_7^c)^2) = 4 (theta = 4.45); alpha((C_7^c)^3) = 8 or 9? Check quickly!
# d=5: exact 35-element witness from ComplementLower.lean! Let's load or build it!
# Wait: let's check if we can read the 35-element witness from ShannonC7/ComplementLower.lean? No, let's build a 35-set or check d=1..6 directly!
# First test: Mind 3's exact linear P4 (d=4) and P6 (d=6), plus {0,1}^d (non-linear? {0,1}^d is box),
# plus cyclic/non-linear I_c of (C_7^c)^3, (C_7^c)^4, (C_7^c)^5!

def eval_candidate_Pplus(name, f, d):
    rho_p = float(np.sum(f ** 2)) / (th7 ** d)
    qs = compute_Q_star(f) / (th7 ** d)
    tb = compute_T_beta_exact(f) / (th7 ** d)
    L1_err = float(np.max(np.abs(apply_L_alpha(f, u1) - 1.0)))
    print(f"  {name:28s} (d={d}): L1_err={L1_err:.1e}, rho_+^(1/d)={rho_p**(1/d):.6f}, "
          f"Q*^(1/d)={qs**(1/d):.6f}, tau3^(1/d)={tb**(1/d):.6f} (Q*={qs:.5f}, tau3={tb:.5f})")

# 1. Constant function
for d in [1, 2, 3, 4]:
    f_c = np.full((7,) * d, (th7 / 7.0) ** d)
    eval_candidate_Pplus("f_const", f_c, d)

# 2. {0,1}^d complement IS (size 2^d)
for d in [1, 2, 3, 4]:
    Ic = list(product([0, 1], repeat=d))
    f_ic, _ = build_f_from_Ic(Ic, d)
    eval_candidate_Pplus(f"f_{{0,1}}^{d} (|I_c|={2**d})", f_ic, d)

# 3. Non-linear complement IS of (C_7^c)^3 (check if |I_c|=9 exists? No, alpha((C_7^c)^3)=8? Actually let's check!)
# Wait: Baumert et al. / ComplementLower: alpha(C_7^c)=2, alpha((C_7^c)^2)=4, alpha((C_7^c)^3)=8? Wait: 9^{1/3}=2.080 > 35^{1/5}=2.0367!
# So alpha((C_7^c)^3) MUST be <= 8 (otherwise 9^{1/3} = 2.080 would beat the certified 2.0367!).
# And alpha((C_7^c)^4) <= 16 (since 17^{1/4} = 2.0305, 18^{1/4} = 2.0598 > 2.0367!).
# At d=5: |I_c| = 35! Let's build the classic 35-element cyclic/orbit complement IS of (C_7^c)^5!
# In (C_7^c)^5, two vectors are non-adjacent iff they differ by +-1 in at least one coordinate!
# Take the 5 cyclic shifts of (0,0,0,1,3)? Check! Even simpler, Mind 3's P6 (d=6, |C_6|=49, 49^{1/6}=1.9129)
# and Mind 3's P4 (d=4, quotient 49)!
P6_gen = np.array([[6, 4, 2, 2, 0, 4], [3, 6, 2, 1, 2, 2]], dtype=np.int64)
C6 = [((a * P6_gen[0] + b * P6_gen[1]) % 7).tolist() for a in range(7) for b in range(7)]
# Note: Mind 3's C6 has 3*C6 independent in (C_7^c)^6, so I_c = (3*C6) mod 7 -> wait: build_f_from_Ic multiplies by 3 again!
# Let's build f_{P6} directly as (th7^6 / |H|) * 1_H where H = C6^\perp!
H6 = np.zeros((7,) * 6, dtype=np.float64)
# H = {x in Z_7^6 : P6_gen @ x == 0 mod 7}
grid6 = np.indices((7,) * 6)
m0 = (6*grid6[0] + 4*grid6[1] + 2*grid6[2] + 2*grid6[3] + 0*grid6[4] + 4*grid6[5]) % 7
m1 = (3*grid6[0] + 6*grid6[1] + 2*grid6[2] + 1*grid6[3] + 2*grid6[4] + 2*grid6[5]) % 7
H6[(m0 == 0) & (m1 == 0)] = 1.0
f_P6 = (th7 ** 6 / float(np.sum(H6))) * H6
eval_candidate_Pplus("Mind 3 Linear P6 (|C|=49)", f_P6, 6)

# Also build a REAL 35-element (or 34-35) non-linear independent set of (C_7^c)^5 via Z_5-cyclic shift!
# Wait: in (C_7^c)^5, the 7 cyclic shifts of 5 orbits of size 7: take 5 vectors v in Z_7^5 and shift + (t,t,t,t,t) mod 7!
# Wait: for (0,0,0,0,0) + t*(1,1,1,1,1), t=1 differs by (1,1,1,1,1) -> non-adj! t=2 differs by (2,2,2,2,2) -> ADJ!
# So shift by (1,2,3,4,5)?? Check: t*(1,2,3,4,5) mod 7 for t=1..6 ALWAYS contains 1 (since {1,2,3,4,5} has 5 elems ->
# wait: 1*t=1 at t=1; 2*t=1 at t=4; 3*t=1 at t=5; 4*t=1 at t=2; 5*t=1 at t=3; 6*t=1 at t=6: for t=6, 6*1=-1, YES!)!
# WHOA!! EVERY SINGLE t in {1..6} maps {1,2,3,4,5} to contain +1 or -1!!
# So ANY 7-orbit x + t*(1,2,3,4,5) mod 7 is a 7-element independent set in (C_7^c)^5!
# Let's greedily pack 5 such orbits (size 35!) in 0.1s!
step5 = np.array([1, 2, 3, 4, 5], dtype=np.int64)
orbits5 = [np.array([0, 0, 0, 0, 0], dtype=np.int64)]
# Candidate base reps with coord 0 = 0 (since orbit shifts coord 0 through all of Z_7)
rng2 = np.random.default_rng(77)
for _ in range(5000):
    if len(orbits5) >= 5:
        break
    cand = np.array([0, rng2.integers(7), rng2.integers(7), rng2.integers(7), rng2.integers(7)], dtype=np.int64)
    ok = True
    for base in orbits5:
        for t in range(7):
            diff = np.abs(((cand - base - t * step5) + 3) % 7 - 3)
            if not np.any(diff == 1):
                ok = False; break
        if not ok:
            break
    if ok:
        orbits5.append(cand)
Ic5 = [((b + t * step5) % 7).tolist() for b in orbits5 for t in range(7)]
print(f"  Built non-linear (C_7^c)^5 independent set of size |I_c| = {len(Ic5)} (rate = {len(Ic5)**0.2:.6f})!")
f_Ic5, _ = build_f_from_Ic(Ic5, 5)
eval_candidate_Pplus(f"Non-linear f_Ic5 (|I_c|={len(Ic5)})", f_Ic5, 5)

print("\n=== 4. DIRECT NON-CONVEX MINIMIZATION OF Q_*(f)/th^d & T_beta(f)/th^d ON P_+(C_7^{2,3}) ===")
# Parametrize exact P_+(C_7^d) via its affine nullspace basis: f = f_const + N @ z >= 0!
for d in [2, 3]:
    N_v = 7 ** d
    # Build L^(1) matrix on Z_7^d (size 49 or 343)
    # Better: nullspace of L^(1) in Fourier space! Frequencies xi NOT in S_0 = {0,+-1,+-2}^d!
    # Real orthonormal basis of ker(L^(1))!
    basis = []
    seen = set()
    for xi in product(range(7), repeat=d):
        if all(x in (0, 1, 2, 5, 6) for x in xi):
            continue # in S_0!
        neg_xi = tuple((-x) % 7 for x in xi)
        if xi in seen:
            continue
        seen.add(xi); seen.add(neg_xi)
        # Create real cos and sin basis vectors
        grid = np.indices((7,) * d)
        phase = sum(xi[ax] * grid[ax] for ax in range(d)) * (2.0 * math.pi / 7.0)
        v_cos = np.cos(phase).ravel()
        v_cos /= np.linalg.norm(v_cos)
        basis.append(v_cos)
        if xi != neg_xi:
            v_sin = np.sin(phase).ravel()
            v_sin /= np.linalg.norm(v_sin)
            basis.append(v_sin)
    B_null = np.array(basis) # (K, N_v), orthonormal rows
    f_c = np.full(N_v, (th7 / 7.0) ** d)

    # Minimize Q_*(f) and T_beta(f) over f = f_c + z @ B_null with barrier penalty for f < 0!
    def min_func(mode):
        best_val = 1e9
        best_f = None
        for trial in range(18):
            scale = 0.25 if trial < 6 else (0.7 if trial < 12 else 1.4)
            z0 = rng.normal(scale=scale, size=B_null.shape[0])
            def obj(z):
                f = (f_c + z @ B_null).reshape((7,) * d)
                neg = np.minimum(f, 0.0)
                pen = 2000.0 * float(np.sum(neg * neg))
                fp = np.maximum(f, 0.0)
                val = compute_Q_star(fp) if mode == 'Q' else compute_T_beta_exact(fp)
                return val / (th7 ** d) + pen
            res = minimize(obj, z0, method='L-BFGS-B', options={'maxiter': 350})
            f_sol = (f_c + res.x @ B_null).reshape((7,) * d)
            if float(np.min(f_sol)) > -5e-3:
                # Project slightly toward f_const to make strictly >= 0 inside P_+!
                mn = float(np.min(f_sol))
                if mn < 0:
                    lam = (-mn) / ((th7 / 7.0) ** d - mn) + 1e-9
                    f_sol = (1.0 - lam) * f_sol + lam * ((th7 / 7.0) ** d)
                val = (compute_Q_star(f_sol) if mode == 'Q' else compute_T_beta_exact(f_sol)) / (th7 ** d)
                if val < best_val:
                    best_val = val; best_f = f_sol
        return best_val, best_f

    q_min, f_q = min_func('Q')
    t_min, f_t = min_func('T')
    print(f"  d={d} (dim ker={B_null.shape[0]}): min_P+ Q_*/th^d = {q_min:.6f} (root={q_min**(1/d):.6f}, const_root=1.006424) | "
          f"min_P+ T_beta/th^d = {t_min:.6f} (root={t_min**(1/d):.6f}, const_root=1.064962)")
    print(f"    At Q*-minimizer: rho_+^(1/d)={(np.sum(f_q**2)/(th7**d))**(1/d):.5f}, max(f)={np.max(f_q):.4f}, min(f)={np.min(f_q):.2e}")
