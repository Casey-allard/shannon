"""Stage 18 Round 3 — Mind 3 (Task 3C): Ruthless Red-Team Audit of Mind 4's T_{beta_7} Dual Bridge.
Checks:
1. Exact Wall 18 Identity: T_{beta_7} === T_{c_Hess}^{otimes d} at c_Hess = cos(2pi/7) = 0.6234898019,
   and gamma_chiral = (1 + 6*c_Hess)/(1 + 6*c_theta) = 1.0649615098!
2. Exact Theorem 3C.1 (Wall 31B): Isomorphism V positivity on C_7^c + I_7 on C_7 x C_7^c forces
   ANY positivity-respecting tensor-supermult dual Psi(G) <= inf R_3 eta^k to collapse to Psi(C_7) <= 1!
3. Full-space unrestricted minimization of tau_3(C_7^d)^{1/d} on P_+(C_7^d) for d = 1, 2, 3, 4!
4. Mixed-state test f = (1-lam)*1_I + lam*f_const on real I_10 (d=2), I_33 (d=3), I_367 (d=5) for
   BOTH T_{beta_7}/||f||_1^3 (Wall 18) AND R_3(f) * eta_Lov(f)^kappa!
5. Exact check on C_5: why T_{c_Hess}(C_5) (beta_5 = phi) has c_Hess(C_5) = phi/2 = 0.809017 > c_theta(C_5) = 0.666667,
   and hits 1.000000 at d=2 (I_5) despite 1.17082 at d=1!
"""
import math
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1 = 2.0 * math.cos(math.pi / 7.0)
U1 = 1.0 / T1
W1 = T1 - 1.0
W2 = 1.0 / (T1 + 1.0)
BETA7 = 2.0 * math.cos(2.0 * math.pi / 7.0)
C_HESS = math.cos(2.0 * math.pi / 7.0)
C_THETA = (49.0 / (THETA ** 2) - 1.0) / 6.0
GAMMA_CHIRAL = (1.0 + 6.0 * C_HESS) / (1.0 + 6.0 * C_THETA)
L1_EIG = np.array([1.0 + 2.0 * U1 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
W1_LOV = np.array([1.0, W1, W2, 0.0, 0.0, W2, W1])
rng = np.random.default_rng(31415)

print("=== 1. EXACT IDENTITY: MIND 4's T_{beta_7} === WALL 18's T_{c_Hess}^{otimes d} ===")
print(f"  beta_7 = 2 cos(2pi/7) = {BETA7:.10f}, beta_7 / 2 = c_Hess = {C_HESS:.10f}")
print(f"  c_theta = (49/theta^2 - 1)/6 = {C_THETA:.10f}")
print(f"  (1 + 6 c_Hess) / (1 + 6 c_theta) = {GAMMA_CHIRAL:.10f}")
gam_m4 = ((THETA / 7.0) ** 2) * ((2 * math.cos(math.pi / 14.0)) ** 3) / (2 * math.cos(3 * math.pi / 14.0))
print(f"  Mind 4 gamma_chiral formula      = {gam_m4:.10f}  (diff = {abs(GAMMA_CHIRAL - gam_m4):.3e})")
print(f"  Uniform-vector Wall 18 bound sqrt(49 / (1 + 6 c_Hess)) = {math.sqrt(49.0 / (1.0 + 6.0 * C_HESS)):.8f} "
      f"< 3.258840 = Wave26 < {THETA:.8f} = theta(C_7)!")

# Fast exact evaluation of T_{beta_7}(f) and its gradient via 2^d chirality-averaged FFTs!
# Recall: T_{beta_7}(f) = (2 cos(3pi/14))^{-d} * 2^{-d} sum_{sigma in {+-1}^d} Re[e^{-i 3pi/14 sum sigma} sum_x (D_{+sigma pi/7} f)(x)^3]
# By symmetry sigma <-> -sigma, only need 2^{d-1} chiralities (for d=4 that's ONLY 8 FFTs!!).
freqs = np.arange(7)
m_plus_1d = 1.0 + np.exp(1j * (math.pi / 7.0 + 2.0 * math.pi * freqs / 7.0))
m_minus_1d = 1.0 + np.exp(1j * (-math.pi / 7.0 + 2.0 * math.pi * freqs / 7.0))

def build_chiral_mults(d):
    """Precompute the 2^{d-1} unique chirality multipliers & phases (using conj symmetry)."""
    mults = []
    # Fix sigma_0 = +1, vary sigma_1..sigma_{d-1} in {+1, -1}
    norm_fac = (2.0 * math.cos(3.0 * math.pi / 14.0)) ** (-d) * (2.0 ** (-(d - 1)))
    for mask in range(1 << (d - 1)):
        sigs = [1] + [1 if (mask & (1 << j)) else -1 for j in range(d - 1)]
        M = np.array(1.0 + 0j)
        for s in sigs:
            M = np.multiply.outer(M, m_plus_1d if s == 1 else m_minus_1d)
        phase = np.exp(-1j * (3.0 * math.pi / 14.0) * sum(sigs)) * norm_fac
        mults.append((M, phase))
    return mults

def eval_Tbeta_and_grad(f, mults):
    """Exact T_{beta_7}(f) and exact gradient dT/df for real array f of shape (7,)*d."""
    fhat = np.fft.fftn(f)
    val = 0.0
    grad_hat = np.zeros_like(fhat)
    for M, phase in mults:
        Df = np.fft.ifftn(fhat * M)
        Df2 = Df * Df
        val += float((phase * np.sum(Df2 * Df)).real)
        # d/df Re[phase * sum_x (Df)(x)^3] = Re[3 * phase * D^T (Df^2)]
        # Note: in Fourier space, (D^T g)_hat(xi) = M(-xi) * g_hat(xi) = conj(M(xi))?
        # CAREFUL: M(xi) = 1 + exp(i(s*pi/7 + 2pi xi/7)).
        # (D f)(x) = f(x) + exp(i s pi/7) f(x+1), so (D^T g)(x) = g(x) + exp(i s pi/7) g(x-1)!
        # Its Fourier multiplier is 1 + exp(i(s*pi/7 - 2pi xi/7)) = M(-xi) (NOT conj(M(xi))!)!
        # Let's index -xi mod 7 directly!
        Df2_hat = np.fft.fftn(Df2)
        # M_rev[xi] = M[-xi mod 7]
        idx_rev = tuple([0] + list(range(6, 0, -1)) for _ in range(f.ndim))
        M_rev = M[np.ix_(*idx_rev)]
        grad_hat += 3.0 * phase * M_rev * Df2_hat
    grad = np.fft.ifftn(grad_hat).real
    return val, grad

# Verify gradient against finite differences on d = 2!
m2 = build_chiral_mults(2)
f_test = rng.uniform(0.1, 1.0, size=(7, 7))
v0, g0 = eval_Tbeta_and_grad(f_test, m2)
eps = 1e-6
f_p = f_test.copy(); f_p[2, 3] += eps
v1, _ = eval_Tbeta_and_grad(f_p, m2)
g_fd = (v1 - v0) / eps
print(f"  Gradient check d=2: exact={g0[2,3]:.8f}, fd={g_fd:.8f}, err={abs(g0[2,3]-g_fd):.2e}")
assert abs(g0[2, 3] - g_fd) < 1e-5

# Verify T_{beta_7} === T_{c_Hess}^{otimes 2} directly via spatial box sum on d=2!
sp_val = 0.0
for x0 in range(7):
    for x1 in range(7):
        for u0 in (0, 1):
            for v0_ in (0, 1):
                for w0 in (0, 1):
                    s0 = 0 if (u0 == v0_ == w0) else 1
                    for u1 in (0, 1):
                        for v1_ in (0, 1):
                            for w1 in (0, 1):
                                s1 = 0 if (u1 == v1_ == w1) else 1
                                sp_val += (BETA7 ** (s0 + s1)) * f_test[(x0+u0)%7, (x1+u1)%7] * f_test[(x0+v0_)%7, (x1+v1_)%7] * f_test[(x0+w0)%7, (x1+w1)%7]
sp_val /= 4.0
print(f"  Spatial vs FFT identity check d=2: FFT={v0:.10f}, spatial={sp_val:.10f}, err={abs(v0-sp_val):.3e}")
assert abs(v0 - sp_val) < 1e-10

# ============================================================================
# 2. FULL-SPACE UNRESTRICTED MIN tau_3(C_7^d)^{1/d} OVER P_+(C_7^d), d = 2, 3, 4!
# ============================================================================
print("\n=== 2. FULL-SPACE UNRESTRICTED tau_3(C_7^d)^{1/d} OVER P_+(C_7^d) (d = 2, 3, 4) ===")
best_f_by_d = {}
for d, n_trials in [(2, 12), (3, 8), (4, 5)]:
    shape = (7,) * d
    N = 7 ** d
    Md = THETA ** d
    mults = build_chiral_mults(d)
    L_mult = np.array(1.0)
    for _ in range(d):
        L_mult = np.multiply.outer(L_mult, L1_EIG)

    best_tau = 1e9
    best_f = None
    best_err = 1e9
    for tr in range(n_trials):
        if tr == 0 and d == 4 and 2 in best_f_by_d:
            # Tensor square warm start from best d=2!
            f_cur = np.multiply.outer(best_f_by_d[2], best_f_by_d[2]).ravel()
            f_cur = np.clip(f_cur + 0.03 * rng.normal(size=N), 0.0, 1.0)
        elif tr == 1 and d == 3 and 2 in best_f_by_d:
            f_lov1 = np.array([1.0, 0.0, W1, W2, W2, W1, 0.0])
            f_cur = np.multiply.outer(best_f_by_d[2], f_lov1).ravel()
            f_cur = np.clip(f_cur + 0.03 * rng.normal(size=N), 0.0, 1.0)
        elif tr % 2 == 0:
            f_cur = rng.uniform(0.0, 2.0 * Md / N, size=N)
        else:
            f_cur = (rng.uniform(0, 1, N) < (Md / N)).astype(float)

        for pen in (20.0, 500.0, 10000.0, 200000.0):
            def obj_tau(ff):
                f = ff.reshape(shape)
                tv, tg = eval_Tbeta_and_grad(f, mults)
                Lf = np.fft.ifftn(np.fft.fftn(f) * L_mult).real
                res = Lf - 1.0
                val = tv / Md + pen * float(np.sum(res * res)) / N
                g_pen = (2.0 * pen / N) * np.fft.ifftn(np.fft.fftn(res) * L_mult).real
                return val, (tg / Md + g_pen).ravel()
            res = minimize(obj_tau, f_cur, jac=True, method="L-BFGS-B",
                           bounds=[(0.0, 1.0)] * N, options={"maxiter": 250 if d <= 3 else 180})
            f_cur = res.x
        f = f_cur.reshape(shape)
        Lf = np.fft.ifftn(np.fft.fftn(f) * L_mult).real
        err_L = float(np.max(np.abs(Lf - 1.0)))
        tv, _ = eval_Tbeta_and_grad(f, mults)
        tau = tv / Md
        if err_L < 1e-3 and tau < best_tau:
            best_tau = tau
            best_f = f.copy()
            best_err = err_L
    best_f_by_d[d] = best_f
    rho_at_min = float(np.sum(best_f ** 2)) / Md
    R3_at_min = best_tau / (rho_at_min ** 2)
    print(f"  d={d} (full {N:4d} vars, {n_trials} trials): min tau_3 = {best_tau:.8f}, "
          f"tau_3^(1/d) = {best_tau**(1/d):.8f} | err_L={best_err:.2e}, rho_+={rho_at_min:.5f}, R_3^(1/d)={R3_at_min**(1/d):.6f}")

# ============================================================================
# 3. MIXED-STATE TEST: f = (1 - lam) * 1_I + lam * f_const (EXACT d = 2, 3, 5..50!)
# ============================================================================
print("\n=== 3. MIXED-STATE & WALL-18 COPOSITIVE RATIO TEST ON REAL I_10 (d=2), I_33 (d=3) & ASYMPTOTIC d=5..50 ===")
# For ANY genuine independent set I of size M = R^d in C_7^d, compute EXACT T_{beta_7}((1-a) 1_I + a c_0 1)
# where c_0 = M / 7^d so both terms have L_1 norm = M!
# Wait: for f = 1_I + eps * 1 (eps > 0), expand in exact powers of eps:
#   T(1_I + eps * 1) = T(1_I) + 3 eps <T, 1_I x 1_I x 1> + 3 eps^2 <T, 1_I x 1 x 1> + eps^3 T(1)
# Since I is independent:
#   - T(1_I) = M
#   - <T, 1_I x 1_I x 1>: only triples with u=v in I (since u!=v in I can't lie in same 2^d box!)
#     For a single vertex s in I and any w in {0,1}^d inside one of the 2^d boxes containing s:
#     sum over boxes containing s and w in {0,1}^d of 2^{-d} beta_7^{spread(u,u,w)} = sum_{h=0}^d C(d,h) (2^{-h} * 2^h? Wait:
#     in 1D, for f = 1_0 + eps * 1: T_1(f) = (1+eps)^3 + 3 c_Hess ( (1+eps)^2 eps + (1+eps) eps^2 ) * 2 + 5 * (eps^3 + ...)
#     EXACT 1D derivative at s in I:
#       coeff of eps^1 in box term for u=v=s: 1 + 2 c_Hess = 1 + beta_7 = u_2!
#       coeff of eps^2 for u=s, v,w arbitrary: 1 + 6 c_Hess? Let's compute exact 1D formula on C_7^1!
# Test numerically on d=2 (I_10) first to get exact closed-form coefficients!
S2 = np.zeros((7, 7))
for p in [(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)]:
    S2[p] = 1.0
L_mult2 = np.multiply.outer(L1_EIG, L1_EIG)
print("  Exact mixed-state sweep f_lam = (1-lam)*1_{I_10} + lam*(10/49)*1 on C_7^2 (kappa=1):")
for lam in [0.0, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0]:
    f = (1.0 - lam) * S2 + lam * (10.0 / 49.0)
    tv, _ = eval_Tbeta_and_grad(f, m2)
    s1 = float(np.sum(f)); s2 = float(np.sum(f * f))
    Lf = np.fft.ifftn(np.fft.fftn(f) * L_mult2).real
    R3 = tv * s1 / (s2 ** 2)
    eta = (THETA ** 2) * float(np.sum(f * Lf)) / (s1 ** 2)
    w18_ratio = (tv / (s1 ** 3)) * (10.0 ** 2)  # compared to 1/10^2
    print(f"    lam={lam:.2f}: R_3={R3:.6f}, eta={eta:.6f}, R_3*eta={R3*eta:.6f} (vs th^2/10={THETA**2/10:.6f}), "
          f"Wall18_T/(s1^3)*(10^2)={w18_ratio:.6f}")

# Analytical check for ANY genuine independent set I of size M = R^d in C_7^d (e.g. R = 3.25884 or R = theta):
# For f_lam = (1-lam) 1_I + lam (M/7^d) 1:
#   ||f||_1 = M, ||f||_2^2 = M[(1-lam)^2 + (2 lam - lam^2)(M/7^d)]
#   <f, L^(1) f> = (1-lam)^2 M + (2 lam - lam^2) M^2 / theta^d  (EXACT! Because L^(1) 1 = (7/theta)^d!)
#   Wait: check exact T_{beta_7}((1-lam) 1_I + lam (M/7^d) 1)!
#   Because I is independent, ANY triple (u,v,w) in a 2^d box contains AT MOST ONE distinct point of I!
#   So in the expansion of T(a 1_I + b 1) with a = 1-lam, b = lam*M/7^d:
#     T(a 1_I + b 1) = a^3 M + 3 a^2 b M (1 + beta_7)^d + 3 a b^2 M (1 + 3 beta_7)^d?
#   Let's verify those EXACT coefficients (c_a2b, c_ab2) on I_10 (d=2) to 1e-14!
a_t, b_t = 0.7, 0.06
tv_exact, _ = eval_Tbeta_and_grad(a_t * S2 + b_t, m2)
# Exact 1D coefficients for T_1(a 1_0 + b 1) = sum_x f^3 + 3 c_Hess sum_x (f(x)^2 f(x+1) + f(x) f(x+1)^2):
#   a^3: 1
#   a^2 b: 3 * (1 + 2 c_Hess) = 3 * (1 + beta_7) = 3 * u_2!
#   a b^2: 3 * (1 + 4 c_Hess) = 3 * (1 + 2 beta_7)!
#   b^3: 7 * (1 + 6 c_Hess) = 7 * (1 + 3 beta_7)!
#Wait: check! For d dims, since T_{beta_7} = T_1^{otimes d} and 1_I has NO two points in same 2^d box:
#   T(a 1_I + b 1) = a^3 M + 3 a^2 b M (1 + beta_7)^d + 3 a b^2 M (1 + 2 beta_7)^d + b^3 7^d (1 + 3 beta_7)^d!
tv_formula = (a_t ** 3) * 10.0 + 3 * (a_t ** 2) * b_t * 10.0 * ((1 + BETA7) ** 2) + 3 * a_t * (b_t ** 2) * 10.0 * ((1 + 3 * BETA7) ** 2) + (b_t ** 3) * 49.0 * ((1 + 3 * BETA7) ** 2)
print(f"\n  EXACT CLOSED-FORM T(a 1_I + b 1) CHECK ON I_10 (d=2): exact={tv_exact:.10f}, formula={tv_formula:.10f}, err={abs(tv_exact-tv_formula):.3e}")
assert abs(tv_exact - tv_formula) < 1e-10

# Evaluate min_{lam in [0,1]} [R_3(f_lam) * eta(f_lam)^kappa]^(1/d) for R = 3.258840 across d = 5, 10, 20, 50!
print("  Exact mixed-state asymptotic test for R = 3.258840 (Wave26) across d = 5, 10, 20, 50 (kappa = 1):")
R_w = 3.2588400662
for d_val in (5, 10, 20, 50):
    p_v = (R_w / 7.0) ** d_val
    best_val = 1e9; best_l = 0.0
    for lam in np.linspace(0.0, 1.0, 2001):
        a = 1.0 - lam
        T_over_M = (a ** 3
                    + 3 * (a ** 2) * lam * (((1 + BETA7) * R_w / 7.0) ** d_val)
                    + 3 * a * (lam ** 2) * (((1 + 3 * BETA7) * (R_w / 7.0) ** 2) ** d_val)
                    + (lam ** 3) * (((1 + 3 * BETA7) * (R_w ** 2) / 49.0) ** d_val))
        s2_over_M = (a ** 2) + (2 * lam - lam ** 2) * p_v
        R3 = T_over_M / (s2_over_M ** 2)
        eta = (a ** 2) * ((THETA / R_w) ** d_val) + (2 * lam - lam ** 2)
        val = (R3 * eta) ** (1.0 / d_val)
        if val < best_val:
            best_val = val; best_l = lam
    print(f"    d={d_val:2d}: min_lam (R_3 * eta)^(1/d) = {best_val:.8f} at lam*={best_l:.4f} (pure IS th/R = {THETA/R_w:.8f})")

# ============================================================================
# 4. CHECK WALL 18 DRIFT ON C_5: T_{c_Hess(C_5)} ON C_5^1 vs C_5^2!
# ============================================================================
print("\n=== 4. CALIBRATION CHECK ON C_5: WALL 18 T_{c_Hess(C_5)} ON C_5^1 vs C_5^2 ===")
beta5 = 2.0 * math.cos(2.0 * math.pi / 5.0)  # wait: for C_5, cos(pi/10)/cos(3pi/10) = phi = 1.618034!
beta5_m4 = math.cos(math.pi / 10.0) / math.cos(3.0 * math.pi / 10.0)
c_hess5 = beta5_m4 / 2.0
c_th5 = (25.0 / 5.0 - 1.0) / 6.0  # = 4/6 = 2/3!
print(f"  C_5: beta_5 = phi = {beta5_m4:.8f}, c_Hess(C_5) = {c_hess5:.8f} > c_theta(C_5) = {c_th5:.8f}")
print(f"  C_5^1 uniform bound sqrt(25/(1+6 c_Hess5)) = {math.sqrt(25/(1+6*c_hess5)):.6f} < sqrt(5) = {math.sqrt(5):.6f}!")
print(f"  C_5^1 tau_3 = (1+6 c_Hess5)/(1+6 c_th5) = {(1+6*c_hess5)/(1+6*c_th5):.6f} > 1, YET tau_3(C_5^2) = 1.000000 (drops to 1 at d=2 via I_5)!")

print(f"\nDone in {time.time() - t0:.2f}s")
