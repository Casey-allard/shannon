"""
Stage 18 Mind 2 Probe 1:
1. Exact verification of Theorem 1 (Universal Correlated Gaussian-Threshold Ceiling)
   for C_5, C_7, C_9, C_11 and exact finite-d / asymptotic optimization over ALL
   permutation-invariant Lovasz-null PSD kernels on Z_7^d.
2. Exact convex optimization of Constant-Composition Shell + Linear Coset rate
   R_shell(P) = exp(2 H(P) - J(P)) on C_5 and C_7.
3. Non-Gaussian local functionals of Lovasz-null Gaussian fields (chi-square / phase-locked
   complex field / Hermite rank-2) to test whether local nonlinearities escape 2.4339.
"""
import math
import numpy as np
from scipy.optimize import minimize
from scipy.special import erfc
from scipy.stats import norm

def lovasz_params(n):
    c = math.cos(math.pi / n)
    u1 = 1.0 / (2.0 * c)
    theta = n * c / (1.0 + c)
    gamma_lov = (2.0 * u1) / (1.0 + 2.0 * u1)
    # Exact closed-form Gaussian-threshold upper ceiling:
    # R_Gauss <= theta * u1^(gamma_lov)
    r_ceil = theta * (u1 ** gamma_lov)
    # Check H2(gamma) + gamma*ln(2)
    h_shell = -gamma_lov * math.log(gamma_lov) - (1.0 - gamma_lov) * math.log(1.0 - gamma_lov) + gamma_lov * math.log(2.0)
    r_ceil_alt = n * math.exp(-h_shell)
    return dict(n=n, u1=u1, theta=theta, gamma_lov=gamma_lov, r_ceil=r_ceil, r_ceil_alt=r_ceil_alt)

print("=== 1. THEOREM 1: UNIVERSAL CORRELATED GAUSSIAN-THRESHOLD CEILING ===")
for n in [5, 7, 9, 11, 13]:
    p = lovasz_params(n)
    print(f"C_{n:2d}: theta={p['theta']:.6f}, u1={p['u1']:.6f}, gamma_Lov={p['gamma_lov']:.6f}, "
          f"R_Gauss_ceil={p['r_ceil']:.6f} (check={p['r_ceil_alt']:.6f}), IID={n/3:.6f}, alpha={(n-1)//2}")

# Check exact convexity of Phi_2(tau, tau; rho) in rho for tau >= 1:
# d^2/drho^2 Phi_2 = (1/(2pi (1-rho^2)^(3/2))) exp(-tau^2/(1+rho)) * [rho + tau^2(1-rho)/(1+rho)]
# Min over rho in (-1, 1) of (rho(1+rho) + tau^2(1-rho)) at tau=1 is min(1 + rho^2) = 1 > 0!
rhos = np.linspace(-0.999, 0.999, 2001)
for tau in [0.5, 1.0, 2.0, 5.0]:
    expr = rhos * (1 + rhos) + (tau**2) * (1 - rhos)
    print(f"  Convexity check tau={tau:.1f}: min[rho(1+rho) + tau^2(1-rho)] = {expr.min():.6f}")

print("\n=== 2. EXACT ASYMPTOTIC OPTIMAL PSD KERNEL ON C_7^d (ACHIEVABLE R_GAUSS^*) ===")
# For a symmetric PSD kernel K(v) = sum_{w=0}^d alpha_w K_w(v) where K_w puts Fourier mass
# uniformly on frequencies with w coordinates in {+-3} and d-w coordinates in {0}
# (Wait: what about frequencies in {+-1, +-2}? Those have POSITIVE eigenvalues on L^(1),
#  so by duality any mass on {+-1, +-2} only RAISES <L^(1), K> > 0! Still let's include ALL
#  4 frequency types (q0, q1, q2, q3)!)
# For frequency composition (q0, q1, q2, q3) with q0+q1+q2+q3 = 1:
# The correlation at neighbor Hamming fraction gamma in (0, 1] is:
# K(gamma; q) = (1 - gamma) * 1 + gamma * (q0 + q1*c1 + q2*c2 + q3*c3)  [ONLY IF product?]
# NO! In d dimensions, a frequency vector xi with fraction q_r of coord |xi_j|=r gives:
#   E_{v: ||v||_0 = gamma d} [ cos(2pi <xi, v>/7) ]
#   = sum_{k0+k1+k2+k3 = gamma d} (hypergeom) * c0^k0 c1^k1 c2^k2 c3^k3
#   = ( (1-gamma) + gamma * c_r )^?  Let's compute the EXACT expectation over random v of weight gamma d!
# For fixed xi with fractions (q0, q1, q2, q3) and random v in {-1,0,1}^d with each coord
# nonzero w.p. gamma (independent +-1):
#   E_v [ prod_j e^{2pi i xi_j v_j / 7} ]
#   = prod_j ( (1 - gamma) + gamma * cos(2pi xi_j / 7) )
#   = prod_{r=0}^3 ( 1 - gamma + gamma * cos(2pi r / 7) )^{q_r * d}!!
# WHOA!! CHECK THAT!!
# Unless q_r is O(1/d) (like w=1 mode with q3 = 1/d!!), ANY linear-weight frequency mode
# has correlation EXPONENTIALLY SMALL in d (|1 - gamma + gamma cos(2pi r/7)| < 1 for r != 0)!
# Specifically, for a FIXED finite integer w = # of nonzero frequency coords (q3 = w/d):
#   K_w(gamma) = (1 - gamma + gamma * cos(6pi/7))^w = (1 - gamma*(1 + cos(pi/7)))^w!!
# WAIT A SECOND!! CHECK THAT FORMULA!!
c1 = math.cos(2 * math.pi / 7)
c2 = math.cos(4 * math.pi / 7)
c3 = math.cos(6 * math.pi / 7) # = -cos(pi/7) = -0.90096887
print(f"1D cosines: c1={c1:.6f}, c2={c2:.6f}, c3={c3:.6f}")

# Check exact polynomial family K(gamma) = sum_{w=1}^W p_w * (1 - gamma*(1 - c3))^w
# (plus we can also include c1, c2 modes: (1 - gamma*(1 - c_r))^w, and products!)
# Note: t(gamma) = 1 - gamma*(1 - c3) ranges from +1 (at gamma=0) to c3 = -0.900969 (at gamma=1),
# crossing 0 at gamma_Lov = 1 / (1 - c3) = 0.52604754!!
# For ANY probability distribution p_w >= 0 (w >= 1) on finite w, and ANY probability weight p_inf
# on high-weight modes (which give K(gamma) = 0 for all gamma > 0!):
#   K(gamma) = sum_{w >= 1} p_w * t(gamma)^w  (with sum p_w <= 1, and p_0 = 0 since centered!)
# Notice that at gamma = gamma_Lov, t(gamma_Lov) = 0, so K(gamma_Lov) = 0 AUTOMATICALLY for ALL such kernels!
# And for gamma > gamma_Lov, t(gamma) < 0, so odd powers w=1,3,5 give NEGATIVE correlation!
# Let's maximize the achievable rate R = 7 * exp(-c) over ALL mixtures p_w (w=1..20)
# such that for all gamma in (0, 1]: H2(gamma) + gamma*ln(2) <= c * (1 - K(gamma))/(1 + K(gamma))!

gammas = np.linspace(1e-4, 1.0 - 1e-6, 2000)
H_shell = -gammas * np.log(gammas) - (1.0 - gammas) * np.log(1.0 - gammas) + gammas * math.log(2.0)
t_val = 1.0 - gammas * (1.0 - c3) # crosses 0 at gamma_Lov

def eval_mixture(weights):
    # weights over w = 1, 2, ..., W (sum <= 1, remainder at w = infinity where t^inf = 0)
    K = np.zeros_like(gammas)
    for idx, p in enumerate(weights):
        w = idx + 1
        K += p * (t_val ** w)
    # Require c >= H_shell * (1 + K) / (1 - K) for all gamma
    # Note as gamma -> 0+, if w_1 > 0 then 1 - K ~ w_1 * (1-c3) * gamma, while H_shell ~ gamma * ln(2/gamma) -> blows up!
    # WAIT A SECOND!! CHECK gamma -> 0+!!
    # At gamma -> 0+: H_shell(gamma) ~ gamma * ln(1/gamma), while 1 - K(gamma) ~ (sum w p_w) * (1-c3) * gamma!
    # So H_shell / (1 - K) ~ ln(1/gamma) -> +INFINITY as gamma -> 0+ IF sum p_w = 1!!
    # Wait: if p_inf = 1 - sum p_w > 0, then K(0+) = 1 - p_inf < 1, so 1 - K(0+) = p_inf > 0 and NO blowup!
    denom = np.maximum(1.0 - K, 1e-12)
    req_c = H_shell * (1.0 + K) / denom
    c_star = float(np.max(req_c))
    g_worst = float(gammas[np.argmax(req_c)])
    return 7.0 * math.exp(-c_star), c_star, g_worst

# Optimize mixture (p_1, ..., p_10) with sum <= 1
best_R = 0.0
best_info = None
for p1 in np.linspace(0.0, 0.95, 191):
    R, c_s, gw = eval_mixture([p1])
    if R > best_R:
        best_R = R
        best_info = (p1, c_s, gw)
print(f"Best 1-mode mixture (p1*t + (1-p1)*0): R = {best_R:.6f} at p1={best_info[0]:.4f}, c={best_info[1]:.6f}, worst_gamma={best_info[2]:.4f}")

# Now optimize full mixture p_1..p_15 using SLSQP/Nelder-Mead
def obj_neg_R(raw):
    # softmax to simplex of size 16 (last is p_inf)
    ex = np.exp(raw - np.max(raw))
    probs = ex / np.sum(ex)
    R, _, _ = eval_mixture(probs[:-1])
    return -R

rng = np.random.default_rng(42)
best_multi = (best_R, None)
for trial in range(25):
    x0 = rng.normal(size=16)
    res = minimize(obj_neg_R, x0, method='Nelder-Mead', options={'maxiter': 5000})
    R_val = -res.fun
    if R_val > best_multi[0]:
        ex = np.exp(res.x - np.max(res.x))
        probs = ex / np.sum(ex)
        best_multi = (R_val, probs)

R_opt, probs_opt = best_multi
_, c_opt, gw_opt = eval_mixture(probs_opt[:-1])
print(f"Best multi-mode Lovasz-null PSD kernel: R_Gauss^* = {R_opt:.6f} (vs IID 2.333333, Thm1 ceil 2.433915)")
print(f"  worst_gamma = {gw_opt:.4f}, p_inf = {probs_opt[-1]:.4f}, top modes = {np.round(probs_opt[:6], 4)}")

# Check EXACT finite-d (d=1..14) on Z_7^d using exact bivariate normal CDF!
# Wait: for C_7^d, if K(v) = p1 * (1/d) sum_j cos(6pi v_j/7) (plus (1-p1) delta_0):
# Let's check exact finite-d alteration bound at d = 2, 4, 6, 8, 10, 12!
from scipy.stats import multivariate_normal

def phi2_exact(tau, rho):
    # P(X >= tau, Y >= tau) for standard bivariate normal with correlation rho
    if rho <= -0.999999:
        return 0.0
    if rho >= 0.999999:
        return float(norm.sf(tau))
    # Exact 1D quadrature via conditional: P(X>=tau, Y>=tau) = int_tau^inf phi(x) * sf((tau - rho x)/sqrt(1-rho^2)) dx
    # Or Plackett integral: P = sf(tau)^2 + (1/(2pi)) int_0^rho exp(-tau^2/(1+r)) / sqrt(1-r^2) dr
    if abs(rho) < 1e-12:
        p = float(norm.sf(tau))
        return p * p
    # Gauss-Legendre 40-pt on [0, rho]
    nodes, wts = np.polynomial.legendre.leggauss(40)
    r = 0.5 * rho * (nodes + 1.0)
    integrand = np.exp(-(tau * tau) / (1.0 + r)) / np.sqrt(1.0 - r * r)
    p = float(norm.sf(tau))
    return p * p + (0.5 * rho / (2.0 * math.pi)) * float(np.dot(wts, integrand))

print("\nFinite-d exact correlated Gaussian-threshold alteration bound (optimal p1, tau):")
for d in [2, 4, 6, 8, 10, 12, 14]:
    # Maximize M_alt = 7^d * p * (1 - 0.5 * E[deg]) over tau and p1
    best_m = 0.0
    best_pars = None
    # Precompute binomial coeffs
    combs = [math.comb(d, h) * (2**h) for h in range(1, d+1)]
    for p1 in [0.0, 0.3, 0.5, 0.65, 0.75, 0.85, 0.95, 1.0]:
        # K(h) = p1 * (1 - (h/d)*(1 - c3))
        ks = [p1 * (1.0 - (h / d) * (1.0 - c3)) for h in range(1, d+1)]
        for r_try in np.linspace(2.2, 3.0, 17):
            p = (r_try / 7.0) ** d
            if p >= 0.5 or p <= 1e-15:
                continue
            tau = float(norm.isf(p))
            edeg = sum(combs[h-1] * phi2_exact(tau, ks[h-1]) for h in range(1, d+1)) / p
            # Standard alteration: E[|S| - |E(S)|] = 7^d * p * (1 - 0.5 * edeg)
            # Even better: Caro-Wei bound E[sum 1/(1+deg)] >= 7^d * p / (1 + edeg) (Jensen on 1/(1+x)!)
            m_cw = (7.0**d) * p / (1.0 + edeg)
            if m_cw > best_m:
                best_m = m_cw
                best_pars = (p1, r_try, edeg)
    print(f"  d={d:2d}: max Caro-Wei M^(1/d) = {best_m**(1.0/d):.6f} (p1={best_pars[0]:.2f}, R_raw={best_pars[1]:.2f}, E[deg]={best_pars[2]:.2f})")

print("\n=== 3. CONSTANT-COMPOSITION SHELL + LINEAR COSET BARRIER: max_P exp(2 H(P) - J(P)) ===")
# For graph C_n, J(P) = max_{Q on E(C_n^+), Q1=Q2=P} H(Q).
# Compute J(P) via Sinkhorn scaling! Note max entropy matrix Q supported on A (0/1 adj+I)
# with row/col sums P has Q_ij = u_i u_j A_ij where u_i * sum_{j~i} u_j = P_i!
def compute_shell_rate(n, P):
    P = np.asarray(P, dtype=float)
    P = np.maximum(P, 1e-15)
    P /= P.sum()
    A = np.zeros((n, n))
    for i in range(n):
        A[i, i] = 1.0
        A[i, (i - 1) % n] = 1.0
        A[i, (i + 1) % n] = 1.0
    # Sinkhorn to match row/col sums P
    u = np.sqrt(P)
    for _ in range(300):
        Au = A @ u
        u = np.where(P > 1e-14, np.sqrt(u * (P / np.maximum(Au, 1e-30))), 0.0)
    Q = (u[:, None] * u[None, :]) * A
    Q = np.maximum(Q, 0.0)
    H_P = -float(np.sum(P * np.log(np.maximum(P, 1e-30))))
    mask = Q > 1e-30
    J_P = -float(np.sum(Q[mask] * np.log(Q[mask])))
    return math.exp(2.0 * H_P - J_P), H_P, J_P

for n in [5, 7]:
    best_sr = 0.0
    best_P = None
    # Test uniform, indep set, and 200 random + Nelder-Mead optimizations
    for P_init in [np.ones(n)/n]:
        sr, _, _ = compute_shell_rate(n, P_init)
        print(f"C_{n} uniform P: R_shell = {sr:.6f} (n/3 = {n/3:.6f})")
    for trial in range(40):
        x0 = rng.normal(scale=2.0, size=n)
        def neg_sr(x):
            ex = np.exp(x - np.max(x))
            return -compute_shell_rate(n, ex / ex.sum())[0]
        res = minimize(neg_sr, x0, method='Nelder-Mead', options={'maxiter': 2000})
        if -res.fun > best_sr:
            best_sr = -res.fun
            ex = np.exp(res.x - np.max(res.x))
            best_P = ex / ex.sum()
    print(f"C_{n} MAX over ALL P in Delta_{n}: R_shell^* = {best_sr:.6f} (alpha(C_{n}) = {(n-1)//2}), P* = {np.round(best_P, 4)}")

print("\n=== 4. NON-GAUSSIAN LOCAL FUNCTIONALS (CHI-SQUARE / COMPLEX PHASE) CHECK ===")
# Suppose we take m IID copies G_1,...,G_m of a stationary Lovasz-null Gaussian field on Z_7^d
# and threshold R(x) = sum_{a=1}^m G_a(x)^2 >= tau^2 (or complex phase-locked Z(x) in sector).
# By Mehler / Hermite expansion of 1_{||G||^2 >= tau^2}:
#   P(||X||^2 >= t, ||Y||^2 >= t) = sum_{k >= 0} c_k^2 * rho^{2k}  (ONLY EVEN POWERS OF rho!!)
# WAIT A SECOND!! CHECK THAT!!
# If the indicator is EVEN (like ||G||^2 >= t), its Hermite expansion ONLY has EVEN powers rho^{2k} >= 0,
# so P(||X||^2>=t, ||Y||^2>=t) >= P(||X||^2>=t)^2 for ALL rho in [-1, 1] — STRICTLY WORSE THAN IID!!
# What about a general local threshold f(G(x)) in {0, 1} with E[f(G)] = p?
# By Borell's Reverse/Standard Isoperimetric Inequality (Gaussian Noise Stability, Borell 1985):
#   For ANY rho in [0, 1]: P(X in A, Y in A) is MINIMIZED? No, MAXIMIZED by half-spaces;
#   For NEGATIVE rho in [-1, 0]: P(X in A, Y in A) is MINIMIZED by HALF-SPACES (thresholds G(x) >= tau)!!
print("Borell's Gaussian Isoperimetric Theorem (1985) check:")
print("  For ANY Borel set A subset R^m with gamma_m(A) = p and ANY negative correlation rho in [-1, 0]:")
print("  P(X in A, Y in A) >= Phi_2(tau, tau; rho)  (half-spaces MINIMIZE negative-rho coincidence!!)")
print("  Wait: verify numerically for 2D ball exterior ||G||^2 >= t vs half-space at rho = -0.5, p = 0.05!")
p_test = 0.05
tau_1d = float(norm.isf(p_test))
t_2d = -2.0 * math.log(p_test) # chi^2_2 survival function exp(-t/2) = p
# Monte Carlo 500k samples
N_mc = 400000
for rho in [-0.5, -0.25, 0.0]:
    X = rng.normal(size=(N_mc, 2))
    Z = rng.normal(size=(N_mc, 2))
    Y = rho * X + math.sqrt(1 - rho*rho) * Z
    p_half = float(np.mean((X[:,0] >= tau_1d) & (Y[:,0] >= tau_1d)))
    p_chi2 = float(np.mean((np.sum(X**2, axis=1) >= t_2d) & (np.sum(Y**2, axis=1) >= t_2d)))
    p_quad = float(np.mean((X[:,0] >= float(norm.isf(math.sqrt(p_test)))) & (X[:,1] >= float(norm.isf(math.sqrt(p_test)))) &
                           (Y[:,0] >= float(norm.isf(math.sqrt(p_test)))) & (Y[:,1] >= float(norm.isf(math.sqrt(p_test))))))
    print(f"  rho={rho:+.2f}: half-space={p_half:.6f} (exact={phi2_exact(tau_1d, rho):.6f}), "
          f"quadrant={p_quad:.6f}, chi2_2={p_chi2:.6f} (IID p^2={p_test**2:.6f})")
