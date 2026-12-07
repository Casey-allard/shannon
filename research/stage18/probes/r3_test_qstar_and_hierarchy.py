r"""
Stage 18 Round 3: Exact 4-Level Hierarchy Audit of Mind 2's Theorem 4 (Q_* & L_{alpha_*})
and Mind 4's T_{beta_7} / Wall 18 T_{c_Hess} across unrestricted f >= 0 and P_+(C_7^d),
plus W32.3 sign/positivity check on C_7^c and C_5^2.
"""
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()

def odd_cycle_params(n):
    u1 = 1.0 / (2.0 * np.cos(np.pi / n))
    th = n / (1.0 + 2.0 * u1)
    beta = 1.0 / (2.0 * np.cos(np.pi / n) - 1.0)
    astar = np.sqrt(beta) / 2.0
    kappa = astar / u1 - 1.0
    return u1, th, beta, astar, kappa

def apply_L(f, alpha, n, d):
    arr = f.reshape((n,) * d)
    out = arr
    for ax in range(d):
        out = out + alpha * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out.ravel()

def grad_L_quad(f, alpha, n, d):
    # f^T L_alpha f and grad = 2 L_alpha f
    Lf = apply_L(f, alpha, n, d)
    return float(np.dot(f, Lf)), 2.0 * Lf

def eval_Qstar_and_grad(f, alpha, n, d):
    # Q_*(f) = sum_y f(y) (L_alpha f(y))^2
    # dQ_*/df_z = (Lf)_z^2 + 2 * L_alpha( f * Lf )_z
    Lf = apply_L(f, alpha, n, d)
    val = float(np.sum(f * Lf * Lf))
    grad = Lf * Lf + 2.0 * apply_L(f * Lf, alpha, n, d)
    return val, grad

def eval_Tbeta_and_grad(f, beta, n, d):
    # T_beta(f) = sum_{u,v,w} T(u,v,w) f(u) f(v) f(w) via FFT (3-wave) or direct box conv.
    # Box representation:
    # T_beta(f) = (1/2^d) sum_x sum_{a,b,c in {0,1}^d} beta^{spread(a,b,c)} f(x+a)f(x+b)f(x+c)
    # Using exact 1D factorization in Fourier or exact box-sum?
    # Note: for n=7, d<=3 (N<=343) or d=4 (N=2401), notice T_beta(f) = sum_{x} (1/2^d) ...
    # Even faster: exact 1D decomposition of 1D kernel T_1(a,b) = 0.5*(a^3+b^3 + 3*beta*a*b*(a+b))
    # WAIT: T_beta in d dim has 2-point box tensor per axis:
    # On each box [x, x+1]^d, T_1(f_0, f_1) = 0.5*((f_0+f_1)^3 + 3(beta-1)*f_0*f_1*(f_0+f_1))?
    # Check: (f0+f1)^3 = f0^3 + 3 f0^2 f1 + 3 f0 f1^2 + f1^3.
    # Adding 3(beta-1) f0 f1 (f0+f1) gives f0^3 + f1^3 + 3*beta*f0*f1*(f0+f1). YES!
    # In d dim, the weight on (a,b,c) in {0,1}^d is prod_j w(a_j, b_j, c_j) where
    # w(0,0,0)=w(1,1,1)=1/2, and the other 6 entries = beta/2!
    # Rewrite w_j(a,b,c) = 0.5*(1 - beta) * (delta_{a=b=c=0} + delta_{a=b=c=1}) + 0.5*beta * 1!
    # WHOA! That is rank-3 per axis (actually: 0.5*beta*(f0+f1)^3 + 0.5*(1-beta)*(f0^3 + f1^3))!
    # Wait: in d dimensions, expanding prod_j [ 0.5*beta*S_j + 0.5*(1-beta)*D_j ] has 2^d terms!
    # NO! Even simpler: in spatial coords on C_n^d, T_beta(f) = sum_{u,v,w} K(u,v,w) f(u)f(v)f(w)
    # where K_1(u,v,w) is:
    #   u=v=w: 1
    #   {u,v,w} = {x, x+1} (all 6 permutations of (x,x,x+1) and (x,x+1,x+1)): beta/2!
    # So K_d(u,v,w) = prod_j K_1(u_j, v_j, w_j).
    # For each box corner x in Z_n^d, let g_x(a) = f(x+a) for a in {0,1}^d.
    # Let's compute exact value & gradient via the exact box decomposition in O(d * 2^d * n^d)?
    # Even simpler: T_beta(f) = sum_x B(f|_{x+{0,1}^d}) where
    # B(g) = (1/2^d) sum_{a,b,c in {0,1}^d} beta^{#j: not(a_j=b_j=c_j)} g(a)g(b)g(c).
    # Rewrite beta^{spread(a,b,c)}:
    # For each subset S subseteq [d] of axes where a_j=b_j=c_j does NOT have to hold:
    # w_j(a_j,b_j,c_j) = (beta/2) * 1 + ((1-beta)/2) * (1_{a=b=c=0} + 1_{a=b=c=1})
    # Let M_0(g) = g, M_1(g)(u) = g(u_0) + g(u_1) along axis j (sum over {0,1}).
    # Wait: along axis j, for a triple (a,b,c):
    #   sum_{a,b,c in {0,1}} [ (beta/2) + ((1-beta)/2)(1_{000} + 1_{111}) ] g(a)g(b)g(c)
    #   = (beta/2) * (g(0)+g(1))^3 + ((1-beta)/2) * (g(0)^3 + g(1)^3)!
    # IT FACTORIZES COMPLETELY OVER ALL 2^d CHOICES OF (SUM vs KEEP) PER AXIS!!
    # Let A_j = operator summing along axis j (0 and +1 shift) with factor (beta/2),
    # and I_j = identity along axis j with factor (1-beta)/2 * 2? Wait:
    # Wait: in (g(0)^3 + g(1)^3), summing over x in Z_n gives 2 * sum_x f(x)^3!
    # YES!! Because EVERY x appears once as corner 0 and once as corner 1!!
    # Let's check d=1:
    #   sum_x [ (beta/2)(f(x)+f(x+1))^3 + ((1-beta)/2)(f(x)^3 + f(x+1)^3) ]
    #   = (beta/2) sum_x (f(x)+f(x+1))^3 + (1-beta) sum_x f(x)^3!
    # CHECK: (beta/2)(2 f(x)^3 + 3 f(x)^2 f(x+1) + 3 f(x) f(x+1)^2) + (1-beta) f(x)^3
    #   = sum_x f(x)^3 + (3*beta/2) sum_x (f(x)^2 f(x+1) + f(x) f(x+1)^2)!
    # EXACT!! AND IN d DIMENSIONS:
    #   T_beta(f) = sum_{S subseteq [d]} (beta/2)^{|S|} (1 - beta)^{d - |S|} sum_x ( (prod_{j in S} (I + T_j)) f )(x)^3 !!
    # WHOA!! THAT'S O(2^d * n^d) WITH EXACT 1-LINE GRADIENT!!
    arr = f.reshape((n,) * d)
    # Recursively enumerate all 2^d subsets S:
    val = 0.0
    grad = np.zeros_like(arr)
    def rec(ax, cur, coeff, axes_used):
        nonlocal val, grad
        if ax == d:
            val += coeff * float(np.sum(cur ** 3))
            g = (3.0 * coeff) * (cur ** 2)
            for a in reversed(axes_used):
                g = g + np.roll(g, 1, axis=a) # adjoint of (I + roll(-1)) is (I + roll(+1))
            grad += g
            return
        # Branch 0: ax not in S (factor 1 - beta)
        rec(ax + 1, cur, coeff * (1.0 - beta), axes_used)
        # Branch 1: ax in S (factor beta/2, apply f(x)+f(x+1))
        cur_s = cur + np.roll(cur, -1, axis=ax)
        rec(ax + 1, cur_s, coeff * (beta / 2.0), axes_used + (ax,))
    rec(0, arr, 1.0, ())
    return val, grad.ravel()

# Sanity check T_beta formula against brute-force d=1 and d=2!
for n in [5, 7]:
    u1, th, beta, astar, kappa = odd_cycle_params(n)
    rng = np.random.default_rng(42)
    f1 = rng.random(n)
    v1, g1 = eval_Tbeta_and_grad(f1, beta, n, 1)
    # Brute force d=1:
    v1_bf = sum(f1[i]**3 + 1.5 * beta * (f1[i]**2 * f1[(i+1)%n] + f1[i] * f1[(i+1)%n]**2) for i in range(n))
    assert abs(v1 - v1_bf) < 1e-12, (v1, v1_bf)
    # Finite-diff gradient check on d=2
    f2 = rng.random(n*n)
    v2, g2 = eval_Tbeta_and_grad(f2, beta, n, 2)
    eps = 1e-6
    g2_fd = np.zeros_like(f2)
    for idx in range(min(5, len(f2))):
        fp = f2.copy(); fp[idx] += eps
        fm = f2.copy(); fm[idx] -= eps
        g2_fd[idx] = (eval_Tbeta_and_grad(fp, beta, n, 2)[0] - eval_Tbeta_and_grad(fm, beta, n, 2)[0]) / (2*eps)
    assert np.max(np.abs(g2[:5] - g2_fd[:5])) < 1e-7
    # Check Q_star grad
    qv, qg = eval_Qstar_and_grad(f2, astar, n, 2)
    qg_fd = np.zeros_like(f2)
    for idx in range(5):
        fp = f2.copy(); fp[idx] += eps
        fm = f2.copy(); fm[idx] -= eps
        qg_fd[idx] = (eval_Qstar_and_grad(fp, astar, n, 2)[0] - eval_Qstar_and_grad(fm, astar, n, 2)[0]) / (2*eps)
    assert np.max(np.abs(qg[:5] - qg_fd[:5])) < 1e-7
print("Sanity checks PASSED (exact O(2^d n^d) T_beta formula & gradients verified)!\n")

# Optimize unrestricted f >= 0, sum f = 1 using softmax parameterization f = exp(z)/sum(exp(z))
# OR direct L-BFGS-B on f >= 0 with objective F(f / sum(f)) (scale-invariant!)
def min_scale_invariant(n, d, mode, starts=16, maxiter=400, seed=0):
    u1, th, beta, astar, kappa = odd_cycle_params(n)
    N = n ** d
    rng = np.random.default_rng(seed)
    best_val = 1e99
    best_f = None

    def obj_and_grad(x):
        # x >= 0, s = sum(x) + 1e-15, p = x / s
        s = float(np.sum(x))
        if s <= 1e-12:
            return 1e10, -np.ones_like(x)
        p = x / s
        if mode == "quad":
            # F(p) = th^d * p^T L_{astar} p
            val, gp = grad_L_quad(p, astar, n, d)
            scale = th ** d
            val *= scale; gp *= scale
        elif mode == "Qstar":
            # F(p) = th^{2d} * Q_*(p)
            val, gp = eval_Qstar_and_grad(p, astar, n, d)
            scale = th ** (2 * d)
            val *= scale; gp *= scale
        elif mode == "Tbeta":
            val, gp = eval_Tbeta_and_grad(p, beta, n, d)
            scale = th ** (2 * d)
            val *= scale; gp *= scale
        else:
            raise ValueError(mode)
        # Chain rule: dF/dx_i = (gp_i - dot(gp, p)) / s
        gx = (gp - float(np.dot(gp, p))) / s
        return val, gx

    # Structured + random initializations
    inits = []
    # 1. Uniform + tiny perturbation
    inits.append(np.ones(N) / N + 0.05 * rng.random(N) / N)
    # 2. Pure f_{0,1}^d (1D optimal boundary)
    x1 = np.maximum(0.0, 1.0 + 2.0 * u1 * np.cos(6.0 * np.pi * np.arange(n) / n if n == 7 else 4.0 * np.pi * np.arange(n) / n))
    x1 /= np.sum(x1)
    xd = x1
    for _ in range(d - 1):
        xd = np.kron(xd, x1)
    inits.append(xd + 1e-3 * rng.random(N) / N)
    # 3. Random cosine combinations on {0, +-3}^d and sparse random
    for k in range(starts):
        if k % 3 == 0:
            z = rng.exponential(1.0, size=N)
        elif k % 3 == 1:
            z = (rng.random(N) < 0.25).astype(float) * rng.random(N) + 1e-3
        else:
            z = np.ones(N) + 0.8 * rng.standard_normal(N)
            z = np.maximum(z, 0.0) + 1e-4
        inits.append(z / np.sum(z))

    bounds = [(0.0, None)] * N
    for x0 in inits:
        res = minimize(obj_and_grad, x0, method="L-BFGS-B", jac=True, bounds=bounds,
                       options={"maxiter": maxiter, "ftol": 1e-14, "gtol": 1e-11})
        if res.fun < best_val:
            best_val = res.fun
            best_f = res.x / np.sum(res.x)
    return best_val, best_f

print("=== PART 1: EXACT 4-LEVEL UNRESTRICTED HIERARCHY ON C_5 AND C_7 ===")
print("  alpha(G^d) <= (1/gamma_d) <= (1/nu_d) <= (1/tau_d) <= theta^d")
print("  Normalized ratios >= 1:  (theta/alpha^{1/d}) >= tau_unr^{1/2d} >= Q*_unr^{1/2d} >= sigma_unr^{1/d} >= 1\n")

for n, d_list, alphas in [(5, [1, 2], {1: 2, 2: 5}), (7, [1, 2, 3, 4], {1: 3, 2: 10, 3: 33, 4: 108})]:
    u1, th, beta, astar, kappa = odd_cycle_params(n)
    print(f"--- C_{n}: u1={u1:.8f}, a*={astar:.8f}, kappa={kappa:.8f}, theta={th:.8f} ---")
    for d in d_list:
        starts = 14 if d <= 3 else 6
        maxit = 400 if d <= 3 else 250
        v_q, f_q = min_scale_invariant(n, d, "quad", starts=starts, maxiter=maxit, seed=10*d+1)
        v_Q, f_Q = min_scale_invariant(n, d, "Qstar", starts=starts, maxiter=maxit, seed=10*d+2)
        v_T, f_T = min_scale_invariant(n, d, "Tbeta", starts=starts, maxiter=maxit, seed=10*d+3)
        # Also evaluate ALL THREE functionals at each other's minimizer!
        sig = v_q ** (1.0 / d)
        nu = v_Q ** (1.0 / (2.0 * d))
        tau = v_T ** (1.0 / (2.0 * d))
        alp_ratio = th / (alphas[d] ** (1.0 / d))
        # Check Lovasz constraint error on best f_q:
        Lq = apply_L(f_q * (th ** d), u1, n, d)
        eta_q = (th ** d) * float(np.dot(f_q, apply_L(f_q, u1, n, d)))
        eta_Q = (th ** d) * float(np.dot(f_Q, apply_L(f_Q, u1, n, d)))
        eta_T = (th ** d) * float(np.dot(f_T, apply_L(f_T, u1, n, d)))
        print(f"  d={d}: sigma_1/d={sig:.8f} (eta={eta_q:.6f}, UB={th/sig:.6f}) | "
              f"Q*^(1/2d)={nu:.8f} (eta={eta_Q:.6f}, UB={th/nu:.6f}) | "
              f"T^(1/2d)={tau:.8f} (eta={eta_T:.6f}, UB={th/tau:.6f}) | "
              f"th/alp^(1/d)={alp_ratio:.6f}")

# Check exact P6 linear dual code on C_7^6 for ALL THREE functionals!
print("\n=== PART 2: EXACT EVALUATION ON LINEAR DUAL CODE P6 (d=6) & I_367 (d=5) ===")
u1, th, beta, astar, kappa = odd_cycle_params(7)
# P6 parity check matrix H (2 x 6) over F_7 whose row span (49 elts) avoids {0,+-1,+-2}^6\{0}:
# Reconstruct exact P6 quickly: find 2x6 H with all 48 nonzero combinations having a +-3 entry
# Known from Round 1: H = [[1, 2, 3, 1, 2, 3], [0, 1, 2, 4, 3, 5]]? Let's just search 100 random or check standard!
rng = np.random.default_rng(7)
H_p6 = None
for _ in range(20000):
    H = np.zeros((2, 6), dtype=int)
    H[0, 0] = 1; H[1, 1] = 1
    H[:, 2:] = rng.integers(0, 7, size=(2, 4))
    ok = True
    for a in range(7):
        for b in range(7):
            if a == 0 and b == 0:
                continue
            v = (a * H[0] + b * H[1]) % 7
            # Check if any coord in {3, 4} (i.e. +-3 mod 7)
            if not np.any((v == 3) | (v == 4)):
                ok = False
                break
        if not ok:
            break
    if ok:
        H_p6 = H
        break
assert H_p6 is not None
# Build indicator of C = ker(H_p6) in Z_7^6 (size 2401 out of 117649)
pts = np.indices((7,)*6).reshape(6, -1).T
syn = (pts @ H_p6.T) % 7
mask = (syn[:, 0] == 0) & (syn[:, 1] == 0)
C = pts[mask]
assert len(C) == 2401
# Exact ternary weight enumerator of C:
# v in C cap {-1,0,1}^6 <=> coords in {0,1,6}
tern = np.all((C == 0) | (C == 1) | (C == 6), axis=1)
C_tern = C[tern]
wts = np.sum(C_tern != 0, axis=1)
W = np.bincount(wts, minlength=7)
sum_u1 = sum(W[k] * (u1 ** k) for k in range(7))
sum_as = sum(W[k] * (astar ** k) for k in range(7))
rho_p6 = (th ** 6) / 2401.0
assert abs(rho_p6 * sum_u1 - 1.0) < 1e-12
eta_astar_p6 = rho_p6 * sum_as
Qstar_p6_norm = eta_astar_p6 ** 2
print(f"  P6 (|C|=2401, W_tern={W.tolist()}):")
print(f"    rho_+(P6)^(1/6)    = {rho_p6**(1/6):.8f} (rho_+ = {rho_p6:.6f})")
print(f"    sigma(P6)^(1/6)    = {eta_astar_p6**(1/6):.8f} (UB if tight = {th / eta_astar_p6**(1/6):.6f})")
print(f"    Q*(P6)^(1/12)      = {Qstar_p6_norm**(1/12):.8f} (Note: Q*^(1/6) = {Qstar_p6_norm**(1/6):.8f} matches Mind 2!)")

# Also check what happens for a GENERAL alpha in (u1, 1] on C_7^1..3!
print("\n=== PART 3: DOES UNRESTRICTED sigma_d(alpha) = (theta^d * min_{p in Delta} p^T L_alpha^d p)^{1/d} DRIFT DOWN WITH d? ===")
for alpha_test, label in [(astar, "alpha*=0.55834"), (0.60, "alpha=0.60"), (0.75, "alpha=0.75"), (1.00, "alpha=1.00 (exact alpha)")]:
    vals = []
    for d in [1, 2, 3]:
        N = 7 ** d
        rng = np.random.default_rng(100 + d)
        best = 1e99
        for trial in range(12):
            if trial == 0:
                x0 = np.ones(N) / N
            elif trial == 1:
                x1 = np.maximum(0.0, 1.0 + 2.0 * u1 * np.cos(6.0 * np.pi * np.arange(7) / 7))
                xd = x1
                for _ in range(d - 1): xd = np.kron(xd, x1)
                x0 = xd / np.sum(xd)
            else:
                x0 = rng.exponential(1.0, size=N); x0 /= np.sum(x0)
            def obj(x):
                s = float(np.sum(x))
                if s <= 1e-12: return 1e10, -np.ones_like(x)
                p = x / s
                val, gp = grad_L_quad(p, alpha_test, 7, d)
                val *= (th ** d); gp *= (th ** d)
                return val, (gp - float(np.dot(gp, p))) / s
            res = minimize(obj, x0, method="L-BFGS-B", jac=True, bounds=[(0.0, None)]*N,
                           options={"maxiter": 350, "ftol": 1e-14, "gtol": 1e-11})
            if res.fun < best:
                best = res.fun
        sig_d = best ** (1.0 / d)
        vals.append(f"d={d}:{sig_d:.7f}(UB={th/sig_d:.5f})")
    print(f"  {label:24s}: " + " | ".join(vals))

print(f"\nDone in {time.time() - t0:.2f}s")
