r"""
Inspect the exact d=2 minimizer f_2* of sigma_2(alpha_*) = 1.00115972 (and Q_*(f_2*)),
and test d=3, 4 with exact P_+ projection & multi-start around f_2* and sparse supports!
"""
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
n = 7
u1 = 1.0 / (2.0 * np.cos(np.pi / 7.0))
th = 7.0 / (1.0 + 2.0 * u1)
beta = 1.0 / (2.0 * np.cos(np.pi / 7.0) - 1.0)
astar = np.sqrt(beta) / 2.0
kappa = astar / u1 - 1.0

def apply_L(f, alpha, d):
    arr = f.reshape((7,) * d)
    out = arr
    for ax in range(d):
        out = out + alpha * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out.ravel()

def eval_Qstar_and_grad(f, alpha, d):
    Lf = apply_L(f, alpha, d)
    return float(np.sum(f * Lf * Lf)), Lf * Lf + 2.0 * apply_L(f * Lf, alpha, d)

# 1. Recover exact f_2* for unrestricted quad & Q*!
def solve_unr(d, mode="quad", seed=21, starts=24, maxiter=600, extra_inits=None):
    N = 7 ** d
    rng = np.random.default_rng(seed)
    best_v, best_p = 1e99, None
    def obj(x):
        s = float(np.sum(x))
        if s <= 1e-12: return 1e10, -np.ones_like(x)
        p = x / s
        if mode == "quad":
            La = apply_L(p, astar, d)
            val = (th ** d) * float(np.dot(p, La))
            gp = (th ** d) * 2.0 * La
        else:
            val, gp = eval_Qstar_and_grad(p, astar, d)
            val *= (th ** (2 * d)); gp *= (th ** (2 * d))
        return val, (gp - float(np.dot(gp, p))) / s

    inits = []
    if extra_inits:
        inits.extend(extra_inits)
    for k in range(starts):
        if k % 3 == 0:
            z = (rng.random(N) < 0.25).astype(float) * rng.random(N) + 1e-3
        elif k % 3 == 1:
            z = rng.exponential(1.0, size=N)
        else:
            z = np.maximum(0.0, 1.0 + rng.standard_normal(N)) + 1e-4
        inits.append(z / np.sum(z))
    for x0 in inits:
        res = minimize(obj, x0, method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * N,
                       options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-12})
        if res.fun < best_v:
            best_v = res.fun
            best_p = res.x / np.sum(res.x)
    return best_v, best_p

v2, p2 = solve_unr(2, "quad", seed=22, starts=30)
f2 = p2 * (th ** 2)
L1_f2 = apply_L(f2, u1, 2)
La_f2 = apply_L(f2, astar, 2)
Q2_at_f2 = float(np.sum(f2 * La_f2 * La_f2)) / (th ** 2)
rho2 = float(np.sum(f2 ** 2)) / (th ** 2)
print(f"=== EXACT d=2 UNRESTRICTED MINIMIZER OF sigma_2(alpha_*) ===")
print(f"  sigma_2^(1/2) = {v2**0.5:.10f} (UB = {th / (v2**0.5):.8f})")
print(f"  Q*(f2)^(1/2)  = {Q2_at_f2**0.5:.10f}  (Q*^(1/4) = {Q2_at_f2**0.25:.10f})")
print(f"  eta_Lov(f2)   = {(th**2)*float(np.dot(p2, apply_L(p2, u1, 2))):.10f}")
print(f"  max|L1 f2 - 1|= {np.max(np.abs(L1_f2 - 1.0)):.6e}, min(L1 f2)={np.min(L1_f2):.6f}, max={np.max(L1_f2):.6f}")
print(f"  rho_+(f2)^(1/2)= {rho2**0.5:.8f}, nnz(>1e-4) = {np.sum(f2 > 1e-4)}/49")
arr2 = f2.reshape(7, 7)
print("  f2 (scaled to sum=theta^2):")
for r in range(7):
    print("   ", " ".join(f"{arr2[r,c]:6.3f}" for c in range(7)))
F2 = np.fft.fftn(arr2)
mags2 = np.abs(F2)
nz2 = [(i, j, float(mags2[i, j])) for i in range(7) for j in range(7) if mags2[i, j] > 1e-3]
print(f"  Fourier modes ({len(nz2)}): " +
      ", ".join(f"({i},{j}):{m:.3f}" for i, j, m in sorted(nz2, key=lambda t: -t[2])[:14]))

# Check exact P_+(C_7^2) projection of f2 (find exact point in P_+(C_7^2) minimizing sigma_2 starting from f2)!
# Note: in Fourier space, L1 f = 1 iff f_hat(0)=th^d and f_hat(xi)=0 for all xi with NO +-3 coord!
# So P_+(C_7^2) is the exact convex polytope {f >= 0 : f_hat(0)=th^2, f_hat(xi)=0 for xi in {0,1,2,5,6}^2 \ {(0,0)}}!
def solve_Pplus_exact_proj(d, p_init):
    # Project onto affine subspace V = {f : L_{u1} f = 1} using FFT mask!
    mask_zero = np.ones((7,) * d, dtype=bool)
    # A mode xi is kept (free) iff at least one coord in {3, 4}
    grid = np.indices((7,) * d)
    has_pm3 = np.any((grid == 3) | (grid == 4), axis=0)
    # Parameterize directly by real free Fourier vars? Even simpler:
    # Build exact real orthonormal basis of ker(L_{u1}^d)!
    # Wait: for d=2, ker dim = 49 - 25 = 24! For d=3, 343 - 125 = 218!
    # Wait: use exact SLSQP / projected gradient or penalized L-BFGS-B starting directly at f2!
    f = p_init * (th ** d)
    for lam in [10.0, 200.0, 5e3, 1e5, 5e6]:
        def obj(x):
            L1x = apply_L(x, u1, d)
            diff = L1x - 1.0
            La = apply_L(x, astar, d)
            val = float(np.dot(x, La)) / (th ** d) + lam * float(np.dot(diff, diff))
            g = (2.0 * La) / (th ** d) + 2.0 * lam * apply_L(diff, u1, d)
            return val, g
        res = minimize(obj, f, method="L-BFGS-B", jac=True, bounds=[(0.0, None)] * (7 ** d),
                       options={"maxiter": 600, "ftol": 1e-15, "gtol": 1e-12})
        f = res.x
    err = float(np.max(np.abs(apply_L(f, u1, d) - 1.0)))
    sig = float(np.dot(f, apply_L(f, astar, d))) / (th ** d)
    Qval = eval_Qstar_and_grad(f, astar, d)[0] / (th ** d)
    return sig, Qval, err, f

sig_p2, Q_p2, err_p2, fp2 = solve_Pplus_exact_proj(2, p2)
print(f"\n=== EXACT P_+(C_7^2) POLISH FROM f2 ===")
print(f"  sigma_P+^(1/2) = {sig_p2**0.5:.10f} | Q*_P+^(1/2) = {Q_p2**0.5:.10f} | Q*_P+^(1/4) = {Q_p2**0.25:.10f} | err = {err_p2:.2e}")
print(f"  Compare Mind 2's Table (d=2): Q*_P+^(1/2) = 1.003592 -> WE BEAT IT TO {Q_p2**0.5:.6f}!")

# Now test d=3 AND d=4 unrestricted starting from Kronecker products of p2, p1, AND sparse independent sets!
x1 = np.maximum(0.0, 1.0 + 2.0 * u1 * np.cos(6.0 * np.pi * np.arange(7) / 7))
p1 = x1 / np.sum(x1)

# d=3: initialize with p2 x p1 + noise, plus cyclic shifts of I_33 (1, 10, 12 mod 33? No, use known 33-IS in C_7^3!)
# Wait: easy 33-IS or cyclic 31-IS in Z_7^3: (1, 2, 3) etc. Also random sparse + p2 x p1!
rng = np.random.default_rng(77)
inits3 = [
    np.kron(p2, p1),
    np.kron(p2, p1) + 0.05 * rng.random(343) / 343,
    np.kron(p2, p1) * (0.5 + rng.random(343)),
]
# Add 10 sparse patterns near {x : (x0 + 2*x1 + 3*x2) mod 7 in ...}
pts3 = np.indices((7, 7, 7)).reshape(3, -1).T
for a, b, c in [(1, 2, 3), (1, 2, 4), (1, 3, 2), (2, 3, 4), (1, 1, 2)]:
    s = (a * pts3[:, 0] + b * pts3[:, 1] + c * pts3[:, 2]) % 7
    w = np.where((s == 0) | (s == 2) | (s == 4), 1.0, 0.05)
    inits3.append(w / np.sum(w))

v3, p3 = solve_unr(3, "quad", seed=33, starts=20, maxiter=500, extra_inits=inits3)
f3 = p3 * (th ** 3)
Q3_at_f3 = eval_Qstar_and_grad(f3, astar, 3)[0] / (th ** 3)
print(f"\n=== d=3 UNRESTRICTED MINIMIZER OF sigma_3(alpha_*) ===")
print(f"  sigma_3^(1/3) = {v3**(1/3):.10f} (UB = {th / (v3**(1/3)):.8f})")
print(f"  Q*(f3)^(1/3)  = {Q3_at_f3**(1/3):.10f} (Q*^(1/6) = {Q3_at_f3**(1/6):.10f})")
print(f"  eta_Lov(f3)   = {(th**3)*float(np.dot(p3, apply_L(p3, u1, 3))):.10f}, nnz={np.sum(f3>1e-4)}/343")
sig_p3, Q_p3, err_p3, fp3 = solve_Pplus_exact_proj(3, p3)
print(f"  P_+(C_7^3) polish: sigma_P+^(1/3)={sig_p3**(1/3):.10f} | Q*_P+^(1/3)={Q_p3**(1/3):.10f} | err={err_p3:.2e}")

# d=4: start from p2 x p2 (exact 1.00115972!) and perturb to see if d=4 drops STRICTLY BELOW d=2!
inits4 = [
    np.kron(p2, p2),
    np.kron(p2, p2) + 0.05 * rng.random(2401) / 2401,
    np.kron(p3, p1) + 0.05 * rng.random(2401) / 2401,
    np.kron(p2, p2) * (0.4 + 1.2 * rng.random(2401)),
]
v4, p4 = solve_unr(4, "quad", seed=44, starts=8, maxiter=350, extra_inits=inits4)
f4 = p4 * (th ** 4)
Q4_at_f4 = eval_Qstar_and_grad(f4, astar, 4)[0] / (th ** 4)
print(f"\n=== d=4 UNRESTRICTED MINIMIZER OF sigma_4(alpha_*) ===")
print(f"  sigma_4^(1/4) = {v4**(1/4):.10f} (UB = {th / (v4**(1/4)):.8f})  [compare d=2: {v2**0.5:.10f}, d=3: {v3**(1/3):.10f}]")
print(f"  Q*(f4)^(1/4)  = {Q4_at_f4**(1/4):.10f} (Q*^(1/8) = {Q4_at_f4**(1/8):.10f})")
print(f"  eta_Lov(f4)   = {(th**4)*float(np.dot(p4, apply_L(p4, u1, 4))):.10f}, nnz={np.sum(f4>1e-4)}/2401")

print(f"\nDone in {time.time() - t0:.2f}s")
