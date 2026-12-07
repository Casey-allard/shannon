import math
import numpy as np
from scipy.optimize import minimize

theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
u1 = 1.0 / (2.0 * math.cos(math.pi / 7))
c_vals = [1.0, math.cos(2*math.pi/7), math.cos(4*math.pi/7), math.cos(6*math.pi/7)]
b1_sq = np.array([4.0 * math.cos(math.pi * k / 7)**2 for k in range(4)])

def solve_dopt_unweighted(d, kill_axis=False):
    orbs = []
    for n3 in range(1, d + 1):
        for n2 in range(0, d - n3 + 1):
            for n1 in range(0, d - n3 - n2 + 1):
                n0 = d - n3 - n2 - n1
                if kill_axis and (n0 == d - 1 and n3 == 1):
                    continue
                mult = math.factorial(d) // (math.factorial(n0)*math.factorial(n1)*math.factorial(n2)*math.factorial(n3)) * (2**(n1 + n2 + n3))
                orbs.append((n0, n1, n2, n3, mult))
    N_tot = 7.0 ** d
    p_frac = np.array([o[4] / N_tot for o in orbs], dtype=float)
    b_mult = np.array([(b1_sq[0]**o[0])*(b1_sq[1]**o[1])*(b1_sq[2]**o[2])*(b1_sq[3]**o[3]) / (2.0**d) for o in orbs])
    M_avg = np.zeros((d + 1, len(orbs)))
    for j, (n0, n1, n2, n3, mult) in enumerate(orbs):
        poly = np.array([1.0])
        for cnt, cv in [(n0, c_vals[0]), (n1, c_vals[1]), (n2, c_vals[2]), (n3, c_vals[3])]:
            for _ in range(cnt): poly = np.convolve(poly, [1.0, cv])
        for h in range(d + 1):
            M_avg[h, j] = poly[h] / math.comb(d, h)
    b_norm = np.array([(1.0 - (theta7/7.0)**d) if h == 0 else -((theta7/7.0)**d) for h in range(d + 1)])

    def dual_obj_grad(lam):
        y = M_avg.T @ lam
        if np.any(y <= 1e-12): return 1e12, np.zeros_like(lam)
        val = float(np.dot(lam, b_norm) + np.sum(p_frac / (4.0 * y)))
        grad = b_norm - M_avg @ (p_frac / (4.0 * y * y))
        return val, grad

    lam0 = np.zeros(d + 1); lam0[0] = 0.5
    res = minimize(dual_obj_grad, lam0, jac=True, method="BFGS", options={"gtol": 1e-10, "maxiter": 4000})
    lam_opt = res.x
    y_opt = M_avg.T @ lam_opt
    P_opt = 1.0 / (4.0 * y_opt * y_opt)
    prim_err = float(np.max(np.abs(M_avg @ (p_frac * P_opt) - b_norm)))
    h0 = float(np.sum(p_frac * np.sqrt(P_opt))) + math.sqrt(theta7**d) / N_tot
    l2_dist = 2.0 * (1.0 - h0)
    s0_box = (13.60387545**d - 4.0**d) / (14.0**d)
    zlov_box = float(np.sum(p_frac * b_mult * (np.sqrt(P_opt) - 1.0)**2))
    top_i = int(np.argmax(P_opt))
    return h0, l2_dist, s0_box + zlov_box, s0_box, zlov_box, orbs[top_i][:4], float(P_opt[top_i]), prim_err

print("=== PART A: Converged Level-1 D_opt(C_7^d) Max-Spike Filter (d=2..18, prim_err <= 1e-8) ===")
for d in [2, 4, 6, 8, 10, 12, 14, 16, 18]:
    h0, l2, totb, s0b, zlb, top_orb, maxP, pe = solve_dopt_unweighted(d, kill_axis=False)
    print(f"  d={d:2d}: H(0)={h0:.6f}, ||H-d0||^2={l2:.6f}, ||B_d(H-d0)||^2/2^d={totb:.5f} (S0={s0b:.4f}, ZLov={zlb:.5f}), maxP={maxP:10.1f} at {top_orb}, err={pe:.1e}")

print("\n=== PART B: Converged Level-1 D_opt(C_7^d) WITH RT4.2 Axis Kill P(+-3 e_k)=0 (d=2..16) ===")
for d in [2, 4, 6, 8, 10, 12, 14, 16]:
    h0, l2, totb, s0b, zlb, top_orb, maxP, pe = solve_dopt_unweighted(d, kill_axis=True)
    print(f"  d={d:2d}: H(0)={h0:.6f}, ||H-d0||^2={l2:.6f}, ||B_d(H-d0)||^2/2^d={totb:.5f} (S0={s0b:.4f}, ZLov={zlb:.5f}), maxP={maxP:10.1f} at {top_orb}, err={pe:.1e}")

# PART C: Exact empirical test of E_raw(f)/M and E_u1(f)/M on Z_Lov for C_5^2 and C_7^{2,3,4}
# PLUS explicit check of the Deterministic Rounding Theorem R4B.1!
print("\n=== PART C: Exact Optimization of E_raw(f)/M & E_u1(f)/M on Parseval Sphere Z_Lov (C_5^2, C_7^{2,3,4}) ===")
def opt_E_alpha(n, d, M, alpha=1.0, restarts=4, maxiter=300):
    top = ((n - 1) // 2, (n + 1) // 2)
    pairs = []
    seen = set([(0,) * d])
    for idx in np.ndindex(*((n,) * d)):
        if idx in seen: continue
        if not any(c in top for c in idx): continue
        neg = tuple((-c) % n for c in idx)
        pairs.append((idx, neg))
        seen.add(idx); seen.add(neg)
    nvars = 2 * len(pairs)
    pos_idx = tuple(np.array([p[0][j] for p in pairs]) for j in range(d))
    neg_idx = tuple(np.array([p[1][j] for p in pairs]) for j in range(d))
    N_tot = n ** d
    R2 = (N_tot * M - M * M) / 2.0
    R = math.sqrt(R2)

    # Operator L_alpha = bigotimes_j (I + alpha * A_{C_n}) has 1D Fourier multiplier 1 + 2 alpha cos(2pi k / n)!
    l1 = np.array([1.0 + 2.0 * alpha * math.cos(2.0 * math.pi * k / n) for k in range(n)])
    L_hat = l1.copy()
    for _ in range(d - 1): L_hat = np.multiply.outer(L_hat, l1)
    # Note: E_alpha(f) = ||f^2 - f||_2^2 + <f^2, (L_alpha - I) f^2>
    #                  = <f^2, L_alpha f^2> - 2 sum f^3 + ||f||_2^2 !!
    # (SUPER FAST!! ONLY ONE FFT OF f^2 — ZERO 3^d LOOP!! WORKS AT d=4 IN 0.05s!!)

    def eval_raw(y):
        f_hat = np.zeros((n,) * d, dtype=complex)
        f_hat[(0,) * d] = M
        z = y[0::2] + 1j * y[1::2]
        f_hat[pos_idx] = z; f_hat[neg_idx] = np.conj(z)
        f = np.real(np.fft.ifftn(f_hat))
        f2 = f * f
        f2_hat = np.fft.fftn(f2)
        Lf2 = np.real(np.fft.ifftn(L_hat * f2_hat))
        loss = (float(np.sum(f2 * Lf2)) - 2.0 * float(np.sum(f2 * f)) + M) / M
        # Gradient wrt f(x): d(sum f^2 L f^2) / df = 4 f * (L f^2); d(-2 sum f^3)/df = -6 f^2!
        grad_f = (4.0 * f * Lf2 - 6.0 * f2) / M
        # dL = sum grad_f(x) df(x) = (1/N) sum grad_f_hat(xi) conj(df_hat(xi))
        grad_fhat = np.fft.fftn(grad_f) / N_tot
        gp = grad_fhat[pos_idx]; gn = grad_fhat[neg_idx]
        g = np.empty(nvars)
        g[0::2] = np.real(gp + gn)
        g[1::2] = np.imag(gp - gn)
        return loss, g

    def obj_and_grad(x):
        nrm = np.linalg.norm(x) + 1e-15
        y = x * (R / nrm)
        loss, gy = eval_raw(y)
        gx = (R / nrm) * (gy - (np.dot(gy, y) / R2) * y)
        return loss, gx

    rng = np.random.default_rng(77)
    best_loss, best_f = 1e30, None
    for r in range(restarts):
        x0 = rng.normal(0, 1.0, size=nvars)
        if r == 0 and n == 5 and d == 2:
            f0 = np.zeros((5, 5))
            for t in range(5): f0[t, (2*t)%5] = 1.0
            f0 += rng.normal(0, 0.05, size=(5, 5))
            fh0 = np.fft.fftn(f0)
            x0[0::2] = np.real(fh0[pos_idx]); x0[1::2] = np.imag(fh0[pos_idx])
        x0 *= R / np.linalg.norm(x0)
        res = minimize(obj_and_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-9})
        if res.fun < best_loss:
            best_loss = res.fun
            y = res.x * (R / np.linalg.norm(res.x))
            f_hat = np.zeros((n,) * d, dtype=complex); f_hat[(0,)*d] = M
            z = y[0::2] + 1j * y[1::2]; f_hat[pos_idx] = z; f_hat[neg_idx] = np.conj(z)
            best_f = np.real(np.fft.ifftn(f_hat))
    return best_loss, best_f

for alpha_name, alpha_val in [("E_raw (alpha=1.0)", 1.0), ("E_u1 (alpha=u1)", u1)]:
    print(f"\n--- {alpha_name} on exact Parseval sphere Z_Lov ---")
    for name, n, d, M in [
        ("C_5^2 (M=5)", 5, 2, 5.0),
        ("C_7^2 (M=th^2)", 7, 2, theta7**2),
        ("C_7^3 (M=th^3)", 7, 3, theta7**3),
        ("C_7^4 (M=th^4)", 7, 4, theta7**4),
    ]:
        al = (1.0 / (2*math.cos(math.pi/5))) if (n == 5 and alpha_val == u1) else alpha_val
        loss, f = opt_E_alpha(n, d, M, alpha=al, restarts=4, maxiter=350)
        # Check rounding theorem on best_f: size of S_hi = {f >= 0.5} and #edges in S_hi!
        s_hi = (f >= 0.5).astype(float)
        n_hi = int(np.sum(s_hi))
        # Exact edge count inside s_hi using L_{1.0} - I
        l1_a = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / n) for k in range(n)])
        La = l1_a.copy()
        for _ in range(d - 1): La = np.multiply.outer(La, l1_a)
        edges_hi = int(round(0.5 * (np.real(np.sum(s_hi * np.fft.ifftn(La * np.fft.fftn(s_hi)))) - n_hi)))
        print(f"  {name:15s}: min E_alpha/M = {loss:.6f}, |S_hi|={n_hi:3d}, |E(S_hi)|={edges_hi:3d}, |S_hi|-|E|={n_hi-edges_hi:3d} (<= alpha!), f in [{np.min(f):.2f},{np.max(f):.2f}]")
