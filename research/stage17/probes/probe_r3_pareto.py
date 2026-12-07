import math, cmath
import numpy as np
from scipy.optimize import minimize

print("=================================================================")
print("R3-B PROBE 6: Exact Pareto Frontier of E2_torus(f)/(2^d M) vs M (ALLOWING S0 / {+-2}^d LEAKAGE!)")
print("=================================================================")

theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
u1 = 1.0 / (2.0 * math.cos(math.pi / 7))
# Lovasz dual eigenvalues w(k) = (1 + 2 u1 cos(2pi k / 7)) / (1 + 2 u1)
w1d = np.array([(1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / 7)) / (1.0 + 2.0 * u1) for k in range(7)])
w1d[3] = 0.0; w1d[4] = 0.0

def box_mult_1d(n, phi):
    return np.array([1.0 + cmath.exp(1j * (phi + 2.0 * math.pi * k / n)) for k in range(n)])

def opt_full_space_with_lovasz(d, M, pen_lov=50.0, pen_pars=50.0, restarts=3, maxiter=300):
    # Optimize over ALL real f in R^{Z_7^d} with sum(f) = M, minimizing:
    # E2_torus(f)/(2^d M) + pen_lov * (Lov_slack_actual - (theta^d/M - 1))^2 + pen_pars * (||f||_2^2/M - 1)^2
    # Wait: for ANY real independent set of size M, ALL THREE TERMS ARE EXACTLY ZERO!!
    # (1) E2_torus(f) = 0, (2) ||f||_2^2 = M, (3) sum_{xi in S0} w(xi) |f_hat(xi)|^2 / M^2 = theta^d/M - 1!
    n = 7
    N_tot = n ** d
    W = w1d.copy()
    for _ in range(d - 1): W = np.multiply.outer(W, w1d)
    W[(0,) * d] = 0.0 # S0 only!
    target_dlov = (theta7 ** d) / M - 1.0

    # All Hermitian pairs in Z_7^d \ {0}
    pairs = []
    seen = set([(0,) * d])
    for idx in np.ndindex(*((n,) * d)):
        if idx in seen: continue
        neg = tuple((-c) % n for c in idx)
        pairs.append((idx, neg))
        seen.add(idx); seen.add(neg)
    nvars = 2 * len(pairs)
    pos_idx = tuple(np.array([p[0][j] for p in pairs]) for j in range(d))
    neg_idx = tuple(np.array([p[1][j] for p in pairs]) for j in range(d))

    pts = [0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0]
    grid = list(np.ndindex(*((3,) * d)))
    M1_arr = []
    for g in grid:
        m1 = box_mult_1d(n, pts[g[0]])
        for j in range(1, d): m1 = np.multiply.outer(m1, box_mult_1d(n, pts[g[j]]))
        M1_arr.append(m1)
    B_mult = box_mult_1d(n, 0.0)
    for j in range(1, d): B_mult = np.multiply.outer(B_mult, box_mult_1d(n, 0.0))
    G_cnt = len(grid)
    scale = (2 ** d) * M

    def obj_and_grad(x):
        f_hat = np.zeros((n,) * d, dtype=complex)
        f_hat[(0,) * d] = M
        z = x[0::2] + 1j * x[1::2]
        f_hat[pos_idx] = z
        f_hat[neg_idx] = np.conj(z)

        S = np.real(np.fft.ifftn(f_hat * B_mult))
        e2 = 0.0
        grad_fhat = np.zeros((n,) * d, dtype=complex)
        for m1 in M1_arr:
            u = np.fft.ifftn(f_hat * m1)
            r = np.abs(u)**2 - S
            e2 += np.sum(r**2) / (G_cnt * scale)
            g_hat = (np.fft.fftn(2.0 * r * u) * np.conj(m1) - np.fft.fftn(r) * np.conj(B_mult)) / (G_cnt * N_tot * scale)
            grad_fhat += 2.0 * g_hat

        # Lovasz constraint: sum_{S0} W * |f_hat|^2 / M^2 == target_dlov
        dlov = float(np.sum(W * np.abs(f_hat)**2)) / (M * M)
        err_lov = dlov - target_dlov
        loss = e2 + pen_lov * (err_lov ** 2)
        grad_fhat += pen_lov * 2.0 * err_lov * (2.0 * W * f_hat / (M * M))

        # Parseval constraint: sum |f_hat|^2 / (N_tot * M) == 1
        pars = float(np.sum(np.abs(f_hat)**2)) / (N_tot * M)
        err_p = pars - 1.0
        loss += pen_pars * (err_p ** 2)
        grad_fhat += pen_pars * 2.0 * err_p * (2.0 * f_hat / (N_tot * M))

        gp = grad_fhat[pos_idx]
        gn = grad_fhat[neg_idx]
        grad = np.empty(nvars)
        grad[0::2] = np.real(gp + gn)
        grad[1::2] = np.imag(gp - gn)
        return float(loss), grad

    rng = np.random.default_rng(42)
    best = (1e30, None)
    for r in range(restarts):
        x0 = rng.normal(0, M / math.sqrt(len(pairs)), size=nvars)
        res = minimize(obj_and_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-9})
        if res.fun < best[0]:
            f_hat = np.zeros((n,) * d, dtype=complex)
            f_hat[(0,) * d] = M
            z = res.x[0::2] + 1j * res.x[1::2]
            f_hat[pos_idx] = z; f_hat[neg_idx] = np.conj(z)
            # Re-evaluate pure E2, err_lov, err_p
            S = np.real(np.fft.ifftn(f_hat * B_mult))
            e2 = sum(np.sum((np.abs(np.fft.ifftn(f_hat * m1))**2 - S)**2) for m1 in M1_arr) / (G_cnt * scale)
            dlov = float(np.sum(W * np.abs(f_hat)**2)) / (M * M)
            pars = float(np.sum(np.abs(f_hat)**2)) / (N_tot * M)
            best = (res.fun, (e2, dlov, target_dlov, pars, np.real(np.fft.ifftn(f_hat))))
    return best[1]

# Sweep M/theta^d = 0.90, 0.95, 0.98, 0.99, 1.00 on d=2 and d=3!
for d in [2, 3]:
    print(f"\n--- C_7^{d} (alpha={10 if d==2 else 33}, theta^d={theta7**d:.3f}) ---")
    for frac in [0.909 if d==2 else 0.904, 0.95, 0.98, 0.99, 1.00]:
        M = frac * (theta7 ** d)
        e2, dlov, tdlov, pars, f = opt_full_space_with_lovasz(d, M, pen_lov=100.0, pen_pars=100.0, restarts=3, maxiter=350)
        # Check how much of f_hat sits in S0!
        fh = np.fft.fftn(f)
        s0_frac = float(np.sum(np.abs(fh[w1d_mask := (np.multiply.outer(w1d, w1d) > 0 if d==2 else np.multiply.outer(np.multiply.outer(w1d, w1d), w1d) > 0)])**2) - M**2) / (np.sum(np.abs(fh)**2) - M**2 + 1e-12)
        print(f"  M={M:6.2f} ({frac:.3f}*th^{d}): E2/(2^d M)={e2:.5f}, dlov={dlov:.4f} (tgt={tdlov:.4f}), pars={pars:.4f}, S0_energy={100*s0_frac:4.1f}%, f in [{np.min(f):.2f},{np.max(f):.2f}]")
