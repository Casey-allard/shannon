import math, cmath, time
import numpy as np
from scipy.optimize import minimize

print("=================================================================")
print("R3-B PROBE 2: Exact d=2,3,4 Scaling of Torus-Averaged & 2^d-Lovasz-Gauge Chiral Energies on Z_Lov")
print("=================================================================")

def box_mult_1d(n, phi):
    return np.array([1.0 + cmath.exp(1j * (phi + 2.0 * math.pi * k / n)) for k in range(n)])

def make_zlov_mask(n, d):
    top = ((n - 1) // 2, (n + 1) // 2)
    mask = np.zeros((n,) * d, dtype=bool)
    mask[(0,) * d] = True
    for idx in np.ndindex(*((n,) * d)):
        if any(c in top for c in idx):
            mask[idx] = True
    return mask

def real_param_spec(n, d, mask):
    pairs = []
    seen = set([(0,) * d])
    for idx in np.ndindex(*((n,) * d)):
        if not mask[idx] or idx in seen:
            continue
        neg = tuple((-c) % n for c in idx)
        pairs.append((idx, neg))
        seen.add(idx)
        seen.add(neg)
    return pairs

def run_opt(n, d, M, mode="E2_lov", restarts=3, maxiter=300):
    t0 = time.time()
    mask = make_zlov_mask(n, d)
    pairs = real_param_spec(n, d, mask)
    nvars = 2 * len(pairs)
    pos_idx = tuple(np.array([p[0][j] for p in pairs]) for j in range(d))
    neg_idx = tuple(np.array([p[1][j] for p in pairs]) for j in range(d))
    N_tot = n ** d

    # Precompute multipliers
    if mode in ("E2_lov", "E3_lov_P", "E2_plus_E3_lov"):
        grid = list(np.ndindex(*((2,) * d)))
        phis_list = [[(1 if b == 0 else -1) * math.pi / n for b in g] for g in grid]
    elif mode == "E2_torus":
        pts = [0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0]
        grid = list(np.ndindex(*((3,) * d)))
        phis_list = [[pts[b] for b in g] for g in grid]

    M1_arr = []
    M3_arr = []
    for phis in phis_list:
        m1 = box_mult_1d(n, phis[0])
        for j in range(1, d): m1 = np.multiply.outer(m1, box_mult_1d(n, phis[j]))
        M1_arr.append(m1)
        if mode in ("E3_lov_P", "E2_plus_E3_lov"):
            m3 = box_mult_1d(n, 3.0 * phis[0])
            for j in range(1, d): m3 = np.multiply.outer(m3, box_mult_1d(n, 3.0 * phis[j]))
            M3_arr.append(m3)

    B_mult = box_mult_1d(n, 0.0)
    for j in range(1, d): B_mult = np.multiply.outer(B_mult, box_mult_1d(n, 0.0))
    G_cnt = len(phis_list)

    # Also build exact 1D multipliers for Parseval and Zero-Edge Autocorrelation check
    def obj_and_grad(x):
        f_hat = np.zeros((n,) * d, dtype=complex)
        f_hat[(0,) * d] = M
        z = x[0::2] + 1j * x[1::2]
        f_hat[pos_idx] = z
        f_hat[neg_idx] = np.conj(z)

        loss = 0.0
        grad_fhat = np.zeros((n,) * d, dtype=complex)

        if mode in ("E2_lov", "E2_torus", "E2_plus_E3_lov"):
            S = np.real(np.fft.ifftn(f_hat * B_mult))
            for m1 in M1_arr:
                u = np.fft.ifftn(f_hat * m1)
                r = np.abs(u)**2 - S
                loss += np.sum(r**2) / G_cnt
                g_hat = (np.fft.fftn(2.0 * r * u) * np.conj(m1) - np.fft.fftn(r) * np.conj(B_mult)) / (G_cnt * N_tot)
                grad_fhat += 2.0 * g_hat

        if mode in ("E3_lov_P", "E2_plus_E3_lov"):
            for m1, m3 in zip(M1_arr, M3_arr):
                u1 = np.fft.ifftn(f_hat * m1)
                u3 = np.fft.ifftn(f_hat * m3)
                r = u1**3 - u3
                loss += np.sum(np.abs(r)**2) / G_cnt
                g_hat = (np.fft.fftn(3.0 * r * np.conj(u1)**2) * np.conj(m1) - np.fft.fftn(r) * np.conj(m3)) / (G_cnt * N_tot)
                grad_fhat += 2.0 * g_hat
            if mode == "E3_lov_P":
                l2 = np.sum(np.abs(f_hat)**2).real / N_tot
                p_err = l2 - M
                loss += 5.0 * (p_err ** 2)
                grad_fhat += 5.0 * 2.0 * p_err * (2.0 * f_hat / N_tot)

        gp = grad_fhat[pos_idx]
        gn = grad_fhat[neg_idx]
        grad = np.empty(nvars)
        grad[0::2] = np.real(gp + gn)
        grad[1::2] = np.imag(gp - gn)
        return float(loss), grad

    rng = np.random.default_rng(77)
    best_loss = 1e30
    best_f = None
    for r in range(restarts):
        # Mix random Gaussian and near-binary initializations
        if r == 0 and n == 5 and d == 2:
            # Verify global min = 0 by including a perturbed I_5 start on C_5^2
            f0 = np.zeros((5, 5))
            for t in range(5): f0[t, (2*t)%5] = 1.0
            f0 += rng.normal(0, 0.1, size=(5, 5))
            fh0 = np.fft.fftn(f0)
            x0 = np.empty(nvars)
            x0[0::2] = np.real(fh0[pos_idx])
            x0[1::2] = np.imag(fh0[pos_idx])
        else:
            x0 = rng.normal(0, M / math.sqrt(len(pairs) + 1), size=nvars)
        res = minimize(obj_and_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-9})
        if res.fun < best_loss:
            best_loss = res.fun
            f_hat = np.zeros((n,) * d, dtype=complex)
            f_hat[(0,) * d] = M
            z = res.x[0::2] + 1j * res.x[1::2]
            f_hat[pos_idx] = z
            f_hat[neg_idx] = np.conj(z)
            best_f = np.real(np.fft.ifftn(f_hat))
    dt = time.time() - t0
    return best_loss, best_f, dt

theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))

# Check E2_lov (NO Parseval penalty!), E3_lov_P, and E2_plus_E3_lov across C_5^2 and C_7^{2,3,4}!
for mode in ["E2_lov", "E3_lov_P", "E2_plus_E3_lov"]:
    print(f"\n--- Mode: {mode} ---")
    cases = [
        ("C_5^2 (M=5)", 5, 2, 5.0, 5, 300),
        ("C_7^2 (M=th^2)", 7, 2, theta7**2, 5, 400),
        ("C_7^3 (M=th^3)", 7, 3, theta7**3, 3, 300),
        ("C_7^4 (M=th^4)", 7, 4, theta7**4, 2, 200),
    ]
    for name, n, d, M, rst, mi in cases:
        loss, f, dt = run_opt(n, d, M, mode=mode, restarts=rst, maxiter=mi)
        l2_rat = float(np.sum(f**2)) / M
        # Also measure f-range and S = B_d f range!
        S = f.copy()
        for ax in range(d): S = S + np.roll(S, -1, axis=ax)
        print(f"  {name:15s}: loss={loss:10.4f}, loss/M={loss/M:8.4f}, loss/(2^d M)={loss/((2**d)*M):8.5f}, ||f||_2^2/M={l2_rat:.4f}, f in [{np.min(f):.2f},{np.max(f):.2f}], S in [{np.min(S):.2f},{np.max(S):.2f}] ({dt:.1f}s)")
