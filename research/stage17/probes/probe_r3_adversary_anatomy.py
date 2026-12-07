import math, cmath
import numpy as np
from scipy.optimize import minimize

print("=================================================================")
print("R3-B PROBE 3: Anatomy of Optimal Z_Lov Adversary & Exact Analytical Decomposition")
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

theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))

# Let's test on C_7^d (d=2, 3, 4) with EXACT ||f||_2^2 = M enforced via radial normalization on nonzero modes!
# Wait: enforcing ||f||_2^2 = M EXACTLY via projection x -> x * sqrt(target_E / ||x||^2) eliminates ALL penalty weight distortion!
def opt_exact_parseval(n, d, M, mode="E2_lov", restarts=4, maxiter=300):
    mask = make_zlov_mask(n, d)
    pairs = real_param_spec(n, d, mask)
    nvars = 2 * len(pairs)
    pos_idx = tuple(np.array([p[0][j] for p in pairs]) for j in range(d))
    neg_idx = tuple(np.array([p[1][j] for p in pairs]) for j in range(d))
    N_tot = n ** d
    # Exact target sum_{pairs} 2 * |z_k|^2 = N_tot * M - M^2 => sum_k (a_k^2 + b_k^2) = (N_tot * M - M^2) / 2!
    R2 = (N_tot * M - M * M) / 2.0
    R = math.sqrt(R2)

    grid = list(np.ndindex(*((2,) * d)))
    phis_list = [[(1 if b == 0 else -1) * math.pi / n for b in g] for g in grid]
    M1_arr, M3_arr = [], []
    for phis in phis_list:
        m1 = box_mult_1d(n, phis[0])
        for j in range(1, d): m1 = np.multiply.outer(m1, box_mult_1d(n, phis[j]))
        M1_arr.append(m1)
        m3 = box_mult_1d(n, 3.0 * phis[0])
        for j in range(1, d): m3 = np.multiply.outer(m3, box_mult_1d(n, 3.0 * phis[j]))
        M3_arr.append(m3)
    B_mult = box_mult_1d(n, 0.0)
    for j in range(1, d): B_mult = np.multiply.outer(B_mult, box_mult_1d(n, 0.0))
    G_cnt = len(phis_list)

    def eval_raw(y):
        # y has exact norm R
        f_hat = np.zeros((n,) * d, dtype=complex)
        f_hat[(0,) * d] = M
        z = y[0::2] + 1j * y[1::2]
        f_hat[pos_idx] = z
        f_hat[neg_idx] = np.conj(z)
        loss = 0.0
        grad_fhat = np.zeros((n,) * d, dtype=complex)
        if mode in ("E2_lov", "E2_and_E3"):
            S = np.real(np.fft.ifftn(f_hat * B_mult))
            for m1 in M1_arr:
                u = np.fft.ifftn(f_hat * m1)
                r = np.abs(u)**2 - S
                loss += np.sum(r**2) / G_cnt
                g_hat = (np.fft.fftn(2.0 * r * u) * np.conj(m1) - np.fft.fftn(r) * np.conj(B_mult)) / (G_cnt * N_tot)
                grad_fhat += 2.0 * g_hat
        if mode in ("E3_lov", "E2_and_E3", "E3_leak_only"):
            k_ext2 = (n - 3) // 2
            for gi, (m1, m3) in enumerate(zip(M1_arr, M3_arr)):
                u1 = np.fft.ifftn(f_hat * m1)
                u3 = np.fft.ifftn(f_hat * m3)
                if mode == "E3_leak_only":
                    sig = [1 if b == 0 else -1 for b in grid[gi]]
                    targets = [(k_ext2 * s) % n for s in sig]
                    ext = np.zeros((n,) * d, dtype=bool)
                    for idx in np.ndindex(*((n,) * d)):
                        if any(idx[j] == targets[j] for j in range(d)): ext[idx] = True
                    u1_3_hat = np.fft.fftn(u1**3)
                    r_hat = np.where(ext, u1_3_hat, 0.0)
                    loss += np.sum(np.abs(r_hat)**2) / (G_cnt * N_tot)
                    r_x = np.fft.ifftn(r_hat)
                    g_hat = (np.fft.fftn(3.0 * r_x * np.conj(u1)**2) * np.conj(m1)) / (G_cnt * N_tot)
                    grad_fhat += 2.0 * g_hat
                else:
                    r = u1**3 - u3
                    loss += np.sum(np.abs(r)**2) / G_cnt
                    g_hat = (np.fft.fftn(3.0 * r * np.conj(u1)**2) * np.conj(m1) - np.fft.fftn(r) * np.conj(m3)) / (G_cnt * N_tot)
                    grad_fhat += 2.0 * g_hat
        gp = grad_fhat[pos_idx]
        gn = grad_fhat[neg_idx]
        g = np.empty(nvars)
        g[0::2] = np.real(gp + gn)
        g[1::2] = np.imag(gp - gn)
        return float(loss), g

    def obj_and_grad(x):
        nrm = np.linalg.norm(x) + 1e-15
        y = x * (R / nrm)
        loss, gy = eval_raw(y)
        # Chain rule for projection onto sphere of radius R: gx = (R/nrm) * (gy - (gy.y / R^2) * y)
        gx = (R / nrm) * (gy - (np.dot(gy, y) / R2) * y)
        return loss, gx

    rng = np.random.default_rng(2025)
    best_loss, best_f = 1e30, None
    for r in range(restarts):
        x0 = rng.normal(0, 1.0, size=nvars)
        x0 *= R / np.linalg.norm(x0)
        res = minimize(obj_and_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-9})
        if res.fun < best_loss:
            best_loss = res.fun
            y = res.x * (R / np.linalg.norm(res.x))
            f_hat = np.zeros((n,) * d, dtype=complex)
            f_hat[(0,) * d] = M
            z = y[0::2] + 1j * y[1::2]
            f_hat[pos_idx] = z
            f_hat[neg_idx] = np.conj(z)
            best_f = np.real(np.fft.ifftn(f_hat))
    return best_loss, best_f

# Run exact Parseval sphere optimization on Z_Lov for E2_lov, E3_lov, and E3_leak_only!
for mode in ["E2_lov", "E3_lov", "E2_and_E3"]:
    print(f"\n=== Exact Parseval Sphere (||f||_2^2 = M) on Z_Lov: {mode} ===")
    for name, n, d, M, rst, mi in [
        ("C_5^2 (M=5)", 5, 2, 5.0, 5, 300),
        ("C_7^2 (M=th^2)", 7, 2, theta7**2, 5, 400),
        ("C_7^3 (M=th^3)", 7, 3, theta7**3, 3, 300),
        ("C_7^4 (M=th^4)", 7, 4, theta7**4, 2, 200),
    ]:
        loss, f = opt_exact_parseval(n, d, M, mode=mode, restarts=rst, maxiter=mi)
        # Decompose Fourier energy of f* by n_3(xi) and check S0 energy of |u_sig|^2!
        fh = np.fft.fftn(f)
        N_tot = n ** d
        top = ((n - 1) // 2, (n + 1) // 2)
        by_n3 = {}
        for idx in np.ndindex(*((n,) * d)):
            if idx == (0,) * d: continue
            k3 = sum(1 for c in idx if c in top)
            by_n3[k3] = by_n3.get(k3, 0.0) + float(abs(fh[idx])**2) / N_tot
        tot_non0 = sum(by_n3.values()) + 1e-15
        frac_str = ", ".join(f"n3={k}:{100*v/tot_non0:.1f}%" for k, v in sorted(by_n3.items()) if v > 1e-5)
        # Check avg ||u_sig||_2^2 / (2^d M) and S0 projection of |u_sig|^2!
        u_l2_sum = 0.0
        r_s0_sum = 0.0
        s0_mask = ~make_zlov_mask(n, d)
        for bits in np.ndindex(*((2,) * d)):
            phis = [(1 if b == 0 else -1) * math.pi / n for b in bits]
            m1 = box_mult_1d(n, phis[0])
            for j in range(1, d): m1 = np.multiply.outer(m1, box_mult_1d(n, phis[j]))
            u = np.fft.ifftn(fh * m1)
            u_l2_sum += np.sum(np.abs(u)**2)
            u2h = np.fft.fftn(np.abs(u)**2)
            r_s0_sum += np.sum(np.abs(u2h[s0_mask])**2) / N_tot
        u_l2_avg = u_l2_sum / ((2**d) * (2**d) * M)
        r_s0_avg = r_s0_sum / (2**d)
        print(f"  {name:15s}: loss={loss:9.4f}, loss/(2^d M)={loss/((2**d)*M):.5f}, S0(|u|^2)/(2^d M)={r_s0_avg/((2**d)*M):.5f}, avg||u||^2/(2^d M)={u_l2_avg:.4f}, [{frac_str}]")
