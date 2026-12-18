#!/usr/bin/env python3
"""Quick exploratory Fourier & additive-combinatorics diagnostics on S1..S5, C5^2, C7xC7c."""
import sys, math
import numpy as np

NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"

def analyze_set(name, pts, mod, active_fn):
    pts = np.asarray(pts, dtype=np.int64)
    m, d = pts.shape
    N = mod ** d
    ind = np.zeros((mod,) * d, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0
    fhat = np.fft.fftn(ind)  # fhat[0] = m
    mu_hat = fhat / m
    abs2 = np.abs(mu_hat) ** 2
    p_S = abs2 * (m / N)  # Parseval prob dist, sums to 1

    # Additive energy E_+(S) = sum |fhat|^4 / N
    E_plus = float(np.sum(np.abs(fhat) ** 4) / N)
    u2_norm_ratio = E_plus / (m ** 3)  # in [1/m, 1]; =1 iff coset of subgroup

    # Third moment / 3-AP / sum of f^3 = m:
    # Check active vs kernel split
    grid = np.indices((mod,) * d)  # shape (d, mod, ..., mod)
    is_active = active_fn(grid)
    is_dc = np.zeros((mod,) * d, dtype=bool)
    is_dc[(0,) * d] = True
    is_active_nz = is_active & (~is_dc)
    is_kernel = ~is_active

    # Max |mu_hat| on active_nz and kernel
    max_mu_A = float(np.max(np.abs(mu_hat[is_active_nz]))) if np.any(is_active_nz) else 0.0
    max_mu_K = float(np.max(np.abs(mu_hat[is_kernel]))) if np.any(is_kernel) else 0.0

    # Parseval mass in DC, A_nz, K
    mass_dc = float(p_S[(0,) * d])
    mass_A = float(np.sum(p_S[is_active_nz]))
    mass_K = float(np.sum(p_S[is_kernel]))

    # L4 mass (additive energy share) in DC, A_nz, K
    l4_tot = float(np.sum(abs2 ** 2))
    l4_dc = 1.0 / l4_tot
    l4_A = float(np.sum(abs2[is_active_nz] ** 2)) / l4_tot
    l4_K = float(np.sum(abs2[is_kernel] ** 2)) / l4_tot

    # Kernel self-convolution leakage into active_nz:
    # psi_K = mu_hat * 1_K. Compute (psi_K * psi_K) via physical space!
    f_K = np.fft.ifftn(fhat * is_kernel)  # real part is physical kernel component
    # (f_K^2) hat = (fhat_K * fhat_K) / N
    fK2_hat = np.fft.fftn(np.real(f_K) ** 2)
    # Compare on active_nz: fhat = (f^2)hat = (alpha + f_A + f_K)^2 hat
    # Pure kernel-squared energy in active_nz:
    k2_in_A = float(np.sum(np.abs(fK2_hat[is_active_nz]) ** 2) / (N * m))
    k2_in_K = float(np.sum(np.abs(fK2_hat[is_kernel]) ** 2) / (N * m))

    # Doubling |S-S|/|S| and |S+S|/|S| for d <= 4 (or via FFT)
    conv_plus = np.real(np.fft.ifftn(fhat ** 2))
    conv_minus = np.real(np.fft.ifftn(np.abs(fhat) ** 2))
    doub_plus = int(np.sum(conv_plus > 0.5)) / m
    doub_minus = int(np.sum(conv_minus > 0.5)) / m

    # Effective support of p_S vs 1/alpha = N/m
    neff = 1.0 / float(np.sum(p_S ** 2))
    neff_ratio = neff / (N / m)  # = 1 / u2_norm_ratio

    # Gowers U^3 norm: E_{x,h1,h2,h3} f(x)f(x+h1)... = E_h ||f * T_h f||_{U^2}^4
    # Wait: compute U^3 only for N <= 7^4 (fast)
    u3_ratio = float("nan")
    if N <= 2500:
        # U^3(f)^8 = (1/N^4) sum_{h1,h2,h3,x} prod_{w in {0,1}^3} f(x + w.h)
        # = (1/N) sum_{h1} (1/N^3) sum_{x,h2,h3} g_{h1}(x) g_{h1}(x+h2) g_{h1}(x+h3) g_{h1}(x+h2+h3)
        # = (1/N) sum_{h1} (1/N^3) sum_w |hat{g_{h1}}(w)|^4 / N  ... wait:
        # E_+(g) = sum_{a+b=c+e} g(a)g(b)g(c)g(e) = (1/N) sum_w |hat{g}(w)|^4
        # So sum_{x,h1,h2,h3} prod = sum_{h1} E_+(g_{h1}) where g_{h1}(x) = f(x) f(x+h1)
        flat_pts = pts
        total_u3 = 0.0
        # iterate over h1 in S - S (nonzero + 0)
        for idx in np.ndindex((mod,) * d):
            shifted = np.roll(ind, shift=[-c for c in idx], axis=tuple(range(d)))
            g = ind * shifted
            if np.any(g):
                ghat = np.fft.fftn(g)
                total_u3 += float(np.sum(np.abs(ghat) ** 4) / N)
        # For a subgroup of size m, each h1 in S gives g=1_S with E_+(g)=m^3, so total_u3 = m * m^3 = m^4
        u3_ratio = total_u3 / (m ** 4)

    # Also check distribution of |mu_hat| > 0.5, > 0.3, > 0.1
    n_gt_05 = int(np.sum(np.abs(mu_hat) > 0.5))
    n_gt_02 = int(np.sum(np.abs(mu_hat) > 0.2))

    print(
        f"{name:12s} d={d} |S|={m:4d} N/m={N/m:6.2f} | "
        f"E+/m^3={u2_norm_ratio:.4f} (^{1/d:.2f}={u2_norm_ratio**(1/d):.4f}) "
        f"U3/m^4={u3_ratio:.4f} | "
        f"|S+S|/m={doub_plus:5.2f} |S-S|/m={doub_minus:5.2f} | "
        f"max|uA|={max_mu_A:.3f} max|uK|={max_mu_K:.3f} | "
        f"mass(A,K)=({mass_A:.4f},{mass_K:.4f}) k2_in_A={k2_in_A:.4f} | "
        f"n>.5={n_gt_05:3d} n>.2={n_gt_02:4d}"
    )

def active_c7(grid):
    return np.all((grid != 3) & (grid != 4), axis=0)

def active_c5(grid):
    return np.all((grid != 2) & (grid != 3), axis=0)

def active_c7xc7c(grid):
    # coord 0: C7 active {0,1,2,5,6}; coord 1: C7c active {0,3,4}
    a0 = (grid[0] != 3) & (grid[0] != 4)
    a1 = (grid[1] == 0) | (grid[1] == 3) | (grid[1] == 4)
    return a0 & a1

data = np.load(NPZ)
c5_sq = np.array([[x, (2 * x) % 5] for x in range(5)], dtype=np.int64)
c7_x_c7c = np.array([[x, x] for x in range(7)], dtype=np.int64)
analyze_set("C5_sq", c5_sq, 5, active_c5)
analyze_set("C7xC7c", c7_x_c7c, 7, active_c7xc7c)
for k in ["S1", "S2", "S3", "S4", "S5", "S5_lin"]:
    analyze_set(k, data[k], 7, active_c7)
