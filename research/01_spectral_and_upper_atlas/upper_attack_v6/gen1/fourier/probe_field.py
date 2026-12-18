#!/usr/bin/env python3
"""Inspect the Lovasz field g_S = 1_S * Phi_d and its Galois conjugates + moments on S1..S5, C5^2."""
import math
import numpy as np

NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"
data = np.load(NPZ)

def analyze_field(name, pts, mod):
    pts = np.asarray(pts, dtype=np.int64)
    m, d = pts.shape
    N = mod ** d
    ind = np.zeros((mod,) * d, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0

    c1 = 1.0 / (2.0 * math.cos(math.pi / mod))
    theta = (mod * math.cos(math.pi / mod)) / (1.0 + math.cos(math.pi / mod))
    rho = m / (theta ** d)

    # 1D kernel Phi_1: Phi_1(0) = 1, Phi_1(+-1) = c1, else 0
    phi1 = np.zeros(mod, dtype=np.float64)
    phi1[0] = 1.0
    phi1[1] = c1
    phi1[-1] = c1

    # Tensor product Phi_d via FFT
    phi1_hat = np.fft.fft(phi1)
    # Construct separable N-dim FFT product
    phi_hat = phi1_hat
    for _ in range(d - 1):
        phi_hat = np.multiply.outer(phi_hat, phi1_hat)
    fhat = np.fft.fftn(ind)
    g = np.real(np.fft.ifftn(fhat * phi_hat))

    # Stats of g
    mean_g = float(np.mean(g))
    var_g = float(np.var(g))
    max_g = float(np.max(g))
    min_g = float(np.min(g))
    frac_zero = float(np.mean(g < 1e-12))
    # Distance to 1 on y not in S
    off_S = g[ind < 0.5]
    min_dist_1 = float(np.min(np.abs(off_S - 1.0))) if len(off_S) > 0 else 0.0
    rms_dist_1 = float(np.sqrt(np.mean((off_S - 1.0) ** 2))) if len(off_S) > 0 else 0.0
    # Ratio var_g / (rho * (1 - rho))
    ratio_var = var_g / (rho * (1.0 - rho)) if (1.0 - rho) > 1e-12 else 0.0
    # Entropy / KL / L1 deviation E|g - rho|
    l1_dev = float(np.mean(np.abs(g - rho)))
    # Also check how many distinct values g takes
    uniq = len(np.unique(np.round(g, 8)))
    # Diagonal lower bound rho * (theta*(1+2*c1^2)/mod)^d
    diag_lb = rho * ((theta * (1.0 + 2.0 * c1 * c1) / mod) ** d)
    eg2 = float(np.mean(g ** 2))
    print(
        f"{name:8s} d={d} rho={rho:.4f} | E[g]={mean_g:.4f} Var={var_g:.5f} "
        f"Var/(r(1-r))={ratio_var:.4f} | E[g^2]={eg2:.4f} (diag={diag_lb:.4f}) | "
        f"holes={frac_zero:.4f} min|g-1|={min_dist_1:.5f} rms|g-1|={rms_dist_1:.4f} "
        f"rng=[{min_g:.3f},{max_g:.3f}] uniq={uniq}"
    )

c5_sq = np.array([[x, (2 * x) % 5] for x in range(5)], dtype=np.int64)
analyze_field("C5_sq", c5_sq, 5)
for k in ["S1", "S2", "S3", "S4", "S5", "S5_lin"]:
    analyze_field(k, data[k], 7)
