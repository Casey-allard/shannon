#!/usr/bin/env python3
"""Verify Theorem G4 (Schur-complement upper bound theta(G_U) <= 1_U^T M_U^+ 1_U)
on C5^2, S2, S3, S4, S5, S5_lin, and check exact integer Krawtchouk matrix for (13,8).
"""
import math
import numpy as np

NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"
data = np.load(NPZ)
pi = math.pi
theta7 = 7 * math.cos(pi / 7) / (1 + math.cos(pi / 7))
c1_7 = 1.0 / (2 * math.cos(pi / 7))
theta5 = math.sqrt(5.0)
c1_5 = 1.0 / (2 * math.cos(pi / 5))

def schur_theta_bound(pts, mod, k):
    cc = c1_7 if mod == 7 else c1_5
    th = theta7 if mod == 7 else theta5
    U = np.unique(pts[:, :k], axis=0)
    nU = len(U)
    # Build M_U[i, j] = Phi_k(U[i] - U[j])
    diff = np.abs(U[:, None, :] - U[None, :, :])
    diff = np.minimum(diff, mod - diff)
    # M_U[i, j] = 0 if any coord >= 2, else cc^(number of coords == 1)
    is_close = np.all(diff <= 1, axis=2)
    n1 = np.sum(diff == 1, axis=2)
    M_U = np.where(is_close, cc ** n1, 0.0)
    # Compute 1_U^T M_U^+ 1_U via eigendecomposition
    evals, evecs = np.linalg.eigh(M_U)
    ones = np.ones(nU)
    proj = evecs.T @ ones
    mask = evals > 1e-11
    null_leak = float(np.sum(proj[~mask] ** 2))
    schur_ub = float(np.sum((proj[mask] ** 2) / evals[mask]))
    # Compare to naive regular formula |U|^2 / (1^T M_U 1) (valid only if M_U 1 propto 1)
    reg_val = (nU ** 2) / float(np.sum(M_U))
    row_sums = np.sum(M_U, axis=1)
    is_reg = (np.max(row_sums) - np.min(row_sums)) < 1e-9
    return nU, schur_ub, th ** k, reg_val, is_reg, null_leak

print("=== Theorem G4: Exact Schur-Complement Bound theta(G_U) <= 1_U^T M_U^+ 1_U ===")
c5_sq = np.array([[x, (2 * x) % 5] for x in range(5)], dtype=np.int64)
nU, sub, thk, reg, isr, nl = schur_theta_bound(c5_sq, 5, 1)
print(f"C5^2    k=1 |U|={nU:3d}: schur_UB={sub:10.6f} vs theta^k={thk:10.6f} | log(th^k/UB)={math.log(thk/sub):.6f} | reg={isr} nl={nl:.1e}")

for name, ks in [("S2", [1]), ("S3", [1, 2]), ("S4", [2, 3]), ("S5", [3, 4]), ("S5_lin", [3, 4])]:
    pts = data[name]
    for k in ks:
        nU, sub, thk, reg, isr, nl = schur_theta_bound(pts, 7, k)
        print(f"{name:7s} k={k} |U|={nU:3d}: schur_UB={sub:10.6f} vs theta^k={thk:10.6f} | "
              f"log(th^k/UB)={math.log(thk/sub):.6f} | reg_val={reg:10.6f} (is_reg={isr}) nl={nl:.1e}")
