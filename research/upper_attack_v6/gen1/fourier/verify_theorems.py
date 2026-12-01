#!/usr/bin/env python3
"""Verify all exact constants and Theorems 1, 2, 3 of Gen 1 Proposal to machine precision."""
import math
import numpy as np

NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"
data = np.load(NPZ)

# Exact algebraic constants for C7
pi = math.pi
c_pi7 = math.cos(pi / 7)
c_2pi7 = math.cos(2 * pi / 7)
c_3pi7 = math.cos(3 * pi / 7)
theta7 = 7 * c_pi7 / (1 + c_pi7)

lam0 = 1.0 / theta7
lam1 = (2.0 / 7.0) * (1.0 + c_2pi7 / c_pi7)
lam2 = (2.0 / 7.0) * (1.0 + math.cos(4 * pi / 7) / c_pi7)
gamma1 = lam1 / (2 * lam0)
gamma2 = lam2 / (2 * lam0)

# Galois conjugates of c1 = 1/(2 cos(pi/7))
c1 = 1.0 / (2 * c_pi7)
c2 = -1.0 / (2 * c_2pi7)
c3 = 1.0 / (2 * c_3pi7)

print("=== Exact Constants Check ===")
print(f"theta(C7)  = {theta7:.12f}")
print(f"gamma1     = {gamma1:.12f}  (2cos(pi/7)-1 = {2*c_pi7 - 1:.12f}, err={abs(gamma1-(2*c_pi7-1)):.2e})")
print(f"gamma2     = {gamma2:.12f}  (1-gamma1^2   = {1 - gamma1**2:.12f}, err={abs(gamma2-(1-gamma1**2)):.2e})")
print(f"c1, c2, c3 = {c1:.10f}, {c2:.10f}, {c3:.10f}")
for lbl, r in [("c1", c1), ("c2", c2), ("c3", c3)]:
    print(f"  m({lbl}) = r^3 - 2r^2 - r + 1 = {r**3 - 2*r**2 - r + 1:.2e}")
print(f"diag factor theta*(1+2c1^2)/7 = {theta7*(1+2*c1**2)/7:.10f}")

# Check 1D fiber marginals for Theorem 2
fibers = {
    "|F|=1": [0],
    "|F|=2 (d=2)": [0, 2],
    "|F|=2 (d=3)": [0, 3],
    "|F|=3": [0, 2, 4],
}
print("\n=== Theorem 2: Exact 1D-Fiber Marginals ===")
log_g1 = math.log(1.0 / gamma1)
log_g2 = math.log(1.0 / gamma2)
log_7th = math.log(7.0 / theta7)
print(f"log(1/gamma1)={log_g1:.8f}, log(1/gamma2)={log_g2:.8f}, log(7/theta)={log_7th:.8f}")
max_p2 = 0.0
max_wsum = 0.0
for name, F in fibers.items():
    ind = np.zeros(7)
    ind[F] = 1.0
    p = np.abs(np.fft.fft(ind))**2 / (7 * len(F))
    p0 = p[0]
    p1 = p[1] + p[6]
    p2 = p[2] + p[5]
    p3 = p[3] + p[4]
    wsum = p1 * log_g1 + p2 * log_g2
    max_p2 = max(max_p2, p2)
    max_wsum = max(max_wsum, wsum)
    print(f"  {name:12s}: p0={p0:.6f} p1={p1:.6f} p2={p2:.6f} p3={p3:.6f} | wsum={wsum:.8f}")
print(f"Max p2 = {max_p2:.10f} (exact 2(1+cos(2pi/7))/7 = {2*(1+c_2pi7)/7:.10f})")
print(f"Max wsum = {max_wsum:.10f}, Kernel LB = 1 - max_wsum/log(7/theta) = {1 - max_wsum/log_7th:.10f}")

# Verify Theorems 1, 2, 3 on S1..S5, S5_lin and C5^2
print("\n=== Verify Theorems 1, 2, 3 on Witnesses ===")
def check_witness(name, pts, mod):
    pts = np.asarray(pts, dtype=np.int64)
    m, d = pts.shape
    N = mod ** d
    ind = np.zeros((mod,) * d, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0
    cc = 1.0 / (2 * math.cos(pi / mod))
    th = mod * math.cos(pi / mod) / (1 + math.cos(pi / mod))
    rho = m / (th ** d)

    phi1 = np.zeros(mod)
    phi1[0] = 1.0
    phi1[1] = cc
    phi1[-1] = cc
    phi1_hat = np.fft.fft(phi1)
    phi_hat = phi1_hat
    for _ in range(d - 1):
        phi_hat = np.multiply.outer(phi_hat, phi1_hat)
    fhat = np.fft.fftn(ind)
    g = np.real(np.fft.ifftn(fhat * phi_hat))

    # Theorem 1 Galois norms (only for mod=7)
    galois_min = float("nan")
    if mod == 7:
        gs = []
        for cl in [c1, c2, c3]:
            p1 = np.zeros(7); p1[0] = 1.0; p1[1] = cl; p1[-1] = cl
            ph = np.fft.fft(p1)
            ph_d = ph
            for _ in range(d - 1):
                ph_d = np.multiply.outer(ph_d, ph)
            gs.append(np.real(np.fft.ifftn(fhat * ph_d)))
        norms = np.abs((gs[0] - 1.0) * (gs[1] - 1.0) * (gs[2] - 1.0))
        off_norms = norms[ind < 0.5]
        # Verify all off-S norms are integers >= 1!
        max_int_err = float(np.max(np.abs(off_norms - np.round(off_norms))))
        galois_min = float(np.min(off_norms))
    else:
        max_int_err = 0.0

    # Theorem 3 exact boundary contact & MGF at q=0.5
    # Compute active-weighted distribution nu_A
    # Active weights per coord: w_1(a) = phi1_hat[a] / (mod / th) = phi1_hat[a] * (th / mod)
    w1_norm = np.real(phi1_hat) * (th / mod)  # 1 at a=0, gamma1 at +-1, gamma2 at +-2, 0 at kernel
    w1_norm[np.abs(w1_norm) < 1e-12] = 0.0
    w_d = w1_norm
    for _ in range(d - 1):
        w_d = np.multiply.outer(w_d, w1_norm)
    # Active conservation check
    w_d_nz = w_d.copy()
    w_d_nz[(0,) * d] = 0.0
    act_sum = float(np.sum(w_d_nz * (np.abs(fhat)**2)) / (m * (th**d)))
    cons_err = abs(act_sum - (1.0 - rho))

    # Mean n0/d under nu_A
    grid = np.indices((mod,) * d)
    n0_grid = np.sum(grid == 0, axis=0)
    w_grid = d - n0_grid
    nu_weights = w_d_nz * (np.abs(fhat)**2)
    nu_tot = float(np.sum(nu_weights))
    n0_bar = float(np.sum(nu_weights * n0_grid) / nu_tot) if nu_tot > 1e-15 else 0.0

    # Exact physical boundary contact (1/d) sum_j (1/|S|) sum_{x != y} Phi_{d-1}(x_{-j} - y_{-j})
    # Compute via FFT: for each j, sum_{x,y in S} Phi_{d-1}(x_{-j}-y_{-j}) = (1/N) sum_{w: w_j=0} (Phi_{d-1})hat |fhat|^2
    # Actually direct via Fourier: sum_{x,y in S} prod_{i!=j} Phi_1(x_i-y_i)
    # = (1/mod^(d-1)) sum_{w: w_j=0} (prod_{i!=j} phi1_hat(w_i)) |fhat(w)|^2 / mod ... wait:
    # Let's compute directly in physical space via autocorrelation r_S!
    r_S = np.real(np.fft.ifftn(np.abs(fhat)**2)) / m  # r_S[u] = (1/|S|) |S cap (S+u)|
    # Compute Phi_d on physical grid
    phi_phys = phi1
    for _ in range(d - 1):
        phi_phys = np.multiply.outer(phi_phys, phi1)
    # For q = 0.5, check MGF identity:
    q = 0.5
    k1 = (1 - q) / th + q * phi1
    k_d = k1
    for _ in range(d - 1):
        k_d = np.multiply.outer(k_d, k1)
    lhs_q = float(np.sum(r_S * k_d))
    rhs_q = rho + (1 - rho) * (float(np.sum(nu_weights * (q ** w_grid)) / nu_tot) if nu_tot > 1e-15 else 0.0)
    mgf_err = abs(lhs_q - rhs_q)

    # First derivative: average boundary contact Delta_bar
    # For each coord j, sum_{u} r_S[u] * prod_{i!=j} phi1[u_i] - 1
    delta_sum = 0.0
    for j in range(d):
        # sum over axis j of r_S, then dot with phi_{d-1}
        r_marg = np.sum(r_S, axis=j)
        if d == 1:
            val_j = float(r_marg) - 1.0
        else:
            p_dm1 = phi1
            for _ in range(d - 2):
                p_dm1 = np.multiply.outer(p_dm1, phi1)
            val_j = float(np.sum(r_marg * p_dm1)) - 1.0
        delta_sum += val_j
    delta_bar = delta_sum / d
    rhs_deriv = th * (rho + (1 - rho) * (n0_bar / d)) - 1.0
    deriv_err = abs(delta_bar - rhs_deriv)

    # Field KL and log-variance
    g_norm = g / rho
    pos = g_norm > 1e-15
    kl_d = float(np.mean(g_norm[pos] * np.log(g_norm[pos]))) / d
    k2_d = math.log(float(np.mean(g**2)) / (rho**2)) / d
    gap_d = -math.log(rho) / d

    print(
        f"{name:7s} d={d} | cons_err={cons_err:.1e} mgf_err={mgf_err:.1e} deriv_err={deriv_err:.1e} | "
        f"GaloisMin={galois_min:4.1f}(err={max_int_err:.1e}) | Delta={delta_bar:.4f} n0/d={n0_bar/d:.3f} | "
        f"KL/d={kl_d:.5f} <= k2/d={k2_d:.5f} <= gap/d={gap_d:.5f}"
    )

c5_sq = np.array([[x, (2 * x) % 5] for x in range(5)], dtype=np.int64)
check_witness("C5_sq", c5_sq, 5)
for k in ["S1", "S2", "S3", "S4", "S5", "S5_lin"]:
    check_witness(k, data[k], 7)
