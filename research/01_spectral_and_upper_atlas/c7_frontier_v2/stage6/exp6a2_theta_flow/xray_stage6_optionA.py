#!/usr/bin/env python3
"""
Stage 6 Option A Deep Structural X-Ray (CPU-only, 1 thread, zero GPU):
1. X-rays exp6a2_flow_minimizers.npz (d=2, 3, 4, 5 at c=0.556..0.995):
   - Checks exact edge-Hamming-distance spectrum (E_1..E_d), Fourier support,
     whether d5_c0.750 (nnz=382) IS exact B_5, and what d5_c0.600 (nnz=637) is!
2. X-rays exact v_I^{(0)}(y) histogram, Fourier shell weights tilde_p_I(xi),
   and WH-3 decomposition (eta = D_KL/d + Jensen + mean_deficit) on C7^2..5 (10, 33, 108, 367)!
"""
import json, math, os, sys
import numpy as np

BASE = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow"
LOG_PATH = os.path.join(BASE, "xray_field_fluid.log")
logf = open(LOG_PATH, "w")

def log(s):
    print(s, flush=True)
    logf.write(s + "\n")
    logf.flush()

z = np.load(os.path.join(BASE, "exp6a2_flow_minimizers.npz"))

def idx_to_coords(idx, d):
    arr = np.zeros((len(idx), d), dtype=np.int8)
    tmp = idx.copy()
    for j in range(d - 1, -1, -1):
        arr[:, j] = tmp % 7
        tmp //= 7
    return arr

def xray_minimizer(key, d, c):
    x = z[key]
    supp = np.where(x > 1e-7)[0]
    w = x[supp]
    coords = idx_to_coords(supp, d)
    # Pairwise Lee distance on support (only if len <= 2500)
    n = len(supp)
    edge_hist = [0] * (d + 1)
    edge_mass = [0.0] * (d + 1)
    diag_mass = float(np.sum(w * w))
    if n <= 1200:
        # Vectorized chunked pairwise check
        for i in range(n):
            diff = np.abs(coords[i+1:] - coords[i])
            lee = np.minimum(diff, 7 - diff)
            is_adj = np.all(lee <= 1, axis=1)
            if np.any(is_adj):
                adj_j = np.where(is_adj)[0] + (i + 1)
                hdist = np.sum(lee[is_adj], axis=1)
                for j_idx, hd in zip(adj_j, hdist):
                    edge_hist[int(hd)] += 1
                    edge_mass[int(hd)] += 2.0 * float(w[i] * w[j_idx])
    tot_quad = diag_mass + sum(edge_mass[k] * (c ** k) for k in range(1, d + 1))
    # Check 1D / 5D FFT dominant modes
    shape = (7,) * d
    X_arr = x.reshape(shape)
    F = np.abs(np.fft.fftn(X_arr)) ** 2
    # Check n3 == 0 mass
    # Build n3 count array
    k1 = np.array([0, 1, 2, 3, 3, 2, 1])
    grid = np.meshgrid(*([k1] * d), indexing="ij")
    n3 = sum((g == 3).astype(np.int8) for g in grid)
    n2 = sum((g == 2).astype(np.int8) for g in grid)
    n1 = sum((g == 1).astype(np.int8) for g in grid)
    tot_F = float(np.sum(F))
    f_n3_0 = float(np.sum(F[n3 == 0])) / tot_F
    f_dc = float(F[(0,)*d]) / tot_F
    # Top non-DC peak
    F_nd = F.copy(); F_nd[(0,)*d] = 0.0
    mx_pos = np.unravel_index(np.argmax(F_nd), shape)
    mx_val = float(F_nd[mx_pos]) / tot_F
    # Check if support is a coset/subgroup (for d=5, nnz=382!)
    is_group = False
    if d == 5 and n == 382:
        # Shift by coords[0] and check closure under addition mod 7!
        sh = (coords - coords[0]) % 7
        sset = set(map(tuple, sh.tolist()))
        # Check if closed under adding generator sh[1]
        is_group = all(tuple(((sh[i] + sh[1]) % 7).tolist()) in sset for i in range(min(50, n)))
    log(f"[{key:13s}] nnz={n:4d} Theta_c={tot_quad**(-1/d):.8f} | diag={diag_mass:.6f} "
        f"edge_cnts={edge_hist[1:]} edge_c_mass={[round(edge_mass[k]*(c**k),6) for k in range(1,d+1)]} "
        f"| F_dc={f_dc:.4f} F(n3=0)={f_n3_0:.4f} top_peak={mx_pos}({mx_val:.4f})"
        + (f" IS_B5_COSET={is_group}" if n == 382 else ""))

log("=== 1. X-RAY OF B_c FLOW MINIMIZERS (d=2, 3, 4, 5) ===")
for key, d, c in [
    ("d2_c0.560000", 2, 0.56), ("d2_c0.600000", 2, 0.60), ("d2_c0.700000", 2, 0.70), ("d2_c0.950000", 2, 0.95),
    ("d3_c0.600000", 3, 0.60), ("d3_c0.750000", 3, 0.75), ("d3_c0.950000", 3, 0.95),
    ("d4_c0.600000", 4, 0.60), ("d4_c0.750000", 4, 0.75), ("d4_c0.950000", 4, 0.95),
    ("d5_c0.600000", 5, 0.60), ("d5_c0.650000", 5, 0.65), ("d5_c0.700000", 5, 0.70),
    ("d5_c0.750000", 5, 0.75), ("d5_c0.800000", 5, 0.80), ("d5_c0.850000", 5, 0.85), ("d5_c0.950000", 5, 0.95),
]:
    xray_minimizer(key, d, c)

# Check exact Fourier/v_I^{(0)} decomposition on d=5 ref367, C367_B, WIT_CAL5!
log("\n=== 2. EXACT WH-3 & FOURIER tilde_p_I DECOMPOSITION ON d=5 CRYSTALS ===")
gamma = 1.0 / (2.0 * math.cos(math.pi / 7.0))
theta_lov = 7.0 / (1.0 + 2.0 * gamma)
w0 = 1.0 / (1.0 + 2.0 * gamma)
w1 = gamma * w0
c2 = (1.0 + 2.0 * gamma * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * gamma)
c3 = (1.0 + 2.0 * gamma * math.cos(4.0 * math.pi / 7.0)) / (1.0 + 2.0 * gamma)
C_ent = 2.0 * w1 * math.log(1.0 / gamma)

# Load ref367 from stage5/track1b_q3/baseR5_data.json
base5 = json.load(open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json"))
I_ref = np.array(base5["I_tandon"], dtype=np.int32)

# Separable 1D conv with f1 = (gamma, 1, gamma)
def conv_f1_5d(arr):
    out = arr.copy()
    for ax in range(5):
        out = out + gamma * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out

ind = np.zeros(16807, dtype=np.float64)
ind[I_ref] = 1.0
v0 = conv_f1_5d(ind.reshape(7,7,7,7,7)).ravel()
# Verify v0 == 1 on I_ref!
assert np.max(np.abs(v0[I_ref] - 1.0)) < 1e-12
N = 16807
eta = math.log((theta_lov ** 5) / len(I_ref)) / 5.0
S_bar = len(I_ref) / (theta_lov ** 5)
P_Y = v0 / (N * S_bar)
E_V = float(np.sum(P_Y * v0))
E_lnV = float(np.sum(P_Y[v0 > 0] * np.log(v0[v0 > 0])))
D_kl_d = float(np.sum(P_Y[P_Y > 0] * np.log(N * P_Y[P_Y > 0]))) / 5.0
D_2_d = math.log(N * float(np.sum(P_Y * P_Y))) / 5.0
jensen_d = (math.log(E_V) - E_lnV) / 5.0
mean_def_d = -math.log(E_V) / 5.0
log(f"  [ref367 d=5] eta={eta:.8f} = D_KL/d({D_kl_d:.8f}) + Jensen({jensen_d:.8f}) + MeanDef(-ln E_PY[V]/d = {mean_def_d:.8f})")
log(f"    Shares of eta: D_KL={100*D_kl_d/eta:.2f}%, Jensen={100*jensen_d/eta:.2f}%, MeanDef={100*mean_def_d/eta:.2f}%")
log(f"    v0 stats on ALL 16807: min={v0.min():.5f}, q10={np.quantile(v0,0.1):.5f}, med={np.median(v0):.5f}, q90={np.quantile(v0,0.9):.5f}, max={v0.max():.5f}")
log(f"    P_Y(v0 > 1.0)={np.sum(P_Y[v0 > 1.0 + 1e-9]):.5f}, P_Y(v0 == 1.0)={np.sum(P_Y[np.abs(v0-1.0)<1e-9]):.5f}, P_Y(v0 < 1.0)={np.sum(P_Y[v0 < 1.0 - 1e-9]):.5f}")
log(f"    Number of ZERO holes (v0 == 0): {np.sum(v0 == 0)} (out of 16807)")

# Exact tilde_p_I(xi) shell breakdown by (n1, n2) for n3 == 0!
F_ind = np.abs(np.fft.fftn(ind.reshape(7,7,7,7,7))) ** 2
mu1d = np.array([1 + 2*gamma*math.cos(2*math.pi*k/7) for k in range(7)])
mu1d[3] = 0.0; mu1d[4] = 0.0
mu5 = mu1d[:,None,None,None,None]*mu1d[None,:,None,None,None]*mu1d[None,None,:,None,None]*mu1d[None,None,None,:,None]*mu1d[None,None,None,None,:]
tilde_p = mu5 * F_ind / (N * len(I_ref))
log(f"    Check sum(tilde_p) = {np.sum(tilde_p):.12f} (exact 1.0!), tilde_p(0) = {tilde_p[0,0,0,0,0]:.8f} (= e^(-5*eta) = {S_bar:.8f})")
# Group by Hamming weight k = n1 + n2 (for n3 == 0)!
k1 = np.array([0, 1, 2, 3, 3, 2, 1])
grid = np.meshgrid(*([k1]*5), indexing="ij")
n3 = sum((g == 3).astype(np.int8) for g in grid)
n2 = sum((g == 2).astype(np.int8) for g in grid)
n1 = sum((g == 1).astype(np.int8) for g in grid)
w5 = (c2 ** n1) * (c3 ** n2) * (n3 == 0)
log(f"    Check sum(w5 * tilde_p) = {np.sum(w5 * tilde_p):.12f} (exact E_PY[V] = {E_V:.12f}!)")
for k in range(6):
    m = (n3 == 0) & ((n1 + n2) == k)
    tp_k = float(np.sum(tilde_p[m]))
    ev_k = float(np.sum((w5 * tilde_p)[m]))
    log(f"      Hamming k={k}: tilde_p_mass={tp_k:.8f}, E_PY[V]_contrib={ev_k:.8f} (avg_w={ev_k/max(1e-30,tp_k):.5f})")

# Also check d=1..4 optimal sets? We can check d=2 (10) and d=3 (33) from exp6a2_flow_minimizers (c=1.0) or direct!
log("=== X-RAY COMPLETE ===")
logf.close()
