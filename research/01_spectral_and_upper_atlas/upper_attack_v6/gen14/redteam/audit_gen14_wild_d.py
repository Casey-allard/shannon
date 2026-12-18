#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 14 Phase D — Track Wild (#217: Thm W22.1', W22.2', W22.3').
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import json
import math
import time
import numpy as np

t0 = time.perf_counter()
PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH7C = 7.0 / TH7

print("===================================================================")
print("1. AUDIT Thm W22.1': Multiplicative gamma_box(C_7 x C_7^c) & n >= 13")
print("===================================================================")
# Build 1D a1 for C_7 and C_7^c
c1 = 1.0 / (2.0 * math.cos(PI / 7.0))
x7 = np.array([(TH7/7.0)*(1.0 + 2.0*c1*math.cos(6.0*PI*u/7.0)) for u in range(7)])
x7[0] = 1.0; x7[1] = x7[6] = 0.0
a7 = 1.0 - (7.0 / TH7) * x7; a7[0] = 1.0
x7c = np.zeros(7); x7c[0] = 1.0; x7c[1] = x7c[6] = (TH7C - 1.0) / 2.0
a7c = 1.0 - (7.0 / TH7C) * x7c; a7c[0] = 1.0

G7 = np.array([[sum(a7[(u - b1) % 7] * a7[(u - b2) % 7] for u in range(7)) for b2 in (0, 1)] for b1 in (0, 1)])
G7c = np.array([[sum(a7c[(u - b1) % 7] * a7c[(u - b2) % 7] for u in range(7)) for b2 in (0, 2, 4)] for b1 in (0, 2, 4)])
gb7 = ((TH7 / 7.0) ** 2) * float(np.linalg.eigvalsh(G7)[-1])
gb7c = ((TH7C / 7.0) ** 2) * float(np.linalg.eigvalsh(G7c)[-1])
gb_prod = gb7 * gb7c
assert abs(gb_prod - 0.94740304) < 1e-6

# Check exact C_7 x C_7^c (n=1, 49v, K_6 = {0,1}x{0,2,4}) R^T R identity with 1/6 denominator & S_nb lmin!
a_prod = np.outer(a7, a7c)
x_prod = (7.0 / 49.0) * (1.0 - a_prod); x_prod[0, 0] = 1.0
rho_p = float(np.max((49.0 / 7.0) * np.where(np.arange(49).reshape(7, 7) == 0, 0.0, x_prod)))
beta_p = 1.0 / rho_p
assert abs(beta_p - 0.54313395) < 1e-6
tx_p = beta_p * x_prod; tx_p[0, 0] = 1.0
K6 = [(i, j) for i in (0, 1) for j in (0, 2, 4)]
Kbar = [(i, j) for i in range(7) for j in range(7) if (i, j) not in K6]
A = np.array([[tx_p[(x[0]-b[0])%7, (x[1]-b[1])%7] for b in K6] for x in Kbar])
R = A - beta_p * (7.0 - 1.0) / (49.0 - 6.0)
RTR = R.T @ R
rk = 6.0 / 49.0; rkV = 42.0 / 49.0
cJ = (rk * (1.0 - rkV) + rkV * (rkV - rk)) / (6.0 * (1.0 - rk))
RTR_ex = (beta_p**2) * ((7.0/49.0)**2) * np.kron(G7, G7c) - (beta_p**2) * cJ * np.ones((6, 6))
assert np.max(np.abs(RTR - RTR_ex)) < 1e-14
# Direct S_nb on C_7 x C_7^c at beta_p:
p_val = beta_p * 6.0 / 48.0
M2_x = np.array([[x_prod[(x[0]-y[0])%7, (x[1]-y[1])%7] for y in Kbar] for x in Kbar])
M2_tx = np.array([[tx_p[(x[0]-y[0])%7, (x[1]-y[1])%7] for y in Kbar] for x in Kbar])
sum_U3 = np.zeros((43, 43))
for bi in range(6):
    col = A[:, bi]
    blk = np.outer(col, col) * 7.0 * M2_x
    np.fill_diagonal(blk, col)
    sum_U3 += blk
g2t = np.sum(A, axis=1)
S_nb = M2_tx - sum_U3 - (p_val / (1.0 - 6.0 * p_val)) * np.outer(1.0 - g2t, 1.0 - g2t)
lmin_p = float(np.linalg.eigvalsh(0.5 * (S_nb + S_nb.T))[0])
assert abs(lmin_p - 0.230799) < 1e-4
print(f"  [PASS] C_7 x C_7^c: gamma_box={gb_prod:.8f} < 1, R^T R err={np.max(np.abs(RTR-RTR_ex)):.2e}, lmin(S_nb)={lmin_p:+.6f}!")

print("\n===================================================================")
print("2. AUDIT Dual S_2(10) Representatives & W14-P1/W14-P2 JSON Numbers")
print("===================================================================")
S2_a = [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
S2_b = [(0,0),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
for name, S, exp_fano, exp_k3 in [("S2_a", S2_a, 22, 26.62), ("S2_b", S2_b, 16, 28.42)]:
    # Verify independent in C_7^2
    for i in range(10):
        for j in range(i + 1, 10):
            assert max(min((S[i][r]-S[j][r])%7, (S[j][r]-S[i][r])%7) for r in range(2)) >= 2
    n_fano = sum(1 for x, y, z in itertools.product(S, repeat=3)
                 if (x[0]+2*y[0]+4*z[0])%7 == 0 and (x[1]+2*y[1]+4*z[1])%7 == 0)
    f = np.zeros((7, 7))
    for a, b in S: f[a, b] = 1.0
    u2 = np.real(np.fft.ifft2(np.abs(np.fft.fft2(f))**2 / 10.0))
    k3_val = 10.0 * float(np.sum(u2 ** 3))
    assert n_fano == exp_fano and abs(k3_val - exp_k3) < 1e-4
    print(f"  [PASS] {name}: valid 10-IS, N_Fano={n_fano}, M*sum(u2^3)={k3_val:.4f}!")

with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/oracle/probe_wild_g14_results.json") as f:
    res = json.load(f)
assert abs(res["W14_P1"]["S_nb_C7"]["n=4"]["lam_min_dense"] - 0.20552945) < 1e-5
assert abs(res["W14_P1"]["S_nb_C7"]["n=5"]["lam_min_lanczos"] - 0.21708021) < 1e-5
assert abs(res["W14_P1"]["SDP_3pt"]["C7_2"]["plus_box_comp"]["val"] - 10.135798) < 1e-4
assert abs(res["W14_P2"]["Fano_W22_2"]["S5"]["Var_gF"] - 777.51) < 0.05
print("  [PASS] W14-P1(a)-(b) & W14-P2(a)-(b) JSON values match gen14_phase_d.md identically!")
print(f"\nALL INDEPENDENT GEN 14 PHASE D (WILD) AUDITS COMPLETED IN {time.perf_counter()-t0:.2f}s (EXIT 0)!")
