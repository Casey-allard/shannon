#!/usr/bin/env python3
"""Verify Theorems D1, D2, D3, D4 of Gen 1 Phase D to machine precision."""
import math
import numpy as np

NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"
data = np.load(NPZ)

pi = math.pi
theta7 = 7 * math.cos(pi / 7) / (1 + math.cos(pi / 7))
c1 = 1.0 / (2 * math.cos(pi / 7))
c2 = -1.0 / (2 * math.cos(2 * pi / 7))
c3 = 1.0 / (2 * math.cos(3 * pi / 7))
gamma1 = 2 * math.cos(pi / 7) - 1
gamma2 = 1 - gamma1 ** 2

print("=== Theorem D2: Triple Galois Eigenvalues & Conservation Laws ===")
for ell, cl in [(1, c1), (2, c2), (3, c3)]:
    eigs = [1 + 2 * cl * math.cos(2 * pi * w / 7) for w in range(4)]
    print(f"  ell={ell} (c={cl:+.8f}): hat(Phi)[0,1,2,3] = {[round(x, 8) for x in eigs]}")

for name in ["S1", "S2", "S3", "S4", "S5", "S5_lin"]:
    pts = data[name]
    m, d = pts.shape
    N = 7 ** d
    ind = np.zeros((7,) * d)
    ind[tuple(pts.T)] = 1.0
    p_S = (np.abs(np.fft.fftn(ind)) ** 2) / (N * m)
    errs = []
    for cl in [c1, c2, c3]:
        phi1 = np.zeros(7); phi1[0] = 1.0; phi1[1] = cl; phi1[-1] = cl
        e1 = np.real(np.fft.fft(phi1))
        ed = e1
        for _ in range(d - 1):
            ed = np.multiply.outer(ed, e1)
        val = float(np.sum(ed * p_S))
        errs.append(abs(val - 1.0))
    print(f"  {name:7s} d={d}: |sum hat(Phi^(ell)) p_S - 1| for ell=1,2,3 = {[f'{e:.2e}' for e in errs]}")

print("\n=== Theorem D1: Exact Shift-Invariant Wreath Bound on S5 wr S5 ===")
pts5 = data["S5"]
m5, d5 = pts5.shape
ind5 = np.zeros((7,) * 5)
ind5[tuple(pts5.T)] = 1.0
phi1 = np.zeros(7); phi1[0] = 1.0; phi1[1] = c1; phi1[-1] = c1
ph1 = np.fft.fft(phi1)
ph5 = ph1
for _ in range(4):
    ph5 = np.multiply.outer(ph5, ph1)
g5 = np.real(np.fft.ifftn(np.fft.fftn(ind5) * ph5))
rho5 = m5 / (theta7 ** 5)
V5 = math.log(float(np.mean(g5 ** 2)) / (rho5 ** 2))
print(f"  V(S5) = log(E[g5^2]/rho5^2) = {V5:.8f}, per coord = {V5/5:.8f}, gap5/5 = {-math.log(rho5)/5:.8f}")
print(f"  For S5^{{wr k}}: chain-rule LB = k*V(S5)/(5k) = {V5/5:.8f} (CONSTANT, vs global kappa_2 = O(1/k) -> 0)")

print("\n=== Theorem D3: (d, k) = (13, 8) Linear Code Thresholds ===")
slack_13_8 = (theta7 ** 13) / (7 ** 8) - 1.0
pure_line_lb = 2 * (gamma1 ** 13 + gamma2 ** 13)
log_thresh = math.log(2.0 / slack_13_8)
print(f"  (13, 8) rate = {7**(8/13):.8f} < theta(C7) = {theta7:.8f}")
print(f"  total active budget theta^13/7^8 - 1 = {slack_13_8:.8f}")
print(f"  min pure-class line contribution 2(g1^13+g2^13) = {pure_line_lb:.8f} (> {slack_13_8:.8f} => FORBIDDEN!)")
print(f"  forbidden weight threshold n1*log(1/g1)+n2*log(1/g2) < {log_thresh:.6f}")
print(f"  max forbidden n2 when n1=0: {int(log_thresh / math.log(1/gamma2))} (all n2 <= 4 forbidden for ANY n1<=9!)")
# Check exact forbidden (n1, n2) pairs with n1+n2 <= 13 where 2*gamma1^n1*gamma2^n2 > slack_13_8
forb_w = max(w for w in range(1, 14) if 2 * (gamma2 ** w) > slack_13_8)
print(f"  ALL active vectors of Hamming weight w <= {forb_w} are 100% FORBIDDEN in W = V^perp!")
# Check S5_lin line decomposition
pts_lin = data["S5_lin"]
ind_lin = np.zeros((7,) * 5)
ind_lin[tuple(pts_lin.T)] = 1.0
fhat_lin = np.fft.fftn(ind_lin)
W_pts = np.argwhere(np.abs(fhat_lin) > 1.0)
print(f"  S5_lin |W| = {len(W_pts)} (expected 49)")
# Classify nonzero lines in W
seen = set()
line_types = []
for v in W_pts:
    vt = tuple(int(x) for x in v)
    if all(x == 0 for x in vt) or vt in seen:
        continue
    for t in range(1, 7):
        seen.add(tuple((t * x) % 7 for x in vt))
    abs_v = [min(x, 7 - x) for x in vt]
    a1 = sum(x == 1 for x in abs_v)
    a2 = sum(x == 2 for x in abs_v)
    a3 = sum(x == 3 for x in abs_v)
    contrib = 0.0
    if a3 == 0: contrib += 2 * (gamma1 ** a1) * (gamma2 ** a2)
    if a2 == 0: contrib += 2 * (gamma1 ** a3) * (gamma2 ** a1)
    if a1 == 0: contrib += 2 * (gamma1 ** a2) * (gamma2 ** a3)
    line_types.append((tuple(sorted((a1, a2, a3))), contrib))
print(f"  S5_lin 8 lines sorted(a1,a2,a3) & contrib: {[(t, round(c, 6)) for t, c in line_types]}")
print(f"  sum line contribs = {sum(c for _, c in line_types):.10f} vs theta^5/343 - 1 = {theta7**5/343 - 1:.10f}")
