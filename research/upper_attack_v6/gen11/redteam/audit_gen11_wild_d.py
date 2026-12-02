#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 11 Phase D — Track Wild (#156: Thm W19.3 & Thm W19.4).
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import math
import numpy as np
import scs
import scipy.sparse as sp

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH7C = 7.0 / TH7
TH = 2.0 * PI / 7.0

print("===================================================================")
print("1. AUDIT Thm W19.3: Sum-Free L^3 Cubic-Integrality Separation")
print("===================================================================")
# Check {+3, -3} is strictly sum-free mod 7 (0/8 triples sum to 0)
n_zero = sum(1 for a in (3, 4) for b in (3, 4) for c in (3, 4) if (a + b + c) % 7 == 0)
assert n_zero == 0
c3 = math.cos(3.0 * PI / 7.0) ** 2
w2 = math.log(2.0) / math.log(1.0 / c3)
w3 = (4.0 / 3.0) * w2
assert abs(w2 - 0.2306285) < 1e-5 and abs(w3 - 0.3075047) < 1e-5
# Check 4^n * c3^(3/2 * w2 * n) == 2^(n/2)
assert abs(4.0 * (c3 ** (1.5 * w2)) - math.sqrt(2.0)) < 1e-12
# Verify C_5^2 (M=5) satisfies BOTH L^2 = 5.0 and L^3 = 5.0 on T_{2.5}^2!
arr5 = np.zeros((5, 5), dtype=float)
for i in range(5): arr5[i, (2 * i) % 5] = 1.0
g5 = arr5 + np.roll(arr5, 1, axis=0) + np.roll(arr5, 1, axis=1) + np.roll(np.roll(arr5, 1, axis=0), 1, axis=1)
assert np.max(g5) <= 1.0 + 1e-12
L2_c5 = float(np.sum(g5 ** 2)) / 4.0
L3_c5 = float(np.sum(g5 ** 3)) / 4.0
assert abs(L2_c5 - 5.0) < 1e-12 and abs(L3_c5 - 5.0) < 1e-12
print(f"  [PASS] Thm W19.3: {{+-3}} sum-free (0/8), w2*={w2:.6f}, w3*={w3:.6f}, ratio=2^(n/2); C_5^2 L2=L3={L3_c5:.6f}!")


print("\n===================================================================")
print("2. AUDIT Thm W19.4: Edge-Reweighted Tilted Z_NE(b2, b3)!")
print("===================================================================")
# Build H_0(beta_2=0.40, beta_3=0.10): maximize h1 s.t. H_0 = circ(1, h1, b2, b3, b3, b2, h1) >= 0!
b2, b3 = 0.40, 0.10
# Eigenvalues: 1 + 2*h1*cos(2pi k/7) + 2*b2*cos(4pi k/7) + 2*b3*cos(6pi k/7) >= 0 for k = 1, 2, 3
# Since cos(2pi*3/7) < 0 and cos(2pi*2/7) < 0, upper bound on h1 comes from negative cos(2pi k/7):
h1 = min(-(1.0 + 2.0*b2*math.cos(4*PI*k/7) + 2.0*b3*math.cos(6*PI*k/7)) / (2.0*math.cos(2*PI*k/7))
         for k in (1, 2, 3) if math.cos(2*PI*k/7) < 0)
row0 = np.array([1.0, h1, b2, b3, b3, b2, h1], dtype=float)
H0 = np.array([[row0[(b - a) % 7] for b in range(7)] for a in range(7)], dtype=float)
eigs_H0 = np.linalg.eigvalsh(H0)
lam0 = float(np.sum(row0))
assert eigs_H0[0] >= -1e-14 and abs(h1 - 0.807069) < 1e-5 and abs(lam0 - 3.614138) < 1e-5
print(f"  H_0(0.40, 0.10): h1={h1:.6f}, lam0={lam0:.6f}, min_eig={eigs_H0[0]:+.2e}")

# Exact 28x28 SDP for min_{A_NE} max_j ||W_0 o K_j + A_NE||_op!
idx_i, idx_j = np.triu_indices(28); sc = np.where(idx_i == idx_j, 1.0, math.sqrt(2.0))
def sv(M): return M[idx_i, idx_j] * sc
def r28(H): return np.block([[H.real, -H.imag], [H.imag, H.real]])
Z7 = np.zeros((7, 7), dtype=complex)
Bs = [np.eye(28)]
for a in range(7):
    b = (a + 1) % 7; Er = np.zeros((7, 7), dtype=complex); Er[a, b] = Er[b, a] = 1.0
    Bs.append(r28(np.block([[Z7, Er], [Er.conj().T, Z7]])))
for a in range(7):
    b = (a + 1) % 7; Ei = np.zeros((7, 7), dtype=complex); Ei[a, b] = Ei[b, a] = 1j
    Bs.append(r28(np.block([[Z7, Ei], [Ei.conj().T, Z7]])))
A_mat = sp.csc_matrix(np.column_stack([-sv(Bk) for Bk in Bs]))
c_vec = np.zeros(15); c_vec[0] = 1.0

W0_edge = H0.copy()
for a in range(7):
    W0_edge[a, (a + 1) % 7] = 0.0; W0_edge[(a + 1) % 7, a] = 0.0

def solve_tilted_ne(phi):
    mx = 0.0; Ks = {}
    for j in (1, 2, 3):
        Kj = W0_edge * np.exp(1j * TH * j * phi)
        sol = scs.solve({"A": A_mat, "b": sv(r28(np.block([[Z7, Kj], [Kj.conj().T, Z7]]))), "c": c_vec},
                        {"s": [28]}, eps_abs=1e-9, eps_rel=1e-9, verbose=False)
        x = sol["x"]; Ane = np.zeros((7, 7), dtype=complex)
        for a in range(7):
            b = (a + 1) % 7; Ane[a, b] = Ane[b, a] = x[1 + a] + 1j * x[8 + a]
        Kt = Kj + Ane
        mx = max(mx, float(np.linalg.norm(Kt, ord=2)))
        Ks[j] = Kt
    return mx, mx * TH7C / lam0, Ks

xv = np.arange(7)[:, None]; yv = np.arange(7)[None, :]
d7 = np.minimum((xv - yv) % 7, (yv - xv) % 7)
phi_circ = (d7 == 2).astype(int)
phi_twist = phi_circ.copy(); phi_twist[0, 0] = 3
phi_sep = (xv**3 + yv**3) % 7

for name, phi, exp_base in [
    ("circ(0,1,0)", phi_circ, 0.925457),
    ("non-circulant circ(0,1,0)+3*1[0,0]", phi_twist, 0.925457),
    ("separable a^3+b^3 (soundness gate)", phi_sep, 1.000000),
]:
    mx, base, Ks = solve_tilted_ne(phi)
    assert abs(base - exp_base) < 5e-4, f"{name}: base={base:.6f} vs {exp_base}"
    print(f"  [PASS] Tilted Z_NE on {name:36s}: max||K_t||={mx:.6f} => BASE={base:.6f}^r!")
    if "non-circulant" in name:
        Ks_twist = Ks

# Full 343x343 spatial matrix audit on TRUE adj_H_true for non-circulant twist at r=3, S={0,1,2,5,6}!
S_phase = [0, 1, 2, 5, 6]; rho = 5.0 / 7.0
cj = {j: sum(np.exp(-1j * TH * j * c) for c in S_phase) for j in range(1, 7)}
Ks_all = {1: Ks_twist[1], 2: Ks_twist[2], 3: Ks_twist[3], 4: Ks_twist[3].conj(), 5: Ks_twist[2].conj(), 6: Ks_twist[1].conj()}
H0_3 = np.kron(np.kron(H0, H0), H0)
W_t = H0_3.astype(complex)
for j in range(1, 7):
    K3 = np.kron(np.kron(Ks_all[j], Ks_all[j]), Ks_all[j])
    W_t += (cj[j] / (7.0 * rho)) * (K3 - np.diag(np.diag(K3)))
assert float(np.max(np.abs(W_t.imag))) < 1e-12
W_t = W_t.real
coords3 = np.array([[i // 49, (i // 7) % 7, i % 7] for i in range(343)], dtype=int)
diff3 = np.minimum(np.abs(coords3[:, None, :] - coords3[None, :, :]), 7 - np.abs(coords3[:, None, :] - coords3[None, :, :]))
is_G3 = (np.sum(diff3 == 1, axis=2) == 0) & (~np.eye(343, dtype=bool))
f3 = (phi_twist[coords3[:, 0][:, None], coords3[:, 0][None, :]]
      + phi_twist[coords3[:, 1][:, None], coords3[:, 1][None, :]]
      + phi_twist[coords3[:, 2][:, None], coords3[:, 2][None, :]]) % 7
adj_H3 = is_G3 & (~np.isin(f3, S_phase))
assert float(np.max(np.abs(np.diag(W_t) - 1.0))) < 1e-13
assert float(np.max(np.abs(W_t[adj_H3]))) < 1e-13
mu_J = (lam0 ** 3) / 343.0
e_min = float(np.linalg.eigvalsh(W_t - mu_J * np.ones((343, 343)))[0])
a_ex = max(0.0, -e_min)
ub_ex = (1.0 + a_ex) * ((TH7C / lam0) ** 3)
assert abs(ub_ex - 0.537295) < 5e-3 and ub_ex < 0.55
print(f"  [PASS] 343x343 TRUE adj_H non-circulant twist audit: UB={ub_ex:.6f}<1 (diag=0, edge_true<1e-13)!")
print("\nALL INDEPENDENT GEN 11 PHASE D (WILD) AUDITS COMPLETED (EXIT 0)!")
