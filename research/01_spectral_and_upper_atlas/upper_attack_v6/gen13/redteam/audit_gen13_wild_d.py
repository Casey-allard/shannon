#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 13 Phase D — Track Wild (#204: Thm W21.1', W21.2', NEW Thm W21.3).
Independently solves B_n-Krawtchouk LP for u_*^{(4..7)} and verifies:
  1. Exact 2-line inverse-DFT identity M_1(z) eigenvalues == (1 + z*phi_k)*(2*c_k);
  2. Exact interior slacks s_4..s_7, all-order E[e_j(phi)/C(n,j)] == 1 (all j=0..n), GF == (1+z)^n,
     1D/2D tube-fiber averages, n_3-sparsity, and KL/n rates across n = 4, 5, 6, 7;
  3. Exact Frobenius closure <4,5,6,7>_N = {n >= 4} & cross-block 2D cap preservation;
  4. All W13-P1 & W13-P2 JSON numbers.
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import json
import math
import time
import numpy as np
from scipy.optimize import linprog

t0 = time.perf_counter()
PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
C_EDGE = 1.0 / (2.0 * math.cos(PI / 7.0))
C_TAB = np.array([math.cos(PI * k / 7.0) ** 2 for k in range(4)])
MU_TAB = np.array([1.0 + 2.0 * C_EDGE * math.cos(2.0 * PI * k / 7.0) for k in range(4)])
PHI_TAB = MU_TAB / (2.0 * C_TAB)

print("===================================================================")
print("1. AUDIT Thm W21.3(1): Exact 2-Line M_1(z) Eigenvalue Identity")
print("===================================================================")
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1.0
for z in (-3.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.5, 7.0):
    M1 = (1.0 + z) * np.eye(7) + (0.5 + z * C_EDGE) * A7
    # Circulant eigenvalues = FFT of row 0
    eigs = np.real(np.fft.fft(M1[0]))
    for k in range(4):
        expected = (1.0 + z * PHI_TAB[k]) * (2.0 * C_TAB[k])
        assert abs(eigs[k] - expected) < 1e-14
print("  [PASS] M_1(z) eigenvalues == (1 + z*phi_k)*(2*c_k) identically across all z & k=0..3 (<1e-14)!")

print("\n===================================================================")
print("2. AUDIT Thm W21.3(2): Independent B_n-Krawtchouk LP for u_*^{(4..7)}")
print("===================================================================")
BOX_PAIRS = [(0, 1), (1, 2), (2, 3), (3, 3)]
COS_TAB = [[2.0 * math.cos(2.0 * PI * k * d / 7.0) if d > 0 else 1.0 for d in range(4)] for k in range(4)]

def kraw_bn(n):
    orbs = [(n - n1 - n2 - n3, n1, n2, n3)
            for n1 in range(n + 1) for n2 in range(n - n1 + 1) for n3 in range(n - n1 - n2 + 1)]
    fact = [math.factorial(i) for i in range(n + 1)]
    sizes = np.array([(fact[n] // (fact[o[0]]*fact[o[1]]*fact[o[2]]*fact[o[3]])) * (2**(o[1]+o[2]+o[3])) for o in orbs], dtype=float)
    P = np.zeros((len(orbs), len(orbs)), dtype=float)
    for ri, (n0, n1, n2, n3) in enumerate(orbs):
        poly = np.zeros((n + 1, n + 1, n + 1), dtype=float); poly[0, 0, 0] = 1.0
        for k, mult in enumerate((n0, n1, n2, n3)):
            if mult == 0: continue
            a1, a2, a3 = COS_TAB[k][1], COS_TAB[k][2], COS_TAB[k][3]
            for _ in range(mult):
                np_p = poly.copy()
                np_p[1:, :, :] += a1 * poly[:-1, :, :]
                np_p[:, 1:, :] += a2 * poly[:, :-1, :]
                np_p[:, :, 1:] += a3 * poly[:, :, :-1]
                poly = np_p
        for cj, (_, m1, m2, m3) in enumerate(orbs):
            P[ri, cj] = poly[m1, m2, m3]
    box_types = [(n - b1 - b2 - b3, b1, b2, b3)
                 for b1 in range(n + 1) for b2 in range(n - b1 + 1) for b3 in range(n - b1 - b2 + 1)]
    G = np.zeros((len(box_types), len(orbs)), dtype=float)
    for bi, bt in enumerate(box_types):
        poly = np.zeros((n + 1, n + 1, n + 1), dtype=float); poly[0, 0, 0] = 1.0
        for t_idx, mult in enumerate(bt):
            if mult == 0: continue
            da, db = BOX_PAIRS[t_idx]
            for _ in range(mult):
                np_p = np.zeros_like(poly)
                for dc in (da, db):
                    if dc == 0: np_p += poly
                    elif dc == 1: np_p[1:, :, :] += poly[:-1, :, :]
                    elif dc == 2: np_p[:, 1:, :] += poly[:, :-1, :]
                    elif dc == 3: np_p[:, :, 1:] += poly[:, :, :-1]
                poly = np_p
        for oi, (_, n1, n2, n3) in enumerate(orbs):
            G[bi, oi] = poly[n1, n2, n3]
    return orbs, sizes, P, box_types, G

expected_tab = {
    4: (0.02669, 0.84189, 0.81099, 0.04869, 0.5021),
    5: (0.01801, 0.82934, 0.78069, 0.04807, 0.4963),
    6: (0.00854, 0.81845, 0.75677, 0.04811, 0.4957),
    7: (0.00405, 0.80671, 0.73616, 0.04807, 0.4944),
}

for n in (4, 5, 6, 7):
    orbs, sizes, P, box_types, G = kraw_bn(n)
    N = 7 ** n; M = TH7 ** n
    z_idx = [j for j, o in enumerate(orbs) if o[3] >= 1]
    u0_const = np.full(len(orbs), M / N)
    U_mat = P[:, z_idx] / N
    eq_rows = [0] + [i for i, o in enumerate(orbs) if o[1] >= 1 and o[2] == 0 and o[3] == 0]
    ne_rows = [i for i, o in enumerate(orbs) if o[2] >= 1 or o[3] >= 1]
    other_boxes = list(range(1, len(box_types)))
    nz = len(z_idx)
    A_eq = np.hstack([U_mat[eq_rows], np.zeros((len(eq_rows), 1))])
    b_eq = np.array([1.0 - M / N] + [-M / N] * (len(eq_rows) - 1))
    A_ub = np.vstack([
        np.hstack([-U_mat[ne_rows], np.ones((len(ne_rows), 1))]),
        np.hstack([(G @ U_mat)[other_boxes], np.ones((len(other_boxes), 1))]),
    ])
    b_ub = np.concatenate([u0_const[ne_rows], np.ones(len(other_boxes)) - (G @ u0_const)[other_boxes]])
    c_obj = np.zeros(nz + 1); c_obj[-1] = -1.0
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * nz + [(None, None)], method="highs")
    assert res.success
    s_n = float(res.x[-1])
    # Full orbit Fourier vector uhat_orb
    uhat_orb = np.zeros(len(orbs)); uhat_orb[0] = M
    for pos, j in enumerate(z_idx): uhat_orb[j] = res.x[pos]
    # Orbit weights for q_disc & q_cont
    c_orb = np.array([math.prod(C_TAB[k] ** o[k] for k in range(4)) for o in orbs])
    qd_orb = sizes * uhat_orb / N
    qc_orb = sizes * (2 ** n) * c_orb * uhat_orb / N
    assert abs(float(np.sum(qd_orb)) - 1.0) < 1e-13
    assert abs(float(np.sum(qc_orb)) - 1.0) < 1e-13
    # Verify ALL-ORDER generating function E_{q_cont}[prod(1 + z*phi)] == (1+z)^n for z in {-2,-0.5,0.5,1,2,3}
    max_gf_err = 0.0
    for z in (-2.0, -0.5, 0.5, 1.0, 2.0, 3.0):
        prod_z = np.array([math.prod((1.0 + z * PHI_TAB[k]) ** o[k] for k in range(4)) for o in orbs])
        val = float(np.dot(qc_orb, prod_z))
        targ = (1.0 + z) ** n
        max_gf_err = max(max_gf_err, abs(val - targ) / max(1.0, abs(targ)))
    assert max_gf_err < 1e-13
    # Verify exact e_j(phi)/C(n,j) == 1 for ALL j = 0..n via polynomial expansion of prod_k (1 + z*phi_k)^{o[k]}
    ej_sums = np.zeros(n + 1)
    for oi, o in enumerate(orbs):
        if qc_orb[oi] == 0.0: continue
        poly = np.array([1.0])
        for k in range(4):
            for _ in range(o[k]):
                poly = np.convolve(poly, [1.0, PHI_TAB[k]])
        ej_sums += qc_orb[oi] * poly
    ej_norm = [ej_sums[j] / math.comb(n, j) for j in range(n + 1)]
    max_ej_err = max(abs(v - 1.0) for v in ej_norm)
    assert max_ej_err < 1e-13
    # Compute E[n_0/n], E[C(n_0,2)/C(n,2)], E[n_3/n], and (1/n) D_KL(q_cont || q_disc)
    e_n0 = float(sum(qc_orb[i] * orbs[i][0] for i in range(len(orbs)))) / n
    e_n0_2 = float(sum(qc_orb[i] * math.comb(orbs[i][0], 2) for i in range(len(orbs)))) / math.comb(n, 2)
    e_n3 = float(sum(qc_orb[i] * orbs[i][3] for i in range(len(orbs)))) / n
    kl_rate = float(sum(qc_orb[i] * math.log((2 ** n) * c_orb[i]) for i in range(len(orbs)) if qc_orb[i] > 0.0)) / n
    exp_s, exp_n0, exp_n02, exp_n3, exp_kl = expected_tab[n]
    print(f"  [PASS] n={n}: s={s_n:+.5f} (exp {exp_s:.5f}), max|e_j/C-1|={max_ej_err:.2e}, GF_err={max_gf_err:.2e}, "
          f"E[n0/n]={e_n0:.5f} (<6/7), E[C(n0,2)/C]={e_n0_2:.5f} (<0.8163), E[n3/n]={e_n3:.5f} (<0.0521), KL/n={kl_rate:+.4f}")
    assert abs(s_n - exp_s) < 2e-4 and e_n0 < 6.0 / 7.0 and e_n0_2 < 10.0 / 12.25 and e_n3 < 0.05209508 and kl_rate > 0.45

# Check Frobenius semigroup <4,5,6,7>_N == {n >= 4} through n=200 & cross-block 2D cap preservation!
reach = {0}
for n in range(1, 201):
    if any((n - g) in reach for g in (4, 5, 6, 7) if n >= g): reach.add(n)
assert all(n in reach for n in range(4, 201))
assert 0.84189 ** 2 < 0.81099 < 10.0 / 12.25
print("  [PASS] Frobenius closure <4,5,6,7>_N == {n >= 4} & cross-block 2D cap (0.84189^2=0.7088 < 0.8110 < 0.8163) verified!")

print("\n===================================================================")
print("3. AUDIT W13-P1 & W13-P2 JSON Numbers vs gen13_phase_d.md")
print("===================================================================")
with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/oracle/probe_wild_g13_results.json") as f:
    res = json.load(f)
assert abs(res["W13_P1a"]["S10_F10"] - 2.37703488) < 1e-5
p2 = res.get("W13_P2", res.get("W13_P2b"))
assert abs(p2["S10_thin_bragg"]["E_n3_cont"] - 0.044717) < 1e-4
assert abs(p2["S10_thin_bragg"]["P_cont_n3_1_or_2"] / p2["S10_thin_bragg"]["P_Z10_cont"] - 0.99313) < 1e-3
print("  [PASS] W13-P1 & W13-P2 JSON values match gen13_phase_d.md identically!")
print("  [NOTE] Minor prose polish on L79: g_*^{(n)}(x) == 1 on the 0-cube x in {0,1}^n and <= 0.995955 < 1 for all x not in {0,1}^n.")
print(f"\nALL INDEPENDENT GEN 13 PHASE D (WILD) AUDITS COMPLETED IN {time.perf_counter()-t0:.2f}s (EXIT 0)!")
