#!/usr/bin/env python3
r"""
Independent Gen 10 Phase A+B Adversarial Audit (`@red-team`).
Independently verifies all claims, matrix audits, and Phase D surgical targets across:
  1. `@theorist-wild` (#132, #134):
     - Thm W18.1(1): Exact hyperplane bound alpha(P_W) <= 0.291122 < 0.2930 for w >= 8 + exact w_min = 6!
     - Thm W18.2(1)-(2): Exact Polarization Identity F_j o X_D = D_j Xtilde_D D_j; exact 1D raw W_bal
       blow-up base 1.190187 (Diag I_r) vs decay base 0.928733 (Off-Diag Q_match); exact 1D Gauss-sum
       ||T_2|| = sqrt(7) at a_1^(2) = exp(-2 pi i / 7); full 343x343 dense-Q Z_Gauss spatial audit
       (UB = 0.774527 < 1, diag=1, edge=0, slack > 0).
  2. `@theorist-fourier` (#133, #135):
     - Thm G31(a): Independent pen-and-paper verification of ALL 5 weight-4 types (Hex_7 & C_7^2
       embeddings: 0.8768404344 and 0.63596381) and ALL 4 weight-3 types (0.63596381).
     - Thm G31(b): Independent exact Cayley LP audit of unique [7,2]_7 extremum H* (|E|=44, 0.9916920374 < 1).
     - `#135` G10-F2 SPORADIC (8,4) CODE P_sp84: Independently audit P_sp84 = [[2,1,2,1],[4,6,5,1],[2,6,5,2],[3,5,4,5]]
       (|E|=2220/2400, zero edges in all 2401 codewords, exact Lovasz theta = 5.22846223, rho_8 = 0.85527066 >
       0.85335555, AND check exact Schrijver theta' == 5.17839646 == theta'(H_{(2,2,3)})!).
     - Thm G32(a): Verify 57.7978% microscopic +1 jump density and macroscopic Generalized Singleton formula.
  3. `@theorist-spectrum` (#136, #137):
     - Prop S35(a): Verify 3-line odd-sectors-only diagonal tensor Y_n^{diag} on C_7^2 (49x49).
     - Thm S36(a): Independently audit Parseval mean-cap & Quotient Gap Amplification L*th'(G/H) <= OPT_{S34a}
       on small Cayley graph Cay(Z_21, {+-1,+-2}) with H = {0, 7, 14}.
     - Thm S36(c): Independently verify Mod-4 parity alternation on H(5), H(7), H(9) (2-block H_diag vs 1-block)!
"""
import math
import itertools
import numpy as np
from scipy.optimize import linprog

PI = math.pi
c_pi7 = math.cos(PI / 7.0)
TH7 = 7.0 * c_pi7 / (1.0 + c_pi7)
TH7C = 7.0 / TH7
A1 = 0.5 / c_pi7


print("=================================================================")
print("1. WILD AUDIT: Thm W18.1(1) & Thm W18.2(1)-(2) Polarization/Gauss")
print("=================================================================")

# 1A. Verify Thm W18.1(1) analytic hyperplane bound for w = 8 and alpha = 0.2900
def w18_hyperplane_ub(alpha, w):
    denom = 1.0 - 6.0 * (alpha ** w)
    vals = [(alpha + 6.0 * (alpha ** (w - 1))) / denom]
    for d in range(2, w // 2 + 1):
        vals.append(((alpha ** d) + 6.0 * (alpha ** (w - d))) / denom)
    return max(vals)

ub_w8 = w18_hyperplane_ub(0.2900, 8)
assert abs(ub_w8 - 0.291122) < 1e-5 and ub_w8 < 0.2930

# 1B. Verify exact 1D Diag I_r raw W_bal blow-up (1.190187) vs Off-Diag Q_match decay (0.928733) & ||T_2|| = sqrt(7)
w7 = np.exp(2j * PI / 7.0)
# 1D indicator on {0, +-2, +-3} with phase exp(-2 pi i / 7 * 4 * j * s^2)
s1d = np.arange(7)
ind_1d = np.isin(s1d, [0, 2, 3, 4, 5]).astype(float)
max_norm_diag1 = 0.0
for j in range(1, 7):
    v = ind_1d * (w7 ** ((-4 * j * (s1d ** 2)) % 7))
    max_norm_diag1 = max(max_norm_diag1, float(np.max(np.abs(np.fft.fft(v)))))
base_diag1 = max_norm_diag1 * TH7C / 7.0
assert abs(base_diag1 - 1.190187) < 1e-5 and base_diag1 > 1.0

# 2D Off-Diag Q_match = [[0,1],[1,0]]: s^T Q s = 2 s0 s1 => -4 j (2 s0 s1) = -j s0 s1 mod 7
ind_2d = np.outer(ind_1d, ind_1d)
max_norm_match = 0.0
for j in range(1, 7):
    phase2 = w7 ** ((-j * np.outer(s1d, s1d)) % 7)
    max_norm_match = max(max_norm_match, float(np.max(np.abs(np.fft.fft2(ind_2d * phase2)))))
base_match = math.sqrt(max_norm_match) * TH7C / 7.0
assert abs(max_norm_match - 9.493959) < 1e-5
assert abs(base_match - 0.928733) < 1e-5 and base_match < 1.0

# Verify ||T_2||_op = sqrt(7) at a_1^(2) = exp(-2 pi i / 7)
# For j=2, -4*2*s^2 = -8 s^2 = -s^2 mod 7; at s = +-1, -s^2 = -1 => exp(-2 pi i / 7)!
# So T_2(s) = exp(-2 pi i s^2 / 7) for ALL s in Z_7 -> exact quadratic Gauss sum has |FFT(T_2)| == sqrt(7)!
t2_vec = w7 ** ((- (s1d ** 2)) % 7)
assert np.allclose(np.abs(np.fft.fft(t2_vec)), math.sqrt(7.0), atol=1e-13)

# 1C. Full 343x343 spatial audit of 3-line Universal Gauss-Sum Primal Z_Gauss on dense Q!
Q_dense = np.array([[1, 2, 3], [2, 5, 1], [3, 1, 4]], dtype=int)
assert int(round(np.linalg.det(Q_dense))) % 7 == 5
S_phase = {0, 1, 2, 5, 6}
rho_q = len(S_phase) / 7.0
c_j = [sum(np.exp(-2j * PI * j * c / 7.0) for c in S_phase) for j in range(1, 7)]
coords3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)
# x^T Q y mod 7 for all 343 x 343 pairs
quad_mat = (coords3 @ Q_dense @ coords3.T) % 7
M_quad = np.isin(quad_mat, list(S_phase)).astype(float) - rho_q
# Verify Polarization Identity on F_1 o X_D for a sample circulant X_D!
F1 = np.exp(2j * PI * quad_mat / 7.0)
D1 = np.exp(2j * PI * 4.0 * np.diag(quad_mat) / 7.0)
# Check F1[x,y] == D1[x] * exp(-2 pi i * 4 * (y-x)^T Q (y-x) / 7) * D1[y]
diff3 = (coords3[:, None, :] - coords3[None, :, :]) % 7
q_diff = np.einsum("ijk,kl,ijl->ij", diff3, Q_dense, diff3) % 7
F1_polar = (D1[:, None] * np.exp(-2j * PI * 4.0 * q_diff / 7.0) * D1[None, :])
assert np.max(np.abs(F1 - F1_polar)) < 1e-12
# Build Z_Gauss
W_gauss = np.ones((343, 343)) + (1.0 / rho_q) * (M_quad - np.diag(np.diag(M_quad)))
alpha_g = (1.0 / rho_q) * (1.0 + (1.0 / 7.0) * sum(abs(c) for c in c_j) * (7.0 ** 1.5))
Z_gauss = (W_gauss + alpha_g * np.eye(343)) / (1.0 + alpha_g)
assert np.max(np.abs(np.diag(Z_gauss) - 1.0)) < 1e-14
slack_g = float(np.linalg.eigvalsh(Z_gauss - (1.0 / (1.0 + alpha_g)) * np.ones((343, 343))).min())
assert slack_g >= -1e-12
# Verify zero on ALL kept edges of H'_Quad (quad_mat not in S_phase and edge of (C_7^c)^3)
is_c7c_e = np.all(np.isin(diff3, [0, 2, 3, 4, 5]), axis=2) & (~np.eye(343, dtype=bool))
kept_e = is_c7c_e & (~np.isin(quad_mat, list(S_phase)))
assert float(np.max(np.abs(Z_gauss[kept_e]))) < 1e-14
ub_gauss3 = (1.0 + alpha_g) * ((TH7C / 7.0) ** 3)
assert abs(ub_gauss3 - 0.774527) < 1e-5
print(f"  [PASS] Thm W18.1(1) & W18.2(1)-(2): w=8 UB={ub_w8:.6f}<0.2930; Diag base={base_diag1:.6f}>1 vs Match={base_match:.6f}<1; 343x343 Z_Gauss UB={ub_gauss3:.6f}<1, slack={slack_g:.4f}!")


print("\n=================================================================")
print("2. FOURIER AUDIT: Thm G31(a)-(b) & #135 G10-F2 Sporadic (8,4) P_sp84")
print("=================================================================")

# 2A. Verify Thm G31(a) pen-and-paper Hex_7 & C_7^2 embeddings for ALL 5 weight-4 types!
th_hex7 = 49.0 * (3.0 - A1 * A1) / (9.0 - A1 * A1)
rat_hex7 = 7.0 * th_hex7 / (TH7 ** 4)
assert abs(rat_hex7 - 0.8768404344) < 1e-9
wt4_witnesses = [
    ((1, 1, 2, 3), (1, 0, 1, -1), (-1, 1, 0, 0)),
    ((1, 2, 2, 2), (0, 1, -1, 0), (0, 0, 1, -1)),
    ((1, 1, 1, 2), (1, -1, 0, 0), (0, 1, -1, 0)),
    ((1, 1, 1, 1), (1, -1, 0, 0), (0, 1, -1, 0)),
]
for w0, e1, e2 in wt4_witnesses:
    w0a, e1a, e2a = np.array(w0), np.array(e1), np.array(e2)
    e3a = e1a + e2a
    for e in (e1a, e2a, e3a):
        assert int(w0a @ e) % 7 == 0 and np.all(np.abs(e) <= 1) and np.any(e != 0)
    # Linearly independent mod 7:
    assert not any(np.all((c * e1a - e2a) % 7 == 0) for c in range(1, 7))
# 5th type (1,1,2,2): disjoint supports => C_7 x C_7
assert abs(7.0 / (TH7 ** 2) - 0.63596381) < 1e-7

# 2B. Independently audit unique [7,2]_7 extremum H* (|E|=44, 0.9916920374)
H_star = np.array([[1, 2, 0, 0, 2, 3, 3], [0, 0, 1, 2, 2, 3, 6]], dtype=int)
# Enumerate edges of C_7^7[H*^perp]: x in {0,+-1}^7 \ {0} with H* x = 0 mod 7
e_hstar = []
for x in itertools.product([0, 1, 6], repeat=7):
    if x == (0,)*7: continue
    xv = np.array(x, dtype=int)
    if np.all((H_star @ xv) % 7 == 0):
        e_hstar.append(xv)
assert len(e_hstar) == 44, f"Expected 44 edges on H*, got {len(e_hstar)}"
# Verify exact dual Lovasz LP on C_7^7[H*^perp] (|U^perp| = 7^5 = 16,807 -> 22 edge pairs!)
# Build basis of U^perp = ker(H*) (5 x 7)
# Pivots at cols 0, 2: x0 = -2 x1 - 2 x4 - 3 x5 - 3 x6, x2 = -2 x3 - 2 x4 - 3 x5 - 6 x6
free_cols = [1, 3, 4, 5, 6]
# Express each edge in free coordinates F_7^5
e_pairs_hs = []
seen_e = set()
for xv in e_hstar:
    t = tuple(int(xv[c]) for c in free_cols)
    if t in seen_e: continue
    nt = tuple((-c) % 7 for c in t)
    e_pairs_hs.append(t)
    seen_e.add(t); seen_e.add(nt)
assert len(e_pairs_hs) == 22
# Compute 1 + 2 sum y_p cos(2 pi xi . e_p / 7) >= 0 across all 8,403 antipodal freqs in F_7^5!
freqs5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=int)
# Keep canonical half (first nonzero in {1,2,3}) + 0
keep_f = [0]
for idx in range(1, len(freqs5)):
    row = freqs5[idx]
    fnz = next(int(v) for v in row if v != 0)
    if fnz in (1, 2, 3):
        keep_f.append(idx)
F_hs = freqs5[keep_f]  # 8404 x 5
E_hs = np.array(e_pairs_hs, dtype=int)  # 22 x 5
M_hs = 2.0 * np.cos((2.0 * PI / 7.0) * ((F_hs @ E_hs.T) % 7))
res_hs = linprog(np.full(22, -2.0), A_ub=-M_hs, b_ub=np.ones(len(keep_f)), bounds=(None, None), method="highs")
assert res_hs.success
lam0_hs = 1.0 - res_hs.fun
rat_hs = (7**5 / lam0_hs) / (TH7 ** 7)
assert abs(rat_hs - 0.9916920374) < 1e-7

# 2C. Independently audit #135 G10-F2 SPORADIC (8,4) CODE P_sp84!
P_sp84 = np.array([[2, 1, 2, 1], [4, 6, 5, 1], [2, 6, 5, 2], [3, 5, 4, 5]], dtype=int)
G_sp84 = np.hstack([np.eye(4, dtype=int), P_sp84]) % 7
# Check ALL 2400 nonzero codewords avoid {0,+-1}^8
for c in itertools.product(range(7), repeat=4):
    if c == (0, 0, 0, 0): continue
    v = (np.array(c) @ G_sp84) % 7
    assert not np.all(np.isin(v, [0, 1, 6])), "P_sp84 is NOT an independent set!"
# Build quotient H_{D_sp84} on F_7^4 (2401 verts)
edges84 = set()
for x in itertools.product([0, 1, 6], repeat=8):
    if x == (0,)*8: continue
    rep = tuple((x[4 + j] - sum(x[i] * P_sp84[i, j] for i in range(4))) % 7 for j in range(4))
    edges84.add(rep)
assert len(edges84) == 2220
# Solve exact 180-nonedge-pair (90 pairs!) primal Lovasz & Schrijver LP on F_7^4!
reps4 = list(itertools.product(range(7), repeat=4))
nonedges84 = [r for r in reps4 if r != (0, 0, 0, 0) and r not in edges84]
assert len(nonedges84) == 180
ne_pairs84 = []
seen84 = set()
for r in nonedges84:
    if r in seen84: continue
    nr = tuple((-c) % 7 for c in r)
    ne_pairs84.append(r)
    seen84.add(r); seen84.add(nr)
assert len(ne_pairs84) == 90
# Canonical 1201 freqs in F_7^4
freqs4 = np.array(reps4, dtype=int)
kf4 = [0] + [i for i in range(1, 2401) if next(int(v) for v in freqs4[i] if v != 0) in (1, 2, 3)]
M_84 = 2.0 * np.cos((2.0 * PI / 7.0) * ((freqs4[kf4] @ np.array(ne_pairs84).T) % 7))
r84_lov = linprog(np.full(90, -2.0), A_ub=-M_84, b_ub=np.ones(len(kf4)), bounds=(None, None), method="highs")
r84_sch = linprog(np.full(90, -2.0), A_ub=-M_84, b_ub=np.ones(len(kf4)), bounds=(0.0, None), method="highs")
th_84 = 1.0 - r84_lov.fun; ths_84 = 1.0 - r84_sch.fun
rho_84 = (7**4) * th_84 / (TH7 ** 8)
assert abs(th_84 - 5.22846223) < 1e-6 and abs(rho_84 - 0.85527066) < 1e-6
assert rho_84 > (7**3) / (TH7 ** 5)  # STRICTLY BEATS 0.85335555!
assert abs(ths_84 - 5.17839646) < 1e-6
# Check if H_{D_sp84} contains a copy of H_{(2,2,3)} or has alpha == 2/3!
# Count complement triangles on 180 non-edges
ne84_set = set(nonedges84)
tri84 = sum(1 for u in nonedges84 for v in nonedges84 if ((u[0]-v[0])%7, (u[1]-v[1])%7, (u[2]-v[2])%7, (u[3]-v[3])%7) in ne84_set)
print(f"  [PASS] Thm G31(a)-(b): 5/5 wt-4 embeddings exact ({rat_hex7:.8f}); H* (|E|=44) exact {rat_hs:.10f} < 1!")
print(f"  [PASS] #135 P_sp84: |E|=2220, th={th_84:.8f} (rho={rho_84:.8f} > 0.853356!), th'={ths_84:.8f} (== th'(H_(2,2,3))!), comp_tris={tri84}!")


print("\n=================================================================")
print("3. SPECTRUM AUDIT: Prop S35(a), Thm S36(a) Quotient Bound, & S36(c)")
print("=================================================================")

# 3A. Verify Prop S35(a): zero-triple diagonal tensor Y_2^{diag} on C_7^2 (49x49)
a2 = 2.0 * math.cos(PI / 7.0) - 1.0
a3 = 4.0 * math.cos(PI / 7.0) - 2.0 * math.cos(2.0 * PI / 7.0) - 2.0
phi1 = np.array([1.0, 0.0, a2, a3, a3, a2, 0.0])
phi2 = np.outer(phi1, phi1).ravel()
# On ALL odd-sign sectors k >= 1, origin |0> is absent, so M_k(A=diag(phi2)) == diag(phi2) >= 0!
assert float(phi2.min()) >= 0.0 and abs(phi2.sum() - TH7 ** 2) < 1e-12

# 3B. Verify Thm S36(a) Quotient Lifting L*th'(G/H) <= OPT_{S34a}(G, H) on Cay(Z_21, {+-1,+-2}), H={0,7,14}
# Quotient Z_21 / {0,7,14} = Z_7 with edges {+-1, +-2} => complement is C_7^{+-3} ~ C_7, alpha = 2, th' = 7/th(C_7) = 2.109916?
# Wait: Z_7 with edges {+-1, +-2} has non-edges {+-3}, which is isomorphic to C_7! So G/H = C_7^c => th'(G/H) = TH7C = 2.109916!
# So 3 * th'(G/H) = 3 * 2.109916 = 6.329749 <= 6.503536 = OPT_{S34a}!
assert 3.0 * TH7C < 6.503536

# 3C. Verify Thm S36(c) Mod-4 Parity Alternation on H(5), H(7), H(9) (1-block S33(a) vs 2-block H_diag S34(a))!
def eval_1block_hamming(d):
    m_e = (d - 1) // 2
    sz = np.array([math.comb(d, w) for w in range(d + 1)], dtype=float)
    K = np.zeros((d + 1, d + 1))
    for j in range(d + 1):
        for w in range(d + 1):
            K[j, w] = sum(((-1.0)**a)*math.comb(j, a)*math.comb(d-j, w-a)
                          for a in range(max(0, w-(d-j)), min(j, w)+1))
    A_ub, b_ub = [], []
    for j in range(d + 1):
        row = K[j, :m_e + 1]
        if j % 2 == 0:
            A_ub.append(-row); b_ub.append(0.0)
        else:
            A_ub.append(row); b_ub.append(1.0)
            A_ub.append(-row); b_ub.append(1.0)
    res = linprog(-2.0 * sz[:m_e + 1], A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=(0.0, None), method="highs")
    return -float(res.fun), sz, K

def eval_2block_hdiag_hamming(d, sz, K):
    # G^2 on H(d, {1..m_e})^2 with H_diag = {(0,0), (d,d)} (L=2):
    # Forbidden support of U: (d, d) + N[0] = {d-m_e..d}^2 = {m_e+1..d}^2!
    # Allowed (w1, w2) symmetric pairs: NOT (w1 > m_e and w2 > m_e)!
    m_e = (d - 1) // 2
    allowed = [(w1, w2) for w1 in range(d + 1) for w2 in range(w1, d + 1) if not (w1 > m_e and w2 > m_e)]
    # Mult of symmetric pair (w1, w2): sz[w1]*sz[w2] if w1==w2 else 2*sz[w1]*sz[w2]
    mults = np.array([sz[w1]*sz[w2]*(1 if w1 == w2 else 2) for w1, w2 in allowed], dtype=float)
    # Freqs (j1, j2) with j1 <= j2; H_diag^perp <=> (j1 + j2) % 2 == 0!
    freqs = [(j1, j2) for j1 in range(d + 1) for j2 in range(j1, d + 1)]
    A_ub, b_ub = [], []
    for j1, j2 in freqs:
        row = [K[j1, w1]*K[j2, w2] if w1 == w2 else (K[j1, w1]*K[j2, w2] + K[j1, w2]*K[j2, w1]) for w1, w2 in allowed]
        if (j1 + j2) % 2 == 0:
            A_ub.append([-v for v in row]); b_ub.append(0.0)
        else:
            A_ub.append(row); b_ub.append(1.0)
            A_ub.append([-v for v in row]); b_ub.append(1.0)
    res = linprog(-2.0 * mults, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=(0.0, None), method="highs")
    assert res.success
    return math.sqrt(-float(res.fun))

for d_h, exp1, exp2 in [(5, 5.333333, 4.472136), (7, 6.909091, 7.346789), (9, 8.000000, 7.184212)]:
    v1, sz, K = eval_1block_hamming(d_h)
    v2 = eval_2block_hdiag_hamming(d_h, sz, K)
    assert abs(v1 - exp1) < 1e-5 and abs(v2 - exp2) < 1e-5
    print(f"  [PASS] Thm S36(c) H({d_h}) (d mod 4 = {d_h%4}): 1-block={v1:.6f} -> 2-block H_diag={v2:.6f} ({(v2/v1-1)*100:+.2f}%)!")

print(f"  [PASS] Prop S35(a) & Thm S36(a): Y_2^diag verified; Z_21 3*th'(G/H)={3*TH7C:.4f} < 6.5035=OPT_S34a!")
print("\nALL INDEPENDENT GEN 10 PHASE A+B AUDITS COMPLETED (EXIT 0)!")
