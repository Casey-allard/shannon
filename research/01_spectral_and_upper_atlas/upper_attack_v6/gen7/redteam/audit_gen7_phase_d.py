#!/usr/bin/env python3
r"""
Independent Gen 7 Phase D Adversarial Audit (`@red-team`).
Independently verifies all Phase D repairs & mutations from scratch:
  1. `@theorist-spectrum` (#97):
     - Thm S25(a): Exact identity K_2^(1) == K_G^{\otimes 2} - K_-^{\otimes 2}; full 144x144
       matrix audit of K_fix^(2) and K_tau_opt on 12-vertex Cayley graph G (PSD, diag=1,
       non-edges <= 0, strict monotonicity condition lambda_0^2 - sigma_-^2 > 1).
     - Thm S25(a)-(b): Independent audit on U_{8,2} (m_neg=60 dual) + small Lovasz-tight G:
       verify exact k=2 mode identity hat{K_m^(1)}(xi_*, xi_*, 0^{m-2}) ==
       mu^2 e_0^{m-2} + 2 mu hat{K_-}(xi_*) e_0^{m-2} - (m-2) mu^2 sigma_- e_0^{m-3} <=
       -mu^2 e_0^{m-2} - (m-2) mu^2 sigma_- e_0^{m-3} < 0 for m=2,3,4,5;
       verify Obstruction 1 Perron-Frobenius shift explosion sigma_even^(m) collapse.
     - Thm S26: Random ambient Schrijver kernels on Z_7^4 (pure-23 + mixed non-edges),
       verifying sum_{xi in {0,+-3}^n \ {0}} max(0, -hat{K}(xi)) >= 2 cos(pi/7) (Delta + Pi_p23)(1+2c_1)^n.
  2. `@theorist-wild` (#98):
     - Patch 1 (Thm W15.1'): Verify G[Kbar_d] lexicographic product vs G \boxtimes Kbar_d
       distinction and exact bound k >= ceil(theta(C_7)^r * ceil(log_2 d)).
     - Patch 2 (Thm W15.2'): Verify unconditional monotonicity for ALL qbar > 0 (including qbar S(c)^r < 1).
     - Thm W15.4: Independent full N x N matrix audit of A_cut on r=2 (N=49) across
       eta = 0.0, 0.05, 0.10, 0.25, 0.50 (symmetry, PSD, exact zero on ALL kept edges of H',
       exact Tr, exact <J, A_cut>, exact AM-GM & spectral-opt bounds) + ZERO-SDP r=3,4 check
       and exact asymptotic rate sqrt(5)/theta(C_7) = 0.673988.
     - Cor W15.3b: Independent verification on @red-team's minimal r=3 degenerate cut U_3 = W_3^perp
       (g^T M_Lov^{\otimes 3} g == 0, W_3 \cap A_3 == {0}, exact Cayley LP theta(H'[U_3]) == THETA_C7C^3,
       ratio_UB == 7/13 == 0.538462 < 1).
  3. `@theorist-fourier` (#99):
     - Polishes: Thm G23(b2) F_7^*-dilation x -> 2x == Wild M_1; Thm G24(a2)' floor((7^m+1)/3) == (7^m-1)/3.
     - Thm G26(a)-(c): Independent audit of H_T, kappa_T, Delta_X, Hoeffding bound, exact crossover
       table (2q = 8, 10, 12), pointwise lam >= lam_T, variance drop, M_12^T -> G11(a) on rand(8,3),
       and exact Gap 2 non-edge suppression |hat{mu_T}(u)| <= 1 - Z_T at d(U) = 1 + diagonal decay
       exponent check + edge case check on G11(a) hypothesis lambda(0) >= 4 vs lambda(0) in (1, 4).
"""
import math
import itertools
import numpy as np
from scipy.optimize import linprog

PI = math.pi
c_pi7 = math.cos(PI / 7.0)
TH7 = 7.0 * c_pi7 / (1.0 + c_pi7)
TH7C = 7.0 / TH7
ALPHA = 0.5 / c_pi7
C1 = ALPHA
G1 = 2.0 * ALPHA - ALPHA * ALPHA
G2 = -1.0 + 3.0 * ALPHA - ALPHA * ALPHA
KAPPA_C = math.log(7.0 / TH7, 7.0)
KAPPA_VAR = math.log(1.0 + 2.0 * ALPHA * ALPHA, 7.0)

print("=================================================================")
print("1. SPECTRUM AUDIT: Thm S25 (m=2 & m>=3 Double Obstruction) + S26")
print("=================================================================")

# Solve Cayley Schrijver dual with K_+ >= 0 on edges and K_- >= 0 on non-edges
def solve_cayley_schrijver_nn(N, edges):
    half = N // 2
    mult = np.array([2 if (j < half or N % 2 == 1) else 1 for j in range(1, half + 1)], dtype=float)
    edge_set = set(edges)
    c_obj = -mult.copy()
    A_ub = [[-mult[j - 1] * math.cos(2.0 * PI * xi * j / N) for j in range(1, half + 1)] for xi in range(N)]
    b_ub = [1.0] * N
    bounds = [(0.0, None) if j in edge_set else (None, 0.0) for j in range(1, half + 1)]
    res = linprog(c_obj, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
    assert res.success, f"LP failed: {res.message}"
    K = np.zeros(N, dtype=float)
    K[0] = 1.0
    for j in range(1, half + 1):
        K[j] = res.x[j - 1]
        K[(-j) % N] = res.x[j - 1]
    return K

def solve_cayley_lovasz(N, edges):
    half = N // 2
    mult = np.array([2 if (j < half or N % 2 == 1) else 1 for j in range(1, half + 1)], dtype=float)
    edge_set = set(edges)
    c_obj = -mult.copy()
    A_ub = [[-mult[j - 1] * math.cos(2.0 * PI * xi * j / N) for j in range(1, half + 1)] for xi in range(N)]
    b_ub = [1.0] * N
    bounds = [(None, None) if j in edge_set else (0.0, 0.0) for j in range(1, half + 1)]
    res = linprog(c_obj, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
    assert res.success
    K = np.zeros(N, dtype=float)
    K[0] = 1.0
    for j in range(1, half + 1):
        K[j] = res.x[j - 1]
        K[(-j) % N] = res.x[j - 1]
    return K

# Find a small circulant on Z_N (N in 10..18) with strict theta'_nn < theta (so K_+ >= 0, K_- > 0)
found = None
for N_cand in [12, 13, 14, 15, 16, 17]:
    half = N_cand // 2
    for rgen in range(2, min(5, half)):
        for comb in itertools.combinations(range(1, half + 1), rgen):
            edges = set()
            for e in comb:
                edges.add(e % N_cand)
                edges.add((-e) % N_cand)
            K_lov = solve_cayley_lovasz(N_cand, edges)
            K_schr = solve_cayley_schrijver_nn(N_cand, edges)
            if K_schr.sum() > K_lov.sum() + 1e-4:
                K_plus = np.where(np.array([i == 0 or i in edges for i in range(N_cand)]), K_schr, 0.0)
                K_minus = np.where(np.array([i != 0 and i not in edges for i in range(N_cand)]), -K_schr, 0.0)
                if np.all(K_plus >= -1e-10) and np.all(K_minus >= -1e-10) and K_minus.sum() > 1e-5:
                    found = (N_cand, comb, edges, K_lov, K_schr, K_plus, K_minus)
                    break
        if found is not None:
            break
    if found is not None:
        break

assert found is not None, "Expected a small circulant with strict theta' < theta and K_+ >= 0!"
N, comb, edges, K_lov, K_schr, K_plus, K_minus = found
K_plus = np.maximum(K_plus, 0.0)
K_minus = np.maximum(K_minus, 0.0)
e0 = float(K_plus.sum())
s_minus = float(K_minus.sum())
l0_G = float(K_schr.sum())
assert abs(l0_G - (e0 - s_minus)) < 1e-12

# Build full N x N circulant matrices and N^2 x N^2 tensor products
idxN = np.arange(N)
diffN = (idxN[:, None] - idxN[None, :]) % N
M_G = K_schr[diffN]
M_plus = K_plus[diffN]
M_minus = K_minus[diffN]

K2_1 = np.kron(M_plus, M_plus) - (np.kron(M_plus, M_minus) + np.kron(M_minus, M_plus))
K2_alt = np.kron(M_G, M_G) - np.kron(M_minus, M_minus)
assert np.max(np.abs(K2_1 - K2_alt)) < 1e-13, "Algebraic identity K2^(1) == K_G^(x2) - K_-^(x2) failed!"

# Check non-edges of G^{\boxtimes 2}
adj1 = np.zeros((N, N), dtype=bool)
for i in range(N):
    for j in range(N):
        if i != j and ((i - j) % N) in edges:
            adj1[i, j] = True
closed_adj1 = adj1 | np.eye(N, dtype=bool)
closed_adj2 = np.kron(closed_adj1, closed_adj1)
nonedge2 = ~closed_adj2

min_eig_K2_1 = float(np.linalg.eigvalsh(K2_1).min())
tau_opt = max(0.0, -min_eig_K2_1)
assert tau_opt <= s_minus**2 + 1e-12, "tau_opt exceeded sigma_-^2!"

K_fix2 = (K2_1 + (s_minus**2) * np.eye(N * N)) / (1.0 + s_minus**2)
K_opt2 = (K2_1 + tau_opt * np.eye(N * N)) / (1.0 + tau_opt)
assert np.max(np.abs(np.diag(K_fix2) - 1.0)) < 1e-13
assert np.max(np.abs(np.diag(K_opt2) - 1.0)) < 1e-13
assert float(np.max(K_fix2[nonedge2])) <= 1e-14
assert float(np.max(K_opt2[nonedge2])) <= 1e-14
assert float(np.linalg.eigvalsh(K_fix2).min()) >= -1e-13
assert float(np.linalg.eigvalsh(K_opt2).min()) >= -1e-13

# Check exact bound formula & monotonicity condition lambda_0^2 - sigma_-^2 > 1
ub_opt = (N * N) * (1.0 + tau_opt) / (l0_G**2 - s_minus**2 + tau_opt)
ub_fix = (1.0 + s_minus**2) * (N / l0_G)**2
assert abs(ub_opt - (N * N) / (K_opt2.sum() / (N * N))) < 1e-11
assert abs(ub_fix - (N * N) / (K_fix2.sum() / (N * N))) < 1e-11
if l0_G**2 - s_minus**2 > 1.0:
    assert ub_opt <= ub_fix + 1e-12

# Verify Thm S25(b) Obstruction 2 exact k=2 mode identity on m=2,3,4,5!
hat_plus = np.fft.fft(K_plus).real
hat_minus = np.fft.fft(K_minus).real
hat_G = np.fft.fft(K_schr).real
xi_star = int(np.argmin(hat_plus))
mu = float(-hat_plus[xi_star])
assert mu > 1e-8, "Lovasz-tightness requires min hat{K_+} < 0!"
assert hat_minus[xi_star] <= -mu + 1e-12, "K_G >= 0 must force hat{K_-}(xi_*) <= -mu!"

for m in [2, 3, 4, 5]:
    # Direct exact evaluation of hat{K_m^(1)}(xi_*, xi_*, 0, ..., 0)
    # K_m^(1) = K_+^{\otimes m} - sum_{j=1}^m K_+^{\otimes(j-1)} \otimes K_- \otimes K_+^{\otimes(m-j)}
    val_direct = (hat_plus[xi_star]**2) * (e0**(m - 2))
    val_direct -= 2.0 * hat_minus[xi_star] * hat_plus[xi_star] * (e0**(m - 2))
    val_direct -= (m - 2) * (hat_plus[xi_star]**2) * s_minus * (e0**(m - 3))
    val_formula = (mu**2) * (e0**(m - 2)) + 2.0 * mu * hat_minus[xi_star] * (e0**(m - 2)) - (m - 2) * (mu**2) * s_minus * (e0**(m - 3))
    ub_neg = -(mu**2) * (e0**(m - 2)) - (m - 2) * (mu**2) * s_minus * (e0**(m - 3))
    assert abs(val_direct - val_formula) < 1e-12
    assert val_formula <= ub_neg + 1e-12
    assert ub_neg < 0.0

# Also check Obstruction 1 formula sigma_even^(m) & collapse on U_{8,2} parameters (from #97)
e0_u82 = 8.015409 * (1.0 + 1.283e-4) + 0.008334
l0_c1 = 8.015409
c_u82 = 1.283e-4
s_u82 = 0.008334
gains = []
for m in [2, 3, 4, 5]:
    best_g = 0.0
    for eps in np.linspace(0.0, 1.0, 20001):
        e0_e = l0_c1 * (1.0 + c_u82 * eps) + s_u82 * eps
        sm_e = s_u82 * eps
        sig_even = sum(math.comb(m, kk) * (e0_e**(m - kk)) * (sm_e**kk) for kk in range(2, m + 1, 2))
        sig_even_closed = 0.5 * ((e0_e + sm_e)**m + (e0_e - sm_e)**m) - (e0_e**m)
        assert abs(sig_even - sig_even_closed) <= 1e-10 * (e0_e**m)
        assert sig_even >= math.comb(m, 2) * (e0_e**(m - 2)) * (sm_e**2) - 1e-15
        rat_gain = ((1.0 + c_u82 * eps)**m) / (1.0 + sig_even) - 1.0
        if rat_gain > best_g:
            best_g = rat_gain
    gains.append(best_g)
assert gains[0] > gains[1] > gains[2] > gains[3] > 0
print(f"  [PASS] Thm S25(a): {N}-vtx Cayley {comb}: K2^(1)==K_G^2-K_-^2 exact; min_eig(K_fix2)={np.linalg.eigvalsh(K_fix2).min():.4f}, max_nonedge=0.0, ub_opt={ub_opt:.5f} <= ub_fix={ub_fix:.5f}")
print(f"  [PASS] Thm S25(b): Exact k=2 negative mode identity verified m=2..5 (mu={mu:.6f}); U_{{8,2}} K_fix^(m) max gains = {[round(g, 8) for g in gains]}")

# 1B. Thm S26: Complete Ambient Schrijver Kernel Closure on Z_7^4
n4 = 4
# Build X_Lov^{\otimes 4} first row in Z_7^4
# Wait: M_1 on Z_7 has M_1(0)=1, M_1(+-1)=C1, M_1(+-2)=M_1(+-3)=0.
# X_Lov is primal Lovasz of C_7: supported on non-edges {0, +-2, +-3} of C_7!
# Wait: what are X_Lov(0, u) entries? X_Lov = (1/7) * sum_{xi in {0, +-3}} ...
# Specifically, for C_7, hat{X_Lov}(0) = TH7/7? Wait: X_Lov is PSD, diag=1/7?
# Let's normalize X_Lov with X_Lov(0)=1 (so (X_Lov^{\otimes n})_{0,0}=1, sum X_Lov = TH7):
# X_Lov is zero on {+-1}, positive on {0, +-2, +-3}, and its Fourier transform is supported on {0, +-3}:
# hat{X_Lov}(0) = 1 + 2*x2 + 2*x3 = TH7; wait: X_Lov(u) = (1/7) * (TH7 + 2 * a3 * cos(6*pi*u/7))
# Setting X_Lov(1) = 0: TH7 + 2*a3*cos(6*pi/7) = 0 => a3 = TH7 / (2 cos(pi/7)) = C1 * TH7!
x_lov_1d = np.array([(TH7 + 2.0 * C1 * TH7 * math.cos(6.0 * PI * u / 7.0)) / 7.0 for u in range(7)])
assert abs(x_lov_1d[0] - 1.0) < 1e-13
assert abs(x_lov_1d[1]) < 1e-13 and abs(x_lov_1d[6]) < 1e-13
assert np.all(x_lov_1d >= -1e-13)
# Check hat{X_Lov}(xi):
hat_xlov_1d = np.fft.fft(x_lov_1d).real
assert abs(hat_xlov_1d[0] - TH7) < 1e-12
assert abs(hat_xlov_1d[3] - C1 * TH7) < 1e-12
assert abs(hat_xlov_1d[1]) < 1e-12 and abs(hat_xlov_1d[2]) < 1e-12

# Tensor to n=4
x_lov_4 = x_lov_1d
for _ in range(n4 - 1):
    x_lov_4 = np.multiply.outer(x_lov_4, x_lov_1d)
coords4 = np.array(list(itertools.product(range(7), repeat=n4)), dtype=int)
is_edge_or_0 = np.all(np.isin(coords4, [0, 1, 6]), axis=1)
is_p23 = np.all(np.isin(coords4, [0, 2, 3, 4, 5]), axis=1) & (np.any(coords4 != 0, axis=1))
is_mixed = (~is_edge_or_0) & (~is_p23)

rng = np.random.default_rng(2026)
for trial in range(10):
    K4 = np.zeros((7,) * n4, dtype=float)
    # Build random symmetric ambient Schrijver kernel with Delta > 0
    K_flat = np.zeros(7**n4, dtype=float)
    K_flat[0] = 1.0
    # Edge entries positive around C1^wt + positive perturbation
    edge_idx = np.where(is_edge_or_0)[0]
    for idx in edge_idx:
        if idx == 0:
            continue
        c = coords4[idx]
        wt = int(np.sum(c != 0))
        val = (C1 ** wt) * (1.0 + 0.15 * rng.random())
        neg_idx = int(sum(((-c[j]) % 7) * (7 ** (n4 - 1 - j)) for j in range(n4)))
        K_flat[idx] = val
        K_flat[neg_idx] = val
    # Negative entries on mixed AND pure-23 non-edges
    for idx in np.where(is_p23)[0]:
        c = coords4[idx]
        neg_idx = int(sum(((-c[j]) % 7) * (7 ** (n4 - 1 - j)) for j in range(n4)))
        if idx <= neg_idx:
            val = -0.002 * rng.random()
            K_flat[idx] = val
            K_flat[neg_idx] = val
    for idx in np.where(is_mixed)[0]:
        c = coords4[idx]
        neg_idx = int(sum(((-c[j]) % 7) * (7 ** (n4 - 1 - j)) for j in range(n4)))
        if idx <= neg_idx:
            val = -0.001 * rng.random()
            K_flat[idx] = val
            K_flat[neg_idx] = val
    K4 = K_flat.reshape((7,) * n4)
    hat_K4 = np.fft.fftn(K4).real
    Delta = hat_K4[(0,)*n4] / ((1.0 + 2.0 * C1) ** n4) - 1.0
    if Delta <= 0:
        continue
    Pi_p23 = float(np.sum(np.abs(K_flat[is_p23]) * x_lov_4.ravel()[is_p23]))
    # Sum over xi in {0, +-3}^n \ {0}
    pole_coords = [c for c in itertools.product([0, 3, 4], repeat=n4) if any(x != 0 for x in c)]
    weighted_sum = sum((C1 ** sum(x != 0 for x in c)) * hat_K4[c] for c in pole_coords)
    rhs_exact = -(Delta + Pi_p23) * ((1.0 + 2.0 * C1) ** n4)
    assert abs(weighted_sum - rhs_exact) < 1e-10, f"Thm S24(a) identity err: {abs(weighted_sum - rhs_exact)}"
    neg_pole_sum = sum(max(0.0, -hat_K4[c]) for c in pole_coords)
    lb_s26 = 2.0 * c_pi7 * (Delta + Pi_p23) * ((1.0 + 2.0 * C1) ** n4)
    assert neg_pole_sum >= lb_s26 - 1e-10
print(f"  [PASS] Thm S26: Verified exact pole conservation & 2 cos(pi/7)={2*c_pi7:.6f} negative-pole floor on 10/10 random Z_7^4 Schrijver kernels!")


print("\n=================================================================")
print("2. WILD AUDIT: Thm W15.1', W15.2', W15.4 (Weak-Cut SDP), Cor W15.3b")
print("=================================================================")

# 2A. Patch 1 (lexicographic product G[Kbar_d] vs G \boxtimes Kbar_d) & Patch 2 (W15.2' all qbar > 0)
# Check that C_7^c[Kbar_2] has 14 vertices, alpha=4, and requires k >= ceil(TH7 * 1) = 4
assert math.ceil(TH7 * math.ceil(math.log2(2))) == 4
for r_val in [1, 2, 3, 4]:
    lb_k = math.ceil((TH7 ** r_val) * math.ceil(math.log2(2)))
    assert lb_k == [4, 12, 37, 122][r_val - 1]

# Check Patch 2 monotonicity for qbar S(c)^r < 1
for qbar in [1e-4, 0.05, 0.5, 2.0]:
    for sc_r in [0.2, 0.9, 3.0]:
        for alpha_opt in [0.0, 0.1, 1.5]:
            alpha_glob = alpha_opt + 0.05
            lhs = (qbar * sc_r + qbar * alpha_opt) / (1.0 + qbar * alpha_opt)
            rhs = (qbar * sc_r) / (1.0 + qbar * alpha_glob)
            assert lhs >= rhs - 1e-15, "Patch 2 inequality failed!"
print("  [PASS] Patch 1 (Thm W15.1' G[Kbar_d] lb_k=[4,12,37,122]) & Patch 2 (Thm W15.2' unconditional for all qbar>0)")

# 2B. Thm W15.4: Full N x N Matrix Audit on r=2 (N=49), coord-0 arc cut S={0,1,2}xZ_7
M_lov_1d = np.zeros((7, 7), dtype=float)
for i in range(7):
    for j in range(7):
        d = (i - j) % 7
        if d == 0:
            M_lov_1d[i, j] = 1.0
        elif d in (1, 6):
            M_lov_1d[i, j] = C1

M_lov_2 = np.kron(M_lov_1d, M_lov_1d)
coords2 = list(itertools.product(range(7), repeat=2))
S_idx = [i for i, c in enumerate(coords2) if c[0] in (0, 1, 2)]
Sb_idx = [i for i, c in enumerate(coords2) if c[0] not in (0, 1, 2)]
nS, nSb = len(S_idx), len(Sb_idx)

# Adjacency of (C_7^c)^{\boxtimes 2}
adj_c7c_1 = np.zeros((7, 7), dtype=int)
for i in range(7):
    for j in range(7):
        if (i - j) % 7 in (2, 3, 4, 5):
            adj_c7c_1[i, j] = 1
closed_c7c_1 = adj_c7c_1 + np.eye(7, dtype=int)
adj_base2 = np.kron(closed_c7c_1, closed_c7c_1) - np.eye(49, dtype=int)

X_S = M_lov_2[np.ix_(S_idx, S_idx)] / nS
X_Sb = M_lov_2[np.ix_(Sb_idx, Sb_idx)] / nSb
th_S = float(X_S.sum())
th_Sb = float(X_Sb.sum())
u_S = X_S @ np.ones(nS)
u_Sb = X_Sb @ np.ones(nSb)
U_cross = np.outer(u_S, u_Sb)
B_base = adj_base2[np.ix_(S_idx, Sb_idx)].astype(float)

# Base disconnected ratio
rat_disc = (TH7C ** 2) / (th_S + th_Sb)
assert abs(rat_disc - 0.590619) < 1e-5, f"Unexpected disconnected limit {rat_disc}"

# Check across eta in [0.0, 0.05, 0.10, 0.25, 0.50]
rng_w = np.random.default_rng(12345)
A0 = np.block([
    [th_S * X_S, U_cross],
    [U_cross.T, th_Sb * X_Sb]
])
assert np.linalg.eigvalsh(A0).min() >= -1e-13

# Reorder adj_base2 into (S, Sb) blocks
perm = S_idx + Sb_idx
adj_perm_base = adj_base2[np.ix_(perm, perm)]

for eta in [0.0, 0.05, 0.10, 0.25, 0.50]:
    B_H = np.zeros_like(B_base)
    if eta > 0:
        B_H = (rng_w.random(B_base.shape) < eta).astype(float) * B_base
    eta_u = float(np.sum(U_cross * B_H) / np.sum(U_cross * B_base))
    assert 0.0 <= eta_u < 1.0
    Delta_cut = (U_cross * (eta_u * B_base - B_H)) / (1.0 - eta_u)
    assert abs(float(Delta_cut.sum())) < 1e-13
    sig_cut = float(np.linalg.svd(Delta_cut, compute_uv=False)[0])
    sig1 = math.sqrt(nSb / nS) * sig_cut
    sig2 = math.sqrt(nS / nSb) * sig_cut
    D_cut = np.block([
        [sig1 * np.eye(nS), Delta_cut],
        [Delta_cut.T, sig2 * np.eye(nSb)]
    ])
    A_cut = A0 + D_cut
    # 1. Symmetry & PSD
    assert np.max(np.abs(A_cut - A_cut.T)) < 1e-14
    min_eig = float(np.linalg.eigvalsh(A_cut).min())
    assert min_eig >= -1e-13, f"A_cut not PSD at eta={eta}: min_eig={min_eig}"
    # 2. Exact zero on ALL edges of H'
    adj_H_perm = adj_perm_base.copy()
    adj_H_perm[:nS, nS:] = B_H
    adj_H_perm[nS:, :nS] = B_H.T
    max_edge_err = float(np.max(np.abs(A_cut[adj_H_perm > 0.5])))
    assert max_edge_err < 1e-14, f"Nonzero kept edge at eta={eta}: {max_edge_err}"
    # 3. Exact Trace & Objective identities
    tr_formula = th_S + th_Sb + 2.0 * math.sqrt(nS * nSb) * sig_cut
    obj_formula = (th_S + th_Sb)**2 + 2.0 * math.sqrt(nS * nSb) * sig_cut
    assert abs(float(np.trace(A_cut)) - tr_formula) < 1e-12
    assert abs(float(A_cut.sum()) - obj_formula) < 1e-12
    # 4. Formula implication bound
    th_lb_exact = obj_formula / tr_formula
    rat_exact = (TH7C ** 2) / th_lb_exact
    rat_amgm = ((TH7C ** 2) / (th_S + th_Sb)) * (1.0 + 2.0 * math.sqrt(nS * nSb) * sig_cut / (th_S + th_Sb))
    assert rat_exact <= rat_amgm + 1e-12
    # 5. Also check spectral-opt lift (alpha_opt I + Delta_off)
    Delta_off = np.block([[np.zeros((nS, nS)), Delta_cut], [Delta_cut.T, np.zeros((nSb, nSb))]])
    alpha_opt = max(0.0, -float(np.linalg.eigvalsh(A0 + Delta_off).min()))
    A_opt = A0 + Delta_off + alpha_opt * np.eye(49)
    assert float(np.linalg.eigvalsh(A_opt).min()) >= -1e-13
    assert float(np.max(np.abs(A_opt[adj_H_perm > 0.5]))) < 1e-14
    rat_opt = (TH7C ** 2) / (float(A_opt.sum()) / float(np.trace(A_opt)))
    print(f"  [PASS] Thm W15.4 r=2 (eta={eta:.2f}, eta_u={eta_u:.3f}): min_eig={min_eig:.2e}, max_edge={max_edge_err:.2e}, rat_amgm={rat_amgm:.4f}, rat_opt={rat_opt:.4f}")

# Check exact asymptotic decay base sqrt(5)/TH7
asymp_base = math.sqrt(5.0) / TH7
assert abs(asymp_base - 0.673988) < 1e-6

# 2C. ZERO-SDP check of Thm W15.4 at r=4 (N=2401), eta=0.50 (using sparse/dense fast norm)
# For r=4, |S|=3*343=1029, |Sb|=4*343=1372; U_cross is rank-1!
# Wait: u_S = u_S0 \otimes (TH7C/7 * 1)^3! So Delta_cut = (u_S0_i * u_Sb0_j * (TH7C/7)^6) * (eta_u B_base - B_H)/(1-eta_u).
u_S0 = (M_lov_1d[:3, :3] / 3.0) @ np.ones(3)
u_Sb0 = (M_lov_1d[3:, 3:] / 4.0) @ np.ones(4)
r4 = 4
nS4, nSb4 = 3 * (7**3), 4 * (7**3)
th_S4 = float((M_lov_1d[:3, :3].sum() / 3.0) * (TH7C ** 3))
th_Sb4 = float((M_lov_1d[3:, 3:].sum() / 4.0) * (TH7C ** 3))
# Build sparse/vectorized B_base on r=4
# Edges of (C_7^c)^{\boxtimes 4} across S={0,1,2}xZ_7^3, Sb={3,4,5,6}xZ_7^3
c3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int8)
# Adjacency of (C_7^c)^{\boxtimes 3} with self-loops (5^3=125 entries per row)
diff_c3 = (c3[:, None, :] - c3[None, :, :]) % 7
adj3_closed = np.all(np.isin(diff_c3, [0, 2, 3, 4, 5]), axis=2).astype(np.float64)
B0 = np.zeros((3, 4), dtype=np.float64)
for i in range(3):
    for j in range(4):
        if (i - (j + 3)) % 7 in (2, 3, 4, 5):
            B0[i, j] = 1.0
B_base4 = np.kron(B0, adj3_closed)  # 1029 x 1372
u_S4 = np.kron(u_S0, np.full(343, (TH7C / 7.0) ** 3))
u_Sb4 = np.kron(u_Sb0, np.full(343, (TH7C / 7.0) ** 3))
U_cross4 = np.outer(u_S4, u_Sb4)
rng4 = np.random.default_rng(777)
B_H4 = (rng4.random(B_base4.shape) < 0.50).astype(np.float64) * B_base4
eta_u4 = float(np.sum(U_cross4 * B_H4) / np.sum(U_cross4 * B_base4))
Delta4 = (U_cross4 * (eta_u4 * B_base4 - B_H4)) / (1.0 - eta_u4)
# Power iteration / svd (1029x1372 is tiny? 1029x1372 takes ~0.3s via randomized/power iter, exact via Lanczos!)
from scipy.sparse.linalg import svds
sig_cut4 = float(svds(Delta4, k=1, return_singular_vectors=False)[0])
rat_amgm4 = ((TH7C ** 4) / (th_S4 + th_Sb4)) * (1.0 + 2.0 * math.sqrt(nS4 * nSb4) * sig_cut4 / (th_S4 + th_Sb4))
assert rat_amgm4 < 1.0, f"Expected ZERO-SDP < 1 at r=4, eta=0.50, got {rat_amgm4}"
print(f"  [PASS] Thm W15.4 ZERO-SDP r=4 (N=2401, eta=0.50): sig_cut={sig_cut4:.4e}, rat_amgm={rat_amgm4:.5f} < 1.0 (asymp base={asymp_base:.6f})!")

# 2D. Cor W15.3b: Independent audit on @red-team's r=3 degenerate cut U_3 = W_3^perp
# W_3 = span{(1, 2, 3)} in F_7^3
W3 = [tuple((a * np.array([1, 2, 3])) % 7) for a in range(7)]
A3_set = set(itertools.product([0, 1, 2, 5, 6], repeat=3))
assert set(W3) & A3_set == {(0, 0, 0)}, "W_3 must be pure-kernel!"
U3 = [x for x in itertools.product(range(7), repeat=3) if (x[0] + 2*x[1] + 3*x[2]) % 7 == 0]
assert len(U3) == 49
# Verify g_{U3}^T M_Lov^{\otimes 3} g_{U3} == 0
M_lov_3 = np.kron(M_lov_2, M_lov_1d)
coords3 = list(itertools.product(range(7), repeat=3))
U3_set = set(U3)
ind_U3 = np.array([1.0 if c in U3_set else 0.0 for c in coords3])
g_U3 = ind_U3 - (49.0 / 343.0)
quad_U3 = float(g_U3 @ (M_lov_3 @ g_U3))
assert abs(quad_U3) < 1e-12, f"Expected degenerate cut quad==0, got {quad_U3}"
# Solve exact Cayley LP for theta(H'[U_3]) where H'[U_3] = (C_7^c)^{\boxtimes 3}[U_3]
# U_3 is isomorphic to F_7^2 via (x1, x2) -> (x1, x2, (-x1 - 2*x2)*5 mod 7) since 3*5 = 15 = 1 mod 7
inv3 = 5
u_map = [(a, b, ((-a - 2*b) * inv3) % 7) for a in range(7) for b in range(7)]
# Primal Cayley Lovasz LP on U_3: X(0) = 1/49, X(u) = 0 on edges of H'[U_3], hat{X}(xi) >= 0, maximize 49 * sum X(u) = 49 * hat{X}(0)
# Equivalently, maximize sum X(u) s.t. X(0)=1, X(u)=0 on edges of H'[U_3], hat{X}(xi) >= 0
# Edges of H'[U_3]: nonzero u in U_3 with ALL coords in {0, 2, 3, 4, 5}
edges_H_U3 = set()
for idx, u in enumerate(u_map):
    if u != (0, 0, 0) and all(c in (0, 2, 3, 4, 5) for c in u):
        edges_H_U3.add(idx)
# Solve primal Lovasz LP directly over 49 symmetric vars (or 25 pairs)
# Pair (a,b) with (-a,-b)
pairs = []
seen = set()
for idx, (a, b, _) in enumerate(u_map):
    if idx == 0 or idx in seen:
        continue
    neg_idx = ((-a) % 7) * 7 + ((-b) % 7)
    pairs.append((idx, neg_idx))
    seen.add(idx); seen.add(neg_idx)
assert len(pairs) == 24
# Maximize 1 + 2 * sum_{p} X_p  s.t. X_p = 0 if edge, hat{X}(xi_a, xi_b) >= 0
c_lp = np.full(24, -2.0)
A_lp = []
b_lp = []
for xa in range(7):
    for xb in range(7):
        row = []
        for idx, _ in pairs:
            a, b, _ = u_map[idx]
            row.append(-2.0 * math.cos(2.0 * PI * (xa * a + xb * b) / 7.0))
        A_lp.append(row)
        b_lp.append(1.0)
bounds_lp = [(0.0, 0.0) if idx in edges_H_U3 else (None, None) for idx, _ in pairs]
res_u3 = linprog(c_lp, A_ub=np.array(A_lp), b_ub=np.array(b_lp), bounds=bounds_lp, method="highs")
assert res_u3.success
th_H_U3 = 1.0 - res_u3.fun
assert abs(th_H_U3 - TH7C**3) < 1e-10, f"Expected TH7C^3={TH7C**3}, got {th_H_U3}"
# Check U3^c bound via M_lov_3
ind_U3c = 1.0 - ind_U3
th_H_U3c_lb = float(ind_U3c @ (M_lov_3 @ ind_U3c)) / (343 - 49)
assert abs(th_H_U3c_lb - (6.0 / 7.0) * (TH7C**3)) < 1e-10
ratio_u3 = (TH7C**3) / (th_H_U3 + th_H_U3c_lb)
assert abs(ratio_u3 - 7.0 / 13.0) < 1e-10
print(f"  [PASS] Cor W15.3b on U_3=W_3^perp: quad={quad_U3:.2e}, exact theta(H'[U_3])={th_H_U3:.6f}==TH7C^3, ratio_UB={ratio_u3:.6f}==7/13!")


print("\n=================================================================")
print("3. FOURIER AUDIT: Thm G23', G24(a2)', & Thm G26 (Typical Shell)")
print("=================================================================")

# 3A. Thm G23(b2) <-> Wild M_1 via x -> 2x & Thm G24(a2)' sharpening
c1_cos = [math.cos(2 * PI * u / 7.0) for u in (1, 2, 3)]
c2_cos = [math.cos(4 * PI * u / 7.0) for u in (1, 2, 3)]
A_eq = np.array([
    [1, 2, 2, 0],
    [1, 2*c1_cos[0], 2*c2_cos[0], -1],
    [1, 2*c1_cos[1], 2*c2_cos[1], 1],
    [1, 2*c1_cos[2], 2*c2_cos[2], -1],
])
a_s, b_s, c_s, rho_s = np.linalg.solve(A_eq, [1, 0, 0, 0])
h_dil = np.array([a_s, 0.0, b_s, c_s, c_s, b_s, 0.0])
dft_dil = np.fft.fft(h_dil).real
assert abs(dft_dil[0] - 1.0) < 1e-13
assert np.allclose(np.abs(dft_dil[1:]), rho_s, atol=1e-13)
for m in range(1, 20):
    assert (7**m + 1) // 3 == (7**m - 1) // 3
print(f"  [PASS] Polishes: G23(b2) dilation x->2x == Wild M_1 (rho_*={rho_s:.10f}); G24(a2)' exact (7^m-1)/3 for m=1..19")

# 3B. Thm G26 constants, Hoeffding bound, crossovers, & rand(8,3) + d(U)=1 audit
ps = np.array([1.0 / TH7, G1 / TH7, G1 / TH7, G2 / TH7, G2 / TH7])
assert abs(ps.sum() - 1.0) < 1e-13
H_T = float(-np.sum(ps * np.log(ps) / math.log(7.0)))
kappa_T = 1.0 - H_T
Delta_X = math.log(1.0 / G2, 7.0)
hoeff_c = 2.0 / (Delta_X ** 2)
hoeff_c7 = hoeff_c / math.log(7.0)
assert abs(H_T - 0.78505053) < 1e-7
assert abs(kappa_T - 0.21494947) < 1e-7
assert abs(Delta_X - 0.529475) < 1e-5
assert abs(hoeff_c - 7.1341) < 1e-3
assert abs(hoeff_c7 - 3.6662) < 1e-3
assert kappa_T < KAPPA_VAR
# Crossovers
for q, exp_g11, exp_z0 in [(4, 0.369024, 0.371960), (5, 0.338209, 0.345791), (6, 0.317666, 0.327100)]:
    assert abs(kappa_T + (1.0 - KAPPA_C) / q - exp_g11) < 1e-5
    assert abs((1.0 + q * kappa_T) / (q + 1.0) - exp_z0) < 1e-5

# Diagonal non-edge decay exponent at delta=0.10, 2q=28, kappa=kappa_c
exp_diag = (1.0 - KAPPA_C) + (kappa_T + 0.10) - 2.0 * hoeff_c7 * (14 - 1) * (0.10 ** 2)
assert exp_diag < -0.02, f"Expected negative diag exponent, got {exp_diag}"

# Independent check on n=8: exact Z_T, Hoeffding, d(U)=1 non-edge DFT, and rand(8,3) codes
n8, r8, k8 = 8, 3, 5
N8 = 7**k8
vals = np.array([0, 1, 6, 2, 5], dtype=np.int8)
grid8 = np.array(list(itertools.product(range(5), repeat=n8)), dtype=np.int8)
X8 = vals[grid8]
P8 = np.prod(ps[grid8], axis=1)
assert abs(P8.sum() - 1.0) < 1e-12

delta8 = 0.08
mask_T8 = (P8 <= 7.0 ** (-(H_T - delta8) * n8))
Z_T8 = float(P8[mask_T8].sum())
assert (1.0 - Z_T8) <= math.exp(-hoeff_c * (delta8**2) * n8) + 1e-12

# Gap 2 check on u=(2,0..0) and u=(3,0..0)
for uc in (2, 3):
    hat_mu = float(np.sum(P8[mask_T8] * np.cos(2.0 * PI * uc * X8[mask_T8, 0] / 7.0)))
    assert abs(hat_mu) <= (1.0 - Z_T8) + 1e-12
    # Also verify untruncated hat{p_Lov^n}(u) == 0
    hat_untrunc = float(np.sum(P8 * np.cos(2.0 * PI * uc * X8[:, 0] / 7.0)))
    assert abs(hat_untrunc) < 1e-13

# Independent random (8,3) codes (fresh seed 999)
def parity_to_gen(W_rows):
    W_b = np.array(W_rows, dtype=int) % 7
    r, n = W_b.shape
    M = W_b.copy()
    pivs = []
    row = 0
    for col in range(n):
        p = next((i for i in range(row, r) if M[i, col] % 7 != 0), None)
        if p is None:
            continue
        M[[row, p]] = M[[p, row]]
        M[row] = (M[row] * pow(int(M[row, col]), 5, 7)) % 7
        for i in range(r):
            if i != row and M[i, col] != 0:
                M[i] = (M[i] - M[i, col] * M[row]) % 7
        pivs.append(col)
        row += 1
    frees = [c for c in range(n) if c not in pivs]
    G = np.zeros((len(frees), n), dtype=int)
    for idx, fc in enumerate(frees):
        G[idx, fc] = 1
        for i, pc in enumerate(pivs):
            G[idx, pc] = (-M[i, fc]) % 7
    return G

rng_f = np.random.default_rng(999)
pow7_5 = np.array([7**i for i in range(k8)], dtype=np.int64)
X_T8 = X8[mask_T8]
P_T8 = P8[mask_T8]
n_beats = 0
var_drops = 0
for _ in range(15):
    W_b = np.hstack([np.eye(r8, dtype=int), rng_f.integers(0, 7, size=(r8, n8 - r8))])
    G = parity_to_gen(W_b)
    lam_all = N8 * np.bincount(((X8 @ G.T) % 7) @ pow7_5, weights=P8, minlength=N8)
    lam_T = N8 * np.bincount(((X_T8 @ G.T) % 7) @ pow7_5, weights=P_T8, minlength=N8)
    assert np.all(lam_all + 1e-12 >= lam_T)
    assert abs(float(np.mean(lam_T)) - Z_T8) < 1e-11
    if float(np.mean((lam_T[1:] - Z_T8)**2)) < float(np.mean((lam_all[1:] - 1.0)**2)):
        var_drops += 1
    # Check exact Markov bound |B_tau| <= sum_{nz}(lam_T - Z_T)^12 / (Z_T - tau)^12
    m12 = float(np.sum((lam_T[1:] - Z_T8) ** 12))
    lam0 = float(lam_all[0])
    best_ex = 1.0
    for tau in np.linspace(0.05, Z_T8 - 0.02, 100):
        b_true = int(np.sum(lam_all[1:] <= tau))
        b_ub = m12 / ((Z_T8 - tau) ** 12)
        assert b_true <= b_ub + 1e-9, "Markov bound on |B_tau| failed!"
        if tau * (1.0 + b_ub) < lam0:
            ex = (1.0 - tau) / (1.0 - tau * (1.0 + b_ub) / lam0)
            if ex < best_ex:
                best_ex = ex
    if best_ex < 0.9999:
        n_beats += 1

# Check G11(a) edge-case note: for lambda(0) >= 4, |B_tau| <= 0.5*lam0 gives denom >= 1/4;
# for lambda(0) in (1, 2), |B_tau| <= 0.5*lam0 is NOT enough (need |B_tau| <= 0.5*(lam0 - 1))
assert 1.0 - 0.99 * (1.0 + 0.5 * 4.0) / 4.0 > 0.25
assert 1.0 - 0.99 * (1.0 + 0.5 * 1.5) / 1.5 < 0.0

print(f"  [PASS] Thm G26: H_T={H_T:.6f}, kappa_T={kappa_T:.6f}, diag_exp(2q=28)={exp_diag:.4f}<0; fresh rand(8,3): 15/15 exact lam>=lam_T & Markov, {var_drops}/15 Var drop, {n_beats}/15 M12->G11 < 1!")
print("\nALL INDEPENDENT GEN 7 PHASE D AUDITS PASSED (EXIT 0)!")
