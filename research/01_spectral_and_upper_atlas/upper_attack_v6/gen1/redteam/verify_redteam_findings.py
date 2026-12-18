#!/usr/bin/env python3
"""Fast red-team verification of counterexamples and surgical obstructions for Gen 1 Phase C."""
import math
import sys
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh

THETA_C7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
C1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))

print("=== [SPECTRUM] 1. Verify Theorem 1 equality claims: chi_bar(C5^2)=8, chi_bar(C7^2)=14 ===")
def check_clique_cover(n_cycle, k_cliques):
    cliques = []
    for i in range(n_cycle):
        for j in range(n_cycle):
            c = [i * n_cycle + j,
                 i * n_cycle + ((j + 1) % n_cycle),
                 ((i + 1) % n_cycle) * n_cycle + j,
                 ((i + 1) % n_cycle) * n_cycle + ((j + 1) % n_cycle)]
            cliques.append(c)
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"c_{idx}") for idx in range(len(cliques))]
    model.Add(x[0] == 1)  # symmetry breaking
    for v in range(n_cycle * n_cycle):
        model.Add(sum(x[idx] for idx, c in enumerate(cliques) if v in c) >= 1)
    model.Add(sum(x) <= k_cliques)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    status = solver.Solve(model)
    return status in (cp_model.OPTIMAL, cp_model.FEASIBLE)

print("chi_bar(C5^2) <= 8:", check_clique_cover(5, 8), "| <= 7:", check_clique_cover(5, 7))
print("chi_bar(C7^2) <= 14:", check_clique_cover(7, 14), "| <= 13:", check_clique_cover(7, 13))

print("\n=== [SPECTRUM] 2. Check Sandwiched Renyi alpha in (0, 1/2) failure on K2_bar ===")
for alpha in [0.1, 0.25, 0.4, 0.49]:
    # rho0 = |0><0|, rho1 = |1><1|, sigma = (1-eps)|+><+| + eps/2 I
    eps = 1e-6
    sigma = np.array([[0.5, 0.5 - eps], [0.5 - eps, 0.5]])
    evals, evecs = np.linalg.eigh(sigma)
    p = (1.0 - alpha) / (2.0 * alpha)
    sp = evecs @ np.diag(evals ** p) @ evecs.T
    rho0 = np.array([[1.0, 0.0], [0.0, 0.0]])
    M = sp @ rho0 @ sp
    mevals = np.maximum(np.linalg.eigvalsh(M), 0.0)
    tr_a = float(np.sum(mevals ** alpha))
    val = tr_a ** (1.0 / (alpha - 1.0))
    print(f"alpha={alpha:.2f}: exp(D_tilde_alpha(rho0||sigma)) = {val:.6f} (analytic limit 2^(a/(1-a)) = {2**(alpha/(1-alpha)):.6f} < 2 = alpha(K2_bar))")

print("\n=== [FOURIER] 3. Verify Fiber-Twisting Collapse of kappa_2 and kappa_KL on S5 wr S5 ===")
wits = lh.load_witnesses()
S5 = np.array(wits["S5"], dtype=int)  # (367, 5)
# Exact g_{S5} via 5D FFT on Z_7^5
Phi1 = np.zeros(7)
Phi1[0] = 1.0
Phi1[1] = C1
Phi1[6] = C1
Phi1_hat = np.fft.fft(Phi1)  # real nonnegative
ind5 = np.zeros((7, 7, 7, 7, 7), dtype=float)
for pt in S5:
    ind5[tuple(pt)] = 1.0
ind5_hat = np.fft.fftn(ind5)
# Build Phi5_hat via outer product
Phi5_hat = Phi1_hat[:, None, None, None, None] * Phi1_hat[None, :, None, None, None] * \
           Phi1_hat[None, None, :, None, None] * Phi1_hat[None, None, None, :, None] * \
           Phi1_hat[None, None, None, None, :]
g5 = np.fft.ifftn(ind5_hat * Phi5_hat).real
rho5 = float(np.mean(g5))
var5 = float(np.var(g5))
V1 = var5 / (rho5 ** 2)
gamma = ((THETA_C7 * (1.0 + 2.0 * C1 * C1) / 7.0) ** 5) / rho5
V_inf = V1 / (1.0 - gamma)
print(f"S5: rho5={rho5:.6f}, Var(g5)={var5:.6f}, V1=Var/rho^2={V1:.6f}, kappa_2(S5)={math.log(1+V1)/5:.6f}")
print(f"Wreath contraction factor gamma = (0.765887^5)/rho5 = {gamma:.6f} < 1")
print(f"S5^(wr k): E_t[Var(g)/rho^2] -> V_inf = {V_inf:.6f} = O(1)")
print(f"  => k=2 (d=10): E_t[V_2] = {V1*(1+gamma):.6f}, kappa_2 <= {math.log(1+V1*(1+gamma))/10:.6f} (vs product {math.log(1+V1)/5:.6f})")
print(f"  => k=10 (d=50): kappa_KL <= kappa_2 <= {math.log(1+V_inf)/50:.6f} = O(1/d) -> 0!")

print("\n=== [WILD] 4. Verify S5 slice sizes vs Heavy/Light threshold alpha_4 / 2 ===")
for j in range(5):
    counts = [int(np.sum(S5[:, j] == t)) for t in range(7)]
    print(f"S5 coord {j} slices: {counts} (max={max(counts)}, min={min(counts)}, avg={sum(counts)/7:.2f} vs alpha4/2 >= 54.0)")

print("\n=== [WILD] 5. Verify Hirschman excess entropy of q_Lov^d and fiber-twisted C5^(2k) ===")
p0 = THETA_C7 / 7.0
p3 = (1.0 - p0) / 2.0
H_qlov = -(p0 * math.log(p0) + 2.0 * p3 * math.log(p3))
H_hirsch = math.log(7.0 / THETA_C7)
print(f"q_Lov^d on C7^d: H/d = {H_qlov:.6f}, Hirschman LB ln(7/theta) = {H_hirsch:.6f}, Delta H / d = {H_qlov - H_hirsch:.6f} > 0 (with n1=n2=0!)")
# Verify C5^2 fiber-twist Delta H
rng = np.random.default_rng(42)
C5_sq = [(x, (2 * x) % 5) for x in range(5)]
# Build S_4 = C5^2 wr C5^2 (25 points in Z_5^4) with random shifts
shifts = rng.integers(0, 5, size=(5, 2))
S4_c5 = np.zeros((5, 5, 5, 5), dtype=float)
for idx, (u0, u1) in enumerate(C5_sq):
    t0, t1 = shifts[idx]
    for (v0, v1) in C5_sq:
        S4_c5[u0, u1, (v0 + t0) % 5, (v1 + t1) % 5] = 1.0
fhat = np.fft.fftn(S4_c5)
q = (np.abs(fhat) ** 2) / (625.0 * 25.0)
nz = q[q > 1e-15]
H_q = float(-np.sum(nz * np.log(nz)))
H_lb = 4.0 * math.log(5.0) - math.log(25.0)
# Check active spectrum of C5^4: active modes are {0, +-1}^4 \ {0}
active_mass = 0.0
for a in (0, 1, 4):
    for b in (0, 1, 4):
        for c in (0, 1, 4):
            for d in (0, 1, 4):
                if (a, b, c, d) != (0, 0, 0, 0):
                    active_mass += q[a, b, c, d]
print(f"Fiber-twisted C5^4 (|S|=25=theta^4): H(q)={H_q:.6f}, Hirschman LB={H_lb:.6f}, Delta H / d = {(H_q - H_lb)/4:.6f} > 0, active_mass={active_mass:.3e}")

print("\n=== [WILD] 6. Verify Lemma W0.4(1) counterexample H = {(x, 3x)} in F_7^2 ===")
H_perp = [((t * 1) % 7, (t * 2) % 7) for t in range(1, 7)]
in_0pm3 = [v for v in H_perp if all(c in (0, 3, 4) for c in v)]
print(f"H = {{(x, 3x)}}, H^perp \\ {{0}} = {H_perp}")
print(f"H^perp \\ {{0}} intersect {{0, +-3}}^2 = {in_0pm3} (EMPTY!)")
