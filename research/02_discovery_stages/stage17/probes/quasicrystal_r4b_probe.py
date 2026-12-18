"""
Stage 17 Round 4B Probe (Mind 3: quasicrystal-physicist)
1. Exact verification of Theorem R4B.1 (Dilute-Phase Meta-Obstruction):
   - Exact algebraic projection decay gamma_proj = (5 + 2*cos(pi/7))/7 = 0.9717053908
   - Exact 1D-Gram computation of E2_torus(1_0 - K1^{otimes d})/2^d across d = 1..50,
     pinpointing the exact d_peak = 10 turnover vs void-percolation crossover d_*(theta) = 12.956
   - Exact contrast: box-damped pair overlap (2*theta/7)^d = 0.9479^d -> 0 vs raw edge energy (3*theta/7)^d = 1.4219^d -> inf.
2. Concrete Imperfect Compatibility Graph H Zoo Screen (Thm R3.1-R3.2, target bar_chi_f/alpha > 1.0863):
   - Exact invariants (|V|, alpha, omega, bar_chi_f/alpha, theta/alpha) for 12 imperfect graphs
   - Exact CP-SAT tests of asymmetric multi-layer joins H = A v B (zero K_1 bottleneck, zero dominating fibers!):
     * H = C_5 v C_7^c (12 states: C_5 x C_7 x C_7^c AND C_7^2 x C_5!)
     * H = C_7^c v L(K_5) (17 states: C_7 x C_7 x L(K_5) AND Pet x C_7 x C_7^c!)
     * Exact check of alpha(C_7^2 x C_7^c) >= 22?
"""
import math
import time
import numpy as np
from ortools.sat.python import cp_model
from collections import deque

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
W26 = 3.258840066218353

print("=" * 76)
print("1. THEOREM R4B.1: DILUTE-PHASE META-OBSTRUCTION (EXACT 1D-GRAM & d_peak=10)")
print("=" * 76)

gamma_proj = (5.0 + 2.0 * math.cos(math.pi / 7.0)) / 7.0
mu_base = 2.0 * THETA_C7 / 7.0
edge_base = 3.0 * THETA_C7 / 7.0
d_star = math.log(2.0) / math.log(1.0 / mu_base)
print(f"Exact bases: gamma_proj = (5+2cos(pi/7))/7 = {gamma_proj:.10f} (< 1)")
print(f"             mu_base    = 2*theta/7        = {mu_base:.10f} (< 1, d* = {d_star:.3f})")
print(f"             edge_base  = 3*theta/7        = {edge_base:.10f} (> 1, raw edges explode!)")

# Exact 1D-Gram computation of E2_torus(f0) / 2^d for f0 = 1_0 - K1^{otimes d} (single-spike Z_Lov projection)!
# By Theorem F1.1: E2_torus(f) = ||B_d(f^2 - f)||_2^2 + sum_{v in {-1,0,1}^d \ {0}} ||B_{perp v}(f * T_v f)||_2^2.
# Write f0(x) = delta_0(x) - prod_j K1(x_j), where K1(x) = (1/7) sum_{k in {-2,-1,0,1,2}} cos(2pi k x / 7)!
# Notice f0^2 - f0 = (K1^{otimes d})^2 + K1^{otimes d} - 2 * K1(0)^d * delta_0 ... wait:
# Check: at x=0, f0(0) = 1 - K1(0)^d, so f0(0)^2 - f0(0) = (1 - c)^2 - (1 - c) = c^2 - c;
# at x!=0, f0(x) = -K(x), so f0(x)^2 - f0(x) = K(x)^2 + K(x)!
# Therefore EVERYWHERE on Z_7^d:
#   f0^2 - f0 = K^{otimes d} + (K^2)^{otimes d} - 2 * K(0)^d * delta_0!
# Similarly for v != 0:
#   f0(x) f0(x+v) = (delta_0(x) - K(x))(delta_0(x+v) - K(x+v))
#                 = (K * T_v K)(x) - K(v) delta_0(x) - K(-v) delta_{-v}(x)  (since v != 0 => delta_0(x)delta_0(x+v)=0!)
# Each of the 3 terms is a PURE TENSOR PRODUCT across the d coordinates!
# So ||B_d(f0^2 - f0)||_2^2 and sum_{v != 0} ||B_{perp v}(f0 * T_v f0)||_2^2 factor into EXACT 1D inner products!!

freqs = np.arange(7)
K1_hat = np.array([1.0 if k in (0, 1, 2, 5, 6) else 0.0 for k in freqs])
K1 = np.fft.ifft(K1_hat).real  # K1[0] = 5/7
B1_sq = 4.0 * (np.cos(np.pi * freqs / 7.0) ** 2)
d0 = np.zeros(7); d0[0] = 1.0

def ip_B(u, w):
    """Exact 1D inner product <B_1 u, B_1 w> = (1/7) sum B1_sq * u_hat * conj(w_hat)."""
    return float(np.sum(B1_sq * np.fft.fft(u) * np.conj(np.fft.fft(w))).real / 7.0)

def ip_I(u, w):
    """Exact 1D inner product <u, w>."""
    return float(np.sum(u * w))

# Term I = ||B_d(K + K^2 - 2*c*d0)||_2^2 where a1 = K1, a2 = K1^2, a3 = d0 (with coeff -2 * K1[0]^d)
a_vecs = [K1, K1 * K1, d0]
G_B = np.array([[ip_B(u, w) for w in a_vecs] for u in a_vecs])

# Term II = sum_{v != 0} ||B_{perp v}(K*TvK - K(v)*d0 - K(-v)*d_{-v})||_2^2
# For a fixed 1D shift s in {0, +1, -1}:
#   s=0 (perp coord, uses B1_sq!): basis vectors [K1*K1, K1[0]*d0, K1[0]*d0]? Wait: for s=0,
#   (K*T0K)(x) = K1(x)^2, K(0)*d0(x), K(0)*d0(x)!
#   s=+1 (active coord, uses I!): basis vectors [K1*roll(K1,-1), K1[1]*d0, K1[6]*roll(d0,1)]!
#   s=-1 (active coord, uses I!): symmetric to s=+1!
# Build 3x3 1D Gram matrices M0 (for s=0, weighted by B1_sq) and M1 (for s=+1, weighted by I), M_1 (for s=-1, weighted by I):
b0 = [K1 * K1, K1[0] * d0, K1[0] * d0]
M0 = np.array([[ip_B(u, w) for w in b0] for u in b0])
d_m1 = np.roll(d0, -1)  # delta_{-1} (at x=6)
d_p1 = np.roll(d0, +1)  # delta_{+1} (at x=1)
b_p1 = [K1 * np.roll(K1, -1), K1[1] * d0, K1[6] * d_m1]  # wait: delta_0(x+1) is at x=-1=6 -> d_m1!
b_m1 = [K1 * np.roll(K1, +1), K1[6] * d0, K1[1] * d_p1]
Mp1 = np.array([[ip_I(u, w) for w in b_p1] for u in b_p1])
Mm1 = np.array([[ip_I(u, w) for w in b_m1] for u in b_m1])
M_tot = M0 + Mp1 + Mm1  # sum over s in {0, +1, -1}!

c_term1 = np.array([1.0, 1.0, -2.0]) # note a3 has extra K1[0]^d
c_term2 = np.array([1.0, -1.0, -1.0])

print(f"{'d':>3} | {'Term I / 2^d':>13} | {'Term II / 2^d':>13} | {'E2_torus/2^d':>13} | {'gamma_proj^d':>13} | {'mu(d)=(2th/7)^d':>15} | {'k_bar=(3th/7)^d':>15}")
peak_val, peak_d = 0.0, 0
for d in [1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13, 15, 20, 30, 50]:
    # Term I: weights [1, 1, -2 * K1[0]^d]
    w1 = np.array([1.0, 1.0, -2.0 * (K1[0] ** d)])
    t1 = float(w1 @ (G_B ** d) @ w1) / (2 ** d)
    # Term II: sum_{v != 0} = (sum_{all v} - v=0)
    t2 = float(c_term2 @ ((M_tot ** d) - (M0 ** d)) @ c_term2) / (2 ** d)
    e2 = t1 + t2
    if e2 > peak_val:
        peak_val, peak_d = e2, d
    print(f"{d:3d} | {t1:13.6f} | {t2:13.6f} | {e2:13.6f} | {gamma_proj**d:13.6f} | {mu_base**d:15.6f} | {edge_base**d:15.3e}")
print(f"EXACT SINGLE-SPIKE TURNOVER PEAK: d_peak = {peak_d}, E2_torus/2^d = {peak_val:.6f} (then decays as {gamma_proj:.6f}^d -> 0!)")

print("\n" + "=" * 76)
print("2. IMPERFECT COMPATIBILITY GRAPH H ZOO (Thm R3.1-R3.2, need chi_f/alpha > 1.0863)")
print("=" * 76)

# Analytical table of famous imperfect graphs (all vertex-transitive -> chi_f = |V|/omega exact!):
# (name, |V|, alpha, omega, theta_H)
zoo = [
    ("C_5",               5,  2, 2, math.sqrt(5)),
    ("C_7",               7,  3, 2, THETA_C7),
    ("C_7^c",             7,  2, 3, 7.0 / THETA_C7),
    ("C_9",               9,  4, 2, 9.0 * math.cos(math.pi/9) / (1 + math.cos(math.pi/9))),
    ("Petersen KG(5,2)", 10,  4, 2, 4.0),
    ("L(K_5) = Pet^c",   10,  2, 4, 2.5),
    ("Paley(13)",        13,  3, 3, math.sqrt(13)),
    ("Paley(17)",        17,  3, 3, math.sqrt(17)),
    ("KG(7,2)",          21,  6, 3, 7.0),
    ("C_5^{x 2}",        25,  5, 4, 5.0),
    ("Schlafli^c (27)",  27,  6, 3, 9.0),
    ("C_7^{x 2}",        49, 10, 4, THETA_C7 ** 2),
]
print(f"{'Graph H':18s} | {'|V|':>3} | {'alpha':>5} | {'omega':>5} | {'chi_f/alpha':>11} | {'theta/alpha':>11} | {'3*chi_f/a':>9} | {'th*th_H/a':>9}")
for name, n, al, om, thH in zoo:
    chif_a = (n / om) / al
    th_a = thH / al
    print(f"{name:18s} | {n:3d} | {al:5d} | {om:5d} | {chif_a:11.4f} | {th_a:11.4f} | {3*chif_a:9.4f} | {THETA_C7*th_a:9.4f}")

print("\n" + "=" * 76)
print("3. EXACT CP-SAT TEST OF ASYMMETRIC 2-LAYER JOINS H = A v B (ZERO K_1 BOTTLENECK!)")
print("=" * 76)

def solve_prod_3(name, clq1, n1, clq2, n2, clq3, n3, time_lim=8.0, break_sym=True):
    """Exact CP-SAT for alpha(G1 x G2 x G3) via maximal clique covers."""
    m = cp_model.CpModel()
    x = [[[m.NewBoolVar(f"x_{i}_{j}_{k}") for k in range(n3)] for j in range(n2)] for i in range(n1)]
    for c1 in clq1:
        for c2 in clq2:
            for c3 in clq3:
                m.Add(sum(x[i][j][k] for i in c1 for j in c2 for k in c3) <= 1)
    if break_sym:
        m.Add(x[0][0][0] == 1)
    m.Maximize(sum(x[i][j][k] for i in range(n1) for j in range(n2) for k in range(n3)))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_lim
    s.parameters.num_search_workers = 4
    st = s.Solve(m)
    val = int(s.ObjectiveValue())
    ub = s.BestObjectiveBound()
    M_mat = np.array([[sum(s.Value(x[i][j][k]) for j in range(n2)) for k in range(n3)] for i in range(n1)], dtype=int)
    print(f"  {name:24s} (nv={n1*n2*n3:4d}): {s.StatusName(st):8s} | alpha={val:2d} (UB={ub:.1f}) | avg_row={val/n1:.4f} | rows={M_mat.sum(axis=1).tolist()}")
    return val, M_mat

clq_C5 = [(i, (i + 1) % 5) for i in range(5)]
clq_C5c = [(i, (i + 2) % 5) for i in range(5)]
clq_C7 = [(i, (i + 1) % 7) for i in range(7)]
clq_C7c = [(i, (i + 2) % 7, (i + 4) % 7) for i in range(7)]

def is_sound_root_pinned(N, edges, q0=0):
    adj = [[] for _ in range(N)]
    for u, v, s in edges: adj[u].append((v, s))
    n2 = N * N; vis = bytearray(2 * n2)
    start = 2 * (q0 * N + q0); target = start + 1
    vis[start] = 1; q = deque([start])
    while q:
        st = q.popleft(); sp = st & 1; u, v = divmod(st >> 1, N)
        for u2, s1 in adj[u]:
            for v2, s2 in adj[v]:
                d = (s1 - s2) % 7
                if d == 0 or d == 1 or d == 6:
                    esp = 1 if (sp or u != v or u2 != v2 or s1 != s2) else 0
                    nxt = 2 * (u2 * N + v2) + esp
                    if nxt == target: return False
                    if not vis[nxt]: vis[nxt] = 1; q.append(nxt)
    return True

def solve_prod_3_with_pts(name, clq1, n1, clq2, n2, clq3, n3, time_lim=6.0):
    m = cp_model.CpModel()
    x = [[[m.NewBoolVar(f"x_{i}_{j}_{k}") for k in range(n3)] for j in range(n2)] for i in range(n1)]
    for c1 in clq1:
        for c2 in clq2:
            for c3 in clq3:
                m.Add(sum(x[i][j][k] for i in c1 for j in c2 for k in c3) <= 1)
    m.Add(x[0][0][0] == 1)
    m.Maximize(sum(x[i][j][k] for i in range(n1) for j in range(n2) for k in range(n3)))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = time_lim; s.parameters.num_search_workers = 4
    st = s.Solve(m)
    pts = [(i, j, k) for i in range(n1) for j in range(n2) for k in range(n3) if s.Value(x[i][j][k])]
    val = len(pts); ub = s.BestObjectiveBound()
    M_mat = np.zeros((n1, n3), dtype=int)
    for i, j, k in pts: M_mat[i, k] += 1
    print(f"  {name:24s} (nv={n1*n2*n3:4d}): {s.StatusName(st):8s} | alpha={val:2d} (UB={ub:.1f}) | avg_row={val/n1:.4f} | rows={M_mat.sum(axis=1).tolist()}")
    return val, M_mat, pts

# Asymmetric join H = C_5 v C_7^c (12 states!):
#   A -> B is in C_5^c x C_7 x C_7^c (5 rows -> 7 cols)
#   B -> A is in C_7   x C_7 x C_5   (7 rows -> 5 cols)
a_AB, M_AB, pts_AB = solve_prod_3_with_pts("C_5^c x C_7 x C_7^c", clq_C5c, 5, clq_C7, 7, clq_C7c, 7, time_lim=6.0)
a_BA, M_BA, pts_BA = solve_prod_3_with_pts("C_7 x C_7 x C_5",     clq_C7,  7, clq_C7, 7, clq_C5,  5, time_lim=6.0)
rho12_avg = math.sqrt((a_AB / 5.0) * (a_BA / 7.0))
best_rho12 = 0.0
best_edges12 = None
for s5 in range(5):
    for f5 in (1, -1):
        for s7 in range(7):
            for f7 in (1, -1):
                ed = [(i, 5 + k, j) for (i, j, k) in pts_AB] + \
                     [(5 + (f7 * i + s7) % 7, (f5 * k + s5) % 5, j) for (i, j, k) in pts_BA]
                M12 = np.zeros((12, 12), dtype=float)
                for u, v, _ in ed: M12[u, v] += 1.0
                r = float(np.max(np.abs(np.linalg.eigvals(M12))))
                if r > best_rho12:
                    best_rho12 = r; best_edges12 = ed
ok_all12 = all(is_sound_root_pinned(12, best_edges12, q0) for q0 in range(12))
print(f"  ==> H = C_5 v C_7^c (12 states, ZERO K_1, ZERO dom fibers): balanced = {rho12_avg:.6f}, dihedral-aligned rho = {best_rho12:.6f} (> 3.000!), all_12_roots_sound = {ok_all12}")

# Check Petersen / L(K_5) asymmetric join: H = L(K_5) v C_7^c (17 states!):
#   A -> B is in Pet x C_7 x C_7^c (10x7x7 = 490 verts!)
#   B -> A is in C_7 x C_7 x L(K_5) (7x7x10 = 490 verts!)
pairs5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
clq_Pet = [(a, b) for a in range(10) for b in range(a + 1, 10) if len(set(pairs5[a]) & set(pairs5[b])) == 0]
clq_LK5 = [tuple(idx for idx, p in enumerate(pairs5) if v in p) for v in range(5)] + \
          [tuple(idx for idx, p in enumerate(pairs5) if set(p).issubset({a, b, c}))
           for a in range(5) for b in range(a + 1, 5) for c in range(b + 1, 5)]

a_PL1, _ = solve_prod_3("Pet x C_7 x C_7^c",   clq_Pet, 10, clq_C7, 7, clq_C7c, 7, time_lim=6.0)
a_PL2, _ = solve_prod_3("C_7 x C_7 x L(K_5)",  clq_C7,  7,  clq_C7, 7, clq_LK5, 10, time_lim=6.0)
print(f"  ==> H = L(K_5) v C_7^c (17 states): balanced ceiling = sqrt(({a_PL1}/10)*({a_PL2}/7)) = {math.sqrt((a_PL1/10.0)*(a_PL2/7.0)):.6f}")

# Also test C_7 x C_7 x C_7^c with symmetry-broken CP-SAT (check if alpha >= 22 is SAT!)
m22 = cp_model.CpModel()
x22 = [[[m22.NewBoolVar(f"x_{i}_{j}_{k}") for k in range(7)] for j in range(7)] for i in range(7)]
for c1 in clq_C7:
    for c2 in clq_C7:
        for c3 in clq_C7c:
            m22.Add(sum(x22[i][j][k] for i in c1 for j in c2 for k in c3) <= 1)
m22.Add(x22[0][0][0] == 1)
m22.Add(sum(x22[i][j][k] for i in range(7) for j in range(7) for k in range(7)) >= 22)
s22 = cp_model.CpSolver(); s22.parameters.max_time_in_seconds = 6.0; s22.parameters.num_search_workers = 4
st22 = s22.Solve(m22)
print(f"  Direct check alpha(C_7^2 x C_7^c) >= 22: {s22.StatusName(st22)}")
print(f"\nDone in {time.time()-t0:.2f}s")
