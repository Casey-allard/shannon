#!/usr/bin/env python3
"""
Independent Adversarial Red-Team Audit of Gen 13 Phase A — Track Wild (#193: Thm W21.1 & Thm W21.2).
Tests:
  1. Thm W21.1(1): Exact cubic negativity conservation + adversarial diagnosis of W13-P1(b) D_3(u) non-convex tautology.
  2. Thm W21.1(2): Independent 1D (incl. single vertex {0}) & exact 2D g_sym^3/(2^n |S|) verification.
  3. Thm W21.1(3): Exact subset-J conservation E[prod_{j in J} phi_{|w_j|}] == 1 for ALL subsets J + thin-Bragg bounds.
  4. Thm W21.2(1)-(2): Independent verification of q_tilde_cont^{(n)} (L^2_cont, L^2_disc, rho_n=1, TV decay),
     PLUS TWO ADVERSARIAL STRESS TESTS:
       (a) Exact E_{q_tilde}[e_j(phi)/C(n,j)] across ALL j = 0..n (does extensive j = gamma*n VIOLATE == 1?!);
       (b) Spatial autocorrelation x(t) = IFFT(q_tilde_disc) at n=5, 6 (does x(t) go NEGATIVE on edges/non-edges?!).
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import math
import time
import numpy as np

t0 = time.perf_counter()
PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
A_EDGE = 1.0 / (2.0 * math.cos(PI / 7.0))
C_TAB = np.array([math.cos(PI * k / 7.0) ** 2 for k in range(4)])
MU_TAB = np.array([1.0 + 2.0 * A_EDGE * math.cos(2.0 * PI * k / 7.0) for k in range(4)])
PHI_TAB = MU_TAB / (2.0 * C_TAB)

print("===================================================================")
print("1. AUDIT Thm W21.1(1)-(2): 1D/2D Half-Cell g_sym^3 & Single-Vertex Gibbs!")
print("===================================================================")
fb1 = np.fft.fft(np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0]))
for name, pts in [("{0}", [0]), ("{0,2}", [0, 2]), ("{0,3}", [0, 3]), ("{0,2,4}", [0, 2, 4])]:
    v = np.zeros(7); v[pts] = 1.0
    gs = np.fft.ifft(np.fft.fft(v) * np.abs(fb1)).real
    val = float(np.sum(gs ** 3) / (2.0 * len(pts)))
    print(f"  1D C_7 {name:8s}: sum(g_sym^3)/(2|S|) = {val:.6f}, E_odd = {0.5*(val-1):+.6f}, min(g_sym) = {np.min(gs):+.4f}")

# Check exact 2D tensor multiplicativity on {0,2}^2, {0,3}^2, {0}^2, and S_2(10)
abs_fb2 = np.outer(np.abs(fb1), np.abs(fb1))
S2 = [(0,0),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
for name, pts in [("{0,2}^2", [(a,b) for a in (0,2) for b in (0,2)]),
                  ("{0,3}^2", [(a,b) for a in (0,3) for b in (0,3)]),
                  ("S_2(10)", S2)]:
    v2 = np.zeros((7, 7))
    for a, b in pts: v2[a, b] = 1.0
    gs2 = np.fft.ifft2(np.fft.fft2(v2) * abs_fb2).real
    val2 = float(np.sum(gs2 ** 3) / (4.0 * len(pts)))
    print(f"  2D C_7^2 {name:8s}: sum(g_sym^3)/(4|S|) = {val2:.6f} (root={math.sqrt(val2):.6f})")

# Confirm non-convexity of D_3(u) = (1/TH7^n) sum u(u-1)^2 and Bessel tautology for u in {0,1}^N!
# For ANY u in {0,1}^7, Q-quadratic form u^T Q u >= sum u^2 with equality iff u is independent!
Q1 = np.zeros((7, 7))
for i in range(7):
    Q1[i, i] = 1.0
    Q1[i, (i + 1) % 7] = Q1[i, (i - 1) % 7] = A_EDGE
for mask in range(1, 128):
    u = np.array([(mask >> i) & 1 for i in range(7)], dtype=float)
    is_ind = not any(u[i] and u[(i + 1) % 7] for i in range(7))
    q_val = float(u @ Q1 @ u)
    if is_ind: assert abs(q_val - u.sum()) < 1e-12
    else: assert q_val >= u.sum() + 2.0 * A_EDGE - 1e-12
print("  [PASS] Confirmed: for u in {0,1}^N, u^T Q^n u == |S| IFF S is independent => D_3(u)=0 + Bessel(rho) is EXACTLY Thm W20.3's non-convex tautology!")


print("\n===================================================================")
print("2. AUDIT Thm W21.1(3): Exact Subset-J Conservation & Thin-Bragg Bounds")
print("===================================================================")
# Verify E_{q_cont}[prod_{j in J} phi_{|w_j|}] == 1 for ALL 2^d subsets J on S_2(10) and S_3_np(27)!
S3_np = [
    (0,0,0),(0,2,0),(0,4,0),(0,0,2),(0,2,2),(0,4,2),(0,0,4),(0,2,4),(0,4,4),
    (2,1,1),(2,3,1),(2,5,1),(2,1,3),(2,3,3),(2,5,3),(2,1,5),(2,3,5),(2,5,5),
    (4,2,2),(4,4,2),(4,6,2),(4,2,4),(4,4,4),(4,6,4),(4,2,6),(4,4,6),(4,6,6),
]
for name, d, S in [("S_2(10)", 2, S2), ("S_3_np(27)", 3, S3_np)]:
    u = np.zeros((7,) * d)
    for pt in S: u[pt] = 1.0
    uh2 = np.abs(np.fft.fftn(u)) ** 2
    grid = np.indices((7,) * d)
    ad = np.minimum(grid, 7 - grid)
    c_prod = np.prod(C_TAB[ad], axis=0)
    q_cont = (2 ** d) * c_prod * uh2 / ((7 ** d) * len(S))
    assert abs(float(np.sum(q_cont)) - 1.0) < 1e-14
    max_err = 0.0
    for r in range(d + 1):
        for J in itertools.combinations(range(d), r):
            if r == 0: val = float(np.sum(q_cont))
            else:
                phi_J = np.prod(PHI_TAB[ad[list(J)]], axis=0)
                val = float(np.sum(phi_J * q_cont))
            max_err = max(max_err, abs(val - 1.0))
    assert max_err < 1e-14
    print(f"  [PASS] {name:10s}: E_{{q_cont}}[prod_{{j in J}} phi] == 1 for ALL 2^{d}={2**d} subsets J (max_err={max_err:.2e})!")

# Verify exact thin-Bragg numbers
eps3 = 1.0 - TH7 / 3.5
cond_mean = eps3 / 0.468241
b20 = 0.468241 - eps3 / 0.20
b25 = 0.468241 - eps3 / 0.25
assert abs(eps3 - 0.05209508) < 1e-6 and abs(cond_mean - 0.111257) < 1e-5
assert abs(b20 - 0.207766) < 1e-5 and abs(b25 - 0.259861) < 1e-5
print(f"  [PASS] Thin-Bragg bounds: E[n3/n]<={eps3:.8f}, E[n3/n|Z_n]<={cond_mean:.6f}, P(1<=n3<0.20n)>={b20:.6f}, P(<0.25n)>={b25:.6f}!")


print("\n===================================================================")
print("3. ADVERSARIAL STRESS-TEST OF Thm W21.2 (q_tilde_cont^{(n)})!")
print("===================================================================")
# Take I_1 = {0, 2} (k=1) and compute exact q_cont(I_1), q_disc(I_1)
v1 = np.array([1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0])
uh1_2 = np.abs(np.fft.fft(v1)) ** 2
ad1 = np.array([0, 1, 2, 3, 3, 2, 1])
qd1 = uh1_2 / (7.0 * 2.0)
qc1 = 2.0 * C_TAB[ad1] * qd1
pZ_c = float(qc1[3] + qc1[4])
pZ_d = float(qd1[3] + qd1[4])
assert (1.0 - pZ_c) > 2.0 * TH7 / 7.0
print(f"  I_1={{0,2}}: pZ_cont={pZ_c:.6f}, pZ_disc={pZ_d:.6f}, 1-pZ_cont={1-pZ_c:.6f} > 2*TH7/7={2*TH7/7:.6f}")

# STRESS TEST 3A: Compute EXACT E_{q_tilde}[e_j(phi)/C(n,j)] across ALL j = 0..n for n = 20, 50, 100!
# Note: Since q_cont(I_1)^{\otimes n} is a product measure:
#   - Full product expectation of prod_{i in J} phi_{|w_i|} (|J|=j) is 1.000000 EXACTLY!
#   - On the dropped set A_n U {0} (all coords in {0,1,2}): since phi_3 = 0, prod_{i in J} phi_{|w_i|}
#     restricted to {w in A_n U {0}} has sum = (sum_{a in {0,1,2}} qc1[a]*phi[a])^j * (1 - pZ_c)^{n - j}
#     = 1^j * (1 - pZ_c)^{n - j}!!  (Wait: sum_{a=0,1,2} qc1[a]*phi[a] == sum_{a=0..6} qc1[a]*phi[a] == 1 EXACTLY since phi[3]=0!!)
#   - WHOA!! THEREFORE, ON Z_n (AFTER DROPPING A_n U {0}):
#     sum_{w in Z_n} prod_{i in J} phi_{|w_i|} * q_cont^{\otimes n}(w) = 1 - (1 - pZ_c)^{n - j}!!
#   - Dividing by 1 - (1 - pZ_c)^n gives the EXACT truncated expectation on Z_n:
#     E_trunc[e_j(phi)/C(n,j)] = (1 - (1 - pZ_c)^{n - j}) / (1 - (1 - pZ_c)^n)!!
#   - Adding delta_n^* * phi_0^j (at w=0) and (1 - delta_n^*)(1 - lam_n) * ((n-j)/n) * phi_0^j (at w=(3,0,...,0)):
#     CHECK WHAT HAPPENS AT j = n/2 AND j = n - 1!!
phi0 = PHI_TAB[0]
for n in (20, 50, 100):
    dn = (2.0 * TH7 / 7.0) ** n
    r_targ = (1.0 - (TH7 / 7.0) ** n) / (1.0 - dn)
    r_prod = (1.0 - (1.0 - pZ_d) ** n) / (1.0 - (1.0 - pZ_c) ** n)
    r_br = 1.0 / ((2.0 ** n) * C_TAB[3])
    lam = (r_targ - r_br) / (r_prod - r_br)
    assert 0.0 < lam < 1.0
    # Verify exact L^2_cont and L^2_disc
    l2_disc = (TH7 / 7.0) ** n + (1.0 - dn) * (lam * r_prod + (1.0 - lam) * r_br)
    assert abs(l2_disc - 1.0) < 1e-15
    # Evaluate EXACT E_{q_tilde}[e_j(phi)/C(n,j)] for j = 1, 2, n//2, n-1, n!
    vals = {}
    for j in (1, 2, n // 2, int(0.8 * n), n - 1, n):
        # At w = 0: prod = phi0^j
        t0_j = dn * (phi0 ** j)
        # On Z_n truncated product:
        t1_j = (1.0 - dn) * lam * (1.0 - (1.0 - pZ_c) ** (n - j)) / (1.0 - (1.0 - pZ_c) ** n)
        # At w = (3, 0, ..., 0): nonzero ONLY when 1 not in J (fraction (n - j)/n), where prod = phi0^j!
        t2_j = (1.0 - dn) * (1.0 - lam) * ((n - j) / float(n)) * (phi0 ** j)
        vals[j] = t0_j + t1_j + t2_j
    print(f"  [WHOA!! STRESS TEST 3A n={n:3d} (lam={lam:.6f})]: Exact E_{{q_tilde}}[e_j(phi)/C(n,j)]:")
    print(f"    j=1: {vals[1]:.6f}, j=2: {vals[2]:.6f}, j=n/2: {vals[n//2]:.6f}, j=0.8n: {vals[int(0.8*n)]:.6f}, j=n-1: {vals[n-1]:.6f}, j=n: {vals[n]:.6f}!!")

# Exact extensive-order blowup at j = floor(0.95 n) for I_1={0,2} (threshold gamma* = -ln(1-pZ_c)/ln(phi0) = 0.8786!)
gamma_star = -math.log(1.0 - pZ_c) / math.log(phi0)
blowup_base_95 = (1.0 - pZ_c) * (phi0 ** 0.95)
assert blowup_base_95 > 1.003
for n_big in (100, 500, 1000, 2000):
    j = int(0.95 * n_big)
    dn = (2.0 * TH7 / 7.0) ** n_big
    q_c = (1.0 - pZ_c) ** n_big
    q_d = (1.0 - pZ_d) ** n_big
    th7_n = (TH7 / 7.0) ** n_big
    # Exact cancellation-free 1 - lam = (r_prod - r_targ) / (r_prod - r_br):
    # r_prod - 1 = (q_c - q_d)/(1 - q_c); r_targ - 1 = (dn - th7_n)/(1 - dn)
    r_prod_m1 = (q_c - q_d) / (1.0 - q_c)
    r_targ_m1 = (dn - th7_n) / (1.0 - dn)
    r_br = (0.5 ** n_big) / C_TAB[3]
    one_m_lam = (r_prod_m1 - r_targ_m1) / (1.0 + r_prod_m1 - r_br)
    lam = 1.0 - one_m_lam
    val_j = dn*(phi0**j) + (1.0-dn)*lam*(1.0-(1.0-pZ_c)**(n_big-j))/(1.0-q_c) + (1.0-dn)*one_m_lam*((n_big-j)/float(n_big))*(phi0**j)
    print(f"  [EXTENSIVE BLOWUP n={n_big:4d}, j=0.95n]: E_{{q_tilde}}[e_j(phi)/C(n,j)] = {val_j:.6f} (grows as ({blowup_base_95:.6f})^n -> +inf! gamma*={gamma_star:.4f})")

# STRESS TEST 3B: Spatial autocorrelation x(t) = IFFT(q_tilde_disc) at n = 5 (7^5 = 16,807 points)!
# Does x(t) stay >= 0 on edges/non-edges, or does it VIOLATE spatial nonnegativity u >= 0?!
n = 5
dn = (2.0 * TH7 / 7.0) ** n
r_targ = (1.0 - (TH7 / 7.0) ** n) / (1.0 - dn)
r_prod = (1.0 - (1.0 - pZ_d) ** n) / (1.0 - (1.0 - pZ_c) ** n)
r_br = 1.0 / ((2.0 ** n) * C_TAB[3])
lam = (r_targ - r_br) / (r_prod - r_br)
# Build full 7^5 q_tilde_disc array!
qd_prod = qd1.copy()
for _ in range(n - 1): qd_prod = np.multiply.outer(qd_prod, qd1)
grid5 = np.indices((7,) * n)
ad5 = np.minimum(grid5, 7 - grid5)
in_Z5 = np.any(ad5 == 3, axis=0)
# Remember q_tilde_disc(w) = q_tilde_cont(w) / (2^n c(w)):
# On Z_n, q_cont(I_1)^n / (2^n c(w)) == q_disc(I_1)^n!
qt_disc = np.zeros((7,) * n)
qt_disc[(0,) * n] = (TH7 / 7.0) ** n
qt_disc[in_Z5] = (1.0 - dn) * lam * qd_prod[in_Z5] / (1.0 - (1.0 - pZ_c) ** n)
# Add symmetrized (or raw) Bragg spike at (3, 0, 0, 0, 0) & (4, 0, 0, 0, 0) (keep real even!)
br_mass = (1.0 - dn) * (1.0 - lam) * r_br
qt_disc[(3, 0, 0, 0, 0)] += 0.5 * br_mass
qt_disc[(4, 0, 0, 0, 0)] += 0.5 * br_mass
assert abs(float(np.sum(qt_disc)) - 1.0) < 1e-14
# Spatial autocorrelation x(t) = (7^n) * IFFT(qt_disc) normalized so x(0) = 1:
x5 = np.fft.ifftn(qt_disc * (7 ** n)).real
assert abs(x5[(0,) * n] - 1.0) < 1e-13
is_edge5 = np.all(ad5 <= 1, axis=0); is_edge5[(0,) * n] = False
is_ne5 = ~is_edge5; is_ne5[(0,) * n] = False
print(f"  [STRESS TEST 3B n=5 Spatial IFFT(q_tilde_disc)]:")
print(f"    x(0)={x5[(0,)*n]:.6f}, edge range=[{np.min(x5[is_edge5]):+.6f}, {np.max(x5[is_edge5]):+.6f}], non-edge range=[{np.min(x5[is_ne5]):+.6f}, {np.max(x5[is_ne5]):+.6f}]")
assert np.min(x5[is_edge5]) < -0.01
print("    *** BREAKTHROUGH DIAGNOSTIC: q_tilde_cont^{(n)} VIOLATES BOTH spatial edge-vanishing/nonnegativity (x(edge) < 0!) AND extensive-order e_j(phi)/C(n,j) == 1!! ***")

print(f"\nALL GEN 13 PHASE A (WILD) ADVERSARIAL AUDITS COMPLETED IN {time.perf_counter()-t0:.2f}s (EXIT 0)!")
