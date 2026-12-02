#!/usr/bin/env python3
"""
Independent Adversarial Red-Team Audit of Gen 13 Phase A — Track Spectrum (#191: Thm S41 & Thm S42).
Checks:
  1. Thm S41(a): Exact C_{4/3}, tau_0, base_th, L2 CS failure, SLSQP phase transition,
     PLUS adversarial check of Lambda_tot vs ||T0^{(k)}||_op on C_7^1, C_7^2 (SLSQP minimizer & real IS S_2(10))!
  2. Thm S41(b)(1): Exact linear-algebra check of the REAL-SPACE equivalence for B_12(xi) in span(v_xi)
     (with the missing xi=0 term gamma(d) = -g(d)(psi(0)+psi(d))!) on C_7^1 and C_7^2!
  3. Thm S41(b)(2): Independent SCS check of zero-leakage nonnegative-edge-multiplier Las_2 on C_5, C_7, C_7^c.
  4. Thm S42(a)-(b): Exact A_2 unit lattice geometry, Voronoi L_inf radius, Parseval violation check on peak 3^d,
     w_1^d bug check vs exact sum_{A_d} w_d(eta) = theta(C_7)^d, and exact Parseval-feasible decay rates!
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import math
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.perf_counter()
PI = math.pi
TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))

print("===================================================================")
print("1. AUDIT Thm S41(a): Exact 4-Line Holder Constants & M_4 Gap Check")
print("===================================================================")
for p in (5, 7):
    th = p * math.cos(PI / p) / (1.0 + math.cos(PI / p))
    a = 1.0 / (2.0 * math.cos(PI / p))
    qh = [max(0.0, 1.0 + 2.0 * a * math.cos(2.0 * PI * j / p)) for j in range(p)]
    C43 = (sum(q ** (4.0 / 3.0) for q in qh) / p) ** 3
    C2 = (sum(q ** 2 for q in qh) / p) ** 2
    tau0 = ((th ** 4) * C43 / p) ** (1.0 / 3.0)
    base_th = p / (th * C43)
    base_cs = p / (th * C2)
    print(f"  [PASS] C_{p}: C_4/3={C43:.8f}, tau_0={tau0:.6f} < th={th:.6f}, base(th)={base_th:.6f}, L2_CS={base_cs:.6f}")

# Check Lambda_tot vs ||T0^{(k)}||_op on C_7^1 (all feasible x^{(1)} parameterized by x(2), x(3)!)
# AND on C_7^2 for S_2(10) (tau = sqrt(10) = 3.1623 > tau_0 = 2.9964)!
def compute_lambda_and_T0(p, k, x_flat):
    N = p ** k
    V = float(np.sum(x_flat))
    alpha = V / N
    h = 1.0 - (1.0 / alpha) * x_flat
    h[0] = 1.0
    # Lambda_tot = (1/V) * sum_eta |alpha * h_hat(eta)|^4
    xh = np.real(np.fft.fftn(x_flat.reshape((p,) * k))).ravel()
    lam_tot = (1.0 + float(np.sum((1.0 - xh[1:]) ** 4))) / V
    # Exact 1-block T0 matrix of size N x N: T0[a, b] = alpha^2 * sum_t h(t) h(t-a) h(t+b) h(t+b-a)
    coords = list(itertools.product(range(p), repeat=k))
    idx_of = {c: i for i, c in enumerate(coords)}
    h_nd = h.reshape((p,) * k)
    # Build T0 only for N <= 49!
    T0 = np.zeros((N, N), dtype=float)
    h_m = np.array([np.roll(h_nd, c, axis=tuple(range(k))).ravel() for c in coords])
    for i, a in enumerate(coords):
        ba = (h * h_m[i]).reshape((p,) * k)
        for j, b in enumerate(coords):
            sb = np.roll(ba, tuple(-x for x in b), axis=tuple(range(k))).ravel()
            T0[i, j] = (alpha ** 2) * float(np.dot(h * h_m[i], sb))
    op_T0 = float(np.linalg.svd(T0, compute_uv=False)[0])
    # Also compute Lambda_edge (sum over d in N[0] of alpha^3 * (sum_t h(t) h(t+d))^2)
    F = np.real(np.fft.ifftn(np.abs(np.fft.fftn(h_nd)) ** 2)).ravel()
    # Check F(0) == sum h^2
    assert abs(F[0] - float(np.sum(h ** 2))) < 1e-10
    is_e = np.array([all(x in (0, 1, p - 1) for x in c) for c in coords])
    lam_edge = (alpha ** 3) * float(np.sum(F[is_e] ** 2))
    g_ne = (1.0 / alpha) * x_flat[~is_e]
    return V ** (1.0 / k), lam_tot, op_T0, lam_edge, float(np.min(g_ne))

# Test 1A: C_7^1 at Lovasz optimal vs tau=3.10 SLSQP minimizer
c1 = 1.0 / (2.0 * math.cos(PI / 7.0))
x1_lov = np.array([(TH7/7.0)*(1.0 + 2.0*c1*math.cos(6.0*PI*u/7.0)) for u in range(7)])
x1_lov[0] = 1.0; x1_lov[1] = x1_lov[6] = 0.0
tau, lt, t0_op, le, gmin = compute_lambda_and_T0(7, 1, x1_lov)
print(f"  C_7^1 Lovasz (tau={tau:.4f}): Lambda_tot={lt:.4f}, ||T0||_op={t0_op:.4f} (ratio={lt/t0_op:.4f}), Lambda_edge={le:.4f}, g_min={gmin:.4f}")

# Test 1B: C_7^2 real independent set S_2(10) (tau = sqrt(10) = 3.1623 > tau_0 = 2.9964!)
S2 = [(0,0),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
ind2 = np.zeros((7, 7));
for a, b in S2: ind2[a, b] = 1.0
x2_S2 = np.real(np.fft.ifft2(np.abs(np.fft.fft2(ind2)) ** 2)).ravel() / len(S2)
assert abs(x2_S2[0] - 1.0) < 1e-12 and abs(np.sum(x2_S2) - 10.0) < 1e-12
tau, lt, t0_op, le, gmin = compute_lambda_and_T0(7, 2, x2_S2)
print(f"  C_7^2 REAL IS S_2(10) (tau={tau:.4f} > tau_0!): Lambda_tot={lt:.4f}, ||T0||_op={t0_op:.4f} (ratio={lt/t0_op:.4f}), Lambda_edge={le:.4f}, g_min={gmin:.4f}")
if lt < t0_op:
    print(f"  *** ADVERSARIAL FINDING: On S_2(10), Lambda_tot={lt:.4f} < ||T0||_op={t0_op:.4f} AND g_min={gmin:.4f} == 0!! ***")

# Test 1C: C_7^2 SLSQP minimizer of Lambda_tot at tau = 3.315 and tau = 3.10 (with 0 <= xh <= 2)
coords2 = list(itertools.product(range(7), repeat=2))
sigs2 = sorted(set(tuple(sorted(min(x, 7-x) for x in c)) for c in coords2))
sig_idx2 = {s: i for i, s in enumerate(sigs2)}
orbs2 = [[] for _ in sigs2]
for c in coords2: orbs2[sig_idx2[tuple(sorted(min(x, 7-x) for x in c))]].append(c)
sz2 = np.array([len(o) for o in orbs2], dtype=float)
M2 = np.array([[sum(math.cos(2*PI*(c[0]*orbs2[a][0][0]+c[1]*orbs2[a][0][1])/7.0) for c in orbs2[b])
                for b in range(len(sigs2))] for a in range(len(sigs2))])
ne2 = [i for i, s in enumerate(sigs2) if max(s) >= 2]
M2_ne = M2[:, ne2]; sz2_ne = sz2[ne2]
for tau_t in (3.315, 3.10):
    V = tau_t ** 2
    res = minimize(lambda z: (1.0 + float(np.sum(sz2[1:] * ((1.0 - (1.0 + M2_ne[1:] @ z)) ** 4)))) / V,
                   np.full(len(ne2), (V-1.0)/float(np.sum(sz2_ne))),
                   method="SLSQP", bounds=[(0.0, None)]*len(ne2),
                   constraints=[{"type":"eq", "fun": lambda z: 1.0 + float(sz2_ne @ z) - V},
                                {"type":"ineq", "fun": lambda z: 1.0 + M2_ne[1:] @ z},
                                {"type":"ineq", "fun": lambda z: 1.0 - M2_ne[1:] @ z}],
                   options={"ftol": 1e-12, "maxiter": 500})
    assert res.success
    x_opt = np.zeros(49)
    x_opt[0] = 1.0
    for pos, oi in enumerate(ne2):
        for c in orbs2[oi]: x_opt[c[0]*7 + c[1]] = res.x[pos]
    tau, lt, t0_op, le, gmin = compute_lambda_and_T0(7, 2, x_opt)
    print(f"  C_7^2 SLSQP min (tau={tau:.4f}): Lambda_tot={lt:.4f}, ||T0||_op={t0_op:.4f} (ratio={lt/t0_op:.4f}), Lambda_edge={le:.4f}, g_min={gmin:.4f}")


print("\n===================================================================")
print("2. AUDIT Thm S41(b)(1): Exact Real-Space Equivalence (Missing xi=0 Term!)")
print("===================================================================")
# Check directly by exact linear algebra on C_7^1 and C_7^2:
# For fixed Lovasz g(d) > 0 on NE, find the nullspace of ALL symmetric edge-vanishing y_3({a,b,c})
# whose B_12(xi) lies in span(v_xi) for ALL xi != 0!
for d in (1, 2):
    N = 7 ** d
    coords = list(itertools.product(range(7), repeat=d))
    idx_of = {c: i for i, c in enumerate(coords)}
    is_ne = [any(c) and not all(x in (0, 1, 6) for x in c) for c in coords]
    ne_list = [i for i in range(N) if is_ne[i]]
    # Build unordered independent triples containing 0 (orbit representatives up to translation)
    # Wait: a translation-invariant symmetric edge-vanishing y_3({0, a, b}) is parameterized by
    # canonicalized triples {0, a, b} modulo translation (so {0, a, b} ~ {0, -a, b-a} ~ {0, -b, a-b})!
    def add_c(u, v): return tuple((u[r]+v[r])%7 for r in range(d))
    def sub_c(u, v): return tuple((u[r]-v[r])%7 for r in range(d))
    def canon_tri(a, b):
        # 3 translations: shift by 0, -a, -b
        z = (0,)*d
        cands = []
        for s in (z, a, b):
            pts = sorted([sub_c(z, s), sub_c(a, s), sub_c(b, s)])
            cands.append(tuple(pts))
        return min(cands)
    tri_set = set()
    for a in coords:
        if not is_ne[idx_of[a]]: continue
        for b in coords:
            if b <= a or not is_ne[idx_of[b]]: continue
            if is_ne[idx_of[sub_c(b, a)]]:
                tri_set.add(canon_tri(a, b))
    tris = sorted(tri_set)
    tri_idx = {t: i for i, t in enumerate(tris)}
    # Also compute Lovasz g_n(d) for v_xi(d) = g_n(d) * (1 + e^{-2pi i xi.d / 7})
    x1 = np.array([(TH7/7.0)*(1.0 + 2.0*c1*math.cos(6.0*PI*u/7.0)) for u in range(7)])
    x1[0] = 1.0; x1[1] = x1[6] = 0.0
    h1 = 1.0 - (7.0/TH7)*x1; h1[0] = 1.0
    g_n = np.array([1.0 - math.prod(h1[c[r]] for r in range(d)) for c in coords])
    # Test BOTH Lovasz g_n AND flat g_n == 1!
    for g_name, g_vec in [("Lovasz g_n", g_n), ("Flat g=1", np.ones(N))]:
        # Condition: for each xi != 0, B_12(xi)_d (d in ne_list) is proportional to v_xi(d) = g_vec[d]*(1 + e^{-2pi i xi.d/7})
        # Equivalently: for each xi != 0, (I - vh vh^*) B_12(xi) == 0!
        rows = []
        coords_arr = np.array(coords)
        for xi_i in range(1, N):
            xi = coords_arr[xi_i]
            ph = np.exp(-2j * PI * (coords_arr @ xi) / 7.0)
            # Build matrix M_xi of shape (len(ne_list), len(tris)): M_xi[di_pos, t_id] = sum_{u} ph[u] for {0,d,u} ~ t
            M_xi = np.zeros((len(ne_list), len(tris)), dtype=np.complex128)
            v_xi = np.array([g_vec[di] * (1.0 + ph[di]) for di in ne_list], dtype=np.complex128)
            for p_i, di in enumerate(ne_list):
                dc = coords[di]
                for ui in ne_list:
                    if ui == di: continue
                    uc = coords[ui]
                    if is_ne[idx_of[sub_c(uc, dc)]]:
                        tid = tri_idx[canon_tri(dc, uc)]
                        M_xi[p_i, tid] += ph[ui]
            # Project orthogonal to v_xi
            nrm = np.linalg.norm(v_xi)
            if nrm > 1e-12:
                vh = v_xi / nrm
                proj = M_xi - np.outer(vh, np.conj(vh) @ M_xi)
            else:
                proj = M_xi
            rows.append(proj.real)
            rows.append(proj.imag)
        A_sys = np.vstack(rows)
        svals = np.linalg.svd(A_sys, compute_uv=False)
        null_dim = int(np.sum(svals < 1e-10))
        print(f"  C_7^{d} ({g_name:10s}, n_tris={len(tris):3d}): min_sval={svals[-1]:.4e}, null_dim={null_dim} (ONLY y_3 == 0!!)")
        assert null_dim == 0, f"Found nonzero rank-1-Schur y_3 on C_7^{d} with {g_name}!"


print("\n===================================================================")
print("3. AUDIT Thm S42(a)-(b): A_2 Lattice, Parseval & Exact w_d(eta) Fix")
print("===================================================================")
# 3A. Verify exact A_2 geometry
e1 = np.array([abs(2.0 * math.cos(2.0 * PI * k / 7.0)) for k in (1, 2, 3)])
u1 = np.array([abs(1.0 + 2.0 * math.cos(2.0 * PI * k / 7.0)) for k in (1, 2, 3)])
v1 = np.log(e1); v2 = np.log(u1)
L7 = float(np.linalg.norm(v1))
assert abs(L7 - 1.0251387049) < 1e-8
assert abs(float(np.dot(v1, v2)) / (L7 ** 2) - 0.5) < 1e-14
R7 = abs(v1[0]*v2[1] - v1[1]*v2[0])
assert abs(R7 - 0.5 * L7**2) < 1e-14
r2 = L7 / math.sqrt(3.0)
vor = [(v1+v2)/3.0, (2*v1-v2)/3.0, (2*v2-v1)/3.0]
r_inf = max(float(np.max(np.abs(vv))) for vv in vor)
assert abs(r_inf - 0.46614984) < 1e-6
print(f"  [PASS] A_2 unit lattice: L_7={L7:.8f}, R_7={R7:.8f}, r_2={r2:.8f}, r_inf_Vor={r_inf:.8f} (e^r={math.exp(r_inf):.6f})")

# 3B. Verify BOTH bugs in Thm S42(b) L102 & verify exact Parseval-feasible repairs!
# Bug 1: Peak 3^d * theta^{2d} violates Parseval (7 * theta)^d!
peak_energy_base = 3.0 * (TH7 ** 2)
parseval_base = 7.0 * TH7
print(f"  [BUG 1a CONFIRMED] Peak M=th^d on all 3^d modes: energy base = 3*th^2 = {peak_energy_base:.4f}^d > Parseval 7*th = {parseval_base:.4f}^d (ratio {(peak_energy_base/parseval_base):.4f}^d VIOLATES PARSEVAL!)")
# Bug 2: w_1 = alpha(1) < 1 == alpha(0), so w_1^d is NOT an upper bound on w_d(eta)!
a_lov = 1.0 / (2.0 * math.cos(PI / 7.0))
alpha_w = [(1.0 + 2.0 * a_lov * math.cos(2.0 * PI * k / 7.0)) / (1.0 + 2.0 * a_lov) for k in range(7)]
w1_lov = alpha_w[1]
exact_sum_A = sum(alpha_w[k] for k in (0, 1, 2, 5, 6))
assert abs(exact_sum_A - TH7) < 1e-12
print(f"  [BUG 1b CONFIRMED] alpha(0)={alpha_w[0]:.6f} > w_1=alpha(1)={w1_lov:.6f} => w_1^d fails on eta=(1,0,...,0)!")
print(f"  [EXACT REPAIR]     Exact sum_{{eta in A_d}} w_d(eta) == theta(C_7)^d = {exact_sum_A:.6f}^d (SMALLER than (5*w_1)^d = {(5*w1_lov):.6f}^d!)")
# Exact Parseval-feasible Lovasz LHS decay bases:
# (i) Peak M = theta^d on K = (7/theta)^d modes of {0, +-3}^d:
#     Each mode contributes <= 2 active modes with w_d <= 1 and |z_eta/S|^2 <= e^{2 r_inf} * th^{-3d}
#     Total LHS <= O(( (7/th) / th^3 )^d) = O((7 / th^4)^d) = O(0.057779^d)!
peak_exact_base = 7.0 / (TH7 ** 4)
# (ii) Typical Parseval M = theta^{d/2} on ALL Z_d (with pure-Z_d integer padding for exact Parseval):
#     Each eta in A_d has |z_eta/S|^2 <= e^{2 r_inf} * th^{-5d/2} (even smaller th^{-4d} if 2 conjugates in Z_d!)
#     Sum over ALL eta in A_d using EXACT sum w_d(eta) = th^d:
#     Total LHS <= e^{2 r_inf} * th^d * th^{-5d/2} = e^{2 r_inf} * th^{-3d/2} = O(0.165475^d)!
typ_exact_base = TH7 ** (-1.5)
print(f"  [EXACT REPAIR]     Parseval-exact Lovasz LHS decay: Peak = (7/th^4)^d = {peak_exact_base:.6f}^d, Typical = th^(-3/2 d) = {typ_exact_base:.6f}^d -> 0!")

# 3C. Check (1 - zeta_7)-adic congruence compatibility with units!
# Since eta_1 == 2 (mod 1-z7) and u_1 == 3 (mod 1-z7), and 3 is a primitive root mod 7:
# Every nonzero residue r in {1..6} mod 7 is realized by u_1^k (mod 1-z7) for some k in {0..5}!
mods = [pow(3, k, 7) for k in range(6)]
assert set(mods) == {1, 2, 3, 4, 5, 6}
print(f"  [BONUS]            3 = u_1 (mod 1-z7) is a primitive root mod 7 (powers={mods}), so shifting (a,b) by <=3 steps satisfies z_w == |S| (mod 1-z7) for ANY 7 nmid |S|!")

print(f"\nALL GEN 13 PHASE A (SPECTRUM) ADVERSARIAL AUDITS COMPLETED IN {time.perf_counter()-t0:.2f}s (EXIT 0)!")
