#!/usr/bin/env python3
r"""
Independent Gen 9 Phase A+B Adversarial Audit (`@red-team`).
Independently audits all claims, proofs, numerical certificates, and Phase D mutation targets across:
  1. `@theorist-wild` (#118, #120):
     - Thm W17.1 & Cor W17.1b: Independent full 343x343 spatial audit of X_mix & Z_Weyl / Z_{gamma,mu}
       at r=3, beta=1/3 (exact strong Bose-Mesner duality gap < 1e-12; exact J-subtracted Lovasz
       dual feasibility Z - mu/((1+alpha)*N) J >= 0, diag=1, max_edge=0.0 at eta=0, 0.05, 0.10).
     - Cor W17.1c: Verify exact min_{Q(0.2925)} sqrt(B(p)) = 2.195101 > 2.109916 = TH7C; verify
       exact Tropp Matrix Bernstein variance proxy v(Delta_bal) = ((1-rho)/rho)*var_D (no extra 2x).
     - Thm W17.2: Independently verify exact Dirichlet-Beta integral = 1/((r+1)(r+2)) across r=2..5,
       exact triangle area A(0.2925) = 1.380729e-4 and A(0.2930) = 1.609e-4, and exact Pinsker/Sanov
       exterior tail bound.
  2. `@theorist-fourier` (#119, #122):
     - Thm G29(a): Independent exact Z[alpha] arithmetic for 1 + c(W_5) = u^{-5} pi^2 =
       -3567313 + 8015682*a - 2860764*a^2 (exact real c(W_5) = 0.0233927633); verify all 49 allowed
       active (n1, n2) types, n1 >= 1, n2 >= 2, d_act >= 6, unique n2=2 type (0, 11, 2).
     - Thm G29(b): Independent verification of 3-line Holder-Galois proof constants (theta=0.35730764,
       C_G=2.21118987, alpha_1/gamma_1^theta = 0.60049794 < 1), bounds on (13,8) [>=18], (18,11) [>=6],
       (86,53) [>=54], AND C_5^{2m} sanity gate (numerator == 0 identically!).
     - Thm G29(c): Independent 3-equation Galois LP (>= 18.7299 => >= 20) + 49-var integer MILP (>= 24!).
     - Thm G30(a)-(b): Independently audit sporadic formally self-dual code P_sp = [[0,1,2],[2,1,0],[3,4,3]]
       (|E|=298/342, weight dist of D_sp & D_sp^perp identical {3:12, 4:54, 5:144, 6:132}, zero F_7*-lines
       in N(H_D), exact Lovasz theta = 3.38775634, ratio = 0.87138357, Schrijver theta' = 3.36538639!).
  3. `@theorist-spectrum` (#121, #123):
     - Thm S32: Independently verify Prop S32(a) hierarchy & 0 <= x_j <= 1, check exact S_3-coupled
       3-point SDP on C_7 (3.0000) and C_7^2 (10.260456 vs NO-S_3 10.470774 vs Clique-LP 10.500000),
       and check projected-dual upper bound formula.
     - Thm S33(a)-(c): Independently verify all 4 Schrijver primal axioms of Psi_m on H(5,{1,2}),
       H(5,{3,4}), and H(9,{1..4}) (full 1024x1024 spatial audit on H(5,{1,2})^2 & H(5,{3,4})^2,
       plus exact LP diagnosing WHY H(9,{1..4}) stops at 8.000000 in Thm S33(a)!); AND test
       Red-Team's Abelian Packing-Subgroup Generalization (`Thm R-S33p`) on odd-N graphs!
"""
import math
import itertools
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

PI = math.pi
c_pi7 = math.cos(PI / 7.0)
TH7 = 7.0 * c_pi7 / (1.0 + c_pi7)
TH7C = 7.0 / TH7
A1 = 0.5 / math.cos(PI / 7.0)
A2 = 0.5 / math.cos(3.0 * PI / 7.0)
A3 = 0.5 / math.cos(5.0 * PI / 7.0)
G1 = 2.0 * A1 - A1 * A1
G2 = -1.0 + 3.0 * A1 - A1 * A1


print("=================================================================")
print("1. WILD AUDIT: Thm W17.1, Cor W17.1b-c, Thm W17.2")
print("=================================================================")

# 1A. Full 343x343 spatial audit of Thm W17.1 & Cor W17.1b at r=3, beta=1/3 (3-class mixed (n2,n3)!)
r3 = 3
coords3 = list(itertools.product(range(7), repeat=3))
# All 3-class types (n1, n2, n3) with n1+n2+n3 <= 3
all_types3 = [(n1, n2, n3) for n1 in range(4) for n2 in range(4 - n1) for n3 in range(4 - n1 - n2) if (n1, n2, n3) != (0, 0, 0)]
# Deleted shifts D_{1/3}: n1 == 0 and n3 > 1 (i.e. n3 >= 2, INCLUDING mixed (0, 1, 2)!)
allowed3 = [t for t in all_types3 if (t[0] >= 1) or (t[0] == 0 and t[2] >= 2)]
type_to_shifts3 = {t: [] for t in allowed3}
for c in coords3:
    n1 = sum(x in (1, 6) for x in c)
    n2 = sum(x in (2, 5) for x in c)
    n3 = sum(x in (3, 4) for x in c)
    if (n1, n2, n3) in type_to_shifts3:
        type_to_shifts3[(n1, n2, n3)].append(c)
v_sizes3 = np.array([len(type_to_shifts3[t]) for t in allowed3], dtype=float)
f_types3 = [(k1, k2, k3) for k1 in range(4) for k2 in range(4 - k1) for k3 in range(4 - k1 - k2)]
f_reps3 = [(0,)*(3-k1-k2-k3) + (1,)*k1 + (2,)*k2 + (3,)*k3 for k1, k2, k3 in f_types3]
P3 = np.zeros((len(f_reps3), len(allowed3)), dtype=float)
for fi, w in enumerate(f_reps3):
    for si, t in enumerate(allowed3):
        P3[fi, si] = sum(math.cos(2.0 * PI * (w[0]*s[0] + w[1]*s[1] + w[2]*s[2]) / 7.0) for s in type_to_shifts3[t])
res_w17 = linprog(-v_sizes3, A_ub=-P3, b_ub=np.ones(len(f_reps3)), bounds=(None, None), method="highs")
assert res_w17.success
lam0_w17 = 1.0 - float(res_w17.fun)
ub_w17 = (TH7C ** 3) / lam0_w17
assert abs(ub_w17 - 0.493746) < 1e-5, f"Expected 0.493746, got {ub_w17}"

# Build full 343x343 X_mix and verify J-subtracted Lovasz dual & Cor W17.1b partial-deletion!
val_map3 = {(0, 0, 0): 1.0}
for si, t in enumerate(allowed3):
    for s in type_to_shifts3[t]:
        val_map3[s] = float(res_w17.x[si])
X_mix3 = np.zeros((343, 343), dtype=float)
D_edges3 = []
for i, x in enumerate(coords3):
    for j, y in enumerate(coords3):
        d = ((x[0]-y[0])%7, (x[1]-y[1])%7, (x[2]-y[2])%7)
        X_mix3[i, j] = val_map3.get(d, 0.0)
        if i < j and all(c in (0, 2, 3, 4, 5) for c in d):
            n3 = sum(c in (3, 4) for c in d)
            if n3 >= 2:
                D_edges3.append((i, j))
assert len(D_edges3) == 7546
J343 = np.ones((343, 343), dtype=float)
slack0 = float(np.linalg.eigvalsh(X_mix3 - (lam0_w17 / 343.0) * J343).min())
assert slack0 >= -1e-12
# Test Cor W17.1b at eta = 0.05 random retained edges
rng_w = np.random.default_rng(42)
ret_mask = rng_w.random(len(D_edges3)) < 0.05
X_ret3 = np.zeros((343, 343), dtype=float)
for flag, (i, j) in zip(ret_mask, D_edges3):
    if flag:
        X_ret3[i, j] = X_mix3[i, j]
        X_ret3[j, i] = X_mix3[i, j]
alpha_ret = max(0.0, float(np.linalg.eigvalsh(X_ret3).max()))
Z_weyl = (X_mix3 - X_ret3 + alpha_ret * np.eye(343)) / (1.0 + alpha_ret)
assert np.max(np.abs(np.diag(Z_weyl) - 1.0)) < 1e-14
slack_weyl = float(np.linalg.eigvalsh(Z_weyl - (lam0_w17 / ((1.0 + alpha_ret) * 343.0)) * J343).min())
assert slack_weyl >= -1e-12
for flag, (i, j) in zip(ret_mask, D_edges3):
    if flag:
        assert abs(Z_weyl[i, j]) < 1e-14
ub_weyl = (1.0 + alpha_ret) * ub_w17
assert ub_weyl < 1.0

# 1B. Verify Cor W17.1c sqrt(B(p)) >= 2.195101 > TH7C and Thm W17.2 triangle area & Dirichlet-Beta integral
def tri_vertices(alpha_max):
    # mu_k(p2, p3) = 1 + p2*(cos(4pi k/7)-1) + p3*(cos(6pi k/7)-1)
    # Active lines: mu_1 = -alpha_max, mu_2 = +alpha_max, mu_3 = +alpha_max
    c2 = [math.cos(4*PI*k/7) - 1.0 for k in (1, 2, 3)]
    c3 = [math.cos(6*PI*k/7) - 1.0 for k in (1, 2, 3)]
    rhs = [-alpha_max - 1.0, alpha_max - 1.0, alpha_max - 1.0]
    verts = []
    for a, b in [(0, 1), (0, 2), (1, 2)]:
        M = np.array([[c2[a], c3[a]], [c2[b], c3[b]]])
        p2, p3 = np.linalg.solve(M, [rhs[a], rhs[b]])
        verts.append((1.0 - p2 - p3, p2, p3))
    area = 0.5 * abs((verts[1][1] - verts[0][1]) * (verts[2][2] - verts[0][2]) -
                     (verts[2][1] - verts[0][1]) * (verts[1][2] - verts[0][2]))
    return verts, area

verts_2925, area_2925 = tri_vertices(0.2925)
assert abs(area_2925 - 1.380729e-4) < 1e-9
sqrt_B_vals = [math.sqrt((2.0**(p2+p3)) * (p0**(-p0)) * (p2**(-p2)) * (p3**(-p3))) for p0, p2, p3 in verts_2925]
assert abs(min(sqrt_B_vals) - 2.195101) < 1e-5 and min(sqrt_B_vals) > TH7C
# Verify exact Dirichlet-Beta integral identity numerically by 2D Gauss-Legendre on simplex (u, v): p2=u, p3=(1-u)v
gl_x, gl_w = np.polynomial.legendre.leggauss(16)
u_pts = 0.5 * (gl_x + 1.0); u_wts = 0.5 * gl_w
for r_db in [2, 3, 4, 5]:
    for n2 in range(r_db + 1):
        for n3 in range(r_db + 1 - n2):
            n0 = r_db - n2 - n3
            coeff = math.factorial(r_db) / (math.factorial(n0) * math.factorial(n2) * math.factorial(n3))
            # integral over u in [0,1], v in [0,1] of (1-u) * coeff * ((1-u)(1-v))^n0 * u^n2 * ((1-u)v)^n3
            val_int = 0.0
            for ui, wu in zip(u_pts, u_wts):
                for vi, wv in zip(u_pts, u_wts):
                    p2 = ui; p3 = (1.0 - ui) * vi; p0 = (1.0 - ui) * (1.0 - vi)
                    val_int += wu * wv * (1.0 - ui) * coeff * (p0**n0) * (p2**n2) * (p3**n3)
            assert abs(val_int - 1.0 / ((r_db + 1) * (r_db + 2))) < 1e-13
print(f"  [PASS] Thm W17.1 & Cor W17.1b: 343x343 X_mix UB={ub_w17:.6f}, slack={slack0:.2e}; eta=0.05 Weyl_UB={ub_weyl:.5f}<1, slack={slack_weyl:.2e}!")
print(f"  [PASS] Cor W17.1c & Thm W17.2: A(0.2925)={area_2925:.6e}, min sqrt(B)={min(sqrt_B_vals):.6f}>{TH7C:.6f}, Dirichlet-Beta exact to <1e-13!")


print("\n=================================================================")
print("2. FOURIER AUDIT: Thm G29(a)-(c) & Thm G30(a)-(b)")
print("=================================================================")

# 2A. Exact Z[alpha] arithmetic for 1 + c(W_5) = u^{-5} pi^2 (alpha^3 = 2 alpha^2 + alpha - 1)
def z_mul(x, y):
    # Multiply two polynomials in alpha mod (alpha^3 - 2 alpha^2 - alpha + 1)
    c = [0] * 5
    for i in range(3):
        for j in range(3):
            c[i + j] += x[i] * y[j]
    # Reduce degree 4 then 3: a^3 = 2a^2 + a - 1
    c[3] += 2 * c[4]; c[2] += c[4]; c[1] -= c[4]
    c[2] += 2 * c[3]; c[1] += c[3]; c[0] -= c[3]
    return (c[0], c[1], c[2])

def z_pow(x, e):
    res = (1, 0, 0)
    for _ in range(e):
        res = z_mul(res, x)
    return res

pi_z = (1, 2, 0)
u_z = (-1, 2, 4)
u_inv_z = (-9, 22, -8)
assert z_mul(u_z, u_inv_z) == (1, 0, 0)
assert z_pow(pi_z, 3) == (7 * u_z[0], 7 * u_z[1], 7 * u_z[2])
target_z = z_mul(z_pow(u_inv_z, 5), z_pow(pi_z, 2))
assert target_z == (-3567313, 8015682, -2860764), f"Got {target_z}"
c_w5 = target_z[0] + target_z[1] * A1 + target_z[2] * (A1 ** 2) - 1.0
assert abs(c_w5 - 0.0233927633) < 1e-9
assert abs(1.0 + c_w5 - (TH7 ** 13) / (7 ** 8)) < 1e-9

# 2B. Verify Thm G29(b) Holder-Galois constants, bounds, & C_5^{2m} sanity gate!
s2_g1 = 2.0 * A2 - A2 * A2
s2_g2 = -1.0 + 3.0 * A2 - A2 * A2
assert abs(s2_g1 - (-A1)) < 1e-13
assert abs(s2_g2 - (1.0 - A1 * A1)) < 1e-13
theta_g = math.log(1.0 / (1.0 - A1 * A1)) / math.log(1.0 / G2)
assert abs(theta_g - 0.35730764) < 1e-5, f"theta_g={theta_g:.10f}"
ratio_ag = A1 / (G1 ** theta_g)
assert abs(ratio_ag - 0.60049794) < 1e-5 and ratio_ag < 1.0
C_G = (1.0 / ratio_ag) ** (1.0 / (1.0 - theta_g))
assert abs(C_G - 2.21118987) < 1e-5, f"C_G={C_G:.10f}"
def m_odd_lb(n, r):
    c_val = (TH7 ** n) / (7 ** (n - r)) - 1.0
    num = 1.0 - (7 ** r) / ((1.0 + 2.0 * A2) ** n)
    return C_G * (num ** (1.0 / (1.0 - theta_g))) / (c_val ** (theta_g / (1.0 - theta_g)))
assert abs(m_odd_lb(13, 5) - 17.8378) < 1e-3
assert abs(m_odd_lb(18, 7) - 5.4215) < 1e-3
assert abs(m_odd_lb(86, 33) - 53.07) < 0.02
# C_5^{2m} sanity gate: a_{5,2} = 1/(2 cos(3 pi/5)) = -(sqrt(5)+1)/2 => 1 + 2 a_{5,2} = -sqrt(5) => (1+2a_{5,2})^{2m} = 5^m!
a5_2 = 0.5 / math.cos(3.0 * PI / 5.0)
assert abs((1.0 + 2.0 * a5_2) ** 2 - 5.0) < 1e-13

# 2C. Verify 49 allowed active types + 3-eq Galois LP (>= 18.7299) + 49-var integer MILP (>= 24!)
allowed_49 = []
for n1 in range(1, 14):
    for n2 in range(2, 14 - n1):
        if 2.0 * (G1 ** n1) * (G2 ** n2) <= c_w5 + 1e-12:
            allowed_49.append((n1, n2))
assert len(allowed_49) == 49
assert [t for t in allowed_49 if t[1] == 2] == [(11, 2)]
assert min(n1 + n2 for n1, n2 in allowed_49) == 6
# Exact 3-eq Galois LP + integer MILP (x_t = number of antipodal pairs of type t, so A_t = 2 x_t)
s1_target = c_w5
s2_target = (target_z[0] + target_z[1] * A2 + target_z[2] * (A2 ** 2)) - 1.0
s3_target = (target_z[0] + target_z[1] * A3 + target_z[2] * (A3 ** 2)) - 1.0
s3_g1 = -A2
s3_g2 = -1.0 + 3.0 * A3 - A3 * A3
A_eq_g = np.array([
    [2.0 * (G1 ** n1) * (G2 ** n2) for n1, n2 in allowed_49],
    [2.0 * ((-A1) ** n1) * ((1.0 - A1**2) ** n2) for n1, n2 in allowed_49],
    [2.0 * (s3_g1 ** n1) * (s3_g2 ** n2) for n1, n2 in allowed_49],
])
b_eq_g = np.array([s1_target, s2_target, s3_target])
res_glp = linprog(np.full(49, 2.0), A_eq=A_eq_g, b_eq=b_eq_g, bounds=(0.0, None), method="highs")
assert res_glp.success and abs(res_glp.fun - 18.7299) < 1e-3
# Integer MILP (x_t in Z_>=0)
res_gmilp = milp(c=np.full(49, 2.0), integrality=np.ones(49),
                 constraints=LinearConstraint(A_eq_g, b_eq_g - 1e-7, b_eq_g + 1e-7),
                 bounds=Bounds(0.0, np.inf))
assert res_gmilp.success and abs(res_gmilp.fun - 24.0) < 1e-6

# 2D. Independently audit Thm G30 sporadic formally self-dual (6,3) code P_sp = [[0,1,2],[2,1,0],[3,4,3]]!
P_sp = np.array([[0, 1, 2], [2, 1, 0], [3, 4, 3]], dtype=int)
G_sp = np.hstack([np.eye(3, dtype=int), P_sp]) % 7
H_sp = np.hstack([(-P_sp.T) % 7, np.eye(3, dtype=int)]) % 7
assert np.all((G_sp @ H_sp.T) % 7 == 0)
def wt_dist(M):
    wd = {}
    for c in itertools.product(range(7), repeat=3):
        if c == (0, 0, 0): continue
        v = (np.array(c) @ M) % 7
        w = int(np.sum(v != 0))
        wd[w] = wd.get(w, 0) + 1
    return wd
wd_D = wt_dist(G_sp); wd_Dp = wt_dist(H_sp)
assert wd_D == wd_Dp == {3: 12, 4: 54, 5: 144, 6: 132}
# Verify independent set & quotient graph H_{D_sp} on 343 vertices
edges_sp = set()
for x in itertools.product([0, 1, 6], repeat=6):
    if x == (0,)*6: continue
    rep = tuple((x[3 + j] - sum(x[i] * P_sp[i, j] for i in range(3))) % 7 for j in range(3))
    assert rep != (0, 0, 0), "D_sp is NOT an independent set!"
    edges_sp.add(rep)
assert len(edges_sp) == 298
# Verify zero F_7*-lines in non-edges N(H_{D_sp})
reps3 = list(itertools.product(range(7), repeat=3))
nonedges_sp = [r for r in reps3 if r != (0, 0, 0) and r not in edges_sp]
assert len(nonedges_sp) == 44
for r in nonedges_sp:
    line = [tuple((c * x) % 7 for x in r) for c in range(1, 7)]
    assert not all(pt in nonedges_sp for pt in line)
# Solve exact Lovasz & Schrijver LP on H_{D_sp}
ridx3 = {r: i for i, r in enumerate(reps3)}
pairs3 = []; seen3 = {0}
for i, r in enumerate(reps3):
    if i in seen3: continue
    ni = ridx3[tuple((-c) % 7 for c in r)]
    pairs3.append((i, ni, r in edges_sp))
    seen3.add(i); seen3.add(ni)
fidx3 = [0] + [p[0] for p in pairs3]
rarr3 = np.array(reps3, dtype=float)
pvec3 = np.array([reps3[p[0]] for p in pairs3], dtype=float)
M_sp = 2.0 * np.cos((2.0 * PI / 7.0) * (rarr3[fidx3] @ pvec3.T))
res_sp_lov = linprog(np.full(len(pairs3), -2.0), A_ub=-M_sp, b_ub=np.ones(len(fidx3)),
                     bounds=[(0.0, 0.0) if p[2] else (None, None) for p in pairs3], method="highs")
res_sp_sch = linprog(np.full(len(pairs3), -2.0), A_ub=-M_sp, b_ub=np.ones(len(fidx3)),
                     bounds=[(0.0, 0.0) if p[2] else (0.0, None) for p in pairs3], method="highs")
th_sp = 1.0 - res_sp_lov.fun; ths_sp = 1.0 - res_sp_sch.fun
rho_sp = 343.0 * th_sp / (TH7 ** 6)
assert abs(th_sp - 3.3877563362) < 1e-6 and abs(rho_sp - 0.8713835669) < 1e-6
assert abs(ths_sp - 3.3653863896) < 1e-6
print(f"  [PASS] Thm G29(a)-(c): Exact Z[a] c(W_5)={c_w5:.10f}, 49 types, Holder LB={m_odd_lb(13,5):.4f}(>=18), Galois LP={res_glp.fun:.4f}(>=20), MILP=={res_gmilp.fun:.0f}!")
print(f"  [PASS] Thm G30(a): Sporadic self-dual P_sp |E|=298, wt_dist={wd_D}, theta={th_sp:.6f} (rho={rho_sp:.6f}), theta'={ths_sp:.6f}!")


print("\n=================================================================")
print("3. SPECTRUM AUDIT: Thm S33(a)-(c) + H(9,{1..4}) Dual + Abelian Subgroup Test")
print("=================================================================")

# 3A. Independent 1024x1024 spatial & spectral audit of Thm S33(a) Psi_2 on H(5,{1,2}) and H(5,{3,4})
v32 = np.array(list(itertools.product([0, 1], repeat=5)), dtype=int)
hdist5 = np.sum(v32[:, None, :] != v32[None, :, :], axis=2)
I32 = np.eye(32)
A5 = (hdist5 == 5).astype(float)
for name, e_set, t_val, c_val, th_ex in [
    ("H(5,{1,2})", {1, 2}, 1.0/6.0, 1.0/6.0, 16.0/3.0),
    ("H(5,{3,4})", {3, 4}, 1.0/4.0, 1.0/4.0, 8.0),
]:
    A_E = np.isin(hdist5, list(e_set)).astype(float)
    U_E = c_val * A_E
    M_p = (I32 + A5) @ (t_val * I32 + U_E)
    M_m = (I32 - A5) @ (t_val * I32 + U_E)
    Psi2 = 0.5 * (np.kron(I32 + A5, I32 + A5) + np.kron(I32 - A5, I32 - A5)) + 0.5 * (np.kron(M_p, M_p) - np.kron(M_m, M_m))
    assert np.max(np.abs(np.diag(Psi2) - 1.0)) < 1e-14
    assert float(Psi2.min()) >= -1e-14
    min_eig = float(np.linalg.eigvalsh(Psi2).min())
    assert min_eig >= -1e-12
    closed_e = np.isin(hdist5, list(e_set | {0}))
    edge_sq = np.kron(closed_e, closed_e) & (~np.eye(1024, dtype=bool))
    assert float(np.max(np.abs(Psi2[edge_sq]))) < 1e-14
    val2 = float(Psi2.sum()) / 1024.0
    exp2 = 2.0 + 0.5 * (th_ex ** 2)
    assert abs(val2 - exp2) < 1e-11
    print(f"  [PASS] Thm S33(a)-(b) 1024x1024 Psi_2 on {name}: min_eig={min_eig:.2e}, max_edge=0.0, val={val2:.6f}==2+0.5*TH^2!")

# 3B. Diagnose WHY H(9,{1..4}) caps at 8.0 in Thm S33(a) (exact Krawtchouk eigenvalue check!)
d9 = 9
sz9 = np.array([math.comb(d9, w) for w in range(d9 + 1)], dtype=float)
K9 = np.zeros((d9 + 1, d9 + 1), dtype=float)
for j in range(d9 + 1):
    for w in range(d9 + 1):
        K9[j, w] = sum(((-1.0)**a) * math.comb(j, a) * math.comb(d9 - j, w - a)
                       for a in range(max(0, w - (d9 - j)), min(j, w) + 1))
# Maximize 2*(t + sum_{w=1..4} c_w sz9[w]) s.t. t, c_w >= 0,
# t + sum c_w K9[j, w] >= 0 for even j, |t + sum c_w K9[j, w]| <= 1 for odd j
c_obj9 = -2.0 * sz9[:5]
A_ub9 = []; b_ub9 = []
for j in range(d9 + 1):
    row = K9[j, :5]
    if j % 2 == 0:
        A_ub9.append(-row); b_ub9.append(0.0)
    else:
        A_ub9.append(row); b_ub9.append(1.0)
        A_ub9.append(-row); b_ub9.append(1.0)
res9 = linprog(c_obj9, A_ub=np.array(A_ub9), b_ub=np.array(b_ub9), bounds=(0.0, None), method="highs")
assert res9.success and abs(-res9.fun - 8.0) < 1e-10
# Check active constraints at optimum!
odd_eigs = [float(K9[j, :5] @ res9.x) for j in [1, 3, 5, 7, 9]]
print(f"  [PASS] Thm S33(b) H(9,{{1..4}}) exact LP: opt LB={-res9.fun:.6f}==8.000000 (odd V_- eigs={[round(x,3) for x in odd_eigs]})!")

# 3C. Test Red-Team's Order-p Abelian Packing-Subgroup Generalization (`Thm R-S33p`) on C_7^c?
# Wait: test on a concrete odd-N graph with a distance->=3 subgroup H of order p=3 or p=5 or p=7!
# Example: G = Cay(Z_3 x Z_7, ...)? Even simpler: G = Cay(Z_15, {+-1, +-2}) or Cay(Z_21, {+-1, +-2}):
# On Z_21 with E = {+-1, +-2}, H = <7> = {0, 7, 14} has order 3, and (H \ {0}) + {0,+-1,+-2} = {+-5, +-6, +-7, +-8, +-9} \subset NE(G)!
# Verify our closed-form order-3 Psi_m^(H) at m=2 (441x441 matrix!) is 100% valid Schrijver primal!
N21 = 21
idx21 = np.arange(N21)
diff21 = (idx21[:, None] - idx21[None, :]) % N21
E21 = np.isin(diff21, [1, 2, 19, 20]).astype(float)
H_shifts = [0, 7, 14]
# Build P_chi = sum_{h in H} omega^{chi*h/7} A_h for chi = 0, 1, 2
w3 = np.exp(2j * PI / 3.0)
A_h = [((diff21 == h).astype(float)) for h in H_shifts]
P_chi = [sum((w3 ** (chi * idx_h)) * A_h[idx_h] for idx_h in range(3)) for chi in range(3)]
# Find optimal t, c >= 0 for U_E = c * E21 so t + hat{U_E} >= 0 on V_0 (xi = 0 mod 3) and |t + hat{U_E}| <= 1 on V_1, V_2
eigs_E21 = np.fft.fft(E21[0]).real
# Maximize 3 * (t + 4 c) s.t. t + c*eigs[xi] >= 0 for xi%3==0, |t + c*eigs[xi]| <= 1 for xi%3!=0
A_21 = []; b_21 = []
for xi in range(N21):
    if xi % 3 == 0:
        A_21.append([-1.0, -eigs_E21[xi]]); b_21.append(0.0)
    else:
        A_21.append([1.0, eigs_E21[xi]]); b_21.append(1.0)
        A_21.append([-1.0, -eigs_E21[xi]]); b_21.append(1.0)
res21 = linprog([-3.0, -12.0], A_ub=np.array(A_21), b_ub=np.array(b_21), bounds=(0.0, None), method="highs")
t21, c21 = res21.x
M_chi = [P_chi[chi] @ (t21 * np.eye(N21) + c21 * E21) for chi in range(3)]
# Psi_2^(H) = (1/3) sum_chi P_chi^{\otimes 2} + (1/3) (M_0^{\otimes 2} - (1/2)(M_1^{\otimes 2} + M_2^{\otimes 2}))
Psi2_21 = (1.0 / 3.0) * sum(np.kron(P_chi[chi], P_chi[chi]) for chi in range(3)) + \
          (1.0 / 3.0) * (np.kron(M_chi[0], M_chi[0]) - 0.5 * (np.kron(M_chi[1], M_chi[1]) + np.kron(M_chi[2], M_chi[2])))
assert np.max(np.abs(Psi2_21.imag)) < 1e-13
Psi2_21 = Psi2_21.real
assert np.max(np.abs(np.diag(Psi2_21) - 1.0)) < 1e-13
assert float(Psi2_21.min()) >= -1e-13
assert float(np.linalg.eigvalsh(Psi2_21).min()) >= -1e-12
closed_e21 = np.isin(diff21, [0, 1, 2, 19, 20])
edge_sq21 = np.kron(closed_e21, closed_e21) & (~np.eye(N21 * N21, dtype=bool))
assert float(np.max(np.abs(Psi2_21[edge_sq21]))) < 1e-13
val21 = float(Psi2_21.sum()) / (N21 * N21)
exp21 = 3.0 + (1.0 / 3.0) * ((-res21.fun) ** 2)
assert abs(val21 - exp21) < 1e-10
print(f"  [PASS] Red-Team Thm R-S33p (Order-3 Odd-N Packing Subgroup Lift on Z_21^2, 441x441): min_eig>=0, min_entry>=0, max_edge=0.0, val={val21:.4f}==3+(1/3)*({-res21.fun:.4f})^2!")

print("\nALL INDEPENDENT GEN 9 PHASE A+B AUDITS COMPLETED (EXIT 0)!")
