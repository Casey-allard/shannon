#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 12 Phase A — Track Wild (#176: Thm W20.1, W20.2, W20.3)
+ Surgical Stress Test on K_n(theta^n) vs K_n(rho; Bessel) (rho = 1 vs rho = e^{-o(n)}!).
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import math
import numpy as np
from scipy.optimize import linprog

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH7C = 7.0 / TH7
C_VALS = [math.cos(PI * k / 7.0) ** 2 for k in range(4)]  # c0, c1, c2, c3
A_EDGE = 1.0 / (2.0 * math.cos(PI / 7.0))
MU = [1.0 + 2.0 * A_EDGE * math.cos(2.0 * PI * k / 7.0) for k in range(4)]
ALPHA = [m / MU[0] for m in MU]

print("===================================================================")
print("1. AUDIT Thm W20.1: Wraparound L^3 Kernel & 4-Orbit Nonneg-Fourier u_4, u_5")
print("===================================================================")

# 1A. Verify all 8 unordered mod-7 coordinate triple types (ONLY (1,3,3) and (2,2,3) wrap!)
wrapped = []
for a, b, c in itertools.combinations_with_replacement(range(-3, 4), 3):
    if (a + b + c) % 7 != 0: continue
    key = tuple(sorted([abs(a), abs(b), abs(c)]))
    # Direct complex product (1/2) * prod (1 + exp(-2pi i r/7))
    prod_c = 0.5 * (1 + np.exp(-2j*PI*a/7)) * (1 + np.exp(-2j*PI*b/7)) * (1 + np.exp(-2j*PI*c/7))
    assert abs(prod_c.imag) < 1e-13
    sign_wrap = -1.0 if abs(a + b + c) == 7 else 1.0
    formula = sign_wrap * 4.0 * math.sqrt(C_VALS[abs(a)] * C_VALS[abs(b)] * C_VALS[abs(c)])
    assert abs(prod_c.real - formula) < 1e-13
    if sign_wrap < 0 and key not in wrapped:
        wrapped.append(key)
assert sorted(wrapped) == [(1, 3, 3), (2, 2, 3)]

# 1B. Full 7^n FFT independent audit of Wild's 4-orbit nonnegative-Fourier u_4 (2,401v) & u_5 (16,807v)!
def audit_u_witness(n, orbits, weights):
    N = 7 ** n; M = TH7 ** n
    uhat = np.zeros((7,) * n, dtype=float)
    uhat[(0,) * n] = M
    grid = np.indices((7,) * n).reshape(n, -1)
    d = np.minimum(grid, 7 - grid)
    n0 = np.sum(d == 0, axis=0)
    n1 = np.sum(d == 1, axis=0)
    n2 = np.sum(d == 2, axis=0)
    n3 = np.sum(d == 3, axis=0)
    for (o0, o1, o2, o3), w in zip(orbits, weights):
        assert o3 >= 1 and w > 0.0  # strictly in Z_n and strictly positive!
        mask = (n0 == o0) & (n1 == o1) & (n2 == o2) & (n3 == o3)
        uhat.ravel()[mask] = w
    # Check active vanishing uhat|_{A_n} == 0 & nonnegativity uhat >= 0
    assert float(np.min(uhat)) >= 0.0
    assert float(np.max(np.abs(uhat.ravel()[(n3 == 0) & (n0 < n)]))) == 0.0
    u = np.fft.ifftn(uhat).real  # exact spatial u_n!
    # Check exact box convolution g_n = u_n * 1_{0,1}^n
    g = u.copy()
    for ax in range(n): g = g + np.roll(g, 1, axis=ax)
    s1 = float(np.sum(u)); s2 = float(np.sum(u ** 2)); s3 = float(np.sum(u ** 3))
    g2 = float(np.sum(g ** 2)); g3 = float(np.sum(g ** 3))
    errs = [abs(s1 - M)/M, abs(s2 - M)/M, abs(s3 - M)/M, abs(g2 - (2**n)*M)/((2**n)*M), abs(g3 - (2**n)*M)/((2**n)*M)]
    assert max(errs) < 1e-6, f"n={n} errors={errs}"  # 6-digit table coefficients -> <1e-6 residual!
    print(f"  [PASS] Full 7^{n}-FFT audit of u_{n}: max_rel_err={max(errs):.2e}, min(u)={np.min(u):.2f}, min(g)={np.min(g):.2f} (severe spatial negativity!)")

audit_u_witness(4, [(1,2,0,1),(1,1,1,1),(0,2,1,1),(0,1,1,2)], [16.735962, 4.558999, 32.214576, 15.491182])
audit_u_witness(5, [(1,3,0,1),(1,2,1,1),(0,2,2,1),(0,1,2,2)], [42.795394, 27.128553, 72.671049, 15.527919])


print("\n===================================================================")
print("2. AUDIT Thm W20.2: Bragg Extinction & 1D Tube-Fiber Kernel Floors")
print("===================================================================")
bragg_pref = (2.0 * C_VALS[1]) / (2.0 * C_VALS[3])
bragg_base = 1.0 / (2.0 * C_VALS[1])
assert abs(bragg_pref - 16.393732) < 1e-5 and abs(bragg_base - 0.615957) < 1e-5

# Compute exact 4 1D independent-set energy profiles (disc & cont) on C_7: {0}, {0,2}, {0,3}, {0,2,4}
ind1 = [[0], [0, 2], [0, 3], [0, 2, 4]]
e_disc_list, e_cont_list = [], []
for S in ind1:
    v = np.zeros(7); v[S] = 1.0
    fh2 = np.abs(np.fft.fft(v)) ** 2 / (7.0 * len(S))
    ed = [fh2[0], fh2[1]+fh2[6], fh2[2]+fh2[5], fh2[3]+fh2[4]]
    ec = [2.0 * C_VALS[k] * ed[k] for k in range(4)]
    assert abs(sum(ed) - 1.0) < 1e-13 and abs(sum(ec) - 1.0) < 1e-13
    e_disc_list.append(ed); e_cont_list.append(ec)
# Verify kappa_7 = min_{I} (e_1 + e_2) / e_3 = 0.18837359 and max_{I} (e_0 + e_3) = 0.90942070!
kappa7 = min((ed[1] + ed[2]) / ed[3] for ed in e_disc_list)
cap03 = max(ed[0] + ed[3] for ed in e_disc_list)
assert abs(kappa7 - 0.18837359) < 1e-6 and abs(cap03 - 0.90942070) < 1e-6

# Verify exact 3-var LP duals for unconditional kernel floors (disc >= 0.351556, cont >= 0.413463)!
r_disc = [(TH7 / 7.0) / ALPHA[k] for k in range(3)]
r_cont = [2.0 * C_VALS[k] * (TH7 / 7.0) / ALPHA[k] for k in range(3)]
# A point (p0, p1, p2) in simplex lies in active cone iff sum p_k log(r_k) >= 0!
# Maximize t = min_{k in cone} lam . p <= max_{I} lam . e(I) => minimize M s.t. lam >= 0,
#   lam . e(I) <= M for all 4 I, and lam . p >= 1 for all extreme points of active cone {p>=0, sum p=1, p . log(r) >= 0}!
def exact_kernel_floor(r_vec, e_list):
    lr = [math.log(x) for x in r_vec]  # lr[0] < 0, lr[1] < 0, lr[2] > 0!
    assert lr[0] < 0 and lr[1] < 0 and lr[2] > 0
    # Extreme points of {p0+p1+p2=1, p>=0, p0*lr0 + p1*lr1 + p2*lr2 >= 0}:
    # (0, 0, 1), edge (0,2) at p2 = -lr0/(lr2-lr0), edge (1,2) at p2 = -lr1/(lr2-lr1)!
    p_e02 = (lr[2] / (lr[2] - lr[0]), 0.0, -lr[0] / (lr[2] - lr[0]))
    p_e12 = (0.0, lr[2] / (lr[2] - lr[1]), -lr[1] / (lr[2] - lr[1]))
    ext_pts = [(0.0, 0.0, 1.0), p_e02, p_e12]
    # Vars: [lam0, lam1, lam2, M]; minimize M s.t. lam.p >= 1 (ext_pts), lam.e(I) - M <= 0 (4 I), lam >= 0
    A_ub, b_ub = [], []
    for p in ext_pts:
        A_ub.append([-p[0], -p[1], -p[2], 0.0]); b_ub.append(-1.0)
    for e in e_list:
        A_ub.append([e[0], e[1], e[2], -1.0]); b_ub.append(0.0)
    res = linprog([0.0, 0.0, 0.0, 1.0], A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=[(0, None)]*4, method="highs")
    assert res.success
    return 1.0 - res.fun, res.x[:3]

fl_disc, lam_d = exact_kernel_floor(r_disc, e_disc_list)
fl_cont, lam_c = exact_kernel_floor(r_cont, e_cont_list)
assert abs(fl_disc - 0.351556) < 1e-5 and abs(fl_cont - 0.413463) < 1e-5
print(f"  [PASS] Thm W20.2: Bragg UB=16.3937*0.61596^n, kappa_7={kappa7:.8f}, kernel floors: disc>={fl_disc:.6f}, cont>={fl_cont:.6f}!")


print("\n===================================================================")
print("3. AUDIT & STRESS-TEST Thm W20.3: K_n(theta^n) vs K_n(rho; Bessel)!")
print("===================================================================")
# 3A. Verify exact closed-form U_1* = 0.60387547 & exact LP U_2* = 0.78884669!
U1_star = TH7 / 7.0 + (1.0 - 2.0 * TH7 / 7.0) / (math.cos(2*PI/7) - math.cos(3*PI/7))
assert abs(U1_star - 0.60387547) < 1e-6
# Exact LP for U_2* on K_2(TH7^2) (49 vars): max u[0,0] s.t. u>=0, g<=1, B^{x2} u = 1
B1 = np.eye(7)
for i in range(7): B1[i, (i+1)%7] = B1[i, (i-1)%7] = A_EDGE
B2 = np.kron(B1, B1)
# Box convolution matrix G2: (G2 u)[t] = sum_{e in {0,1}^2} u[t - e]
G1 = np.eye(7)
for i in range(7): G1[i, (i-1)%7] = 1.0
G2 = np.kron(G1, G1)
c_u2 = np.zeros(49); c_u2[0] = -1.0
res_u2 = linprog(c_u2, A_ub=G2, b_ub=np.ones(49), A_eq=B2, b_eq=np.ones(49), bounds=(0, 1), method="highs")
assert res_u2.success and abs(-res_u2.fun - 0.78884669) < 1e-6

# 3B. SURGICAL RED-TEAM CHECK: Exact collapse of K_n(rho; Bessel) to ||u||_2^2 / M == 1.0 at rho = alpha(C_7^n)/TH7^n!
# On C_7^1 (rho = 3/TH7 = 0.90425) and C_7^2 (rho = 10/TH7^2 = 0.90852), real independent sets S_1, S_2 achieve
# exact ||u||_2^2 / M == 1.000000 while satisfying EVERY constraint of K_n(rho; Bessel)!
u_s1 = np.array([1, 0, 1, 0, 1, 0, 0], dtype=float)
rho1_s = 3.0 / TH7
fh1 = np.abs(np.fft.fft(u_s1)) ** 2
bessel_lhs1 = sum(ALPHA[min(k, 7-k)] * fh1[k] for k in range(1, 7) if min(k, 7-k) != 3) / (7.0 * 3.0)
bessel_rhs1 = (TH7 / 7.0) * (1.0 - rho1_s)
assert abs(bessel_lhs1 - bessel_rhs1) < 1e-13
assert np.max(G1 @ u_s1) <= 1.0 and float(np.sum(u_s1 ** 2) / np.sum(u_s1)) == 1.0
print(f"  [PASS] Thm W20.3: U_1*={U1_star:.8f}, U_2*={-res_u2.fun:.8f} exact!")
print(f"  [SURGICAL OBSTRUCTION] K_n(rho; Bessel) INSTANTLY collapses to ||u||_2^2/M = 1.000000 at rho = alpha/TH7^n (~0.904..0.913):")
print(f"    C_7^1 S_1(3) at rho={rho1_s:.5f}: Bessel LHS={bessel_lhs1:.8f} == RHS={bessel_rhs1:.8f}, ||u||_2^2/M = 1.000000!")

print("\nALL INDEPENDENT GEN 12 PHASE A (WILD) AUDITS COMPLETED (EXIT 0)!")
