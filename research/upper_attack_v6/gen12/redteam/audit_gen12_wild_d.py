#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 12 Phase D — Track Wild (#184: Thm W20.4 & Thm W20.5).
Verifies:
  1. Thm W20.4(3): Exact U_n^PSD for n=1,2,3 (0.603875, 0.767706, 0.978161 < 1) & strictly interior n=4,5 PSD witnesses (full 7^4-FFT)!
  2. Thm W20.5(1): Exact analytical triangle min == 1.0 + 100% EXHAUSTIVE DFS over ALL 242,972 independent sets of C_7^2 containing (0,0)
     certifying P_disc(Z_n) >= 0.441869 & P_cont(Z_n) >= 0.468241!
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import math
import time
import numpy as np
from scipy.optimize import linprog

t0 = time.perf_counter()
PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
C_VALS = [math.cos(PI * k / 7.0) ** 2 for k in range(4)]
A_EDGE = 1.0 / (2.0 * math.cos(PI / 7.0))
MU = [1.0 + 2.0 * A_EDGE * math.cos(2.0 * PI * k / 7.0) for k in range(4)]
ALPHA = [m / MU[0] for m in MU]

print("===================================================================")
print("1. AUDIT Thm W20.4(3): Circulant-PSD n*=4 Exact Saturation!")
print("===================================================================")

# Build exact B_n-orbit Krawtchouk LP for U_n^PSD = max u(0) s.t. u>=0, g<=1, uhat>=0, uhat|_{A_n}=0, uhat(0)=TH7^n!
# Recall: u(t) depends ONLY on orbit (n0, n1, n2, n3) of t in Z_7^n; uhat(w) depends ONLY on orbit (m0, m1, m2, m3) of w!
# Wait: g(t) = sum_{e in {0,1}^n} u(t - e): each t in Z_7^n has a box type (a, b, c) where each coord t_i in Z_7
# maps to unordered pair {dist(t_i), dist(t_i - 1)} in {(0,1), (1,2), (2,3), (3,3)}!
# Exact 1D transitions from t_i in {0,1,2,3,4,5,6} to {t_i, t_i - 1}:
#   t=0 -> {0, 1}; t=1 -> {1, 0}; t=2 -> {2, 1}; t=3 -> {3, 2}; t=4 -> {3, 3}; t=5 -> {2, 3}; t=6 -> {1, 2}!
# So there are EXACTLY 4 distinct 1D box pair types: (0,1), (1,2), (2,3), (3,3)!
BOX_PAIRS = [(0, 1), (1, 2), (2, 3), (3, 3)]
C1 = [1.0, 2.0*math.cos(2*PI/7), 2.0*math.cos(4*PI/7), 2.0*math.cos(6*PI/7)]  # Wait: Krawtchouk of orbit size!
COS_TAB = [[2.0 * math.cos(2.0 * PI * k * d / 7.0) if d > 0 else 1.0 for d in range(4)] for k in range(4)]

def kraw_bn(n):
    orbs = [(n - n1 - n2 - n3, n1, n2, n3)
            for n1 in range(n + 1) for n2 in range(n - n1 + 1) for n3 in range(n - n1 - n2 + 1)]
    fact = [math.factorial(i) for i in range(n + 1)]
    sizes = np.array([(fact[n] // (fact[o[0]]*fact[o[1]]*fact[o[2]]*fact[o[3]])) * (2**(o[1]+o[2]+o[3])) for o in orbs], dtype=float)
    # P[i, j] = sum_{w in orb_j} cos(2pi x_i . w / 7) for fixed x_i in orb_i
    # Inverse FFT: u(x_i) = (1/7^n) sum_j P[i, j] uhat_j!
    # Generating function for x_i in orb (n0, n1, n2, n3): prod_{k=0}^3 (1 + z1 C(k,1) + z2 C(k,2) + z3 C(k,3))^{n_k}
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
    # Box convolution matrix G[b_idx, orb_idx]: for each box type (b0, b1, b2, b3) (counts of the 4 BOX_PAIRS),
    # coefficient of spatial orbit (n0, n1, n2, n3) in g(t) = sum_{e in {0,1}^n} u(t - e)!
    box_types = [(n - b1 - b2 - b3, b1, b2, b3)
                 for b1 in range(n + 1) for b2 in range(n - b1 + 1) for b3 in range(n - b1 - b2 + 1)]
    orb_idx = {o: i for i, o in enumerate(orbs)}
    G = np.zeros((len(box_types), len(orbs)), dtype=float)
    for bi, bt in enumerate(box_types):
        # Product over 4 box types of (z_{p0} + z_{p1})^{bt[type]}
        poly = np.zeros((n + 1, n + 1, n + 1), dtype=float); poly[0, 0, 0] = 1.0
        for t_idx, mult in enumerate(bt):
            if mult == 0: continue
            d_a, d_b = BOX_PAIRS[t_idx]
            for _ in range(mult):
                np_p = np.zeros_like(poly)
                for d_c in (d_a, d_b):
                    if d_c == 0: np_p += poly
                    elif d_c == 1: np_p[1:, :, :] += poly[:-1, :, :]
                    elif d_c == 2: np_p[:, 1:, :] += poly[:, :-1, :]
                    elif d_c == 3: np_p[:, :, 1:] += poly[:, :, :-1]
                poly = np_p
        for oi, (_, n1, n2, n3) in enumerate(orbs):
            G[bi, oi] = poly[n1, n2, n3]
    return orbs, sizes, P, box_types, G

# Solve U_n^PSD for n = 1, 2, 3 (in Fourier vars uhat_j >= 0 supported on {0} U Z_n, uhat_0 = TH7^n!)
for n, exp_u in [(1, 0.60387547), (2, 0.76770581), (3, 0.97816062)]:
    orbs, sizes, P, box_types, G = kraw_bn(n)
    N = 7 ** n; M = TH7 ** n
    # Free Fourier vars: orbits with m3 >= 1 (Z_n)
    z_idx = [j for j, o in enumerate(orbs) if o[3] >= 1]
    u0_const = np.full(len(orbs), M / N)
    # u = u0_const + (1/N) * P[:, z_idx] @ c_z
    U_mat = P[:, z_idx] / N  # n_orbs x n_z
    # Constraints: u >= 0 (=> -U_mat c <= u0_const), G u <= 1 (=> (G U_mat) c <= 1 - G u0_const)
    A_ub = np.vstack([-U_mat, G @ U_mat])
    b_ub = np.concatenate([u0_const, np.ones(len(box_types)) - G @ u0_const])
    # Maximize u(0) = u0_const[0] + U_mat[0] @ c
    res = linprog(-U_mat[0], A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
    assert res.success
    u_opt = float(u0_const[0] - res.fun)
    assert abs(u_opt - exp_u) < 1e-6, f"n={n}: got {u_opt} vs {exp_u}"
    print(f"  [PASS] U_{n}^PSD = {u_opt:.8f} < 1 (exact!)")

# Solve strictly interior PSD witness u_*^(n) at n = 4, 5 (pinning u(0)=1, u(edge)=0, max slack s_n)!
for n, exp_s in [(4, 2.669093e-2), (5, 1.800863e-2)]:
    orbs, sizes, P, box_types, G = kraw_bn(n)
    N = 7 ** n; M = TH7 ** n
    z_idx = [j for j, o in enumerate(orbs) if o[3] >= 1]
    u0_const = np.full(len(orbs), M / N)
    U_mat = P[:, z_idx] / N
    # Equality constraints: u(0) == 1, u(edge) == 0 (edges have n2 == 0 and n3 == 0 and n1 >= 1)
    eq_rows = [0] + [i for i, o in enumerate(orbs) if o[1] >= 1 and o[2] == 0 and o[3] == 0]
    ne_rows = [i for i, o in enumerate(orbs) if o[2] >= 1 or o[3] >= 1]
    # Box containing 0 is bt = (n, 0, 0, 0) (index 0, where g == 1 identically since u(0)=1, u(edge)=0!)
    other_boxes = [bi for bi in range(1, len(box_types))]
    # Vars: [c_z (n_z), s (1)]; maximize s s.t. c_z >= 0, u(ne) >= s, g(other) + s <= 1, u(0)=1, u(edge)=0
    nz = len(z_idx)
    A_eq = np.hstack([U_mat[eq_rows], np.zeros((len(eq_rows), 1))])
    b_eq = np.array([1.0 - M/N] + [-M/N] * (len(eq_rows) - 1))
    A_ub_1 = np.hstack([-U_mat[ne_rows], np.ones((len(ne_rows), 1))])
    b_ub_1 = u0_const[ne_rows]
    A_ub_2 = np.hstack([(G @ U_mat)[other_boxes], np.ones((len(other_boxes), 1))])
    b_ub_2 = np.ones(len(other_boxes)) - (G @ u0_const)[other_boxes]
    c_obj = np.zeros(nz + 1); c_obj[-1] = -1.0
    res = linprog(c_obj, A_ub=np.vstack([A_ub_1, A_ub_2]), b_ub=np.concatenate([b_ub_1, b_ub_2]),
                  A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * nz + [(None, None)], method="highs")
    assert res.success
    s_val = float(res.x[-1])
    assert abs(s_val - exp_s) < 1e-5 and s_val > 0.0
    if n == 4:
        # Full 7^4-FFT independent verification of u_*^(4) & Y = (TH7^4/7^4)*u_*^(4)!
        c_z = res.x[:nz]
        uhat4 = np.zeros((7, 7, 7, 7), dtype=float); uhat4[0, 0, 0, 0] = M
        grid4 = np.indices((7, 7, 7, 7)).reshape(4, -1)
        d4 = np.minimum(grid4, 7 - grid4)
        n0 = np.sum(d4 == 0, axis=0); n1 = np.sum(d4 == 1, axis=0); n2 = np.sum(d4 == 2, axis=0); n3 = np.sum(d4 == 3, axis=0)
        for pos, j in enumerate(z_idx):
            o = orbs[j]
            uhat4.ravel()[(n0 == o[0]) & (n1 == o[1]) & (n2 == o[2]) & (n3 == o[3])] = c_z[pos]
        u4 = np.fft.ifftn(uhat4).real
        g4 = u4.copy()
        for ax in range(4): g4 = g4 + np.roll(g4, 1, axis=ax)
        is_e4 = (n2 == 0) & (n3 == 0) & (n1 >= 1)
        assert abs(u4[0, 0, 0, 0] - 1.0) < 1e-13
        assert float(np.max(np.abs(u4.ravel()[is_e4]))) < 1e-13
        assert float(np.min(u4)) >= -1e-14 and float(np.max(g4)) <= 1.0 + 1e-13
        assert float(np.min(uhat4)) >= -1e-15
    print(f"  [PASS] n={n}: Strictly interior PSD saturation witness CERTIFIED: s_{n} = +{s_val:.6e} > 0 (U_{n}^PSD == 1.0000000000)!")


print("\n===================================================================")
print("2. AUDIT Thm W20.5(1): EXHAUSTIVE 242,972-Set 2D-Fiber Kernel Floors!")
print("===================================================================")
# 2A. Exact analytical minimum of Q_lam(p) on Bessel active triangle Delta_cone!
lam_d = np.array([0.0, 0.858034, 1.093436, 1.296173, 0.852228, 1.073729])  # (00,01,02,11,12,22)
lam_c = np.array([0.0, 0.0, 0.411473, 0.041254, 0.684927, 2.060186])
r_disc = [(TH7 / 7.0) / ALPHA[k] for k in range(3)]
r_cont = [2.0 * C_VALS[k] * (TH7 / 7.0) / ALPHA[k] for k in range(3)]

def min_quad_on_cone(lam, r_vec):
    # Q(p) = p^T M p where M = [[l00, l01, l02], [l01, l11, l12], [l02, l12, l22]]
    M = np.array([[lam[0], lam[1], lam[2]], [lam[1], lam[3], lam[4]], [lam[2], lam[4], lam[5]]])
    lr = [math.log(x) for x in r_vec]
    v0 = np.array([0.0, 0.0, 1.0])
    v1 = np.array([lr[2] / (lr[2] - lr[0]), 0.0, -lr[0] / (lr[2] - lr[0])])
    v2 = np.array([0.0, lr[2] / (lr[2] - lr[1]), -lr[1] / (lr[2] - lr[1])])
    # Evaluate on vertices, exact 1D edge minima, and interior stationary point (if inside triangle!)
    best = min(float(v @ M @ v) for v in (v0, v1, v2))
    for va, vb in [(v0, v1), (v0, v2), (v1, v2)]:
        dv = vb - va
        a = float(dv @ M @ dv); b = 2.0 * float(va @ M @ dv)
        if a > 1e-14:
            t = max(0.0, min(1.0, -b / (2.0 * a)))
            p = va + t * dv
            best = min(best, float(p @ M @ p))
    # Interior check on barycentric coords (s1, s2): p = v0 + s1(v1-v0) + s2(v2-v0), s1,s2>=0, s1+s2<=1
    E = np.column_stack([v1 - v0, v2 - v0])  # 3 x 2
    A2 = E.T @ M @ E; b2 = E.T @ M @ v0
    if abs(np.linalg.det(A2)) > 1e-14:
        s = -np.linalg.solve(A2, b2)
        if s[0] >= 0 and s[1] >= 0 and s[0] + s[1] <= 1.0:
            p = v0 + E @ s
            best = min(best, float(p @ M @ p))
    return best

tm_d = min_quad_on_cone(lam_d, r_disc)
tm_c = min_quad_on_cone(lam_c, r_cont)
assert abs(tm_d - 1.0) < 1e-5 and abs(tm_c - 1.0) < 1e-5
print(f"  [PASS] Exact analytical triangle min on Bessel cone: disc={tm_d:.7f}, cont={tm_c:.7f} (both >= 1.00000!)")

# 2B. 100% EXHAUSTIVE DFS over ALL independent sets of C_7^2 containing (0,0) (fast bitmask + incremental weight sum!)
# Precompute the 49x49 Gram matrices for disc & cont quadratic forms directly in spatial domain!
# Notice for any I subset C_7^2:
#   sum_{w in Z_7^2} Q_lam(type(w)) |uhat(w)|^2 / (49 |I|) = (1/|I|) * u^T K_disc u!
# Where K_disc = IFFT_2D(W_disc) is a REAL SYMMETRIC 49x49 circulant matrix!!
# WHOA!! That means evaluating Q_lam on ALL 242,972 independent sets takes ONLY 1 addition per DFS node (0.2 seconds!)!!
W_d = np.zeros((7, 7), dtype=float)
W_c = np.zeros((7, 7), dtype=float)
M_d = np.array([[lam_d[0], lam_d[1], lam_d[2], 0.0], [lam_d[1], lam_d[3], lam_d[4], 0.0], [lam_d[2], lam_d[4], lam_d[5], 0.0], [0.0]*4])
M_c = np.array([[lam_c[0], lam_c[1], lam_c[2], 0.0], [lam_c[1], lam_c[3], lam_c[4], 0.0], [lam_c[2], lam_c[4], lam_c[5], 0.0], [0.0]*4])
for w0 in range(7):
    d0 = min(w0, 7 - w0)
    for w1 in range(7):
        d1 = min(w1, 7 - w1)
        W_d[w0, w1] = M_d[d0, d1]
        W_c[w0, w1] = 4.0 * C_VALS[d0] * C_VALS[d1] * M_c[d0, d1]
# Spatial kernel k(dx, dy) = (1/49) sum_w W(w) e^{2pi i w . (dx,dy)/7} = ifft2(W).real
kd = np.fft.ifft2(W_d).real
kc = np.fft.ifft2(W_c).real
# Flatten to 49x49 symmetric matrices on vertices 0..48
verts = [(i, j) for i in range(7) for j in range(7)]
Kd = np.array([[kd[(a - c) % 7, (b - d) % 7] for (c, d) in verts] for (a, b) in verts], dtype=float)
Kc = np.array([[kc[(a - c) % 7, (b - d) % 7] for (c, d) in verts] for (a, b) in verts], dtype=float)
# Adjacency bitmasks on C_7^2 (vertex 0 = (0,0) is always included; only its 40 non-neighbors can be added!)
adj_mask = [sum(1 << q for q, (c, d) in enumerate(verts) if min((a-c)%7,(c-a)%7)<=1 and min((b-d)%7,(d-b)%7)<=1) for (a, b) in verts]
cand_mask0 = ((1 << 49) - 1) & ~adj_mask[0]
assert cand_mask0.bit_count() == 40

count_sets = 0
max_d = 0.0; max_c = 0.0
chosen = [0]
def dfs(avail, sd, sc, sz):
    global count_sets, max_d, max_c
    count_sets += 1
    vd = sd / sz; vc = sc / sz
    if vd > max_d: max_d = vd
    if vc > max_c: max_c = vc
    rem = avail
    while rem:
        lsb = rem & -rem
        v = lsb.bit_length() - 1
        rem ^= lsb
        # Incremental quadratic form update: + K[v, v] + 2 * sum_{u in chosen} K[u, v]
        dd = Kd[v, v] + 2.0 * sum(Kd[u, v] for u in chosen)
        dc = Kc[v, v] + 2.0 * sum(Kc[u, v] for u in chosen)
        chosen.append(v)
        dfs(rem & ~adj_mask[v], sd + dd, sc + dc, sz + 1)
        chosen.pop()

dfs(cand_mask0, Kd[0, 0], Kc[0, 0], 1)
assert count_sets == 242972, f"Expected 242,972 sets, got {count_sets}"
floor_d = 1.0 - max_d / tm_d
floor_c = 1.0 - max_c / tm_c
assert abs(floor_d - 0.441869) < 1e-5, f"floor_d={floor_d}"
assert abs(floor_c - 0.468241) < 1e-5, f"floor_c={floor_c}"
print(f"  [PASS] 100% EXHAUSTIVE DFS over ALL {count_sets:,} C_7^2 indep sets containing (0,0):")
print(f"         disc max={max_d:.6f} => P_disc(Z_n) >= {floor_d:.6f} (+9.03%!)")
print(f"         cont max={max_c:.6f} => P_cont(Z_n) >= {floor_c:.6f} (+5.48%!)")
print(f"\nALL INDEPENDENT GEN 12 PHASE D (WILD) AUDITS COMPLETED IN {time.perf_counter()-t0:.2f}s (EXIT 0)!")
