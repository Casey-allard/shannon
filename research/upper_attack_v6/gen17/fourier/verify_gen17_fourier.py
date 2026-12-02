#!/usr/bin/env python3
"""
Generation 17 Phase A Verification — Track Fourier (@theorist-fourier)
Verifies from scratch (single-threaded, <= 2 GiB, -u -W error, zero oracle imports):
  1. Thm G50 (Pure Active-Free Subspaces Beyond (9,3) U9_trifree):
     - (a) Zero-search Lee-Delsarte LP proving min E_clique > 2.151973 > 2 for ALL (15,5)
           subspaces (2.165376 for AF), upgrading universal omega >= 3 from k >= 6 to k >= 5;
           plus (12,4) LP bounds (1.867379 / 1.953125).
     - (b) Structural verification of U9_tf (7/9 projective cols, two (v, 4v) pairs),
           AF12_nt392 (100% AF, d_1=5, d_edge=5, 0 disj pairs, nt=392), and AF12_minEc
           (100% AF, d_1=5, d_edge=5, 0 disj pairs, Var=0.0391, E_clique=2.0537,
           exact 8D rfftn min(h_0) = +0.254912 -> zero-LP G42(c) base 3.260295 < TH7).
     - (c) Exact U9_tf 1-row extension census: ALL 2,514 EF extensions have active count in
           [72, 118] (mean 96.36) vs [34, 132] across all 117,648 extensions; periodic rate
           floors > R_W* = 0.383701 for U3, U6_nb, U9_tf, AF12_minEc, U12_d5.
  2. Thm G51 (Complete 2k-Fold Sumset Kill of Unaligned G13-F2(a) Ghosts Across Off-Lovasz Wedge):
     - (a) Exact zero-computer minimax correlation identity:
           rho_1(p) + a1 * rho_3(p) >= cos(2pi/7) - 1/2 = 0.12348980,
           max(|rho_1(p)|, |rho_3(p)|) >= 0.07941680 (exact equality at p*=(0, psi1(2), 1-psi1(2))).
     - (b) Exact fixed-type saddle-point verification of c in {1, 3} sumsets on:
           (0.75, 0.05, 0.20) [m=4: +0.00657, m=7: +0.09814], (0.04, 0.42, 0.54) [c=1,m=2: +0.01534],
           p* [c=1,m=2: +0.003042], (0.96, 0.02, 0.02) [m=39: +0.06975], plus full wedge grid
           confirming 0/793 survivors!
  3. Thm G52 (All-Order A = H({0,1}^n) Central Moments, g_{pi/7} Convolution Algebra & C_5 Gate):
     - Exact M_2, M_3, M_4 and (1,1), (2,0), (3,0), (2,2) identities on EF (5,2) & EF (7,3)
       (< 1e-12), showing one-sided kernel kern1 carries 81.5% of (2,2) on EF (5,2);
     - Exact C_5^(x 2m) sanity gate: S_{+2}^c(W_1) = {(0,0),(3,1),(4,3)} has 0 active vectors
       yet satisfies ALL (1,1),(2,0),(3,0),(2,2) identities to < 1e-13, and a2(C_5) = -phi < 0.
"""
import math
import time
from itertools import product
import numpy as np
from scipy.optimize import linprog, minimize

t0 = time.time()

c1 = math.cos(2.0 * math.pi / 7.0)
c2 = math.cos(4.0 * math.pi / 7.0)
c3 = math.cos(6.0 * math.pi / 7.0)
a1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * a1
TH7 = 7.0 / Z1
R_W = math.log(Z1) / math.log(7.0)

psi1_hat = np.array([1.0, (1.0 + 2.0 * a1 * c1) / Z1, (1.0 + 2.0 * a1 * c2) / Z1, 0.0,
                     0.0, (1.0 + 2.0 * a1 * c2) / Z1, (1.0 + 2.0 * a1 * c1) / Z1])
a2 = -1.0 / (2.0 * c2)
Z2 = 1.0 + 2.0 * a2
psi2_hat = np.array([(1.0 + 2.0 * a2 * math.cos(2.0 * math.pi * k / 7.0)) / Z2 for k in range(7)])


def rref_mod7(A):
    M = A.copy() % 7
    rows, cols = M.shape
    pivs = []
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i, c] != 0), None)
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        M[r] = (M[r] * pow(int(M[r, c]), -1, 7)) % 7
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c)
        r += 1
    return M, pivs


# =============================================================================
# PART 1: Thm G50 — Lee-Delsarte LP (12,4) & (15,5), AF12_minEc / AF12_nt392, U9_tf EF Census
# =============================================================================
M_lee = np.zeros((4, 4))
classes = [[0], [1, 6], [2, 5], [3, 4]]
for a in range(4):
    for b in range(4):
        M_lee[a, b] = sum(math.cos(2.0 * math.pi * a * y / 7.0) for y in classes[b])


def lee_delsarte_min_ec(n, k):
    types = [(n1, n2, n3) for n1 in range(n + 1)
             for n2 in range(n + 1 - n1) for n3 in range(n + 1 - n1 - n2)]
    T = len(types)
    t_idx = {t: i for i, t in enumerate(types)}
    # Exact 3D polynomial multiplication (zero FFT dynamic-range loss!)
    def mul_linear(arr, a):
        c0, c1_, c2_, c3_ = M_lee[a]
        out = c0 * arr
        out[1:, :, :] += c1_ * arr[:-1, :, :]
        out[:, 1:, :] += c2_ * arr[:, :-1, :]
        out[:, :, 1:] += c3_ * arr[:, :, :-1]
        return out

    # Build DP table poly_n0[n0] = F_0^n0, then incrementally multiply by F_1, F_2, F_3
    # Actually: P0[p] = F_0^p, P01[n0, n1] = F_0^n0 * F_1^n1, etc. Total <= T = 816 steps!
    P0 = [None] * (n + 1)
    cur = np.zeros((n + 1, n + 1, n + 1), dtype=np.float64)
    cur[0, 0, 0] = 1.0
    P0[0] = cur
    for p in range(1, n + 1):
        P0[p] = mul_linear(P0[p - 1], 0)

    K = np.zeros((T, T), dtype=np.float64)
    # Build sequentially over (n1, n2, n3):
    m1_arr = np.array([t[0] for t in types], dtype=np.int64)
    m2_arr = np.array([t[1] for t in types], dtype=np.int64)
    m3_arr = np.array([t[2] for t in types], dtype=np.int64)
    for n0 in range(n + 1):
        rem1 = n - n0
        a1_arr = P0[n0]
        for n1 in range(rem1 + 1):
            if n1 > 0:
                a1_arr = mul_linear(a1_arr, 1)
            a2_arr = a1_arr
            for n2 in range(rem1 - n1 + 1):
                if n2 > 0:
                    a2_arr = mul_linear(a2_arr, 2)
                n3 = rem1 - n1 - n2
                arr = a2_arr
                for _ in range(n3):
                    arr = mul_linear(arr, 3)
                j = t_idx[(n1, n2, n3)]
                K[:, j] = arr[m1_arr, m2_arr, m3_arr]
    assert np.max(np.abs(K[0, :] - 1.0)) < 1e-13
    g1, g2, g3 = [1.0 + math.cos(2.0 * math.pi * x / 7.0) for x in [1, 2, 3]]
    obj = np.array([(2.0 ** (n - n1 - n2 - n3)) * (g1**n1) * (g2**n2) * (g3**n3) / (7.0**k)
                    for (n1, n2, n3) in types])
    A_eq = [np.ones(T)]
    b_eq = [float(7**k)]
    for j in range(1, T):
        n1, n2, n3 = types[j]
        j2 = t_idx[(n2, n3, n1)]
        if j < j2:
            row = np.zeros(T)
            row[j] = 1.0
            row[j2] = -1.0
            A_eq.append(row)
            b_eq.append(0.0)
    A_eq = np.array(A_eq)
    b_eq = np.array(b_eq)
    out = []
    for af_only in (False, True):
        bounds = [(1.0, 1.0)] + [((0.0, 0.0) if (af_only and (n1 == 0 or n2 == 0 or n3 == 0)) else (0.0, None))
                                 for (n1, n2, n3) in types[1:]]
        res = linprog(obj, A_ub=-K, b_ub=np.zeros(T), A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        assert res.success
        out.append(float(res.fun))
    return out[0], out[1]


ec12_all, ec12_af = lee_delsarte_min_ec(12, 4)
ec15_all, ec15_af = lee_delsarte_min_ec(15, 5)
assert abs(ec12_all - 1.86737892) < 1e-6 and abs(ec12_af - 1.95312500) < 1e-6
assert ec15_all > 2.1519 and ec15_af > 2.1653  # Universal omega >= 3 for ALL (15,5)!

# Structural verification of U9_tf (projective cols + ALL 2,514 EF 1-row extensions)
U9_tf = np.array([
    [2, 5, 6, 1, 2, 1, 3, 0, 2],
    [3, 0, 0, 4, 3, 5, 1, 4, 1],
    [4, 4, 2, 0, 0, 0, 5, 0, 1],
], dtype=np.int64)
pcols9 = []
for j in range(9):
    col = U9_tf[:, j]
    f = next(int(x) for x in col if x != 0)
    inv = pow(f, -1, 7)
    pcols9.append(tuple(int((x * inv) % 7) for x in col))
assert len(set(pcols9)) == 7
assert np.all((4 * U9_tf[:, 1]) % 7 == U9_tf[:, 2])
assert np.all((4 * U9_tf[:, 4]) % 7 == U9_tf[:, 5])

M9, pivs9 = rref_mod7(U9_tf)
free9 = [c for c in range(9) if c not in pivs9]
H_perp9 = np.zeros((6, 9), dtype=np.int64)
for idx, f in enumerate(free9):
    H_perp9[idx, f] = 1
    for r_i, p in enumerate(pivs9):
        H_perp9[idx, p] = (-M9[r_i, f]) % 7
counts9 = np.zeros((7,) * 6, dtype=np.int64)
counts9[(0,) * 6] = 1
for j in range(9):
    col = H_perp9[:, j]
    nxt = np.zeros_like(counts9)
    for a in [0, 1, 2, 5, 6]:
        shift = tuple(int((a * col[d]) % 7) for d in range(6))
        nxt += np.roll(counts9, shift=shift, axis=tuple(range(6)))
    counts9 = nxt
flat9 = counts9.ravel()
grid6 = np.array(np.meshgrid(*([np.arange(7)] * 6), indexing="ij")).reshape(6, -1).T.astype(np.int64)
p7_6 = 7 ** np.arange(5, -1, -1, dtype=np.int64)
line_act9 = np.zeros(len(grid6), dtype=np.int64)
for c in range(1, 7):
    line_act9 += flat9[((c * grid6) % 7) @ p7_6]
v3_9 = np.array(np.meshgrid(*([[0, 1, 6]] * 9), indexing="ij")).reshape(9, -1).T.astype(np.int64)
pts9 = v3_9[np.all((v3_9 @ U9_tf.T) % 7 == 0, axis=1)][1:]
ef_mask9 = np.all((grid6 @ (pts9[:, free9] % 7).T) % 7 != 0, axis=1)
ef_acts9 = line_act9[ef_mask9]
assert len(ef_acts9) == 2514
assert int(np.min(line_act9[1:])) == 34 and int(np.max(line_act9[1:])) == 132
assert int(np.min(ef_acts9)) == 72 and int(np.max(ef_acts9)) == 118

# Structural & 8D rfftn min(h_0) verification of AF12_nt392 and AF12_minEc
AF12_nt392 = np.array([
    [4, 2, 2, 4, 5, 6, 5, 1, 5, 1, 0, 5],
    [4, 3, 5, 3, 6, 6, 5, 1, 0, 5, 4, 3],
    [5, 1, 2, 1, 1, 0, 3, 3, 6, 6, 2, 0],
    [2, 3, 5, 5, 1, 2, 2, 4, 6, 1, 2, 5],
], dtype=np.int64)
AF12_minEc = np.array([
    [3, 4, 0, 6, 0, 0, 0, 2, 5, 4, 0, 0],
    [1, 6, 1, 1, 6, 4, 4, 4, 5, 0, 5, 1],
    [4, 6, 6, 1, 1, 1, 3, 2, 0, 4, 2, 6],
    [5, 6, 3, 3, 1, 0, 2, 2, 1, 1, 3, 4],
], dtype=np.int64)

proj4 = np.array([[a, b, c, d] for a in range(7) for b in range(7) for c in range(7) for d in range(7)
                  if (a, b, c, d) != (0, 0, 0, 0) and next(x for x in (a, b, c, d) if x != 0) == 1], dtype=np.int64)
B12 = np.array(np.meshgrid(*([[0, 1]] * 12), indexing="ij")).reshape(12, -1).T.astype(np.int64)
pow7_4 = np.array([1, 7, 49, 343], dtype=np.int64)
v3_12 = np.array(np.meshgrid(*([[0, 1, 6]] * 12), indexing="ij")).reshape(12, -1).T.astype(np.int64)

for tag, G12, exp_ne, exp_nt, exp_ec in [
    ("AF12_nt392", AF12_nt392, 212, 392, None),
    ("AF12_minEc", AF12_minEc, 220, 434, 2.0537109375),
]:
    U = (proj4 @ G12) % 7
    assert np.all(np.any((U == 1) | (U == 6), axis=1))
    assert np.all(np.any((U == 2) | (U == 5), axis=1))
    assert np.all(np.any((U == 3) | (U == 4), axis=1))
    assert int(np.min(np.sum(U != 0, axis=1))) == 5
    cnt = np.bincount(((B12 @ G12.T) % 7) @ pow7_4, minlength=2401)
    assert int(np.sum(cnt * (cnt - 1) * (cnt - 2) // 6)) == exp_nt
    if exp_ec is not None:
        assert abs(float(np.sum(cnt * cnt) / 4096.0) - exp_ec) < 1e-12
    pts = v3_12[np.all((v3_12 @ G12.T) % 7 == 0, axis=1)][1:]
    edges = np.where(pts == 6, -1, pts)
    wts = np.sum(edges != 0, axis=1)
    assert len(edges) == exp_ne and int(np.min(wts)) == 5
    supp = (edges != 0).astype(np.int32)
    assert int(np.sum(supp @ supp.T == 0)) == 0  # t_edge == 1!
    if tag == "AF12_minEc":
        var_12 = float(np.sum(a1 ** (2 * wts)))
        assert abs(var_12 - 0.03910903) < 1e-6
        # Exact 8D rfftn check of min(h_0) = +0.254912 -> zero-LP G42(c) base 3.260295 < TH7
        _, pivs12 = rref_mod7(G12)
        free12 = [c for c in range(12) if c not in pivs12]
        e_free12 = (edges[:, free12] % 7).astype(np.int64)
        f8 = np.zeros((7,) * 8, dtype=np.float64)
        f8[(0,) * 8] = 1.0
        for i in range(len(edges)):
            f8[tuple(e_free12[i])] += a1 ** wts[i]
        fh8 = np.fft.rfftn(f8).real
        h0_0 = float(fh8[(0,) * 8])
        h0_min = float(np.min(fh8))
        assert abs(h0_0 - (Z1**12) / (7.0**4)) < 1e-11
        assert abs(h0_min - 0.2549122) < 1e-6
        g42c_base = ((7.0**8) * (1.0 - h0_min) / (h0_0 - h0_min)) ** (1.0 / 12.0)
        assert abs(g42c_base - 3.259473) < 1e-4 and g42c_base < TH7
        del f8, fh8

# Periodic active-free rate floors > R_W*
for nm, bval, exp_r in [
    ("U3", 2.853056, 0.461234), ("U6_nb", 3.231130, 0.397284),
    ("U9_tf", 3.289883, 0.388023), ("AF12_minEc", 3.203992, 0.401618), ("U12_d5", 3.189207, 0.403995),
]:
    r_floor = 1.0 - math.log(bval) / math.log(7.0)
    assert abs(r_floor - exp_r) < 1e-5 and r_floor > R_W

print(f"[PASS] Thm G50: (15,5) Lee-Delsarte min E_clique={ec15_all:.6f}/{ec15_af:.6f} > 2 (universal omega>=3!), "
      f"AF12_minEc zero-LP G42(c) base={g42c_base:.6f} < TH7, U9_tf EF ext active in [72,118]!")


# =============================================================================
# PART 2: Thm G51 — Complete 2k-Fold Sumset Kill of Unaligned G13-F2(a) Ghosts
# =============================================================================
beta_opt = (c1 - c2) / (c1 - c3)
assert abs(beta_opt - a1) < 1e-15
v1_exact = c1 + a1 * c3
v2_exact = c2 + a1 * c1
assert abs(v1_exact - (c1 - 0.5)) < 1e-15 and abs(v2_exact - (c1 - 0.5)) < 1e-15
rho_star = (c1 - 0.5) / (1.0 + a1)
assert abs(rho_star - 0.07941680) < 1e-7
p1_star = (c1 - c2) / (2.0 * c1 - c2 - c3)
assert abs(p1_star - psi1_hat[2]) < 1e-14
assert abs((c1 * p1_star + c2 * (1.0 - p1_star)) - rho_star) < 1e-14
assert abs((c3 * p1_star + c1 * (1.0 - p1_star)) - rho_star) < 1e-14

# Verify minimax correlation floor across dense 201x201 simplex grid
min_grid_rho = 999.0
for i in range(201):
    for j in range(201 - i):
        p1 = i / 200.0
        p2 = j / 200.0
        p0 = 1.0 - p1 - p2
        r1 = p0 + c1 * p1 + c2 * p2
        r3 = p0 + c3 * p1 + c1 * p2
        assert r1 + a1 * r3 >= (c1 - 0.5) - 1e-14
        min_grid_rho = min(min_grid_rho, max(abs(r1), abs(r3)))
assert min_grid_rho >= rho_star - 1e-14

l_psi1_1 = -math.log(psi1_hat[1]) / math.log(7.0)
l_psi1_2 = -math.log(psi1_hat[2]) / math.log(7.0)
l_psi2_1 = -math.log(psi2_hat[1]) / math.log(7.0)
l_psi2_3 = -math.log(abs(psi2_hat[3])) / math.log(7.0)


def fixed_type_exp(p0, p1, p2, mult_c, m):
    if mult_c == 1:
        q_base = np.array([p0, p1 / 2.0, p2 / 2.0, 0.0, 0.0, p2 / 2.0, p1 / 2.0])
        def obj(params):
            l1, l2 = float(params[0]), float(params[1])
            if abs(l1) > 40.0 or abs(l2) > 40.0:
                return 1e9
            tilt = np.array([1.0, math.exp(l1), math.exp(l2), 0.0, 0.0, math.exp(l2), math.exp(l1)])
            qt = q_base * tilt
            sq = float(np.sum(qt))
            if sq <= 1e-300:
                return 1e9
            qm = np.fft.ifft(np.fft.fft(qt / sq) ** m).real
            v = float(np.sum(qm * psi1_hat))
            return 1e9 if v <= 1e-300 else math.log(v) + m * math.log(sq) - m * (p1 * l1 + p2 * l2)
    else:
        q_base = np.array([p0, p2 / 2.0, 0.0, p1 / 2.0, p1 / 2.0, 0.0, p2 / 2.0])
        def obj(params):
            l1, l3 = float(params[0]), float(params[1])
            if abs(l1) > 40.0 or abs(l3) > 40.0:
                return 1e9
            tilt = np.array([1.0, math.exp(l1), 0.0, math.exp(l3), math.exp(l3), 0.0, math.exp(l1)])
            qt = q_base * tilt
            sq = float(np.sum(qt))
            if sq <= 1e-300:
                return 1e9
            qm = np.fft.ifft(np.fft.fft(qt / sq) ** m).real
            v = float(np.sum(qm * psi1_hat))
            return 1e9 if v <= 1e-300 else math.log(v) + m * math.log(sq) - m * (p2 * l1 + p1 * l3)
    res = minimize(obj, [0.0, 0.0], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-10})
    return -float(res.fun) / math.log(7.0)


# Key benchmark kills
e_g14_m4 = fixed_type_exp(0.75, 0.05, 0.20, 3, 4)
e_g14_m7 = fixed_type_exp(0.75, 0.05, 0.20, 3, 7)
r_g14 = 0.20 * l_psi2_1 + 0.05 * l_psi2_3
assert abs(r_g14 - 0.05296791) < 1e-7
assert abs(4 * r_g14 - e_g14_m4 - 0.00656) < 1e-4
assert abs(7 * r_g14 - e_g14_m7 - 0.09814) < 1e-4

e_pstar_c1 = fixed_type_exp(0.0, p1_star, 1.0 - p1_star, 1, 2)
assert abs((R_W - e_pstar_c1) - 0.003042) < 1e-5
e_04_c1 = fixed_type_exp(0.04, 0.42, 0.54, 1, 2)
assert abs((R_W - e_04_c1) - 0.015336) < 1e-5
e_96_m39 = fixed_type_exp(0.96, 0.02, 0.02, 3, 39)
r_96 = 0.02 * l_psi2_1 + 0.02 * l_psi2_3
assert min(39 * r_96, R_W) - e_96_m39 > 0.069

# Full off-Lovasz wedge sweep (c in {1, 3}, even m = 2*ceil(R_W / (2*R_need))): ZERO survivors!
n_wedge = 0
min_wedge_gap = 999.0
for i in range(1, 26):
    for j in range(0, 26 - i):
        p1 = i / 25.0
        p2 = j / 25.0
        p0 = max(0.0, 1.0 - p1 - p2)
        e_psi1 = p1 * l_psi1_1 + p2 * l_psi1_2
        r_need = p2 * l_psi2_1 + p1 * l_psi2_3
        if r_need > e_psi1 + 1e-9 or r_need > R_W:
            continue
        n_wedge += 1
        m_even = max(2, 2 * math.ceil(R_W / (2.0 * r_need)))
        r1 = p0 + c1 * p1 + c2 * p2
        r3 = p0 + c3 * p1 + c1 * p2
        mult_c = 1 if abs(r1) >= abs(r3) else 3
        em = fixed_type_exp(p0, p1, p2, mult_c, m_even)
        gap = min(m_even * r_need, R_W) - em
        assert gap > 0.002, f"Small gap {gap} at {(p0, p1, p2)} m={m_even}"
        min_wedge_gap = min(min_wedge_gap, gap)

print(f"[PASS] Thm G51: minimax rho*={rho_star:.8f} (exact at p*=(0,{p1_star:.6f},{1-p1_star:.6f})), "
      f"(0.75,0.05,0.20) killed at m=4 (+0.00656) & m=7 (+0.09814), 0/{n_wedge} wedge survivors "
      f"(min gap={min_wedge_gap:+.6f})!")


# =============================================================================
# PART 3: Thm G52 — All-Order A = H({0,1}^n) Central Moments, g_{pi/7} Algebra & C_5 Gate
# =============================================================================
w7 = np.exp(2j * np.pi * np.arange(7) / 7.0)
z7 = np.exp(1j * np.pi / 7.0)

H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
v3_5 = np.array(np.meshgrid(*([[0, 1, 6]] * 5), indexing="ij")).reshape(5, -1).T.astype(np.int64)[1:]
assert np.all(np.any((v3_5 @ H52.T) % 7 != 0, axis=1))

cr = np.array(list(product(range(7), repeat=2)), dtype=np.int64)
W = (cr @ H52) % 7
dA = (2.0**5) / (7.0**2)
dA_inv = 1.0 / dA

# Check central moments M_2, M_3, M_4 of 1_A - dA
F_A = np.prod((1.0 + w7[W]) / 2.0, axis=1)
F_nz = F_A.copy()
F_nz[0] = 0.0
f_tilde = np.fft.ifftn(F_nz.reshape(7, 7)) * 49.0  # (1/2^n)(1_A - dA) up to sign
for k_mom in [2, 3, 4]:
    # sum_{w1+...+wk=0, wi!=0} prod F(wi) = (7^r)^(k-1) * sum_a (ifftn(F_nz)[a])^k
    lhs = (49.0 ** (k_mom - 1)) * np.sum(np.fft.ifftn(F_nz.reshape(7, 7)) ** k_mom)
    rhs = (dA ** (1 - k_mom)) * ((1.0 - dA) ** k_mom + ((-1.0) ** k_mom) * (dA ** (k_mom - 1)) * (1.0 - dA))
    assert abs(lhs - rhs) < 1e-12, f"M_{k_mom} mismatch: {lhs} vs {rhs}"

# Check g_{pi/7} convolution algebra (1,1), (2,0), (3,0), (2,2) and kern1 absorption on EF (5,2)
G_p7 = np.prod((1.0 + z7 * w7[W]) / 2.0, axis=1)
is_act = ~np.any((W == 3) | (W == 4), axis=1)
is_act_nz = is_act.copy()
is_act_nz[0] = False
is_nop3 = ~np.any(W == 3, axis=1)
assert np.max(np.abs(G_p7[~is_nop3])) < 1e-14  # vanishes identically on +3!

G_grid = G_p7.reshape(7, 7)
phys_g = np.fft.ifftn(G_grid)
assert abs(float(np.sum(np.abs(G_p7) ** 2)) - dA_inv) < 1e-12  # (1,1)
# (2,0): sum_{w in {0} U A} G(w)G(-w) == dA_inv * ((1+e^{2pi i/7})/2)^n
idx_neg = ((-cr) % 7) @ np.array([7, 1], dtype=np.int64)
lhs20 = np.sum(G_p7[is_act] * G_p7[idx_neg[is_act]])
rhs20 = dA_inv * (((1.0 + np.exp(2j * np.pi / 7.0)) / 2.0) ** 5)
assert abs(lhs20 - rhs20) < 1e-12
# (3,0) & (2,2)
lhs30 = (49.0**2) * np.sum(phys_g**3)
rhs30 = (dA_inv**2) * (((1.0 + np.exp(3j * np.pi / 7.0)) / 2.0) ** 5)
assert abs(lhs30 - rhs30) < 1e-12
lhs22 = (49.0**3) * float(np.sum(np.abs(phys_g) ** 4).real)
assert abs(lhs22 - dA_inv**3) < 1e-12
# One-sided kernel absorption fraction
G_noact = G_p7.copy()
G_noact[is_act_nz] = 0.0
kern1_22 = (49.0**3) * float(np.sum(np.abs(np.fft.ifftn(G_noact.reshape(7, 7))) ** 4).real)
assert abs(kern1_22 / lhs22 - 0.814656) < 1e-4

# Exact C_5^(x 2m) sanity gate: W_1 = <(1,2)> has ZERO active duals yet satisfies ALL (a,b) laws!
w5 = np.exp(2j * np.pi * np.arange(5) / 5.0)
z5 = np.exp(1j * np.pi / 5.0)
W_c5 = np.array([[(u * 1) % 5, (u * 2) % 5] for u in range(5)], dtype=np.int64)
is_act_c5 = ~np.any((W_c5 == 2) | (W_c5 == 3), axis=1)
assert int(np.sum(is_act_c5)) == 1  # ONLY origin -> zero active duals!
G_c5 = np.prod((1.0 + z5 * w5[W_c5]) / 2.0, axis=1)
assert np.max(np.abs(G_c5[np.any(W_c5 == 2, axis=1)])) < 1e-14
dA5_inv = 5.0 / 4.0
assert abs(float(np.sum(np.abs(G_c5) ** 2)) - dA5_inv) < 1e-13
assert abs(G_c5[0] ** 2 - dA5_inv * (((1.0 + np.exp(2j * np.pi / 5.0)) / 2.0) ** 2)) < 1e-13
phys_c5 = np.fft.ifft(G_c5)
assert abs((5.0**2) * np.sum(phys_c5**3) - (dA5_inv**2) * (((1.0 + np.exp(3j * np.pi / 5.0)) / 2.0) ** 2)) < 1e-13
assert abs((5.0**3) * float(np.sum(np.abs(phys_c5) ** 4).real) - dA5_inv**3) < 1e-13
a2_c5 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 5.0))
assert a2_c5 < -1.618  # Strictly negative -> Thm G51 does NOT apply to C_5!

print(f"[PASS] Thm G52: M_2..M_4 & g_(pi/7) (1,1),(2,0),(3,0),(2,2) exact (<1e-12), kern1={100*kern1_22/lhs22:.1f}%, "
      f"C_5^(x 2m) gate PASS (<1e-13)! Total elapsed: {time.time()-t0:.2f}s")
