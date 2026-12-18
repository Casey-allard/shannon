#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 10 Phase D — ALL THREE TRACKS:
  1. Wild (#139): Thm W18.1(1)', Thm W18.3 (Z_mod & Z_coh on TRUE adj_H_true), Thm W18.4 (Z_spec + MM Bent + 1D/2D cubics)
  2. Fourier (#140): Thm G31(a)' (ALL 2,400 w_0), Thm G31(e) (Q0 & Q_zh), Thm G32(c) (P_sp84 + NEW RECORD P_sp84*)
  3. Spectrum (#142): Thm S35(c1)' & S35(c2)' (independent eigvalsh on ALL 17 & ALL 32 blocks + 5D-FFT 2-pt check),
                      Thm S36(c)' (exact closed-form 3-freq duals for ALL odd d=5..43 + exact 2-blk H_diag d=17 crossover!)
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import math
import sys
import time
import numpy as np
from scipy.optimize import linprog, minimize

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH7C = 7.0 / TH7
A1 = 1.0 / (2.0 * math.cos(PI / 7.0))
ALPHA_STAR = 1.0 / (1.0 + 4.0 * math.cos(2.0 * PI / 7.0))
TH = 2.0 * PI / 7.0

t_start = time.perf_counter()

print("===================================================================")
print("1. WILD PHASE D AUDIT: Thm W18.1(1)', Thm W18.3, Thm W18.4")
print("===================================================================")

# 1A. Thm W18.1(1)': Exact w_min = 6 hyperplane threshold over all 7^6 = 117,649 characters
c2 = [math.cos(4 * PI * k / 7.0) - 1.0 for k in (1, 2, 3)]
c3 = [math.cos(6 * PI * k / 7.0) - 1.0 for k in (1, 2, 3)]
amax = 0.2900
lines = [(c2[0], c3[0], -amax - 1.0), (c2[1], c3[1], amax - 1.0), (c2[2], c3[2], amax - 1.0)]
verts = []
for i in range(3):
    j = (i + 1) % 3
    p2, p3 = np.linalg.solve([[lines[i][0], lines[i][1]], [lines[j][0], lines[j][1]]], [lines[i][2], lines[j][2]])
    m = [1.0] + [1.0 + p2 * c2[k] + p3 * c3[k] for k in range(3)]
    verts.append(np.array([m[0], m[1], m[2], m[3], m[3], m[2], m[1]], dtype=float))
m1_vec = np.array([1.0, -ALPHA_STAR, ALPHA_STAR, ALPHA_STAR, ALPHA_STAR, ALPHA_STAR, -ALPHA_STAR], dtype=float)

g6 = np.indices((7,) * 6).reshape(6, -1)
triv6 = np.all(g6 == g6[0:1, :], axis=0)
def exact_hyperplane_alpha(mu_arr, g, triv):
    w = g.shape[0]
    denom = float(np.sum(mu_arr ** w))
    num = np.zeros(g.shape[1], dtype=float)
    for j in range(7):
        num += np.prod(mu_arr[(g + j) % 7], axis=0)
    vals = np.abs(num / denom)
    vals[triv] = 0.0
    return float(np.max(vals))

m1_w6 = exact_hyperplane_alpha(m1_vec, g6, triv6)
q29_w6 = max(exact_hyperplane_alpha(v, g6, triv6) for v in verts)
assert abs(m1_w6 - 0.287729) < 1e-5
assert abs(q29_w6 - 0.291678) < 1e-5 and q29_w6 < 0.2930
print(f"  [PASS] Thm W18.1(1)': w_min=6 exact over 117,649 chars: M_1={m1_w6:.6f}, Q(0.2900) max={q29_w6:.6f} < 0.2930!")

# 1B. Thm W18.3: Independent 343x343 spatial audit of Z_mod on TRUE adj_H_true (M1_box pad=0.18, Diag I_3, S={0,1,2,5,6})
r = 3; N = 343
coords3 = np.array([[i % 7, (i // 7) % 7, i // 49] for i in range(N)], dtype=int)
diff3 = (coords3[:, None, :] - coords3[None, :, :]) % 7
dist3 = np.minimum(diff3, 7 - diff3)
n1_mat = np.sum(dist3 == 1, axis=2)
n2_mat = np.sum(dist3 == 2, axis=2)
n3_mat = np.sum(dist3 == 3, axis=2)
bilin3 = (coords3 @ coords3.T) % 7
S_phase = [0, 1, 2, 5, 6]
in_S = np.isin(bilin3, S_phase)
in_D = (n1_mat == 0) & (np.abs(n2_mat / 3.0 - 0.2767) <= 0.18) & (np.abs(n3_mat / 3.0 - 0.4986) <= 0.18)
np.fill_diagonal(in_D, False)
is_G_edge = (n1_mat == 0) & (~np.eye(N, dtype=bool))
adj_H_true = is_G_edge & (~(in_D & in_S))

orbits3 = [(n1, n2, n3) for n1 in range(4) for n2 in range(4 - n1) for n3 in range(4 - n1 - n2) if n1 + n2 + n3 > 0]
allowed_orbs = [o for o in orbits3 if (o[0] >= 1) or (abs(o[1] / 3.0 - 0.2767) <= 0.18 and abs(o[2] / 3.0 - 0.4986) <= 0.18)]
orb_eigs, orb_sizes = [], []
for (n1, n2, n3) in allowed_orbs:
    vec = ((n1_mat[0] == n1) & (n2_mat[0] == n2) & (n3_mat[0] == n3)).astype(float)
    orb_sizes.append(float(np.sum(vec)))
    orb_eigs.append(np.fft.fftn(vec.reshape(7, 7, 7)).real.ravel())
E_mat = np.column_stack(orb_eigs)
_, uniq_idx = np.unique(np.round(E_mat, 9), axis=0, return_index=True)
res_x = linprog(-np.array(orb_sizes), A_ub=-E_mat[uniq_idx], b_ub=np.ones(len(uniq_idx)), bounds=(-100, 100), method="highs")
assert res_x.success
lam0 = 1.0 - float(res_x.fun)
X_NE = np.zeros((N, N)); X_D = np.zeros((N, N))
for val, (n1, n2, n3) in zip(res_x.x, allowed_orbs):
    mask = (n1_mat == n1) & (n2_mat == n2) & (n3_mat == n3)
    if n1 >= 1: X_NE[mask] = val
    else: X_D[mask] = val

D_in = np.where(in_S, X_D, 0.0)
NE_in = np.where(in_S, X_NE, 0.0)
NE_out = np.where(~in_S, X_NE, 0.0)
Jn = np.ones((N, N)) / N
W_raw = np.eye(N) + X_NE + (7.0 / 5.0) * D_in
araw = max(0.0, -float(np.linalg.eigvalsh(W_raw - lam0 * Jn)[0]))
ub_raw = (1.0 + araw) * (TH7C ** 3) / lam0
assert ub_raw > 1.15, f"Expected raw W_bal > 1.15, got {ub_raw}"

def obj_mod(p):
    if p[3] <= 1e-6: return 1e6
    W = np.eye(N) + p[0]*D_in + p[1]*NE_in + p[2]*NE_out
    e0 = float(np.linalg.eigvalsh(W - (p[3]*lam0)*Jn)[0])
    return (1.0 + max(0.0, -e0)) * (TH7C ** 3) / (p[3] * lam0)
rm = minimize(obj_mod, [7.0/5.0, 7.0/5.0, 0.5, 1.0], method="Nelder-Mead", options={"maxiter": 600})
g0, hi, ho, muf = rm.x; mu3 = muf * lam0
W_mod = np.eye(N) + g0*D_in + hi*NE_in + ho*NE_out
a3 = max(0.0, -float(np.linalg.eigvalsh(W_mod - mu3*Jn)[0]))
Z_mod = (W_mod + a3*np.eye(N)) / (1.0 + a3)
ub_mod = (1.0 + a3) * (TH7C ** 3) / mu3
assert np.max(np.abs(np.diag(Z_mod) - 1.0)) < 1e-13
assert np.max(np.abs(Z_mod[adj_H_true])) < 1e-13
assert np.linalg.eigvalsh(Z_mod - (mu3 / (1.0 + a3)) * Jn)[0] >= -1e-12
assert ub_mod < 0.985
print(f"  [PASS] Thm W18.3 (343x343 TRUE adj_H): raw W_bal={ub_raw:.5f}>1, Z_mod={ub_mod:.6f}<1 (diag=0, edge_true=0, PSD exact)!")

# 1C. Thm W18.4: Maiorana-McFarland Bent exact unitarity + 49x49 Z_spec + 49-case 1D cubic converse + 2D cubic
pts2 = np.array([[i // 7, i % 7] for i in range(49)], dtype=int)
x1, x2 = pts2[:, 0][:, None], pts2[:, 1][:, None]
y1, y2 = pts2[:, 0][None, :], pts2[:, 1][None, :]
for deg, psi in [(3, (x1**2 * y1 + x1 * y1**2) % 7), (5, (x1**4 * y1 + x1 * y1**4) % 7)]:
    f_mm = (x1 * y2 + x2 * y1 + psi) % 7
    assert np.array_equal(f_mm, f_mm.T)
    for j in range(1, 7):
        Kj = np.exp(1j * TH * j * f_mm)
        assert float(np.max(np.abs(Kj.conj().T @ Kj - 49.0 * np.eye(49)))) < 1e-12

f_mm3 = (x1 * y2 + x2 * y1 + x1**2 * y1 + x1 * y1**2) % 7
in_S2 = np.isin(f_mm3, S_phase).astype(float)
rho2 = 5.0 / 7.0
M_del2 = in_S2 - rho2 * np.ones((49, 49))
W_sp2 = np.ones((49, 49)) + (1.0 / rho2) * (M_del2 - np.diag(np.diag(M_del2)))
d2 = np.minimum(np.abs(pts2[:, None, :] - pts2[None, :, :]), 7 - np.abs(pts2[:, None, :] - pts2[None, :, :]))
is_G2 = (np.sum(d2 == 1, axis=2) == 0) & (~np.eye(49, dtype=bool))
adj_H2 = is_G2 & (in_S2 == 0.0)
e_min2 = float(np.linalg.eigvalsh(W_sp2 - np.ones((49, 49)))[0])
a_ex2 = max(0.0, -e_min2)
Z_sp2 = (W_sp2 + a_ex2 * np.eye(49)) / (1.0 + a_ex2)
ub_mm2 = (1.0 + a_ex2) * ((TH7C / 7.0) ** 2)
assert np.max(np.abs(np.diag(Z_sp2) - 1.0)) < 1e-14
assert np.max(np.abs(Z_sp2[adj_H2])) < 1e-14
assert np.linalg.eigvalsh(Z_sp2 - (1.0 / (1.0 + a_ex2)) * np.ones((49, 49)))[0] >= -1e-13
assert abs(ub_mm2 - 0.800234) < 1e-5

xv = np.arange(7)[:, None]; yv = np.arange(7)[None, :]
best_1d = min(
    max(float(np.linalg.norm(np.exp(1j * TH * j * ((xv**2 * yv + xv * yv**2 + b * xv * yv + c * (xv**3 + yv**3)) % 7)), ord=2)) for j in range(1, 7))
    for b in range(7) for c in range(7)
)
assert abs(best_1d - 4.740939) < 1e-5 and best_1d > TH7
f2c = (x1 * x2 * (y1 + y2) + y1 * y2 * (x1 + x2)) % 7
per_coord_2d = math.sqrt(max(float(np.linalg.norm(np.exp(1j * TH * j * f2c), ord=2)) for j in range(1, 7)))
assert abs(per_coord_2d - 3.724252) < 1e-5 and per_coord_2d > TH7
print(f"  [PASS] Thm W18.4: deg-3/5 MM Bent exact unitarity (<1e-12), 49x49 Z_spec UB={ub_mm2:.6f}<1; 1D cubic min={best_1d:.6f}>TH7, 2D cubic={per_coord_2d:.6f}>TH7!")


print("\n===================================================================")
print("2. FOURIER PHASE D AUDIT: Thm G31(a)', G31(e), G32(c) P_sp84 & P_sp84*")
print("===================================================================")

# 2A. Thm G31(a)' 4-line pigeonhole check over ALL 2,400 nonzero w_0 in F_7^4!
bin4 = np.array(list(itertools.product([0, 1], repeat=4)), dtype=int)
for w0 in itertools.product(range(7), repeat=4):
    if w0 == (0, 0, 0, 0): continue
    w0a = np.array(w0, dtype=int)
    vals = (bin4 @ w0a) % 7
    counts = np.bincount(vals, minlength=7)
    b_max = int(np.argmax(counts))
    assert counts[b_max] >= 3
    idx3 = np.where(vals == b_max)[0][:3]
    x, y, z = bin4[idx3[0]], bin4[idx3[1]], bin4[idx3[2]]
    e1, e2, e3 = y - x, z - y, z - x
    for e in (e1, e2, e3):
        assert int(w0a @ e) % 7 == 0 and np.all(np.abs(e) <= 1) and np.any(e != 0)
    assert not any(np.all((c * e1 - e2) % 7 == 0) for c in range(1, 7))
th_hex7 = 49.0 * (3.0 - A1 * A1) / (9.0 - A1 * A1)
assert abs(7.0 * th_hex7 / (TH7 ** 4) - 0.8768404344) < 1e-9
assert abs((7.0 ** 4) * th_hex7 / (TH7 ** 9) - 0.7482566546) < 1e-9
print("  [PASS] Thm G31(a)' 4-line pigeonhole verified across ALL 2,400/2,400 nonzero w_0 in F_7^4!")

# 2B. Thm G31(e2): Independently verify Q0 & Q_zh
def audit_9_3(name, Q):
    H = np.hstack([np.eye(3, dtype=int), np.array(Q, dtype=int)]) % 7
    lines_u3, seen = [], set()
    for a in itertools.product(range(7), repeat=3):
        if a == (0, 0, 0): continue
        v = tuple((np.array(a) @ H) % 7)
        fnz = next(x for x in v if x != 0)
        inv = pow(int(fnz), 5, 7)
        canon = tuple((x * inv) % 7 for x in v)
        if canon not in seen:
            seen.add(canon); lines_u3.append(canon)
    assert len(lines_u3) == 57
    d1 = min(sum(1 for x in v if x != 0) for v in lines_u3)
    n_active = sum(1 for v in lines_u3 if all(x not in (3, 4) for x in v))
    d2 = 9
    for normal in itertools.product(range(7), repeat=3):
        if normal == (0, 0, 0): continue
        n_arr = np.array(normal, dtype=int)
        zero_cols = sum(1 for col_idx in range(9) if any(np.all((c * n_arr - H[:, col_idx]) % 7 == 0) for c in range(7)))
        d2 = min(d2, 9 - zero_cols)
    edges, edge_set = [], set()
    Q_arr = np.array(Q, dtype=int)
    for e_free in itertools.product([0, 1, 6], repeat=6):
        if e_free == (0,)*6: continue
        ef = np.array(e_free, dtype=int)
        ep = (-Q_arr @ ef) % 7
        if np.all((ep == 0) | (ep == 1) | (ep == 6)):
            et = tuple(int(v) for v in ep) + e_free
            edges.append(et); edge_set.add(et)
    hex_tris = 0
    for e1 in edges:
        for e2 in edges:
            e3 = tuple((a + b) % 7 for a, b in zip(e1, e2))
            if e3 in edge_set and e1 != e2 and any((a + b) % 7 != 0 for a, b in zip(e1, e2)):
                hex_tris += 1
    assert hex_tris % 12 == 0
    n_hex_pairs = hex_tris // 2  # unordered {e1, e2} with e1+e2 in E (= 6 x #distinct Hex_7 2D planes)
    print(f"    {name}: d1={d1}, d2={d2}, active={n_active}/57, |E|={len(edges)}, Hex_7_tris={n_hex_pairs} ({hex_tris//12} planes)")
    return d1, d2, n_active, len(edges), n_hex_pairs

Q0 = [[5,2,4,5,3,2],[6,3,5,4,6,0],[3,5,0,0,6,1]]
Q_zh = [[0,6,2,2,4,1],[4,5,4,3,6,2],[4,0,0,3,6,5]]
d1_0, d2_0, act_0, ne_0, hx_0 = audit_9_3("Q0", Q0)
assert d1_0 == 5 and d2_0 >= 8 and act_0 == 0 and ne_0 == 48 and hx_0 == 30
d1_z, d2_z, act_z, ne_z, hx_z = audit_9_3("Q_zh", Q_zh)
assert d1_z == 5 and d2_z <= 7 and act_z == 0 and ne_z == 54 and hx_z == 0
print("  [PASS] Thm G31(e2): Q0 (pure-inactive, d1=5, d2>=8, 30 Hex_7 tris) & Q_zh (0 Hex_7 tris, d2<=7) exact!")

# 2C. Thm G32(c1)-(c2): Independent full audit of P_sp84 & NEW WORLD RECORD P_sp84*!
msgs4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=int)
keep4 = [0] + [idx for idx in range(1, 2401) if next(int(v) for v in msgs4[idx] if v != 0) in (1, 2, 3)]
Fk4 = msgs4[keep4]

def rank_mod7(M):
    A = M.copy() % 7
    rk = 0
    for col in range(A.shape[1]):
        piv = next((row for row in range(rk, A.shape[0]) if A[row, col] != 0), None)
        if piv is None: continue
        A[[rk, piv]] = A[[piv, rk]]
        inv = pow(int(A[rk, col]), 5, 7)
        A[rk] = (A[rk] * inv) % 7
        for row in range(A.shape[0]):
            if row != rk and A[row, col] != 0:
                A[row] = (A[row] - A[row, col] * A[rk]) % 7
        rk += 1
    return rk

def audit_8_4_code(name, P_mat):
    P = np.array(P_mat, dtype=int) % 7
    G = np.hstack([np.eye(4, dtype=int), P]) % 7
    H_dual = np.hstack([(-P.T) % 7, np.eye(4, dtype=int)]) % 7
    assert np.all((G @ H_dual.T) % 7 == 0)
    C = (msgs4 @ G) % 7
    C_dual = (msgs4 @ H_dual) % 7
    dist_c = np.minimum(C[1:], 7 - C[1:])
    assert np.all(np.max(dist_c, axis=1) >= 2)
    wt_C = np.bincount(np.sum(C[1:] != 0, axis=1), minlength=9)
    wt_D = np.bincount(np.sum(C_dual[1:] != 0, axis=1), minlength=9)
    assert np.array_equal(wt_C, wt_D)
    for mask in range(1, 128):
        S1 = [i for i in range(8) if (mask >> i) & 1]
        S2 = [i for i in range(8) if not ((mask >> i) & 1)]
        assert (4 - rank_mod7(G[:, S2])) + (4 - rank_mod7(G[:, S1])) < 4
    # Build exact quotient graph H_P = C_7^8 / V_8 on F_7^4 (edges = H_dual @ x for x in {0, +-1}^8 \ {0})
    edges_q = set()
    for x in itertools.product([0, 1, 6], repeat=8):
        if x == (0,)*8: continue
        rep = tuple((x[4 + j] - sum(x[i] * int(P[i, j]) for i in range(4))) % 7 for j in range(4))
        edges_q.add(rep)
    n_has_1 = len(edges_q)
    ne_pairs, seen_ne = [], set()
    for m in itertools.product(range(7), repeat=4):
        if m == (0, 0, 0, 0) or m in edges_q or m in seen_ne: continue
        ne_pairs.append(m); seen_ne.add(m); seen_ne.add(tuple((-v) % 7 for v in m))
    P_ne = np.array(ne_pairs, dtype=int)
    M = 2.0 * np.cos(TH * ((Fk4 @ P_ne.T) % 7))
    c_obj = np.full(len(ne_pairs), -2.0)
    r_th = linprog(c_obj, A_ub=-M, b_ub=np.ones(len(keep4)), bounds=(None, None), method="highs")
    r_thp = linprog(c_obj, A_ub=-M, b_ub=np.ones(len(keep4)), bounds=(0.0, None), method="highs")
    assert r_th.success and r_thp.success
    th = 1.0 - float(r_th.fun); thp = 1.0 - float(r_thp.fun)
    denom_8 = (TH7 ** 8) / (7.0 ** 4)
    rho8, rho8p = th / denom_8, thp / denom_8
    w_dict = {k: int(wt_C[k]) for k in range(1, 9) if wt_C[k] > 0}
    print(f"    {name}: |E|={n_has_1}/2400, th={th:.10f} (rho_8={rho8:.10f}), th'={thp:.10f} (rho'_8={rho8p:.10f})")
    return n_has_1, th, rho8, thp, rho8p, w_dict, edges_q

P_sp84 = [[2,1,2,1],[4,6,5,1],[2,6,5,2],[3,5,4,5]]
P_sp84_star = [[2,1,2,1],[4,6,5,1],[2,6,3,2],[3,0,0,5]]
e1, th1, r1, thp1, rp1, w1, eq1 = audit_8_4_code("P_sp84 (#135)", P_sp84)
assert e1 == 2220 and abs(th1 - 5.22846223) < 1e-6 and abs(thp1 - 5.17839646) < 1e-6
e2, th2, r2, thp2, rp2, w2, eq2 = audit_8_4_code("P_sp84* (NEW RECORD!)", P_sp84_star)
assert e2 == 2120 and abs(th2 - 5.5686892711) < 1e-8 and abs(r2 - 0.9109249223) < 1e-8
assert abs(thp2 - 5.2378852970) < 1e-8 and abs(rp2 - 0.8568120836) < 1e-8
assert rp2 > (7.0**3) / (TH7**5)
u1, u2 = np.array([1, 4, 0, 4], dtype=int), np.array([0, 0, 1, 0], dtype=int)
e_p2 = sum(1 for a in range(7) for b in range(7) if (a or b) and tuple(((a*u1 + b*u2) % 7).tolist()) in eq1)
assert e_p2 == 22, f"Expected |E(P_2)|=22, got {e_p2}"
print("  [PASS] Thm G32(c1)-(c2): P_sp84 induced 49v H_(2,2,3) & NEW WORLD RECORD P_sp84* (rho_8=0.910925, rho'_8=0.856812 > 0.853356) VERIFIED!")


print("\n===================================================================")
print("3. SPECTRUM PHASE D AUDIT: Thm S35(c1)'-(c2)' & Thm S36(c)'")
print("===================================================================")

# 3A. Independently audit c75_k012_witness.npz & c75_all32_lb_witness.npz against libc75.so + full 5D-FFT check!
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/spectrum")
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum")
from verify_gen9_spectrum import unpack_svec
from certify_c75_warm import build_c75_cheby

th5 = TH7 ** 5
A17, b17, _, n_lin17, sdp17, bn17, n_x17, n_ne17, _, E17, osz17 = build_c75_cheby([0, 1, 2], 100.0)
w17 = np.load("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/c75_k012_witness.npz")["x_clean"]
val17 = 1.0 + float(np.dot(osz17, w17[:n_ne17]))
min_x17 = float(np.min(w17))
min_2pt17 = float(np.min(1.0 + E17 @ w17[:n_ne17]))
s17 = (b17 - A17 @ np.append(w17, 0.0))[n_lin17:]
off = 0; min_ev17 = 1e9; worst17 = ""
for bn, rk in zip(bn17, sdp17):
    ds = rk * (rk + 1) // 2
    ev = float(np.linalg.eigvalsh(unpack_svec(s17[off:off+ds], rk))[0])
    if ev < min_ev17: min_ev17 = ev; worst17 = bn
    off += ds
assert abs(val17 - th5) < 1e-12 and min_x17 >= 0.0 and min_2pt17 >= -1e-12 and min_ev17 > 2.0e-5
print(f"  [PASS] Thm S35(c1)' k=[0,1,2] (17 blks): val={val17:.10f} (err={val17-th5:+.2e}), min_x={min_x17:.1e}, min_2pt={min_2pt17:+.2e}, min_3pt={min_ev17:+.6e} ({worst17}) > 0!")

A32, b32, _, n_lin32, sdp32, bn32, n_x32, n_ne32, _, E32, osz32 = build_c75_cheby([0, 1, 2, 3, 4, 5], 100.0)
w32 = np.load("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/c75_all32_lb_witness.npz")["x_clean"]
val32 = 1.0 + float(np.dot(osz32, w32[:n_ne32]))
min_x32 = float(np.min(w32))
min_2pt32 = float(np.min(1.0 + E32 @ w32[:n_ne32]))
s32 = (b32 - A32 @ np.append(w32, 0.0))[n_lin32:]
off = 0; min_ev32 = 1e9; worst32 = ""
for bn, rk in zip(bn32, sdp32):
    ds = rk * (rk + 1) // 2
    ev = float(np.linalg.eigvalsh(unpack_svec(s32[off:off+ds], rk))[0])
    if ev < min_ev32: min_ev32 = ev; worst32 = bn
    off += ds
root5 = val32 ** 0.2
assert val32 >= 400.40 and min_x32 >= 0.0 and min_2pt32 > 3.0e-3 and min_ev32 > 4.0e-5
# Independent sanity check: verify 5D-FFT of the 50 non-edge orbits matches E32 @ w32[:50]!
# Enumerate canonical B_5 non-edge orbits (sorted dist tuple in {0,1,2,3}^5 with max>=2)
ne_orbs5 = sorted(t for t in itertools.combinations_with_replacement([0, 1, 2, 3], 5) if max(t) >= 2)
assert len(ne_orbs5) == 50 == n_ne32
# Build 7^5 array for w32[:50] and check exact 5D-FFT min!
arr5 = np.zeros((7, 7, 7, 7, 7), dtype=float)
arr5[0, 0, 0, 0, 0] = 1.0
orb_map = {t: w32[i] for i, t in enumerate(ne_orbs5)}
d_lut = np.array([0, 1, 2, 3, 3, 2, 1], dtype=int)
grid5 = np.indices((7, 7, 7, 7, 7))
d5 = d_lut[grid5]  # 5 x 7^5
d5_sorted = np.sort(d5.reshape(5, -1), axis=0)
# Match each vertex to its orbit
for i, t in enumerate(ne_orbs5):
    m = (d5_sorted[0] == t[0]) & (d5_sorted[1] == t[1]) & (d5_sorted[2] == t[2]) & (d5_sorted[3] == t[3]) & (d5_sorted[4] == t[4])
    assert int(np.sum(m)) == int(round(osz32[i])), f"Orb size mismatch at {t}"
    arr5.ravel()[m] = w32[i]
fft5_min = float(np.min(np.fft.fftn(arr5).real))
assert abs(fft5_min - min_2pt32) < 1e-12
assert abs(float(np.sum(arr5)) - val32) < 1e-10
print(f"  [PASS] Thm S35(c2)' ALL 32 BLOCKS: val={val32:.10f} (5th-root={root5:.8f}), 5D-FFT min_2pt={fft5_min:+.6e}, min_3pt={min_ev32:+.6e} ({worst32}) > 0!")

# 3B. Thm S36(c)': Independent exact verification of 6-line 3-freq dual proof for ALL odd d = 5..43 + 2-blk d=17 crossover!
def kraw_bin(d, w, j):
    # Exact Krawtchouk K_w(j) = sum_{r=0}^w (-1)^r C(j, r) C(d-j, w-r)
    s = 0
    for r in range(max(0, w - (d - j)), min(w, j) + 1):
        s += ((-1) ** r) * math.comb(j, r) * math.comb(d - j, w - r)
    return float(s)

for d in range(5, 44, 2):
    k = (d - 1) // 2
    # Build exact 1-block S33a LP on H(d, {1..k})
    K = np.array([[kraw_bin(d, w, j) for w in range(k + 1)] for j in range(d + 1)], dtype=float)
    b_comb = np.array([float(math.comb(d, w)) for w in range(k + 1)], dtype=float)
    # Maximize 2 * sum_w C(d,w) u_w s.t. u_w >= 0, hat(u)(j) >= 0 (j even), -1 <= hat(u)(j) <= 1 (j odd)
    A_ub_rows, b_ub_vals = [], []
    for j in range(d + 1):
        if j % 2 == 0:
            A_ub_rows.append(-K[j]); b_ub_vals.append(0.0)
        else:
            A_ub_rows.append(K[j]); b_ub_vals.append(1.0)
            A_ub_rows.append(-K[j]); b_ub_vals.append(1.0)
    res_d = linprog(-2.0 * b_comb, A_ub=np.array(A_ub_rows), b_ub=np.array(b_ub_vals), bounds=(0.0, None), method="highs")
    assert res_d.success
    opt_lp = -float(res_d.fun)
    if d % 4 == 1:
        formula = 2.0 * (d + 3) / 3.0
        mu2 = 2.0 * d / 3.0
        lam_d = 2.0 * (d - 3) / (3.0 * (d - 1))
        lam_1 = 2.0 * d * (d + 1) / (3.0 * (d - 1))
        for w in range(k + 1):
            lhs = (lam_1 * K[1, w] + lam_d * K[d, w] - mu2 * K[2, w]) / b_comb[w] - 2.0
            rhs = (8.0 / (3.0 * (d - 1))) * (w * (k - w) if w % 2 == 0 else (w - 1) * (k - 1 - w))
            assert abs(lhs - rhs) < 1e-11 and rhs >= -1e-15
    else:
        formula = 2.0 * (d * d + 4 * d - 1) / (3.0 * d + 1.0)
        mu2 = 2.0 * d * (d - 1) / (3.0 * d + 1.0)
        lam_d = 2.0 * (d - 1) / (3.0 * d + 1.0)
        lam_1 = 2.0 * d * (d + 3) / (3.0 * d + 1.0)
        for w in range(k + 1):
            lhs = (lam_1 * K[1, w] - lam_d * K[d, w] - mu2 * K[2, w]) / b_comb[w] - 2.0
            rhs = (8.0 / (3.0 * d + 1.0)) * (w * (k - 1 - w) if w % 2 == 0 else (w + 1) * (k - w))
            assert abs(lhs - rhs) < 1e-11 and rhs >= -1e-15
    assert abs(opt_lp - formula) < 1e-10, f"d={d}: lp={opt_lp} vs formula={formula}"

# Independently verify 2-block H_diag crossover at d = 13 (-2.49%) -> d = 17 (+5.71%)!
def solve_2blk_hdiag(d):
    k = (d - 1) // 2
    K = np.array([[kraw_bin(d, w, j) for w in range(d + 1)] for j in range(d + 1)], dtype=float)
    # Independent set of G_d x G_d with subgroup H_diag = {(0,0), (1,1)}:
    # wait: H_diag is {(x,x)}? No: 2-block order-2 subgroup H_diag = {(0,0), (1^d, 1^d)} in F_2^d x F_2^d!
    # Wait: in G_d x G_d, non-edges of (0,0) have (w1, w2) with w1 in {0, k+1..d} AND w2 in {0, k+1..d}.
    # Forbidden by H_diag = {(0,0), (1^d, 1^d)}: shift by (1^d, 1^d) maps (w1, w2) -> (d-w1, d-w2).
    # In Thm S33a on G_d x G_d with H_diag = <(1^d, 1^d)>, support of U is ALL (w1, w2) NOT in (1^d,1^d) + N[0,0]!
    # Neighborhood N[0,0] in G_d x G_d is {(w1, w2) : w1 <= k AND w2 <= k}.
    # So (1^d, 1^d) + N[0,0] is {(w1, w2) : w1 >= k+1 AND w2 >= k+1}!
    # Therefore U is supported on ALL (w1, w2) EXCEPT {w1 >= k+1 AND w2 >= k+1}!
    # Dual freq (j1, j2) is in H_diag^perp iff (j1 + j2) is EVEN!
    supp = [(w1, w2) for w1 in range(d + 1) for w2 in range(d + 1) if not (w1 >= k + 1 and w2 >= k + 1)]
    c_vec = np.array([-2.0 * math.comb(d, w1) * math.comb(d, w2) for (w1, w2) in supp], dtype=float)
    # Exploit symmetry w1 <-> w2? No need, d<=17 has ~240 vars, instant!
    A_rows, b_vals = [], []
    for j1 in range(d + 1):
        for j2 in range(d + 1):
            row = np.array([K[j1, w1] * K[j2, w2] for (w1, w2) in supp], dtype=float)
            if (j1 + j2) % 2 == 0:
                A_rows.append(-row); b_vals.append(0.0)
            else:
                A_rows.append(row); b_vals.append(1.0)
                A_rows.append(-row); b_vals.append(1.0)
    res = linprog(c_vec, A_ub=np.array(A_rows), b_ub=np.array(b_vals), bounds=(0.0, None), method="highs")
    assert res.success
    return math.sqrt(-float(res.fun))

v13 = solve_2blk_hdiag(13)
v17 = solve_2blk_hdiag(17)
assert abs(v13 - 10.400909) < 1e-5 and v13 < 32.0 / 3.0
assert abs(v17 - 14.094576) < 1e-5 and v17 > 40.0 / 3.0
print(f"  [PASS] Thm S36(c)': 6-line dual EXACT across ALL odd d=5..43 (<1e-10); 2-blk H_diag crossover CONFIRMED: d=13 ({v13:.6f} < 10.6667, -2.49%) -> d=17 ({v17:.6f} > 13.3333, +5.71%)!")

print(f"\nALL INDEPENDENT GEN 10 PHASE D (WILD + FOURIER + SPECTRUM) AUDITS COMPLETED IN {time.perf_counter()-t_start:.2f}s (EXIT 0)!")
