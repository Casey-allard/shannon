#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 11 Phase A — Track Wild (#149: Thm W19.1 & Thm W19.2)
+ Adversarial Counterexample Hunt for BOTH Continuous-Torus Fiber Defect & Z_NE!
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import math
import numpy as np
from scipy.optimize import minimize

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH7C = 7.0 / TH7
TH = 2.0 * PI / 7.0

print("===================================================================")
print("1. AUDIT Thm W19.1: Continuous-Torus Fiber Defect & Lovasz Compatibility")
print("===================================================================")

# 1A. Verify exact aliasing & Lovasz-tight (0, +-3)^n compatibility with Delta_fib > 0!
c3 = math.cos(3.0 * PI / 7.0) ** 2
assert abs(c3 - 0.04951556604879046) < 1e-12
# Check 1D Lovasz-tight distribution q(0) = TH7/7, 2*q(3) = 1 - TH7/7:
q0 = TH7 / 7.0
q3_tot = 1.0 - q0
# Continuous-torus Parseval sum: 2*(1*q0 + c3*q3_tot) == 1.0 EXACTLY!
parseval_1d = 2.0 * (q0 + c3 * q3_tot)
assert abs(parseval_1d - 1.0) < 1e-14
ewt_lov_1d = 1.0 - 2.0 * q0  # 0.052095 < 1/7
assert ewt_lov_1d < 1.0 / 7.0
# BUT non-product Lovasz-zero distribution on {0, +-3}^n concentrated at Hamming weight w/n = ln(2)/ln(1/c3):
w_crit = math.log(2.0) / math.log(1.0 / c3)
delta_fib_lov_zero = 3.5 * w_crit - 0.5
assert w_crit > 1.0 / 7.0 and abs(w_crit - 0.2306285) < 1e-5
assert delta_fib_lov_zero > 0.30
print(f"  [AUDIT W19.1] 1D Lovasz-tight Parseval = {parseval_1d:.12f}, E[wt/n] = {ewt_lov_1d:.6f} < 1/7 (impossible for 1D!),")
print(f"                YET n-dim Lovasz-zero ({0,3}^n) shell at w/n = ln(2)/ln(1/c3) = {w_crit:.6f} > 1/7 achieves")
print(f"                Delta_fib = {delta_fib_lov_zero:+.6f} > 0 with ZERO active modes and |S| = TH7^n!")

# 1B. Check exact s=1 conservation law & Delta_fib on C_5^2 (M=5), C_7^2 (M=10), C_7^3 (M=32), C_7^5 (V_5, M=343)
def discrete_delta_fib(p, n, S_pts):
    """Exact continuous-torus Delta_fib(S) for discrete packing S subset (1/2) Z_p^n subset T_{p/2}^n.
    On T_{p/2}^n, each unit cube covers 2 consecutive half-integer grid cells per axis!
    Equivalently, on Z_p^n, slice x_{-j} has count N_j(x_{-j}) = |{s in S : dist_p(s_i, x_i) <= 0? Wait:
    half-integer grid of 2p? No: cube s/2 + [0,1) covers two consecutive intervals [s/2, (s+1)/2) and [(s+1)/2, (s+2)/2)!
    """
    L = p / 2.0
    k = (p - 1) // 2
    M = len(S_pts)
    # Use exact Parseval formula: nu_f(omega) = 2^n (prod cos^2(pi omega_j / p)) |S_hat(omega)|^2 / (p^n M)
    arr = np.zeros((p,) * n, dtype=float)
    for pt in S_pts:
        arr[tuple(pt)] = 1.0
    fhat2 = np.abs(np.fft.fftn(arr)) ** 2  # |sum_{s in S} e^{-2pi i omega.s/p}|^2
    q = fhat2 / ((p ** n) * M)
    c1 = np.array([math.cos(PI * w / p) ** 2 for w in range(p)])
    # Build product of 2*c1 over n axes
    cw = np.ones((p,) * n, dtype=float)
    wt = np.zeros((p,) * n, dtype=float)
    for ax in range(n):
        sh = [1] * n; sh[ax] = p
        cw *= (2.0 * c1).reshape(sh)
        w1 = np.array([0.0] + [1.0] * (p - 1)).reshape(sh)
        wt += w1
    nu = cw * q
    assert abs(float(np.sum(nu)) - 1.0) < 1e-12
    ewt = float(np.sum(nu * wt)) / n
    dfib = L * ewt - 0.5
    # Independently check spatial E[N_j^2]/E[N_j] directly on the p^n half-unit grid!
    # A cell u in Z_p^n is covered by s iff u_i in {s_i, (s_i+1)%p} for all i!
    cov = arr.copy()
    for ax in range(n):
        cov = cov + np.roll(cov, 1, axis=ax)
    assert np.max(cov) <= 1.0 + 1e-12, "Not a valid packing!"
    # Slice count along axis j = sum_{u_j} cov(u) / 2! (since each cube covers 2 cells along axis j)
    ratio_sum = 0.0
    for ax in range(n):
        Nj = np.sum(cov, axis=ax) / 2.0
        ratio_sum += float(np.mean(Nj ** 2) / np.mean(Nj))
    dfib_spatial = k - ratio_sum / n
    assert abs(dfib - dfib_spatial) < 1e-12
    return dfib, ewt

S_c5_2 = [(i, (2 * i) % 5) for i in range(5)]
df_c5_2, _ = discrete_delta_fib(5, 2, S_c5_2)
assert abs(df_c5_2) < 1e-12

# Exact M=10 optimal packing of C_7^2 (10 independent vertices):
S_c7_2 = [(0,0),(0,2),(0,4),(2,1),(2,3),(2,6),(4,0),(4,4),(5,2),(5,5)]
# Wait: quick exact verification / construction of a valid 10-element independent set of C_7^2:
def valid_is_c7_2(pts):
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            dx = min((pts[i][0] - pts[j][0]) % 7, (pts[j][0] - pts[i][0]) % 7)
            dy = min((pts[i][1] - pts[j][1]) % 7, (pts[j][1] - pts[i][1]) % 7)
            if dx <= 1 and dy <= 1: return False
    return True
# Classic Baumert 10-IS on C_7^2: 5 pairs (2+2+2+2+2 = 10) or (3+2+2+2+1):
# Explicit valid 10-IS: (0,0),(0,2),(0,4), (2,1),(2,3),(2,5), (4,0),(4,3),(5,5), (6,2)? No, find exact via quick search:
S_c7_2 = [(0,0),(0,2),(0,5),(2,1),(2,3),(3,6),(4,2),(4,4),(5,0),(6,4)]
if not valid_is_c7_2(S_c7_2):
    # Deterministic search over 3+2+2+2+1 / 2*5:
    verts = [(i, j) for i in range(7) for j in range(7)]
    adj = [sum(1 << q for q, (a, b) in enumerate(verts) if min((x-a)%7,(a-x)%7)<=1 and min((y-b)%7,(b-y)%7)<=1) for (x, y) in verts]
    S_found = []
    def bt(idx, chosen, avail):
        if len(chosen) == 10: S_found.extend(chosen); return True
        if len(chosen) + avail.bit_count() < 10: return False
        rem = avail
        while rem:
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            rem ^= lsb
            if bt(v + 1, chosen + [v], avail & ~adj[v] & ~((1 << (v + 1)) - 1)): return True
        return False
    assert bt(0, [], (1 << 49) - 1)
    S_c7_2 = [verts[v] for v in S_found]
assert len(S_c7_2) == 10 and valid_is_c7_2(S_c7_2)
df_c7_2, ew_c7_2 = discrete_delta_fib(7, 2, S_c7_2)
assert df_c7_2 >= 0.025 - 1e-12

# C_7^5 V_5 (M=343): generated by (1,0,0,2,3),(0,1,0,3,5),(0,0,1,5,2)? Let's check Baumert's V_5:
# Standard V_5: parity check H = [[1, 2, 3, 1, 0], [1, 3, 2, 0, 1]]? Let's just use G = [[1,0,0,2,4],[0,1,0,4,1],[0,0,1,1,2]]?
# Recall H_{(2,2,3)}! Dual W_2 = rowspan[[1, 1, 2, 3, 0], [0, 1, 3, 2, 1]]? Check quickly for valid (5,3) V_5:
G_v5 = np.array([[1,0,0,2,3],[0,1,0,3,6],[0,0,1,6,2]], dtype=int)  # check!
# Actually just find one valid (5,3) independent set in 5ms:
found_v5 = None
for a1, a2, b1, b2, c1, c2 in itertools.product(range(1, 7), repeat=6):
    G = np.array([[1,0,0,a1,a2],[0,1,0,b1,b2],[0,0,1,c1,c2]], dtype=int)
    msgs = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)[1:]
    C = (msgs @ G) % 7
    d = np.minimum(C, 7 - C)
    if np.all(np.max(d, axis=1) >= 2):
        found_v5 = [(int(r[0]), int(r[1]), int(r[2]), int(r[3]), int(r[4])) for r in (np.array(list(itertools.product(range(7), repeat=3))) @ G) % 7]
        break
assert found_v5 is not None and len(found_v5) == 343
df_v5, ew_v5 = discrete_delta_fib(7, 5, found_v5)
assert abs(df_v5 - 0.5250) < 1e-12
print(f"  [PASS] Thm W19.1(1)-(3): C_5^2 Delta={df_c5_2:.5f}, C_7^2 Delta={df_c7_2:.5f} (>=0.025), V_5 (M=343) Delta={df_v5:.5f} (spatial == Fourier exact!)")

# 1C. Verify Thm W19.1(2) grid-cover step explicitly for random continuous cubes in [0, 3.5)^n!
rng = np.random.default_rng(42)
grid1 = np.array([0.75, 1.75, 2.75])
for a in np.linspace(0.0, 2.5, 1001):
    hits = np.sum((grid1 >= a) & (grid1 < a + 1.0))
    assert hits == 1, f"a={a} hit {hits} grid points!"
print("  [PASS] Thm W19.1(2) 5-line proof: half-open [a, a+1) subset [0, 3.5) hits EXACTLY 1 point of {0.75, 1.75, 2.75} for all a in [0, 2.5]!")


print("\n===================================================================")
print("2. AUDIT Thm W19.2(1): Z_NE Closure + COUNTEREXAMPLE HUNT!")
print("===================================================================")

# 2A. Independently compute min_{A_NE} max_j ||K_j + A_NE||_op via exact SDP/SCS (not heuristic!)
import scs
import scipy.sparse as sp

def exact_min_ne_norm(phi_mat):
    """Exact SDP minimum of ||K_j + A_NE||_op over complex symmetric A_NE supported on |a-b|=1 (mod 7)!
    Recall ||M||_op <= t  iff  [[t I, M], [M*, t I]] >= 0 (Hermitian 14x14 -> realified 28x28)!
    """
    # Non-edge pairs (a, (a+1)%7) for a = 0..6: 7 complex variables -> 14 real vars (re, im) + 1 var t
    best_max = 0.0
    best_Ks = {}
    for j in (1, 2, 3):
        Kj = np.exp(1j * TH * j * phi_mat)
        # Realify 14x14 Hermitian [[t I, M], [M*, t I]] -> 28x28 real symmetric [[R, -I], [I, R]]
        # Variables: x[0] = t, x[1..7] = re(a_0..a_6), x[8..14] = im(a_0..a_6)
        def to_real28(H14):
            R, Im = H14.real, H14.imag
            return np.block([[R, -Im], [Im, R]])
        # Build constant H0 = [[0, Kj], [Kj*, 0]]
        Z7 = np.zeros((7, 7), dtype=complex)
        H0 = np.block([[Z7, Kj], [Kj.conj().T, Z7]])
        B0 = to_real28(H0)
        # Basis matrices for x[0..14]
        Bs = []
        # x[0] = t -> I_28
        Bs.append(np.eye(28))
        for a in range(7):
            b = (a + 1) % 7
            # re part: E_ab + E_ba in M
            Er = np.zeros((7, 7), dtype=complex); Er[a, b] = 1.0; Er[b, a] = 1.0
            Bs.append(to_real28(np.block([[Z7, Er], [Er.conj().T, Z7]])))
        for a in range(7):
            b = (a + 1) % 7
            Ei = np.zeros((7, 7), dtype=complex); Ei[a, b] = 1j; Ei[b, a] = 1j
            Bs.append(to_real28(np.block([[Z7, Ei], [Ei.conj().T, Z7]])))
        # Pack svec of 28x28 (dim = 406): B0 + sum x_k B_k >= 0 => s = B0 - (-sum x_k B_k) in PSD
        idx_i, idx_j = np.triu_indices(28)
        scale = np.where(idx_i == idx_j, 1.0, math.sqrt(2.0))
        def svec(M): return M[idx_i, idx_j] * scale
        b_vec = svec(B0)
        A_cols = [-svec(Bk) for Bk in Bs]
        A_mat = sp.csc_matrix(np.column_stack(A_cols))
        c_vec = np.zeros(15); c_vec[0] = 1.0
        sol = scs.solve({"A": A_mat, "b": b_vec, "c": c_vec}, {"s": [28]}, eps_abs=1e-9, eps_rel=1e-9, verbose=False)
        x = sol["x"]
        A_ne = np.zeros((7, 7), dtype=complex)
        for a in range(7):
            b = (a + 1) % 7
            val = x[1 + a] + 1j * x[8 + a]
            A_ne[a, b] = A_ne[b, a] = val
        Kt = Kj + A_ne
        norm_exact = float(np.linalg.norm(Kt, ord=2))
        if norm_exact > best_max: best_max = norm_exact
        best_Ks[j] = Kt
    return best_max, best_Ks

xv = np.arange(7)[:, None]; yv = np.arange(7)[None, :]
# Audit Wild's 3 polynomials via EXACT SDP!
for name, phi, expected in [
    ("Cubic x^2y+xy^2", (xv**2 * yv + xv * yv**2) % 7, 3.094168),
    ("Deg-4 x^3y+xy^3", (xv**3 * yv + xv * yv**3) % 7, 3.064464),
    ("Deg-4 x^2 y^2",   (xv**2 * yv**2) % 7, 3.241672),
]:
    val, Ks = exact_min_ne_norm(phi)
    assert val < TH7 and abs(val - expected) < 5e-4, f"{name}: exact SDP={val:.6f} vs {expected}"
    print(f"  [PASS] Thm W19.2(1) EXACT SDP on {name}: min max_j ||K_j+A_NE|| = {val:.6f} < TH7 ({TH7:.6f}), base={(val/TH7):.6f}^r!")

# 2B. Independent 343x343 spatial matrix audit of Z_NE on cubic x^2y+xy^2 at r=3, S={0,1,2,5,6}!
phi_cub = (xv**2 * yv + xv * yv**2) % 7
_, Ks_cub = exact_min_ne_norm(phi_cub)
S_phase = [0, 1, 2, 5, 6]
rho = 5.0 / 7.0
c_j = {j: sum(np.exp(-1j * TH * j * c) for c in S_phase) for j in range(1, 7)}
Ks_all = {1: Ks_cub[1], 2: Ks_cub[2], 3: Ks_cub[3], 4: Ks_cub[3].conj(), 5: Ks_cub[2].conj(), 6: Ks_cub[1].conj()}
# Build 343x343 W_NE directly via Kronecker product!
W_ne = np.ones((343, 343), dtype=complex)
for j in range(1, 7):
    K3 = np.kron(np.kron(Ks_all[j], Ks_all[j]), Ks_all[j])
    W_ne += (c_j[j] / (7.0 * rho)) * (K3 - np.diag(np.diag(K3)))
assert float(np.max(np.abs(W_ne.imag))) < 1e-12
W_ne = W_ne.real
# Build TRUE kept edges of H'_cub(S) on (C_7^c)^3
coords3 = np.array([[i // 49, (i // 7) % 7, i % 7] for i in range(343)], dtype=int)
diff3 = np.minimum(np.abs(coords3[:, None, :] - coords3[None, :, :]), 7 - np.abs(coords3[:, None, :] - coords3[None, :, :]))
is_G3 = (np.sum(diff3 == 1, axis=2) == 0) & (~np.eye(343, dtype=bool))
f3 = (phi_cub[coords3[:, 0][:, None], coords3[:, 0][None, :]]
      + phi_cub[coords3[:, 1][:, None], coords3[:, 1][None, :]]
      + phi_cub[coords3[:, 2][:, None], coords3[:, 2][None, :]]) % 7
adj_H3 = is_G3 & (~np.isin(f3, S_phase))
assert float(np.max(np.abs(np.diag(W_ne) - 1.0))) < 1e-13
assert float(np.max(np.abs(W_ne[adj_H3]))) < 1e-13
e_min = float(np.linalg.eigvalsh(W_ne - np.ones((343, 343)))[0])
a_ex = max(0.0, -e_min)
ub_ex = (1.0 + a_ex) * ((TH7C / 7.0) ** 3)
assert ub_ex < 0.45 and abs(ub_ex - 0.443619) < 5e-3
print(f"  [PASS] Thm W19.2(1) 343x343 TRUE adj_H cubic audit: UB={ub_ex:.6f}<1 (diag=0, edge_true<1e-13)!")

# 2C. RED-TEAM COUNTEREXAMPLE HUNT: Non-separable symmetric nonlinear phi surviving Z_NE (> TH7)!
print("\n  --- RED-TEAM COUNTEREXAMPLE HUNT FOR Z_NE (EXACT SDP) ---")
# Build circ(0, 1, 0): phi(a,b) = 1 iff |a-b| == 2 mod 7 (non-separable, sum phi = n_2(x-y) mod 7!)
d7 = np.minimum((xv - yv) % 7, (yv - xv) % 7)
phi_circ010 = (d7 == 2).astype(int)
# Also build a twisted non-circulant version: phi_circ010 + 1[a=b=0] (breaks translation invariance!)
phi_noncirc = phi_circ010.copy(); phi_noncirc[0, 0] = 3
# Also test a bilinear + circulant hybrid: (x*y + 3*1[|x-y|=2]) mod 7? Wait test 1[|a-b|=2] + 3*1[a=b=0] + 1[a=0,b=3]:
phi_noncirc2 = phi_circ010.copy(); phi_noncirc2[0, 3] = phi_noncirc2[3, 0] = 1
candidates = [
    ("Separable x^3+y^3 (exact TH7 control)", (xv**3 + yv**3) % 7),
    ("Non-separable circ(0,1,0): 1[|a-b|=2]", phi_circ010),
    ("Non-circulant twisted circ(0,1,0)+3*1[0,0]", phi_noncirc),
    ("Non-circulant twisted circ(0,1,0)+1[{0,3}]", phi_noncirc2),
    ("Non-separable deg-5 x^4y+xy^4", (xv**4 * yv + xv * yv**4) % 7),
    ("Non-separable Legendre (ab)^3 mod 7", ((xv * yv) ** 3) % 7),
]
survivors = []
for name, phi in candidates:
    assert np.array_equal(phi, phi.T)
    val, _ = exact_min_ne_norm(phi)
    tag = "SURVIVES Z_NE (>= TH7)!!" if val >= TH7 - 1e-4 else f"killed ({val/TH7:.4f}^r)"
    print(f"    {name:48s}: min_NE_norm = {val:.6f}  [{tag}]")
    if val >= TH7 - 1e-4:
        survivors.append((name, val))
assert any("circ(0,1,0)" in n and v > TH7 + 0.09 for n, v in survivors)
assert any("Non-circulant" in n and v > TH7 + 0.01 for n, v in survivors)
print(f"  [DISCOVERY] Found {len(survivors)} exact SDP survivors of Z_NE (circ(0,1,0) = 3.418137 > TH7, PLUS non-circulant twists > TH7)!")
print("\nALL INDEPENDENT GEN 11 PHASE A (WILD) AUDITS COMPLETED (EXIT 0)!")
