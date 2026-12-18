"""
Stage 18 Mind 2 Probe 4:
1. Verification of the Telescoping Coordinate-Lock Theorem & test of democratic
   (multi-coordinate tied) super-dense lattices + continuous non-lattice unjamming
   initialized FROM super-dense lattices (d = 5, 6, 7).
2. Test of Zero-Error Linear vs Nonlinear (Honda-Yamamoto) Polar Shaping on C_7^d (d = 2, 4, 8),
   verifying exact zero-error synthetic channel collapse on W^- / W^+ for all 2x2 GL_2(F_7) kernels,
   and testing non-brick recursive Plotkin/Butterfly packings in T_7^d.
3. Exact Quantitative Profile of the "Occupied-vs-Void Shell Dichotomy" on real C_7^d packings
   vs. hypothetical Theta = vartheta asymptotics (d = 1..50).
"""
import math
import time
import numpy as np
from itertools import product

rng = np.random.default_rng(2026)

print("=== 1. EXACT ZERO-ERROR ARIKAN POLAR KERNEL AUDIT OVER GL_2(F_7) ===")
# For EVERY invertible 2x2 matrix G = [[a, b], [c, d]] over F_7:
# Consider x = (u1, u2) @ G mod 7, with C_7 confusion channel y_j in {x_j, x_j + 1} mod 7.
# Compute exact zero-error independence numbers alpha(W^-) and alpha(W^+)!
# Wait: for W^+ (u1 known), two u2, u2' are confusable iff both (u2-u2')*c and (u2-u2')*d are in {-1,0,1} mod 7.
# For W^- (u2 arbitrary in Z_7), two u1, u1' are confusable iff there exist u2, u2' in Z_7 such that
# (u1-u1')*a + (u2-u2')*c in {-1,0,1} AND (u1-u1')*b + (u2-u2')*d in {-1,0,1}.
def indep_num_circ7(bad_diffs):
    # bad_diffs: set of nonzero d in Z_7 that are edges
    best = 0
    for mask in range(1, 1 << 7):
        verts = [i for i in range(7) if (mask >> i) & 1]
        if len(verts) <= best:
            continue
        ok = True
        for i in range(len(verts)):
            for j in range(i + 1, len(verts)):
                if ((verts[i] - verts[j]) % 7) in bad_diffs:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            best = len(verts)
    return best

polar_results = {}
for a, b, c, d in product(range(7), repeat=4):
    if (a * d - b * c) % 7 == 0:
        continue
    # W^+ bad diffs for du2:
    bad_p = set()
    for du2 in range(1, 7):
        x1 = (du2 * c) % 7
        x2 = (du2 * d) % 7
        if (x1 in (0, 1, 6)) and (x2 in (0, 1, 6)):
            bad_p.add(du2)
    # W^- bad diffs for du1:
    bad_m = set()
    for du1 in range(1, 7):
        for du2 in range(7):
            x1 = (du1 * a + du2 * c) % 7
            x2 = (du1 * b + du2 * d) % 7
            if (x1 in (0, 1, 6)) and (x2 in (0, 1, 6)):
                bad_m.add(du1)
                break
    ap = indep_num_circ7(bad_p)
    am = indep_num_circ7(bad_m)
    key = (am, ap, am * ap)
    polar_results[key] = polar_results.get(key, 0) + 1

print("All GL_2(F_7) 2x2 zero-error polar kernels (alpha(W^-), alpha(W^+), product): count")
for k, cnt in sorted(polar_results.items()):
    print(f"  {k}: {cnt} matrices (rate = {k[2]**0.5:.5f})")

# Same check for C_5 over GL_2(F_5)!
polar_c5 = {}
for a, b, c, d in product(range(5), repeat=4):
    if (a * d - b * c) % 5 == 0:
        continue
    bad_p = {du2 for du2 in range(1, 5) if ((du2*c)%5 in (0,1,4)) and ((du2*d)%5 in (0,1,4))}
    bad_m = {du1 for du1 in range(1, 5) if any(((du1*a+du2*c)%5 in (0,1,4)) and ((du1*b+du2*d)%5 in (0,1,4)) for du2 in range(5))}
    def indep5(bd):
        best = 0
        for mask in range(1, 32):
            vs = [i for i in range(5) if (mask >> i) & 1]
            if len(vs) > best and all(((vs[i]-vs[j])%5) not in bd for i in range(len(vs)) for j in range(i+1,len(vs))):
                best = len(vs)
        return best
    ap, am = indep5(bad_p), indep5(bad_m)
    k = (am, ap, am * ap)
    polar_c5[k] = polar_c5.get(k, 0) + 1
print("Calibration GL_2(F_5) on C_5:")
for k, cnt in sorted(polar_c5.items()):
    print(f"  {k}: {cnt} matrices (rate = {k[2]**0.5:.5f})")

# Now test NONLINEAR subset-restricted W^- on C_7^2: u2 in V subset Z_7!
best_nl = (0, None)
for a, b, c, d in [(1, 1, 1, 2), (1, 1, 1, 3), (1, 1, 1, 6)]:
    for mask in range(1, 1 << 7):
        V = [i for i in range(7) if (mask >> i) & 1]
        # V must be independent in W^+
        diffs_V = {(v1 - v2) % 7 for v1 in V for v2 in V}
        if any(dv != 0 and ((dv*c)%7 in (0,1,6)) and ((dv*d)%7 in (0,1,6)) for dv in diffs_V):
            continue
        bad_m = {du1 for du1 in range(1, 7)
                 if any(((du1*a + dv*c)%7 in (0,1,6)) and ((du1*b + dv*d)%7 in (0,1,6)) for dv in diffs_V)}
        am = indep_num_circ7(bad_m)
        if am * len(V) > best_nl[0]:
            best_nl = (am * len(V), (am, len(V), (a,b,c,d), V))
print(f"Best subset-restricted 2x2 polar product on C_7^2: size={best_nl[0]} (rate={best_nl[0]**0.5:.5f}) {best_nl[1]}")

print("\n=== 2. TELESCOPING COORDINATE-LOCK vs. DEMOCRATIC SUPER-DENSE LATTICE UNJAMMING ===")
# Check if continuous soft-L_inf relaxation starting FROM a super-dense lattice can unjam!
# Compare:
# (a) skew-cycle B_5 = 3I + T - T^{-1} (M0 = 393, 1-coord dominated: v = (1.9415, 0.588, ...))
#     -> Telescoping Lock predicts NO small perturbation can unjam!
# (b) Democratic / Walsh-Hadamard / Paley-skew super-dense lattice B_d where B^{-T} has MANY equal/large coords!
#     Wait: for a Hadamard/Paley skew matrix H_d (d = 4, 5, 6, 7, 8):
#     Let S_d be a k-regular skew matrix with S_d^T S_d ~ k I_d (e.g. Paley tournament of order 7,
#     S_7 has S_7^T S_7 = 7 I - J, so (a I + b S_7)^{-1} is nearly flat!).
#     For B_7 = 2 I_7 + S_7 (or 1 I_7 + S_7): let's compute det and shortest vector profile!

def paley_skew(p):
    # p = 3 mod 4 prime: Legendre symbol (j-i | p) is skew-symmetric!
    S = np.zeros((p, p))
    quad = {(x * x) % p for x in range(1, p)}
    for i in range(p):
        for j in range(p):
            if i != j:
                d = (j - i) % p
                S[i, j] = 1.0 if d in quad else -1.0
    return S

for p in [3, 7, 11]:
    S = paley_skew(p)
    for diag in [1.0, 2.0, 3.0]:
        B = diag * np.eye(p) + S
        detB = int(round(abs(np.linalg.det(B))))
        rate = detB ** (1.0 / p)
        A = 7.0 * np.linalg.inv(B.T)
        col0 = np.sort(np.abs(A[:, 0]))[::-1]
        print(f"  Paley skew p={p:2d}, B={int(diag)}I+S: M0={detB:10d} (rate={rate:.5f}), "
              f"top-4 |col0| = {np.round(col0[:min(4,p)], 4)}")

# Check continuous soft-L_inf relaxation starting from:
# (i) Full skew-cycle B_5 (M=393) and subsampled skew-cycle B_5 (M=367, 370, 375)
# (ii) Paley-skew B_7 (1I + S_7 has det = 2^7 * ? Let's see!)
def relax_soft_cubes_fast(X_init, n_steps=500, lr=0.06, momentum=0.82, beta_lse=14.0):
    X = X_init.copy() % 7.0
    M, d = X.shape
    V = np.zeros_like(X)
    best_n_conf = M * M
    best_min_d = 0.0
    best_X = X.copy()
    for step in range(n_steps):
        diff = X[:, None, :] - X[None, :, :]
        diff -= 7.0 * np.round(diff / 7.0)
        adiff = np.abs(diff)
        linf = np.max(adiff, axis=2)
        np.fill_diagonal(linf, 7.0)
        min_d = float(np.min(linf))
        mask = linf < 2.0
        n_conf = int(np.sum(mask)) // 2
        if n_conf < best_n_conf or (n_conf == best_n_conf and min_d > best_min_d):
            best_n_conf = n_conf
            best_min_d = min_d
            best_X = X.copy()
        if n_conf == 0:
            return best_X, 0, min_d, step
        ii, jj = np.where(np.triu(mask, k=1))
        d_ij = diff[ii, jj]
        a_ij = adiff[ii, jj]
        l_ij = linf[ii, jj]
        gap = 2.015 - l_ij
        w = np.exp(beta_lse * (a_ij - l_ij[:, None]))
        w /= np.sum(w, axis=1, keepdims=True)
        sgn = np.where(d_ij >= 0, 1.0, -1.0)
        f_ij = (gap[:, None] * w) * sgn
        G = np.zeros_like(X)
        np.add.at(G, ii, f_ij)
        np.add.at(G, jj, -f_ij)
        gnorm = float(np.max(np.abs(G)))
        step_lr = lr / max(0.5, gnorm)
        V = momentum * V + step_lr * G
        if step % 120 == 119:
            V *= 0.4
        X = (X + V) % 7.0
    return best_X, best_n_conf, best_min_d, n_steps

# Enumerate skew-cycle B_5 (M0 = 393) lattice points via sympy HNF
import sympy
from sympy.matrices.normalforms import hermite_normal_form

def lattice_pts(B):
    d = B.shape[0]
    M_int = np.round(B.T).astype(np.int64)
    H = np.array(hermite_normal_form(sympy.Matrix(M_int.tolist())).tolist(), dtype=np.int64)
    diag = np.diag(H)
    BinvT = np.linalg.inv(B.T)
    ms = np.array(list(product(*[range(int(x)) for x in diag])), dtype=np.float64)
    return (7.0 * (ms @ BinvT.T)) % 7.0

B5 = np.zeros((5, 5))
for i in range(5):
    B5[i, i] = 3.0; B5[i, (i+1)%5] = 1.0; B5[i, (i-1)%5] = -1.0
pts5 = lattice_pts(B5)
print(f"\nLattice-initialized continuous relaxation on d=5 skew-cycle (M0={len(pts5)}):")
for M_sub, jitter in [(393, 0.02), (393, 0.25), (370, 0.05), (367, 0.05), (350, 0.05)]:
    idx = rng.choice(len(pts5), size=M_sub, replace=False) if M_sub < len(pts5) else np.arange(len(pts5))
    X0 = (pts5[idx] + rng.uniform(-jitter, jitter, size=(M_sub, 5))) % 7.0
    _, nc, md, st = relax_soft_cubes_fast(X0, n_steps=400, lr=0.08, momentum=0.80)
    print(f"  d=5 M={M_sub} (jitter={jitter}): final confs={nc:4d}, min_linf={md:.5f}, steps={st}")

# Also test democratic Paley-7 B = 1*I_7 + S_7? Wait check det(1*I_7 + S_7) first!
# Wait: for p=7, eigenvalues of S_7 are 0 (mult 1) and +-i*sqrt(7) (mult 3 each)!
# So det(a I_7 + S_7) = a * (a^2 + 7)^3!
# At a=1: 1 * 8^3 = 512 (rate 2.438).
# At a=2: 2 * 11^3 = 2662 (rate 3.084).
# At a=3: 3 * 16^3 = 12288 (rate 3.835 > 3.5!).
# What about a=2 on Paley(7) + 1 extra coupling, OR a=2.something? B must be INTEGER!
# What about B_8 = 2 I_8 + S_8 (conference/Hadamard skew matrix of order 8, S_8^T S_8 = 7 I_8)?
# det(2 I_8 + S_8) = (4 + 7)^4 = 11^4 = 14641!!
# WAIT A SECOND!! CHECK 11^4 = 14641 vs vartheta(C_7)^8 = 14681.36!!
print("\n=== 3. SURPRISE CHECK: HADAMARD / CONFERENCE SKEW LATTICE B_8 = 2 I_8 + S_8 (det = 11^4 = 14641!) ===")
# Construct exact 8x8 skew-Hadamard matrix S_8 (diagonal 0, off-diag +-1, S_8^T = -S_8, S_8^T S_8 = 7 I_8)!
# Border Paley(7) with +1 row and -1 col!
S7 = paley_skew(7)
S8 = np.zeros((8, 8))
S8[0, 1:] = 1.0
S8[1:, 0] = -1.0
S8[1:, 1:] = S7
assert np.allclose(S8.T, -S8) and np.allclose(S8.T @ S8, 7.0 * np.eye(8)), "S8 not skew-conference!"
B8 = 2.0 * np.eye(8) + S8
det8 = int(round(abs(np.linalg.det(B8))))
# Exact inverse! (2I + S8)(2I - S8) = 4I - S8^2 = 4I + 7I = 11 I!!
# SO B8^{-1} = (1/11) * (2 I - S8)!!
# WAIT A SECOND!! CHECK THE COLUMNS OF 7 * B8^{-T} = (7/11) * (2 I + S8)!!
# Diagonal entry = 14/11 = 1.2727, off-diag = +-7/11 = +-0.6364 -> ||col||_inf = 14/11 = 1.2727 < 2!
print(f"  B_8 = 2I_8 + S_8: det = {det8} = 11^4 (rate = {det8**(1/8):.6f} vs vartheta = 3.317667!)")
print(f"  EXACT B_8^(-T) = (1/11)(2I + S_8) -> 7*||col||_inf = 14/11 = {14/11:.5f} << 2.0 (MULTI-COORD DEMOCRATIC COLLISION!)")
# What about B_4 = 3I + S_4 (skew-conference order 4, S_4^T S_4 = 3 I_4 -> det = (9+3)^2 = 144 -> rate 3.464)?
# Wait: (3I + S_4)^{-1} = (1/12)(3I - S_4) -> 7*3/12 = 1.75 < 2!

print("\n=== 4. EXACT OCCUPIED-vs-VOID SHELL DICHOTOMY SCALING (d = 1..50) ===")
c = math.cos(math.pi / 7.0)
u1 = 1.0 / (2.0 * c)
theta = 7.0 * c / (1.0 + c)
gamma_lov = 2.0 * u1 / (1.0 + 2.0 * u1)
print(f"At Lovasz density M = vartheta(C_7)^d = ({theta:.6f})^d:")
print(f"  Occupied vertex y in S:   |N(y) cap S| = 0,          Psi(y) = 1.0000")
print(f"  Typical void y notin S:   E[|N(y) cap S|] = (3*theta/7)^d = ({3*theta/7:.6f})^d")
print(f"  Lovasz saddle shell h/d = {gamma_lov:.6f}: E[c_h] = ({(theta/7)*math.exp(-gamma_lov*math.log(gamma_lov)-(1-gamma_lov)*math.log(1-gamma_lov)+gamma_lov*math.log(2)):.6f})^d, weight u1^h = ({u1**gamma_lov:.6f})^d")
for d in [5, 10, 13, 20, 30, 50]:
    e_h1 = 2 * d * ((theta / 7.0) ** d)
    e_tot = ((3.0 * theta / 7.0) ** d)
    vol_cov = ((2.0 * theta / 7.0) ** d)
    print(f"  d={d:2d}: E[c_1(void)]={e_h1:9.3e}, E[|N(void) cap S|]={e_tot:10.3e}, cube_vol_frac={vol_cov:.4e}")
