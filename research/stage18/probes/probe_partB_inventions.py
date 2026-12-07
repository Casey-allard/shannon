"""Stage 18 Mind 3: Part A Dual-Code Certification (d=6 & d=5,8) +
Part B Deep Testing of Three Radically New Non-Monotone Door C2' Families:
  - Family 1: Z_2-Equivariant Topological Stiefel-Whitney / Box-Complex & Ind(G) Homology
  - Family 2: Semiring Operator Norm Phi_hat_0(G) & Non-Monotone / Ramsey-Lifted Bases
  - Family 3: Complex-Fugacity Lee-Yang / Odd-vs-Even Bifurcation & q-Permanent / Immanant Tests
"""
import math
import time
import numpy as np
from ortools.sat.python import cp_model

t0 = time.time()
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7C = 7.0 / THETA_C7
T1 = 2.0 * math.cos(math.pi / 7.0)
U1 = 1.0 / T1
L1_EIG = np.array([1.0 + 2.0 * U1 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
rng = np.random.default_rng(777)

# ============================================================================
# PART A BONUS: EXPLICIT d=6 LINEAR CODE C_6 <= F_7^6 AVOIDING S_0 \ {0}
#               + CHECK d=8, k=3 LINEAR CODE & d=5 I_35 ADDITIVE ENERGY
# ============================================================================
print("=== PART A BONUS: EXACT DUAL-CODE THEOREM & d=6, 8 LINEAR CODES IN (C_7^c)^d ===")

# 1. Find explicit 2x6 matrix P6 over F_7 with ZERO nonzero vectors in S_0 = {0,1,2,5,6}^6
U2 = np.indices((7, 7)).reshape(2, 49).T[1:]  # 48 nonzero vectors in F_7^2
P6 = None
for _ in range(5000):
    P = rng.integers(0, 7, size=(2, 6))
    XI = (U2 @ P) % 7
    if np.any(np.all(XI == 0, axis=1)):
        continue
    if not np.any(np.all((XI <= 2) | (XI >= 5), axis=1)):
        P6 = P
        break

assert P6 is not None, "Failed to find P6"
# Check FULL 7^6 = 117,649 torus!
# C_6 = rowspace(P6) of size 49; H = C_6^perp = {x in Z_7^6 : P6 x = 0 mod 7} of size 7^4 = 2401
# f_H(x) = (theta^6 / 2401) * 1_H(x)
coords6 = np.indices((7,) * 6).reshape(6, 7 ** 6)
synd = (P6 @ coords6) % 7
in_H = (synd[0] == 0) & (synd[1] == 0)
assert int(np.sum(in_H)) == 7 ** 4
f6 = np.zeros(7 ** 6, dtype=float)
f6[in_H] = (THETA_C7 ** 6) / (7 ** 4)
f6_nd = f6.reshape((7,) * 6)
L_mult6 = np.array(1.0)
for _ in range(6):
    L_mult6 = np.multiply.outer(L_mult6, L1_EIG)
f6_hat = np.fft.fftn(f6_nd)
Lf6 = np.fft.ifftn(f6_hat * L_mult6).real
err_L6 = float(np.max(np.abs(Lf6 - 1.0)))
rho6 = float(np.sum(f6_nd * f6_nd)) / (THETA_C7 ** 6)
# Check axis modes f6_hat(+-3 e_k)
ax_errs = [abs(f6_hat[tuple(3 if j == k else 0 for j in range(6))]) for k in range(6)]
# Also verify 3 * C_6 is a genuine independent set of (C_7^c)^6 of size 49!
C6_pts = np.vstack([np.zeros((1, 6), dtype=int), (U2 @ P6) % 7])
Ic_pts = (3 * C6_pts) % 7
# In (C_7^c)^6, two distinct points are non-adjacent iff some coord has diff in {1, 6} mod 7
indep_ok = True
for i in range(49):
    for j in range(i + 1, 49):
        diff = (Ic_pts[i] - Ic_pts[j]) % 7
        if not np.any((diff == 1) | (diff == 6)):
            indep_ok = False
            break
print(f"  EXPLICIT d=6 LINEAR CODE P6 = {P6.tolist()}")
print(f"    |C_6| = 49, 3*C_6 is exact IS of (C_7^c)^6: {indep_ok}")
print(f"    FULL 117,649-VERTEX VERIFICATION: max|L^(1) f - 1| = {err_L6:.3e}, max|f_hat(+-3 e_k)| = {max(ax_errs):.3e}")
print(f"    EXACT rho_+(C_7^6) >= {rho6:.10f} (= theta^6 / 7^4), rho_+(C_7^6)^(1/6) >= {rho6**(1/6):.10f} (> 0.90 KILL-SWITCH!)")
print(f"    EXACT identity check: 7^(1/3)/theta(C_7^c) = {(7**(1/3))/THETA_C7C:.10f}")

# 2. Quick search for d=7,8,9 k=3 linear code in F_7^d avoiding S_0 \ {0} (57 projective lines in P^2(F_7))
# Represent projective lines of F_7^3: (1, a, b), (0, 1, b), (0, 0, 1) -> 49 + 7 + 1 = 57 lines!
proj3 = []
for a in range(7):
    for b in range(7):
        proj3.append([1, a, b])
for b in range(7):
    proj3.append([0, 1, b])
proj3.append([0, 0, 1])
P3_lines = np.array(proj3, dtype=int)  # (57, 3)

def bad_lines_k3(P):
    # A projective line v in F_7^d avoids S_0 for ALL scalar multiples iff v contains at least one
    # entry of each magnitude {1, 2, 3} mod 7 (i.e. {1,6}, {2,5}, {3,4})!
    V = (P3_lines @ P) % 7  # (57, d)
    has1 = np.any((V == 1) | (V == 6), axis=1)
    has2 = np.any((V == 2) | (V == 5), axis=1)
    has3 = np.any((V == 3) | (V == 4), axis=1)
    return int(np.sum(~(has1 & has2 & has3)))

for d_test in (7, 8, 9):
    best_bad = 999
    best_P = None
    # Random + greedy coordinate hill-climbing
    for restart in range(25):
        P = rng.integers(0, 7, size=(3, d_test))
        cur = bad_lines_k3(P)
        for _ in range(120):
            if cur == 0:
                break
            r = int(rng.integers(0, 3))
            c = int(rng.integers(0, d_test))
            old = P[r, c]
            best_v = old
            for val in range(7):
                if val == old:
                    continue
                P[r, c] = val
                nb = bad_lines_k3(P)
                if nb < cur:
                    cur = nb
                    best_v = val
            P[r, c] = best_v
        if cur < best_bad:
            best_bad = cur
            best_P = P.copy()
        if best_bad == 0:
            break
    rate = (7.0 ** (3.0 / d_test)) / THETA_C7C
    print(f"  k=3 linear code search at d={d_test}: min bad projective lines = {best_bad}/57 "
          f"(if 0 => rho_+^(1/{d_test}) >= {rate:.8f})")
    if best_bad == 0:
        print(f"    FOUND EXACT d={d_test}, k=3 LINEAR CODE! P = {best_P.tolist()}")

# 3. Also check additive energy E_+(I_c) of a max IS of (C_7^c)^d for d = 2, 3, 4 (exact CP-SAT!)
print("  Check non-linear IS I_c of (C_7^c)^d -> f_I in P_+(C_7^d) via auto-correlation:")
for d_c in (2, 3):
    N_c = 7 ** d_c
    coords = np.indices((7,) * d_c).reshape(d_c, N_c).T
    # Adjacency in (C_7^c)^d: all coords have diff in {0, 2, 3, 4, 5} (i.e. NOT {1, 6})
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    cd = np.minimum(diff, 7 - diff)
    adj_c = np.all(cd != 1, axis=2)
    np.fill_diagonal(adj_c, False)
    m = cp_model.CpModel()
    xv = [m.NewBoolVar(f"x_{i}") for i in range(N_c)]
    for i in range(N_c):
        for j in range(i + 1, N_c):
            if adj_c[i, j]:
                m.Add(xv[i] + xv[j] <= 1)
    m.Maximize(sum(xv))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 3.0
    s.parameters.num_search_workers = 4
    st = s.Solve(m)
    I_pts = [coords[i] for i in range(N_c) if s.Value(xv[i])]
    # Compute exact E_+(I_pts) via FFT
    ind = np.zeros((7,) * d_c)
    for p in I_pts:
        ind[tuple(p)] = 1.0
    ihat = np.fft.fftn(ind)
    E_plus = float(np.sum(np.abs(ihat) ** 4)) / N_c
    rho_I = (E_plus / (len(I_pts) ** 2)) / (THETA_C7C ** d_c)
    print(f"    (C_7^c)^{d_c}: alpha={len(I_pts)} (status={s.StatusName(st)}), E_+={E_plus:.1f} "
          f"(ratio E_+/|I|^3={E_plus/(len(I_pts)**3):.4f}), rho_+(f_I)={rho_I:.6f} (root={rho_I**(1/d_c):.6f})")

# ============================================================================
# PART B FAMILY 1: Z_2-EQUIVARIANT TOPOLOGY OF Box(G^c) / Hom(K_2, G^c)
# ============================================================================
print("\n=== PART B FAMILY 1: EXACT Z_2-TOPOLOGY OF Hom(K_2, G^c) & Ind(C_5 x C_7) ===")

def make_cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
    return A

def make_compl(A):
    n = A.shape[0]
    return 1 - np.eye(n, dtype=int) - A

def strong_prod(A, B):
    IA = np.eye(A.shape[0], dtype=int) + A
    IB = np.eye(B.shape[0], dtype=int) + B
    P = np.kron(IA, IB)
    np.fill_diagonal(P, 0)
    return P

def gf2_rank(rows_bits):
    basis = {}
    rk = 0
    for r in rows_bits:
        cur = r
        while cur:
            msb = cur.bit_length() - 1
            if msb in basis:
                cur ^= basis[msb]
            else:
                basis[msb] = cur
                rk += 1
                break
    return rk

def hom_k2_stiefel_whitney(H_adj):
    """Build exact cellular chain complex of Box_0(H) / Hom(K_2, H) and compute:
       - F_2-Betti numbers of Hom(K_2, H)
       - Exact Z_2-equivariant Stiefel-Whitney height ht_{Z_2}(Hom(K_2, H)) via
         Smith / equivariant transfer homology of quotient X / Z_2!
       Recall: cells of Hom(K_2, H) are pairs (A, B) of nonempty disjoint subsets of V(H)
       such that every a in A is adjacent in H to every b in B.
       Dim of cell (A, B) is |A| + |B| - 2. Free Z_2 action swaps (A, B) <-> (B, A)!
    """
    n = H_adj.shape[0]
    nbr = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if H_adj[i, j]:
                m |= (1 << j)
        nbr[i] = m
    # Enumerate all nonempty subsets A whose common neighborhood CN(A) is nonempty!
    # Wait: for small n <= 10, direct enumeration of pairs (A, B) is instant!
    cells_by_dim = {}
    # Find all nonempty A with common_nbr(A) != 0
    A_list = []
    def enum_A(start, mask, cn):
        if mask != 0:
            A_list.append((mask, cn))
        for v in range(start, n):
            ncn = cn & nbr[v]
            if ncn != 0:
                enum_A(v + 1, mask | (1 << v), ncn)
    enum_A(0, 0, (1 << n) - 1)
    # For each A, B is any nonempty subset of cn(A)!
    # Keep canonical orbit representatives (A < B) for quotient X / Z_2!
    quot_cells = {}
    total_cells = 0
    for a_mask, cn in A_list:
        ka = a_mask.bit_count()
        # Enumerate nonempty subsets of cn
        sub = cn
        while sub > 0:
            if a_mask < sub:  # unique Z_2 orbit representative!
                dim = ka + sub.bit_count() - 2
                quot_cells.setdefault(dim, []).append((a_mask, sub))
                total_cells += 2
            sub = (sub - 1) & cn
    max_d = max(quot_cells.keys()) if quot_cells else -1
    if max_d < 0:
        return [], -1, 0

    # Compute exact F_2-homology of the QUOTIENT X / Z_2 AND the total space X!
    # Wait: even better, compute the EXACT Z_2-equivariant Stiefel-Whitney height ht(X):
    # A class in H_k(X / Z_2; F_2) maps to the generator of H_k(RP^inf; F_2) = F_2 iff
    # the classifying map c: X/Z_2 -> RP^inf has c_*(z) != 0!
    # By the exact cellular equivariant chain complex (Smith-Gysin sequence):
    # Let t = 1 + T (transfer / norm map) on C_*(X; F_2).
    # For a free Z_2-CW complex X, ht_{Z_2}(X) = max k such that w_1^k != 0 in H^k(X/Z_2; F_2)!
    # Equivalently, using the EXACT transfer chain map / cup-1 / Gysin sequence:
    # Actually, compute the exact chain homotopy / connecting homomorphism of:
    #   0 -> C_*(X/Z_2) --tr--> C_*(X) --pi--> C_*(X/Z_2) -> 0
    # In the Gysin long exact sequence over F_2:
    #   ... -> H_k(X) -> H_k(X/Z_2) --cap w_1--> H_{k-1}(X/Z_2) -> H_{k-1}(X) -> ...
    # SO cap w_1 : H_k(X/Z_2) -> H_{k-1}(X/Z_2) IS LITERALLY THE CONNECTING HOMOMORPHISM delta_k!
    # And ht_{Z_2}(X) = max k such that (delta_1 o delta_2 o ... o delta_k) : H_k(X/Z_2) -> H_0(X/Z_2) is NONZERO!!
    # THAT IS 100% EXACT AND PURE LINEAR ALGEBRA OVER F_2!!

    # Build boundary matrices for quotient X/Z_2 AND full X (for each orbit e=(A,B),
    # let e^+ = (A,B) and e^- = (B,A) in X).
    idx_map = {d: {c: i for i, c in enumerate(quot_cells.get(d, []))} for d in range(max_d + 1)}
    # For each cell (A, B) of dim d, its boundary in X is:
    #   d(A, B) = sum_{a in A, |A|>1} (A\a, B) + sum_{b in B, |B|>1} (A, B\b)
    # Record BOTH the plus-part (where face is canonical a'<b') and minus-part (where face is flipped b'<a')!
    d_plus = {}   # d_plus[dim][j] = bitmask of canonical faces in dim-1
    d_minus = {}  # d_minus[dim][j] = bitmask of flipped faces in dim-1
    for dim in range(1, max_d + 1):
        cells = quot_cells.get(dim, [])
        prev = idx_map.get(dim - 1, {})
        dp_list, dm_list = [], []
        for a_mask, b_mask in cells:
            pm = 0
            mm = 0
            if a_mask.bit_count() > 1:
                tmp = a_mask
                while tmp:
                    lsb = tmp & -tmp
                    na = a_mask ^ lsb
                    if na < b_mask:
                        pm ^= (1 << prev[(na, b_mask)])
                    else:
                        mm ^= (1 << prev[(b_mask, na)])
                    tmp ^= lsb
            if b_mask.bit_count() > 1:
                tmp = b_mask
                while tmp:
                    lsb = tmp & -tmp
                    nb = b_mask ^ lsb
                    if a_mask < nb:
                        pm ^= (1 << prev[(a_mask, nb)])
                    else:
                        mm ^= (1 << prev[(nb, a_mask)])
                    tmp ^= lsb
            dp_list.append(pm)
            dm_list.append(mm)
        d_plus[dim] = dp_list
        d_minus[dim] = dm_list

    # Quotient boundary on C_dim(X/Z_2) is d_Q = d_plus XOR d_minus!
    # Compute F_2-Betti numbers of X/Z_2 and exact connecting homomorphism delta_k = cap w_1!
    # Recall how delta_k works on a cycle z in Z_k(X/Z_2):
    # Lift z to z^+ in C_k(X) (just put coefficient z_j on canonical representative e_j^+).
    # Compute boundary in X: d_X(z^+) = (d_plus z)^+ + (d_minus z)^-.
    # Since z is a cycle in X/Z_2, d_plus(z) == d_minus(z) (mod 2)!!
    # Therefore d_X(z^+) = (d_plus z)^+ + (d_plus z)^- = tr(d_plus z)!!
    # SO THE CONNECTING HOMOMORPHISM delta_k(z) IN H_{k-1}(X/Z_2) IS LITERALLY [d_plus(z)]!!
    # OH HOW CLEAN IS THAT?! (Standard homological algebra snake lemma over F_2!)

    # Compute basis of Z_k(X/Z_2) and B_k(X/Z_2) for each k = 0..max_d:
    def nullspace_gf2(cols_masks, n_vars):
        # Find basis of {v in F_2^{n_vars} : sum v_j cols_masks[j] == 0}
        # Track combination mask for each row
        pivots = {}  # bit_pos -> (col_val, comb_mask)
        ker = []
        for j in range(n_vars):
            val = cols_masks[j]
            comb = 1 << j
            while val:
                msb = val.bit_length() - 1
                if msb in pivots:
                    pv, pc = pivots[msb]
                    val ^= pv
                    comb ^= pc
                else:
                    pivots[msb] = (val, comb)
                    break
            else:
                ker.append(comb)
        return ker

    def apply_mat(cols_masks, vec_mask):
        out = 0
        tmp = vec_mask
        while tmp:
            lsb = tmp & -tmp
            j = lsb.bit_length() - 1
            out ^= cols_masks[j]
            tmp ^= lsb
        return out

    # Reduce a list of vectors modulo a boundary subspace B_k
    def in_span(vec, basis_dict):
        cur = vec
        while cur:
            msb = cur.bit_length() - 1
            if msb in basis_dict:
                cur ^= basis_dict[msb]
            else:
                return False
        return True

    def make_basis(vecs):
        b = {}
        for v in vecs:
            cur = v
            while cur:
                msb = cur.bit_length() - 1
                if msb in b:
                    cur ^= b[msb]
                else:
                    b[msb] = cur
                    break
        return b

    # Compute Z_k and B_k for quotient X/Z_2
    B_basis = {}
    Z_vecs = {}
    q_betti = []
    for k in range(max_d + 1):
        nk = len(quot_cells.get(k, []))
        if k == 0:
            Z_vecs[0] = [1 << j for j in range(nk)]
        else:
            dQ_k = [d_plus[k][j] ^ d_minus[k][j] for j in range(nk)]
            Z_vecs[k] = nullspace_gf2(dQ_k, nk)
        if k < max_d:
            nk1 = len(quot_cells.get(k + 1, []))
            dQ_k1 = [d_plus[k + 1][j] ^ d_minus[k + 1][j] for j in range(nk1)]
            B_basis[k] = make_basis(dQ_k1)
        else:
            B_basis[k] = {}
        q_betti.append(len(Z_vecs[k]) - len(B_basis[k]))

    # Compute exact Stiefel-Whitney height: max k s.t. delta_1 o ... o delta_k (Z_k) is NOT in B_0!
    # Wait: in H_0(X/Z_2), a 0-chain c is nonzero in H_0 iff for some connected component of X/Z_2,
    # it has odd parity! Wait: B_0 is EXACTLY the boundaries of 1-cells of X/Z_2, so c not in B_0
    # iff [c] != 0 in H_0(X/Z_2; F_2)!
    # Even better: check if there exists z in Z_k such that delta_1(...delta_k(z)) has ODD total weight
    # (which maps to 1 in H_0(RP^inf; F_2) = F_2 under augmentation eps: H_0(X/Z_2) -> F_2!!)!
    # CHECK THAT: w_1^k != 0 iff <w_1^k, z> = eps(z cap w_1^k) = (wt(delta_1 o ... o delta_k(z)) mod 2) == 1!!
    sw_height = -1
    for k in range(max_d + 1):
        nonzero = False
        for z in Z_vecs[k]:
            cur = z
            for step in range(k, 0, -1):
                cur = apply_mat(d_plus[step], cur)
            if cur.bit_count() % 2 == 1:
                nonzero = True
                break
        if nonzero:
            sw_height = k
    return q_betti, sw_height, total_cells

for nm, A in [
    ("K2", make_compl(np.zeros((2, 2), dtype=int))),
    ("K3", make_compl(np.zeros((3, 3), dtype=int))),
    ("C4", make_cycle(4)),
    ("C5", make_cycle(5)),
    ("C6", make_cycle(6)),
    ("C7", make_cycle(7)),
    ("C7c", make_compl(make_cycle(7))),
]:
    qb, swh, nc = hom_k2_stiefel_whitney(make_compl(A))
    print(f"  G={nm:4s} (H=G^c): |cells(Hom)|={nc:4d}, H_*(Hom/Z_2; F_2)={qb}, "
          f"ht_Z2={swh} => Phi_SW(G) = ht+2 = {swh + 2}")

# Also test exact Z_2-index / Lovasz odd-vs-even real-rootedness bifurcation on C_7 x C_4, C_7^c x C_4, C_5 x C_4!
print("\n=== PART B FAMILY 3: ODD-vs-EVEN REAL-ROOTEDNESS BIFURCATION EXPANSION ===")
def exact_indep_poly_fast(A):
    n = A.shape[0]
    adj_mask = [0] * n
    for i in range(n):
        m = 1 << i
        for j in range(n):
            if A[i, j]:
                m |= (1 << j)
        adj_mask[i] = m
    memo = {}
    def solve(rem):
        if rem == 0:
            return np.array([1], dtype=np.int64)
        if rem in memo:
            return memo[rem]
        best_v = -1; best_d = -1; tmp = rem
        while tmp:
            lsb = tmp & -tmp; v = lsb.bit_length() - 1
            d = (adj_mask[v] & rem).bit_count()
            if d > best_d: best_d = d; best_v = v
            tmp ^= lsb
        if best_d == 1:
            k = rem.bit_count()
            res = np.array([math.comb(k, j) for j in range(k + 1)], dtype=np.int64)
            memo[rem] = res
            return res
        p0 = solve(rem ^ (1 << best_v))
        p1 = solve(rem & (~adj_mask[best_v]))
        L = max(len(p0), len(p1) + 1)
        res = np.zeros(L, dtype=np.int64)
        res[:len(p0)] += p0
        res[1:1 + len(p1)] += p1
        memo[rem] = res
        return res
    return solve((1 << n) - 1)

for nm, A in [
    ("C5 x C4", strong_prod(make_cycle(5), make_cycle(4))),
    ("C5 x C6", strong_prod(make_cycle(5), make_cycle(6))),
    ("C7 x C4", strong_prod(make_cycle(7), make_cycle(4))),
    ("C7 x C6", strong_prod(make_cycle(7), make_cycle(6))),
    ("C7c x C4", strong_prod(make_compl(make_cycle(7)), make_cycle(4))),
    ("C7c x C6", strong_prod(make_compl(make_cycle(7)), make_cycle(6))),
    ("C7c x C7c", strong_prod(make_compl(make_cycle(7)), make_compl(make_cycle(7)))),
]:
    Z = exact_indep_poly_fast(A)
    deg = len(Z) - 1
    roots = np.roots(Z[::-1])
    n_real = int(np.sum(np.abs(roots.imag) < 1e-6))
    z_m1 = int(sum(((-1) ** k) * int(Z[k]) for k in range(len(Z))))
    max_ang = float(np.max(np.abs(np.angle(-roots))))
    print(f"  {nm:10s} (n={A.shape[0]:2d}, alpha={deg:2d}): real={n_real:2d}/{deg:2d}, "
          f"max|arg(-r)|={math.degrees(max_ang):6.2f} deg, Z(-1)={z_m1:5d}, top2=[{Z[-2]}, {Z[-1]}]")

# ============================================================================
# PART B FAMILY 2: NON-MONOTONE q-PERMANENT / COMPLEX IMMANANT &
#                  NON-CONCAVE / NON-MONOTONE SIGN-WEIGHTED MATRIX TESTS
# ============================================================================
print("\n=== PART B FAMILY 2: q-PERMANENT & QUANTUM-GROUP IMMANANT TESTS ON C_5, C_7, C_7^c ===")
# Compute exact q-permanent perm_q(M) = sum_{pi in S_n} q^{inv(pi)} prod_i M_{i, pi(i)}
# on M = I + u A_G (with u = u_1(G), Lovasz matrix!) for q = 1 (perm), q = -1 (det), q = exp(2pi i / m)!
from itertools import permutations
def q_perm(M, q):
    n = M.shape[0]
    tot = 0j
    for pi in permutations(range(n)):
        prod = 1.0 + 0j
        zero = False
        for i in range(n):
            v = M[i, pi[i]]
            if v == 0:
                zero = True
                break
            prod *= v
        if zero:
            continue
        inv = sum(1 for i in range(n) for j in range(i + 1, n) if pi[i] > pi[j])
        tot += (q ** inv) * prod
    return tot

u1_c5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
for nm, A, u in [
    ("C5", make_cycle(5), u1_c5),
    ("C7", make_cycle(7), U1),
    ("C7c", make_compl(make_cycle(7)), 1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0) + 1.0)),  # approx
]:
    M = np.eye(A.shape[0]) + u * A.astype(float)
    vals = []
    for qlab, qv in [("1", 1.0), ("-1", -1.0), ("i", 1j), ("w5", np.exp(2j * math.pi / 5)), ("w7", np.exp(2j * math.pi / 7))]:
        qp = q_perm(M, qv)
        vals.append(f"q={qlab}:{abs(qp):.4f}")
    print(f"  {nm:4s} (I + u*A): " + ", ".join(vals))

print(f"\nDone in {time.time() - t0:.2f}s")
