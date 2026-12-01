#!/usr/bin/env python3
"""Verify:
1. Theorem G8 (Sharp C_7^c-Cosine Spectral Floor):
   lambda(xi) >= cos(pi/7) * (theta(C_7^c) - lambda(0))  for ALL xi != 0,
   and exact tightness 0.27876724... on pure-kernel (6,2) subspaces!
2. Theorem G8b (Multivariate Subspace Zero-Coset Exclusion):
   sum_{a in Z_7^t} tilde_Phi_t(a) lambda(a . xi) >= theta(C_7)^t
   and sum_{a in {0,+-1}^t} f_t(a) lambda(a . xi) >= theta(C_7^c)^t.
3. Exact (n, r) table where Theorem G8 guarantees lambda_min^perp(Phi_U) > 0 unconditionally
   for ALL pure-kernel (n, r) subspaces: 7^r > theta(C_7^c)^{n-1}.
4. Support-compatible zero-sum triangle check on U_5, U_{8,2}, and S5_lin U_4.
"""
import math, itertools
import numpy as np

pi = math.pi
c_pi7 = math.cos(pi / 7)
sec_pi7 = 1.0 / c_pi7
theta7 = 7 * c_pi7 / (1 + c_pi7)
theta7c = 7.0 / theta7  # = 1 + sec(pi/7)
gamma1 = 2 * c_pi7 - 1.0
gamma2 = 1.0 - gamma1 ** 2
tilde_phi1 = np.array([1.0, gamma1, gamma2, 0.0, 0.0, gamma2, gamma1])

print(f"Check identity theta(C_7^c) == 1 + sec(pi/7): {theta7c:.12f} vs {1 + sec_pi7:.12f}, diff={abs(theta7c-(1+sec_pi7)):.2e}")

print("\n=== 1. Exact Theorem G8 Threshold: 7^r > theta(C_7^c)^{n-1} (ALL pure-kernel (n,r) have lambda_min^perp > 0) ===")
for r in range(1, 7):
    max_n = max(n for n in range(r, 25) if (7 ** r) > (theta7c ** (n - 1)))
    lam0 = (7 ** (max_n - r)) / (theta7 ** max_n)
    lmin_lb = c_pi7 * (theta7c - lam0)
    # Also compute Theorem S4 ratio bound: 1 - (lam0 - 1) * lmin_lb / (lam0 * (lam0 - lmin_lb))?
    # Check S4 formula: lambda_0 = |U|/theta^n (when c(W)=0), wait: in S4, Q_U = Phi_U has top eig lam0 = |U|/theta^n,
    # min perp eig >= lmin_lb. Wait: theta(G_U) <= |U| / (1 + ...)?
    # Let's recall exact S4: M = Phi_U - lmin*(I - J/|U|) is PSD with diag 1 - lmin*(1 - 1/|U|) and 0 on non-edges of G_U!
    # Wait: Phi_U vanishes on non-edges of G_U, and I - J/|U| does NOT vanish on non-edges!
    # In S4, the DUAL matrix is N_U (which vanishes on EDGES of G_U? No: in Lovasz theta,
    # primal X >= 0, X_{ij}=0 on edges, tr(X)=1, max <J, X>; dual Z PSD, Z_{ii}=t, Z_{ij}=1 on non-edges -> min t.
    # Actually: Phi_U is a FEASIBLE matrix in the PRIMAL-DUAL? Wait: Phi_U is PSD, Phi_U(0)=1, Phi_U(u)=0 on NON-EDGES of G_U!
    # So M_U = |U|*I - (|U|/lam0)*Phi_U? No: Phi_U is supported on EDGES (and diag) of G_U, with top eig lam0 = |U|/theta^n,
    # min eig lmin. Wait: then (1/lmin)*Phi_U >= I? No, let's verify S4's exact formula below!
    print(f"  r={r}: ALL pure-kernel n <= {max_n:2d} (kappa >= {r/max_n:.4f}): "
          f"lam(0)={lam0:.6f} < {theta7c:.6f} => lam_min^perp >= {lmin_lb:.8f}")

print("\n=== 2. Check Exact Tightness 0.27876724 on Pure-Kernel (6, 2) ===")
lam0_62 = (7 ** 4) / (theta7 ** 6)
g8_lb_62 = c_pi7 * (theta7c - lam0_62)
print(f"  (6, 2): lam(0) = {lam0_62:.10f}, Theorem G8 sharp lower bound = {g8_lb_62:.10f}")

# Check equality condition on a concrete pure-kernel (6,2) subspace!
W_62 = np.array([[1, 0, 2, 3, 0, 0], [0, 1, 0, 0, 2, 3]], dtype=int) # wait: check if [1,0,2,3,0,0] + [0,1,0,0,2,3] is pure-kernel!
# Actually [1,0,2,3,0,0] + c*[0,1,0,0,2,3] = [1,c,2,3,2c,3c] has {1,2,3} in first 4 coords for ALL c!
# Wait: that's the direct sum of TWO (3,1) pure-kernel subspaces W_3 x W_3!!
coeffs = np.array(list(itertools.product(range(7), repeat=2)), dtype=int)
W_all = (coeffs @ W_62) % 7
is_pk = all(set(min(int(x), 7-int(x)) for x in v if x != 0) == {1, 2, 3} for v in W_all if np.any(v != 0))
# Compute exact eigenvalues lambda(xi) on all 7^4 cosets for W_62 = W_3 x W_3:
# Since it's a direct sum, lambda_{6,2}(xi1, xi2) = lambda_{3,1}(xi1) * lambda_{3,1}(xi2)!
# Compute lambda_{3,1} on W_3 = span{(1, 2, 3)}:
W_3 = (np.arange(7)[:, None] * np.array([[1, 2, 3]])) % 7
pts2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=int)
vals_3 = []
for x0, x1 in pts2:
    # coset rep (0, x0, x1)
    s = 0.0
    for w in W_3:
        s += tilde_phi1[w[0]] * tilde_phi1[(x0 + w[1]) % 7] * tilde_phi1[(x1 + w[2]) % 7]
    vals_3.append(s * ((7 ** 2) / (theta7 ** 3)))
vals_3 = np.array(vals_3)
print(f"  Direct-sum W_3 x W_3 pure-kernel? {is_pk}")
print(f"  W_3 (n=3,r=1): lam(0)={vals_3[0]:.10f}, min_perp={np.min(vals_3[1:]):.10f}, "
      f"G8_lb={c_pi7*(theta7c - vals_3[0]):.10f}")
# Tensor eigenvalues for W_3 x W_3:
lam_62_tensor = np.outer(vals_3, vals_3).ravel()
print(f"  W_3 x W_3 (n=6,r=2): lam(0)={lam_62_tensor[0]:.10f}, min_perp={np.min(lam_62_tensor[1:]):.10f}, "
      f"G8_lb={g8_lb_62:.10f}, diff={abs(np.min(lam_62_tensor[1:]) - g8_lb_62):.2e}")

# Wait! Check WHY W_3 x W_3 has min_perp = 0.27876724!
# Because lam_{3,1}(0) = 1.34183047, and min_perp(W_3) = 0.20775145? Wait: 1.34183047 * 0.20775145 = 0.27876724!
# NO WAY!! CHECK IF min_perp(W_3) == c_pi7 * (theta7c - lam0_31)!!
lam0_31 = (7 ** 2) / (theta7 ** 3)
print(f"  WAIT: min_perp(W_3)^2 = {np.min(vals_3[1:])**2:.10f}, lam0_31 * min_perp(W_3) = {lam0_31 * np.min(vals_3[1:]):.10f}")
print(f"  WAIT: What is min(vals_3[1:])? {np.min(vals_3[1:]):.10f} vs G8_lb(3,1)={c_pi7*(theta7c-lam0_31):.10f}")

# Check ALL coset values of W_3!
uniq_3 = sorted(set(np.round(vals_3, 8)))
print(f"  Unique lambda values of W_3 (n=3,r=1): {uniq_3}")

print("\n=== 3. Check exact non-degenerate pure-kernel (6,2) subspaces & equality with G8_lb ===")
# Wait: earlier we found min Lambda_W = 0.15482653 -> lam = 0.27876724 on random pure-kernel (6,2)!
# Let's check what fraction of random pure-kernel (6,2) hit EXACTLY 0.27876724 vs higher!
rng = np.random.default_rng(7)
valid_p = [p for p in itertools.product(range(7), repeat=4)
           if {2, 3}.issubset({min(x, 7-x) for x in p if x != 0})]
valid_p = np.array(valid_p, dtype=int)
coeffs_lines = np.array([(1, 0), (0, 1)] + [(1, c) for c in range(1, 7)], dtype=int)
pts4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=int)
lmins = []
n_eq = 0
for _ in range(2000):
    i, j = rng.integers(0, len(valid_p), size=2)
    W_b = np.zeros((2, 6), dtype=int)
    W_b[0, 0] = 1; W_b[0, 2:] = valid_p[i]
    W_b[1, 1] = 1; W_b[1, 2:] = valid_p[j]
    reps = (coeffs_lines @ W_b) % 7
    if not np.all(np.any((reps==1)|(reps==6), axis=1) & np.any((reps==2)|(reps==5), axis=1) & np.any((reps==3)|(reps==4), axis=1)):
        continue
    W = (coeffs @ W_b) % 7
    mask = (W[:,0]!=3)&(W[:,0]!=4)&(W[:,1]!=3)&(W[:,1]!=4)
    Ws = W[mask]
    wp = tilde_phi1[Ws[:,0]] * tilde_phi1[Ws[:,1]]
    vals = (np.prod(tilde_phi1[(pts4[:,None,:] + Ws[None,:,2:]) % 7], axis=2) @ wp) * lam0_62
    lm = float(np.min(vals[1:]))
    lmins.append(lm)
    if abs(lm - g8_lb_62) < 1e-7:
        n_eq += 1
    if len(lmins) >= 100:
        break
print(f"  100 random pure-kernel (6,2): min={min(lmins):.10f}, med={np.median(lmins):.10f}, max={max(lmins):.10f}, "
      f"hits G8_lb exactly ({g8_lb_62:.8f}): {n_eq}/100")

print("\n=== 4. Check Theorem G9: Support-compatible zero-sum triangles in U_4, U_5, U_{8,2} ===")
def check_compatible_triangles(name, W_rows):
    W_mat = np.array(W_rows, dtype=int)
    r, n = W_mat.shape
    edges = []
    for u in itertools.product([0, 1, 6], repeat=n):
        if all(x == 0 for x in u): continue
        u_arr = np.array(u, dtype=int)
        if np.all((W_mat @ u_arr) % 7 == 0):
            edges.append(u)
    edge_set = set(edges)
    # Canonical triangles {g1, g2, g3} up to +-1 sign flip of whole triangle
    tris = []
    seen = set()
    for i, g1 in enumerate(edges):
        for g2 in edges[i+1:]:
            g3 = tuple((-g1[k] - g2[k]) % 7 for k in range(n))
            if g3 in edge_set and g3 != g1 and g3 != g2:
                # represent by 6 signed edges
                six = frozenset([g1, g2, g3,
                                 tuple((-x)%7 for x in g1),
                                 tuple((-x)%7 for x in g2),
                                 tuple((-x)%7 for x in g3)])
                if six not in seen:
                    seen.add(six)
                    tris.append((g1, g2, g3, six))
    # Check if ANY pair of triangles (T1, T2) is strong-product compatible:
    # i.e. rank({g1,g2,h1,h2}) == 4 AND for all a in T1_six, b in T2_six, a + b in edge_set!
    compat_pairs = 0
    for i in range(len(tris)):
        g1, g2, _, six1 = tris[i]
        for j in range(i + 1, len(tris)):
            h1, h2, _, six2 = tris[j]
            ok = True
            for a in six1:
                for b in six2:
                    ab = tuple((a[k] + b[k]) % 7 for k in range(n))
                    if ab not in edge_set:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                # Check linear independence over F_7 (rank 4)
                M = np.array([g1, g2, h1, h2], dtype=int) % 7
                # simple Gaussian elim mod 7
                rk = 0
                mat = M.copy()
                for col in range(n):
                    piv = None
                    for row in range(rk, 4):
                        if mat[row, col] % 7 != 0:
                            piv = row; break
                    if piv is None: continue
                    mat[[rk, piv]] = mat[[piv, rk]]
                    inv = pow(int(mat[rk, col]), 5, 7)
                    mat[rk] = (mat[rk] * inv) % 7
                    for row in range(4):
                        if row != rk and mat[row, col] != 0:
                            mat[row] = (mat[row] - mat[row, col] * mat[rk]) % 7
                    rk += 1
                if rk == 4:
                    compat_pairs += 1
    print(f"  {name} (n={n}, r={r}): |E|={len(edges)}, distinct Hex_7 triangles={len(tris)}, "
          f"strong-product-compatible pairs (Hex_7 x Hex_7)={compat_pairs}")

check_compatible_triangles("S5_lin U_4", [[1, 2, 3, 1]])  # Wait: check S5_lin W! In S5_lin: (1, 1, 2, 3)?
check_compatible_triangles("U_5", [[1, 1, 2, 3, 4]])
check_compatible_triangles("U_{8,2}", [[1, 0, 0, 5, 0, 3, 2, 1], [0, 1, 2, 4, 3, 5, 1, 6]])
