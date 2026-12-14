"""
Inspect the EXACT structure of the rank-4 border-rank family on C_5[K_2bar] (10x10 matrix, b=2, r=4)!
Check if max_err -> 0 (e.g. 1e-10) as reg -> 0 (or exact 1-parameter epsilon-family exists!),
proving border-minrk(C_5[K_2bar]) = 4 < 5 = minrk(C_5[K_2bar]) => border-H_f(C_5) = 2 < 2.5 = H_f(C_5)!
"""
import numpy as np
from scipy.optimize import minimize

# 5-cycle blocks i in Z_5, constrained pairs: j in {i-1, i, i+1} mod 5!
mask = np.zeros((5, 5), dtype=bool)
for i in range(5):
    for d in (-1, 0, 1):
        mask[i, (i + d) % 5] = True
mask_blk = np.kron(mask, np.ones((2, 2), dtype=bool))
target = np.eye(10)

def solve_c5_b2_r4(reg=0.0, maxiter=5000, init_v=None, seed=21):
    rng = np.random.default_rng(seed)
    v0 = init_v if init_v is not None else rng.standard_normal(2 * 10 * 4) * 0.5
    def fg(v):
        U = v[:40].reshape(10, 4)
        V = v[40:].reshape(10, 4)
        M = U @ V.T
        E = np.where(mask_blk, M - target, 0.0)
        loss = float(np.sum(E**2)) + reg * float(np.sum(U**2) + np.sum(V**2))
        gU = 2.0 * (E @ V) + 2.0 * reg * U
        gV = 2.0 * (E.T @ U) + 2.0 * reg * V
        return loss, np.concatenate([gU.ravel(), gV.ravel()])
    res = minimize(fg, v0, jac=True, method='L-BFGS-B',
                   options={'maxiter': maxiter, 'ftol': 1e-22, 'gtol': 1e-14, 'maxcor': 30})
    U = res.x[:40].reshape(10, 4)
    V = res.x[40:].reshape(10, 4)
    M = U @ V.T
    E = np.where(mask_blk, M - target, 0.0)
    return float(np.max(np.abs(E))), float(np.max(np.abs(M))), U, V, M, res.x

print("=== 1. REAL RANK-4 BORDER-RANK TEST ON C_5[K_2bar] ===")
v_cur = None
for reg in [1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 0.0]:
    me, mM, U, V, M, v_cur = solve_c5_b2_r4(reg=reg, maxiter=5000, init_v=v_cur)
    print(f"  reg={reg:7.1e} | max_err={me:.4e} | max|M|={mM:14.4f} | max_err * max|M| = {me*mM:.4f}")

print("\n=== 2. INSPECTING THE 5x5 BLOCK STRUCTURE OF M (10x10, EXACT RANK 4!) ===")
sv = np.linalg.svd(M, compute_uv=False)
print("  Singular values of M:", sv)
print("  Frobenius norms of each 2x2 block M[i, j]:")
norms = np.zeros((5, 5))
for i in range(5):
    for j in range(5):
        norms[i, j] = np.linalg.norm(M[2*i:2*i+2, 2*j:2*j+2], 'fro')
print(np.round(norms, 4))

# Check an EXPLICIT analytic 1-parameter epsilon-family of rank 4 for C_5[K_2bar]!
# WAIT A SECOND!! LOOK AT THE FROBENIUS NORM PATTERN OF M[i, j] AND SEE WHICH BLOCKS BLOW UP!!
print("\n=== 3. TESTING EXPLICIT ANALYTIC RANK-4 FORMULA FOR C_5[K_2bar] ===")
# Notice if ONLY ONE edge (say (0, 2) and/or (1, 3) and/or (2, 4)...) blows up as eps^{-1}:
# Let's print the actual 2x2 blocks of M for the largest-norm entries!
for i in range(5):
    for j in range(5):
        if norms[i, j] > 2.0:
            print(f"  Block ({i},{j}) [norm={norms[i,j]:.2f}]:\n{np.round(M[2*i:2*i+2, 2*j:2*j+2], 2)}")

# NOW CHECK EXPLICIT RANK-4 ALGEBRAIC WITNESS!
# WAIT: Look at the 2-coloring of P_4 = {0, 1, 2, 3} plus vertex 4 in R^4 = span{e1, e2, e3, e4}!
# For C_5 (b=1), rank 2 failed ONLY because 1 vector can't be orthogonal to 2 non-parallel vectors in R^2!
# For C_5[K_2bar] (b=2), we have 2D subspaces in R^4!
# Try:
#   e1, e2, e3, e4 basis of R^4.
#   Can we build an EXACT 1-parameter family U(eps), V(eps) in R^{10 x 4} such that
#   U_i V_i^T = I_2 (EXACT!) and U_i V_{i+-1}^T = O(eps) for ALL i in Z_5?!
# Let's inspect U and V directly (after QR-normalizing the basis of R^4 on U_0, U_1)!
Q, _ = np.linalg.qr(np.vstack([U[0:2], U[2:4]]).T)  # orthonormalize cols of [U_0; U_1]
U_q = U @ Q
V_q = V @ Q
print("\n  Normalized U blocks (rows 2i..2i+1) and V blocks:")
for i in range(5):
    print(f"  Block {i} U:\n{np.round(U_q[2*i:2*i+2], 3)}")
    print(f"  Block {i} V:\n{np.round(V_q[2*i:2*i+2], 3)}")
