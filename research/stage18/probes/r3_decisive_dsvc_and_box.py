"""Stage 18 Round 3 — Mind 3 (Decisive Task 3A + 3B):
Exact Log-Sum-Exp Minimax Strict Vector Coloring d_svc(G^c) with NO artificial hinge floor!
Decides:
  - (C_5^2)^c in R^4, R^5, R^6  (does Phi_Box(C_5^2) <= 5 or 6 < 6.25 = bar_chi_f(C_5^2)?!)
  - (C_7^2)^c in R^9, R^10      (polish & certify Phi_Box(C_7^2) <= 11 < 11.0069 = theta(C_7^2)!)
  - (C_5^3)^c in R^10..R^14     (does Phi_Box(C_5^3) <= 12 < 15.625 = bar_chi_f(C_5^3)?!)
  - (C_7 x C_7^c)^c in R^6..R^8, (C_5 x C_7^c)^c in R^4..R^6, (C_5 x C_7)^c in R^6..R^8!
"""
import math
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
rng = np.random.default_rng(202603)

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

def minimax_vector_coloring(H_adj, k, n_restarts=20, betas=(15.0, 60.0, 250.0, 1000.0), maxiter=300):
    """Smooth LSE minimax minimizing max_{ij in E(H)} u_i . u_j over unit vectors u_i in S^{k-1}."""
    n = H_adj.shape[0]
    ei, ej = np.where(np.triu(H_adj, 1) > 0)
    evals, evecs = np.linalg.eigh(H_adj.astype(float))
    spec = evecs[:, :min(k, n)]
    if spec.shape[1] < k:
        spec = np.hstack([spec, rng.normal(size=(n, k - spec.shape[1]))])

    best_md = 1e9
    best_U = None
    for rs in range(n_restarts):
        if rs == 0:
            V0 = spec + 0.05 * rng.normal(size=(n, k))
        elif rs == 1:
            V0 = spec + 0.3 * rng.normal(size=(n, k))
        else:
            V0 = rng.normal(size=(n, k))
        x = V0.ravel()
        for beta in betas:
            def obj_lse(xv):
                V = xv.reshape(n, k)
                norms = np.linalg.norm(V, axis=1, keepdims=True)
                U = V / np.maximum(norms, 1e-12)
                dots = np.sum(U[ei] * U[ej], axis=1)
                m = float(np.max(dots))
                ex = np.exp(beta * (dots - m))
                s = float(np.sum(ex))
                val = m + math.log(s) / beta
                w = ex / s  # softmax weights summing to 1
                gU = np.zeros_like(U)
                np.add.at(gU, ei, w[:, None] * U[ej])
                np.add.at(gU, ej, w[:, None] * U[ei])
                dot_Ug = np.sum(U * gU, axis=1, keepdims=True)
                gV = (gU - dot_Ug * U) / np.maximum(norms, 1e-12)
                return val, gV.ravel()
            res = minimize(obj_lse, x, jac=True, method="L-BFGS-B", options={"maxiter": maxiter})
            x = res.x
        V = x.reshape(n, k)
        U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
        md = float(np.max(np.sum(U[ei] * U[ej], axis=1)))
        if md < best_md:
            best_md = md
            best_U = U.copy()
        if best_md < -0.02 and rs >= 3:
            break
    return best_md, best_U

C5 = make_cycle(5)
C7 = make_cycle(7)
C7c = make_compl(C7)
C5_2 = strong_prod(C5, C5)
C5_3 = strong_prod(C5_2, C5)
C7_2 = strong_prod(C7, C7)
C7xC7c = strong_prod(C7, C7c)
C5xC7c = strong_prod(C5, C7c)
C5xC7 = strong_prod(C5, C7)
C7c_2 = strong_prod(C7c, C7c)

print("=== 1. HIGH-PRECISION LSE MINIMAX ON (C_5^2)^c (k = 4, 5, 6) ===")
for k, nr in [(4, 30), (5, 30), (6, 8)]:
    md, U = minimax_vector_coloring(make_compl(C5_2), k, n_restarts=nr, betas=(15.0, 60.0, 250.0, 1500.0), maxiter=350)
    print(f"  (C_5^2)^c in R^{k} ({nr:2d} restarts): EXACT max edge dot = {md:+.10f}  "
          f"{'*** STRICT < 0 => Phi_Box(C_5^2) <= ' + str(k+1) + ' ***' if md < -1e-6 else '[NOT < 0]'}")

print("\n=== 2. HIGH-PRECISION LSE MINIMAX ON PRODUCT SUITE ===")
tests = [
    ("C5xC7c", C5xC7c, [4, 5, 6]),
    ("C7c^2",  C7c_2,  [4, 5, 6]),
    ("C7xC7c", C7xC7c, [6, 7, 8]),
    ("C5xC7",  C5xC7,  [6, 7, 8]),
    ("C7^2",   C7_2,   [9, 10]),
]
for nm, A, ks in tests:
    H = make_compl(A)
    for k in ks:
        nr = 15 if A.shape[0] <= 35 else 10
        md, U = minimax_vector_coloring(H, k, n_restarts=nr, betas=(15.0, 60.0, 250.0, 1000.0), maxiter=300)
        tag = f"*** VALID < 0 => Phi_Box({nm}) <= {k+1} ***" if md < -1e-6 else "[no]"
        print(f"  ({nm:6s})^c in R^{k:2d}: max edge dot = {md:+.8f}  {tag}")
        if md < -1e-4:
            break

print("\n=== 3. HIGH-PRECISION LSE MINIMAX ON (C_5^3)^c (125v, alpha=10, theta=11.180, bar_chi_f=15.625) ===")
H_c53 = make_compl(C5_3)
for k in (10, 11, 12, 13, 14):
    md, U = minimax_vector_coloring(H_c53, k, n_restarts=4, betas=(15.0, 60.0, 200.0, 600.0), maxiter=250)
    tag = f"*** VALID < 0 => Phi_Box(C_5^3) <= {k+1} (root={(k+1)**(1/3):.5f}!) ***" if md < -1e-5 else "[no]"
    print(f"  (C_5^3)^c in R^{k:2d}: max edge dot = {md:+.8f}  {tag}")
    if md < -1e-4:
        break

print(f"\nDone in {time.time() - t0:.2f}s")
