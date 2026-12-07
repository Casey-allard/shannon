r"""
Stage 18 Round 4B: Test whether d_svc(H[K_b]) = b * omega(H) - 1 (or b * omega(H) + O(1))
holds universally even on high-chromatic / triangle-free / Kneser / Mycielski graphs,
and inspect the exact geometry of C_5[K_2] in R^3!
"""
import time
import itertools
import numpy as np
from scipy.optimize import minimize

t0 = time.time()

def cycle_adj(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A

def compl(A):
    return 1 - A - np.eye(A.shape[0], dtype=int)

def strong_prod(A, B):
    P = np.kron(A + np.eye(A.shape[0], dtype=int), B + np.eye(B.shape[0], dtype=int))
    np.fill_diagonal(P, 0)
    return P

def mycielski(H):
    n = H.shape[0]
    M = np.zeros((2 * n + 1, 2 * n + 1), dtype=int)
    M[:n, :n] = H
    M[:n, n:2*n] = H
    M[n:2*n, :n] = H
    M[n:2*n, 2*n] = 1
    M[2*n, n:2*n] = 1
    return M

def kneser(n, k):
    sets = list(itertools.combinations(range(n), k))
    m = len(sets)
    A = np.zeros((m, m), dtype=int)
    for i in range(m):
        si = set(sets[i])
        for j in range(i + 1, m):
            if si.isdisjoint(sets[j]):
                A[i, j] = A[j, i] = 1
    return A

def lex_Kb(H, b):
    n = H.shape[0]
    Jb = np.ones((b, b), dtype=int)
    Kb = Jb - np.eye(b, dtype=int)
    return np.kron(H, Jb) + np.kron(np.eye(n, dtype=int), Kb)

def test_svc(H, d_list, starts=8, seed=0):
    n = H.shape[0]
    ei, ej = np.where(np.triu(H, 1) > 0)
    rng = np.random.default_rng(seed)
    out = {}
    best_U = None
    best_d = None
    for d in d_list:
        best_md = 1e9
        best_Ud = None
        for st in range(starts):
            V0 = rng.standard_normal((n, d))
            V0 /= np.linalg.norm(V0, axis=1, keepdims=True)
            x = V0.ravel()
            for beta, maxit in [(12.0, 120), (60.0, 160), (300.0, 160), (1200.0, 120)]:
                def obj_grad(z):
                    V = z.reshape(n, d)
                    nrm = np.linalg.norm(V, axis=1, keepdims=True) + 1e-12
                    U = V / nrm
                    dots = np.sum(U[ei] * U[ej], axis=1)
                    mx = float(np.max(dots))
                    ex = np.exp(beta * (dots - mx))
                    s = float(np.sum(ex))
                    w = ex / s
                    val = mx + np.log(s) / beta
                    gU = np.zeros_like(U)
                    np.add.at(gU, ei, w[:, None] * U[ej])
                    np.add.at(gU, ej, w[:, None] * U[ei])
                    proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
                    return val, (proj / nrm).ravel()
                res = minimize(obj_grad, x, method="L-BFGS-B", jac=True,
                               options={"maxiter": maxit, "ftol": 1e-13, "gtol": 1e-9})
                x = res.x
                V = x.reshape(n, d)
                U = V / (np.linalg.norm(V, axis=1, keepdims=True) + 1e-12)
                md = float(np.max(np.sum(U[ei] * U[ej], axis=1)))
                if md < -0.02:
                    break
            if md < best_md:
                best_md = md
                best_Ud = U
            if best_md < -0.02:
                break
        out[d] = best_md
        if best_md < -1e-4 and best_d is None:
            best_d = d
            best_U = best_Ud
            break
    return best_d, out, best_U

C5 = cycle_adj(5)
C7 = cycle_adj(7)
MC5 = mycielski(C5)          # Grötzsch: 11v, omega=2, chi=4, chi_f=2.9
MMC5 = mycielski(MC5)        # 23v, omega=2, chi=5
KG72 = kneser(7, 2)          # 21v, omega=3, chi=5, chi_f=3.5
KG83 = kneser(8, 3)          # 56v, omega=2, chi=4, chi_f=8/3=2.667
C7_2_c = compl(strong_prod(C7, C7))  # 49v, omega=10, d_svc=10

print("=== 1. INSPECT EXACT GEOMETRY OF C_5[K_2] IN R^3 ===")
d_c5, out_c5, U_c5 = test_svc(lex_Kb(C5, 2), [3], starts=10, seed=42)
print(f"  C_5[K_2] in R^3: max_dot = {out_c5[3]:.6f}")
# Compute barycenters B_i = u_i + v_i and inner dot u_i . v_i!
B = np.array([U_c5[2*i] + U_c5[2*i+1] for i in range(5)])
B_norm = np.linalg.norm(B, axis=1)
B_unit = B / B_norm[:, None]
print(f"  Internal dots u_i.v_i: {np.round([float(np.dot(U_c5[2*i], U_c5[2*i+1])) for i in range(5)], 4)}")
print(f"  Barycenter norms ||u_i+v_i||: {np.round(B_norm, 4)}")
print(f"  Barycenter Gram matrix (rank={np.linalg.matrix_rank(B_unit, tol=1e-3)}):")
print(np.round(B_unit @ B_unit.T, 3))
# Compute difference vectors D_i = (u_i - v_i) / ||u_i - v_i||!
D = np.array([U_c5[2*i] - U_c5[2*i+1] for i in range(5)])
D_unit = D / np.linalg.norm(D, axis=1, keepdims=True)
print(f"  Diff-vector Gram D_i.D_j (rank={np.linalg.matrix_rank(D_unit, tol=1e-3)}):")
print(np.round(D_unit @ D_unit.T, 3))
print(f"  Cross B_unit . D_unit:")
print(np.round(B_unit @ D_unit.T, 3))

print("\n=== 2. HIGH-CHROMATIC / TRIANGLE-FREE / KNESER BLOW-UPS H[K_b] ===")
for name, H, om, chi, b_list in [
    ("M(C_5) [Grotzsch]", MC5, 2, 4, [1, 2, 3, 4]),
    ("M(M(C_5))",         MMC5, 2, 5, [1, 2, 3]),
    ("KG(7, 2)",          KG72, 3, 5, [1, 2, 3]),
    ("KG(8, 3)",          KG83, 2, 4, [1, 2]),
]:
    print(f"\n--- H = {name} (n={H.shape[0]}, omega={om}, chi={chi}) ---")
    for b in b_list:
        Hb = lex_Kb(H, b)
        d_lo = max(2, b * om - 1)
        d_hi = max(d_lo + 4, b * chi)
        df, mp, _ = test_svc(Hb, list(range(d_lo, d_hi + 1)), starts=8 if Hb.shape[0] <= 70 else 4, seed=200 + b)
        detail = ", ".join(f"R^{k}:{v:+.5f}" for k, v in sorted(mp.items()))
        ratio = (df + 1) / b if df is not None else float("nan")
        print(f"  b={b} (n={Hb.shape[0]:3d}, b*omega={b*om:2d}): d_svc={df} => (d_svc+1)/b={ratio:.6f}  [{detail}]")

print("\n=== 3. TEST (C_7^2)^c[K_2] (98v, 2*omega=20, 2*theta=22.014) ===")
H_c72_b2 = lex_Kb(C7_2_c, 2)
df, mp, _ = test_svc(H_c72_b2, [19, 20, 21], starts=4, seed=999)
detail = ", ".join(f"R^{k}:{v:+.5f}" for k, v in sorted(mp.items()))
print(f"  (C_7^2)^c[K_2]: d_svc={df} => (d_svc+1)/2={(df+1)/2 if df else float('nan'):.6f}  [{detail}]")

print(f"\nDone in {time.time() - t0:.2f}s")
