"""Stage 18 Round 3 — Mind 3 (Tasks 3A & 3B):
1. DECIDE d_svc(C_5^2^c) in {4, 5, 6} (strict vector coloring: v_i . v_j < 0 on all edges of G^c)
   AND direct open-hemisphere Z_2-map on ALL maximal bicliques of C_5^2^c!
   Recall: d_svc(G^c) + 1 >= Phi_Box(G) >= alpha(G).
   If d_svc(C_5^2^c) <= 5 => Phi_Box(C_5^2) <= 6 < 6.25 = bar_chi_f(C_5^2)!!
2. Compute d_svc(G^c) + 1 across full product suite:
   C_5, C_7, C_7^c, Pet, Pet^c, C_5^2, C_5 x C_7^c, C_5 x C_7, C_7 x C_7^c, (C_7^c)^2, C_7^2, C_5^3!
3. Test Semiring Operator Norm Phi_hat_0(G) = max_H Phi_0(G x H)/Phi_0(H) for Phi_0 = d_svc(G^c)+1
   and Hom(K_3, G^c) topological indicators.
"""
import math
import time
import numpy as np
from scipy.optimize import minimize

t0 = time.time()
rng = np.random.default_rng(1803)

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

def make_petersen():
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    A = np.zeros((10, 10), dtype=int)
    for a in range(10):
        for b in range(a + 1, 10):
            if set(verts[a]).isdisjoint(verts[b]):
                A[a, b] = A[b, a] = 1
    return A

def find_strict_vector_coloring(H_adj, k, n_restarts=20, maxiter=400, margin=0.05):
    """Find unit vectors V in R^{n x k} minimizing max_{ij in E(H)} v_i . v_j.
    Uses smooth soft-max / hinge penalty + exact L-BFGS-B on unnormalized V (normalized inside obj).
    Returns (best_max_dot, best_V). If best_max_dot < -1e-6, strictly valid!
    """
    n = H_adj.shape[0]
    ei, ej = np.where(np.triu(H_adj, 1) > 0)
    m = len(ei)
    if m == 0:
        return -1.0, np.ones((n, k)) / math.sqrt(k)

    best_md = 1e9
    best_V = None

    # Also try spectral initialization (bottom k eigenvectors of H_adj) on restart 0!
    evals, evecs = np.linalg.eigh(H_adj.astype(float))
    spec_init = evecs[:, :k].copy()
    spec_init /= np.maximum(np.linalg.norm(spec_init, axis=1, keepdims=True), 1e-12)

    for rs in range(n_restarts):
        if rs == 0 and k <= n:
            V0 = spec_init + 0.05 * rng.normal(size=(n, k))
        elif rs == 1 and k <= n:
            # Try Lovasz-like bottom-k shifted slightly
            V0 = evecs[:, :min(k, n)]
            if V0.shape[1] < k:
                V0 = np.hstack([V0, rng.normal(size=(n, k - V0.shape[1]))])
            V0 = V0 + 0.2 * rng.normal(size=(n, k))
        else:
            V0 = rng.normal(size=(n, k))

        # Stage 1: minimize sum max(0, dot + margin)^2
        def obj_hinge(x, mrg):
            V = x.reshape(n, k)
            norms = np.linalg.norm(V, axis=1, keepdims=True)
            U = V / np.maximum(norms, 1e-12)
            dots = np.sum(U[ei] * U[ej], axis=1)
            viol = dots + mrg
            mask = viol > 0
            if not np.any(mask):
                return 0.0, np.zeros_like(x)
            val = float(np.sum(viol[mask] ** 2))
            # grad wrt U
            gU = np.zeros_like(U)
            w = 2.0 * viol[mask]
            np.add.at(gU, ei[mask], w[:, None] * U[ej[mask]])
            np.add.at(gU, ej[mask], w[:, None] * U[ei[mask]])
            # project grad onto tangent space of sphere & divide by norm
            dot_Ug = np.sum(U * gU, axis=1, keepdims=True)
            gV = (gU - dot_Ug * U) / np.maximum(norms, 1e-12)
            return val, gV.ravel()

        x = V0.ravel()
        for mrg in (margin, 0.01, 0.001):
            res = minimize(obj_hinge, x, args=(mrg,), jac=True, method="L-BFGS-B", options={"maxiter": maxiter})
            x = res.x
            V = x.reshape(n, k)
            U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
            md = float(np.max(np.sum(U[ei] * U[ej], axis=1)))
            if md < best_md:
                best_md = md
                best_V = U.copy()
            if md < -1e-4:
                # Polish margin downward (push max dot even more negative!)
                res2 = minimize(obj_hinge, x, args=(max(0.05, -md + 0.05),), jac=True,
                                method="L-BFGS-B", options={"maxiter": 200})
                V2 = res2.x.reshape(n, k)
                U2 = V2 / np.maximum(np.linalg.norm(V2, axis=1, keepdims=True), 1e-12)
                md2 = float(np.max(np.sum(U2[ei] * U2[ej], axis=1)))
                if md2 < best_md:
                    best_md = md2
                    best_V = U2.copy()
                return best_md, best_V
    return best_md, best_V

# ============================================================================
# 1. DECISIVE ATTACK ON C_5^2 (k = 4, 5, 6)!
# ============================================================================
print("=== 1. DECISIVE STRICT VECTOR-COLORING TEST ON (C_5^2)^c (k = 4, 5, 6) ===")
C5 = make_cycle(5)
C7 = make_cycle(7)
C7c = make_compl(C7)
C5_2 = strong_prod(C5, C5)
H_c52 = make_compl(C5_2)

for k in (4, 5, 6):
    n_r = 60 if k <= 5 else 15
    md, V = find_strict_vector_coloring(H_c52, k, n_restarts=n_r, maxiter=500, margin=0.05)
    status = "VALID (< 0)!!" if md < -1e-5 else "FAILED (>= 0)"
    print(f"  (C_5^2)^c in R^{k} ({n_r} restarts): max edge dot = {md:+.8f}  [{status}]  => Phi_Box(C_5^2) <= {k+1 if md < -1e-5 else '?'}")

# Also test exact SDP lower bound on strict vector coloring of (C_5^2)^c AND check rank of optimal Lovasz M!
import cvxpy as cp
n = 25
M = cp.Variable((n, n), symmetric=True)
t = cp.Variable()
cons = [M >> 0, cp.diag(M) == 1]
for i in range(n):
    for j in range(i + 1, n):
        if H_c52[i, j]:
            cons.append(M[i, j] <= t)
prob = cp.Problem(cp.Minimize(t), cons)
prob.solve(solver=cp.CLARABEL)
eigs_M = np.sort(np.linalg.eigvalsh(M.value))[::-1]
rk_M = int(np.sum(eigs_M > 1e-6))
print(f"  Optimal Lovasz SDP vector coloring of (C_5^2)^c: min_t = {t.value:.8f} (= -1/(theta-1) = -0.25), "
      f"rank(M_opt) = {rk_M}, top eigs = {np.round(eigs_M[:10], 4)}")

# ============================================================================
# 2. FULL BENCHMARK SUITE FOR d_svc(G^c) + 1 (INCLUDING C_5^3, C_7^2, C_7 x C_7^c!)
# ============================================================================
print("\n=== 2. STRICT VECTOR-COLORING DIMENSION d_svc(G^c) + 1 ACROSS PRODUCT SUITE ===")
suite = [
    ("C5", C5, 2, math.sqrt(5)),
    ("C7", C7, 3, 7 * math.cos(math.pi/7)/(1 + math.cos(math.pi/7))),
    ("C7c", C7c, 2, 7 / (7 * math.cos(math.pi/7)/(1 + math.cos(math.pi/7)))),
    ("Pet", make_petersen(), 4, 4.0),
    ("Petc", make_compl(make_petersen()), 2, 2.5),
    ("C5^2", C5_2, 5, 5.0),
    ("C5xC7c", strong_prod(C5, C7c), 4, math.sqrt(5) * 2.109916264),
    ("C5xC7", strong_prod(C5, C7), 7, math.sqrt(5) * 3.3176672074),
    ("C7xC7c", strong_prod(C7, C7c), 7, 7.0),
    ("C7c^2", strong_prod(C7c, C7c), 4, 2.109916264 ** 2),
    ("C7^2", strong_prod(C7, C7), 10, 3.3176672074 ** 2),
]

dsvc_vals = {}
for nm, A, alp, th in suite:
    H = make_compl(A)
    # Start search from k = alpha - 1 (theoretical minimum since omega(H) = alpha => d_svc >= alpha - 1!)
    k_start = max(1, alp - 1)
    k_found = None
    best_md_found = 0.0
    for k in range(k_start, min(A.shape[0], alp + 6)):
        nr = 25 if A.shape[0] <= 35 else 12
        md, _ = find_strict_vector_coloring(H, k, n_restarts=nr, maxiter=350, margin=0.03)
        if md < -1e-4:
            k_found = k
            best_md_found = md
            break
    dsvc_vals[nm] = k_found + 1 if k_found is not None else -1
    print(f"  {nm:7s} (n={A.shape[0]:2d}, alpha={alp:2d}, theta={th:7.4f}): "
          f"d_svc(G^c) <= {k_found}, Phi_svc = d_svc+1 <= {dsvc_vals[nm]:2d} (max_dot={best_md_found:+.5f})")

# Also test C_5^3 (125 verts, alpha=10, theta=11.180, bar_chi_f=15.625)!
print("\n=== 3. BONUS HIGH-DIM CHECK: C_5^3 (125 verts, alpha=10, theta=11.180, bar_chi_f=15.625) ===")
C5_3 = strong_prod(C5_2, C5)
H_c53 = make_compl(C5_3)
for k in (9, 10, 11, 12, 13, 14):
    md, _ = find_strict_vector_coloring(H_c53, k, n_restarts=6, maxiter=250, margin=0.02)
    print(f"  (C_5^3)^c in R^{k:2d}: max edge dot = {md:+.6f}  {'VALID!! => Phi_Box <= ' + str(k+1) if md < -1e-4 else 'no'}")
    if md < -1e-4:
        break

# ============================================================================
# 4. TASK 3B: SEMIRING OPERATOR NORM RATIOS FOR Phi_svc = d_svc(G^c) + 1
# ============================================================================
print("\n=== 4. TASK 3B: SEMIRING OPERATOR NORM RATIOS Phi_svc(G x H) / Phi_svc(H) ===")
pairs_check = [
    ("C5", "K1", "C5"),
    ("C5", "C5", "C5^2"),
    ("C5", "C7", "C5xC7"),
    ("C5", "C7c", "C5xC7c"),
    ("C7", "K1", "C7"),
    ("C7", "C5", "C5xC7"),
    ("C7", "C7", "C7^2"),
    ("C7", "C7c", "C7xC7c"),
    ("C7c", "K1", "C7c"),
    ("C7c", "C5", "C5xC7c"),
    ("C7c", "C7", "C7xC7c"),
    ("C7c", "C7c", "C7c^2"),
]
dsvc_vals["K1"] = 1
for g, h, gh in pairs_check:
    r = dsvc_vals[gh] / dsvc_vals[h]
    print(f"  G={g:3s}, H={h:3s}: Phi_svc({gh:6s})={dsvc_vals[gh]:2d} / Phi_svc({h:3s})={dsvc_vals[h]:2d} = {r:.5f}")

print(f"\nDone in {time.time() - t0:.2f}s")
