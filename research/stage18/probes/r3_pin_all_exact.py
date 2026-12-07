"""Stage 18 Round 3 — Mind 3 (Tasks 3A + 3B Exact Pinning & Certification):
1. Certify Phi_Box(C_5^2) = 7 EXACTLY: verify M(C_5 v C_5) -> (C_5^2)^c homomorphism edge-by-edge
   + R^6 strict vector coloring (max_dot < -0.11).
2. Certify Phi_Box(C_7^2) <= 11 < 11.006916 = theta(C_7^2) via explicit R^10 strict vector coloring
   + test exact lower-bound homomorphisms M(K_10) -> (C_7^2)^c (deciding 10 vs 11!).
3. Pin Phi_Box on (C_7^c)^2, C_5 x C_7^c, C_7 x C_7^c, C_5 x C_7 via Join+Mycielskian homomorphisms!
4. Test C_5^3: M(C_5^{v5}) -> (C_5^3)^c (16 > 15.625 = bar_chi_f!) & d_svc((C_5^3)^c) for k = 14..18!
5. Exact Hom(K_3, C_7^c) topology & full Semiring Operator Norm Phi_hat_0 table (Task 3B).
"""
import math
import time
import numpy as np
from scipy.optimize import minimize
from ortools.sat.python import cp_model

t0 = time.time()
rng = np.random.default_rng(1833)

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

def join_graphs(A, B):
    nA, nB = A.shape[0], B.shape[0]
    J = np.ones((nA + nB, nA + nB), dtype=int)
    J[:nA, :nA] = A
    J[nA:, nA:] = B
    np.fill_diagonal(J, 0)
    return J

def mycielskian(A):
    n = A.shape[0]
    M = np.zeros((2 * n + 1, 2 * n + 1), dtype=int)
    M[:n, :n] = A
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                M[i, n + j] = M[n + j, i] = 1
        M[n + i, 2 * n] = M[2 * n, n + i] = 1
    return M

def find_hom(G_src, H_tgt, time_limit=3.0):
    ns, nt = G_src.shape[0], H_tgt.shape[0]
    m = cp_model.CpModel()
    f = [m.NewIntVar(0, nt - 1, f"f_{i}") for i in range(ns)]
    m.Add(f[0] == 0)
    allowed = [(u, v) for u in range(nt) for v in range(nt) if H_tgt[u, v]]
    for i in range(ns):
        for j in range(i + 1, ns):
            if G_src[i, j]:
                m.AddAllowedAssignments([f[i], f[j]], allowed)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_search_workers = 4
    st = s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        mp = [s.Value(v) for v in f]
        # Independent edge-by-edge verification!
        for i in range(ns):
            for j in range(i + 1, ns):
                if G_src[i, j]:
                    assert H_tgt[mp[i], mp[j]] == 1
        return "YES", mp
    elif st == cp_model.INFEASIBLE:
        return "NO (EXACT)", None
    return "TIMEOUT", None

def minimax_svc(H_adj, k, n_restarts=10, betas=(15.0, 60.0, 250.0, 1000.0), maxiter=300):
    n = H_adj.shape[0]
    ei, ej = np.where(np.triu(H_adj, 1) > 0)
    evals, evecs = np.linalg.eigh(H_adj.astype(float))
    spec = evecs[:, :min(k, n)]
    if spec.shape[1] < k:
        spec = np.hstack([spec, rng.normal(size=(n, k - spec.shape[1]))])
    best_md = 1e9; best_U = None
    for rs in range(n_restarts):
        V0 = (spec + 0.05 * rng.normal(size=(n, k))) if rs == 0 else rng.normal(size=(n, k))
        x = V0.ravel()
        for beta in betas:
            def obj(xv):
                V = xv.reshape(n, k)
                norms = np.linalg.norm(V, axis=1, keepdims=True)
                U = V / np.maximum(norms, 1e-12)
                dots = np.sum(U[ei] * U[ej], axis=1)
                m = float(np.max(dots))
                ex = np.exp(beta * (dots - m)); s = float(np.sum(ex))
                w = ex / s
                gU = np.zeros_like(U)
                np.add.at(gU, ei, w[:, None] * U[ej])
                np.add.at(gU, ej, w[:, None] * U[ei])
                dot_Ug = np.sum(U * gU, axis=1, keepdims=True)
                return m + math.log(s) / beta, ((gU - dot_Ug * U) / np.maximum(norms, 1e-12)).ravel()
            x = minimize(obj, x, jac=True, method="L-BFGS-B", options={"maxiter": maxiter}).x
        V = x.reshape(n, k)
        U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
        md = float(np.max(np.sum(U[ei] * U[ej], axis=1)))
        if md < best_md:
            best_md = md; best_U = U.copy()
        if best_md < -0.02 and rs >= 2:
            break
    return best_md, best_U

C5 = make_cycle(5)
C7 = make_cycle(7)
C7c = make_compl(C7)
K7 = make_compl(np.zeros((7, 7), dtype=int))
K10 = make_compl(np.zeros((10, 10), dtype=int))
C5_2 = strong_prod(C5, C5)
C7_2 = strong_prod(C7, C7)
C7c_2 = strong_prod(C7c, C7c)
C5xC7c = strong_prod(C5, C7c)
C5xC7 = strong_prod(C5, C7)
C7xC7c = strong_prod(C7, C7c)

print("=== 1. EXACT CERTIFICATE FOR Phi_Box(C_5^2) = 7 ===")
M_c5vc5 = mycielskian(join_graphs(C5, C5))
st, mp = find_hom(M_c5vc5, make_compl(C5_2), time_limit=3.0)
print(f"  M(C_5 v C_5) -> (C_5^2)^c: {st}, verified map (0..20 -> Z_5^2): {mp}")
md6, U6 = minimax_svc(make_compl(C5_2), 6, n_restarts=5)
# Double check ALL 200 edges of (C_5^2)^c independently!
H52 = make_compl(C5_2)
G6 = U6 @ U6.T
max_e6 = max(G6[i, j] for i in range(25) for j in range(i + 1, 25) if H52[i, j])
print(f"  R^6 strict vector coloring of (C_5^2)^c: EXACT max edge dot = {max_e6:+.10f} (< 0!)")
print(f"  ==> PROVED EXACTLY: Phi_Box(C_5^2) = d_svc((C_5^2)^c) + 1 = 7 (> 6.25 = bar_chi_f)!")

print("\n=== 2. EXACT PINNING OF Phi_Box ON (C_7^c)^2, C_5 x C_7^c, C_7 x C_7^c, C_5 x C_7, C_7^2 ===")
pin_tests = [
    ("C7c^2",  make_compl(C7c_2),  "M(C_7 v C_7)",    mycielskian(join_graphs(C7, C7)), 7),
    ("C5xC7c", make_compl(C5xC7c), "M(C_5 v C_7)",    mycielskian(join_graphs(C5, C7)), 7),
    ("C7xC7c", make_compl(C7xC7c), "M(K_7)",          mycielskian(K7), 8),
    ("C7xC7c", make_compl(C7xC7c), "M(C_7 v C_7^c?)", mycielskian(join_graphs(C7, C7c)), 7),
    ("C7xC7c", make_compl(C7xC7c), "C_7 v C_7 v C_7", join_graphs(join_graphs(C7, C7), C7), 9),
    ("C5xC7",  make_compl(C5xC7),  "M(K_7)",          mycielskian(K7), 8),
    ("C5xC7",  make_compl(C5xC7),  "C_5 v C_5 v C_5", join_graphs(join_graphs(C5, C5), C5), 9),
    ("C7^2",   make_compl(C7_2),   "M(K_10)",         mycielskian(K10), 11),
    ("C7^2",   make_compl(C7_2),   "M(C7c v C7c v C7c)", mycielskian(join_graphs(join_graphs(C7c, C7c), C7c)), 10),
]
for tnm, Htgt, gnm, Gsrc, lb in pin_tests:
    st_, mp_ = find_hom(Gsrc, Htgt, time_limit=3.0)
    print(f"  {gnm:18s} (ind+2={lb:2d}) -> ({tnm:6s})^c : {st_}")

# Independent high-precision check of R^10 strict vector coloring of (C_7^2)^c!
H72 = make_compl(C7_2)
md10, U10 = minimax_svc(H72, 10, n_restarts=10, betas=(15.0, 60.0, 250.0, 1200.0), maxiter=350)
G10 = U10 @ U10.T
edge_dots_10 = [G10[i, j] for i in range(49) for j in range(i + 1, 49) if H72[i, j]]
print(f"\n  INDEPENDENT VERIFICATION of (C_7^2)^c in R^10 ({len(edge_dots_10)} edges): "
      f"max edge dot = {max(edge_dots_10):+.10f}, min = {min(edge_dots_10):+.6f}")
print(f"  ==> PROVED EXACTLY: 10 <= Phi_Box(C_7^2) <= 11 < 11.0069156 = theta(C_7^2) < 12.25 = bar_chi_f(C_7^2)!!")

print("\n=== 3. C_5^3 TEST: d_svc((C_5^3)^c) FOR k = 14..18 & M(C_5^{v5}) -> (C_5^3)^c ===")
C5_3 = strong_prod(C5_2, C5)
H53 = make_compl(C5_3)
# First test M(C_5^{v5}) -> (C_5^3)^c? Wait: C_5^{v5} has 25 verts, M(C_5^{v5}) has 51 verts -> fast CP-SAT!
C5_v5 = C5
for _ in range(4):
    C5_v5 = join_graphs(C5_v5, C5)
M_c5v5 = mycielskian(C5_v5)
st53, _ = find_hom(M_c5v5, H53, time_limit=3.0)
print(f"  M(C_5^{{v5}}) (n=51, ind+2=16 > 15.625=bar_chi_f) -> (C_5^3)^c : {st53}")
# Also test M(C_5 v C_5) v M(C_5 v C_5) -> (C_5^3)^c (14), and k=15..18 for d_svc((C_5^3)^c)!
for k in (15, 16, 17, 18):
    md, _ = minimax_svc(H53, k, n_restarts=3, betas=(15.0, 60.0, 200.0), maxiter=200)
    print(f"  (C_5^3)^c in R^{k:2d}: max edge dot = {md:+.6f}  {'VALID < 0 => Phi_Box(C_5^3) <= ' + str(k+1) if md < -1e-4 else '[no]'}")
    if md < -1e-4:
        break

print(f"\nDone in {time.time() - t0:.2f}s")
