#!/usr/bin/env python3
"""
Round 4B (4B-M1a) Phase 0 Screening:
Compute exact graph invariants (n, deg range, alpha, omega, theta(H), theta(H^c),
A(H) = theta(H)*theta(H^c)/n, uniform chi_f/omega, bar_chi_f/alpha, and
Theorem 4B.1 weighted imperfection ratio gamma_imp(H)) for compact non-VT k=2 candidates.
"""
import itertools
import json
import math
import time
from pathlib import Path
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")

def complement(A):
    C = 1 - A
    np.fill_diagonal(C, 0)
    return C

def all_maximal_cliques(A):
    """Bron-Kerbosch with pivoting for exact maximal cliques on n <= 45."""
    n = A.shape[0]
    adj = [set(np.flatnonzero(A[i]).tolist()) for i in range(n)]
    cliques = []
    def bk(R, P, X):
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & adj[v]))
        for v in list(P - adj[u]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)
    bk(set(), set(range(n)), set())
    return cliques

def weighted_chi_f(indep_sets, y):
    """Exact chi_f(H; y) = min sum lambda_I s.t. sum_{I ni u} lambda_I >= y_u."""
    n = len(y)
    m = len(indep_sets)
    A_ub = np.zeros((n, m), dtype=np.float64)
    for j, I in enumerate(indep_sets):
        for u in I:
            A_ub[u, j] = -1.0
    res = linprog(np.ones(m), A_ub=A_ub, b_ub=-np.asarray(y, dtype=np.float64), bounds=(0, None), method="highs")
    return float(res.fun)

def weighted_omega(cliques, y):
    return max(sum(y[v] for v in C) for C in cliques)

def estimate_gamma_imp(A, cliques, indep_sets, n_restarts=12):
    """
    Compute gamma_imp(H) = max_{y, z >= 0} (y^T z) / (omega(H; y) * alpha(H; z))
    via alternating exact LP duals (each step is monotonically non-decreasing!).
    """
    n = A.shape[0]
    # Dual LP for chi_f(H; y): max y^T z s.t. sum_{u in I} z_u <= 1 for all I, z >= 0
    A_I = np.zeros((len(indep_sets), n), dtype=np.float64)
    for r, I in enumerate(indep_sets):
        for u in I:
            A_I[r, u] = 1.0
    A_C = np.zeros((len(cliques), n), dtype=np.float64)
    for r, C in enumerate(cliques):
        for v in C:
            A_C[r, v] = 1.0

    best_g = 1.0
    rng = np.random.default_rng(42)
    inits = [np.ones(n)] + [rng.exponential(1.0, size=n) for _ in range(n_restarts)]
    for y in inits:
        y = y / max(weighted_omega(cliques, y), 1e-12)
        for _ in range(15):
            # Maximize y^T z s.t. A_I z <= 1, z >= 0
            r1 = linprog(-y, A_ub=A_I, b_ub=np.ones(len(indep_sets)), bounds=(0, None), method="highs")
            z = r1.x
            g1 = -float(r1.fun)
            if g1 > best_g:
                best_g = g1
            # Maximize z^T y2 s.t. A_C y2 <= 1, y2 >= 0
            r2 = linprog(-z, A_ub=A_C, b_ub=np.ones(len(cliques)), bounds=(0, None), method="highs")
            y_new = r2.x
            g2 = -float(r2.fun)
            if g2 > best_g:
                best_g = g2
            if abs(g2 - g1) < 1e-9:
                break
            y = y_new
    return best_g

def lovasz_theta_sdp(A):
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, 1) > 0)
    if len(edges) > 0:
        constraints.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=cp.SCS, eps=1e-7, max_iters=15000)
    return float(prob.value)

def graph_c7():
    A = np.zeros((7, 7), dtype=np.int8)
    for i in range(7): A[i, (i+1)%7] = A[i, (i-1)%7] = 1
    return A

def graph_c5():
    A = np.zeros((5, 5), dtype=np.int8)
    for i in range(5): A[i, (i+1)%5] = A[i, (i-1)%5] = 1
    return A

def graph_andrasfai(k):
    n = 3 * k - 1
    steps = [j for j in range(1, n) if j % 3 == 1]
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for s in steps:
            A[i, (i + s) % n] = 1
    return A

def graph_paley(p):
    qr = set((x * x) % p for x in range(1, p))
    A = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(p):
            if i != j and ((i - j) % p) in qr: A[i, j] = 1
    return A

def graph_strong_prod(A, B):
    nA, nB = A.shape[0], B.shape[0]
    IA = A + np.eye(nA, dtype=np.int8)
    IB = B + np.eye(nB, dtype=np.int8)
    P = np.kron(IA, IB)
    np.fill_diagonal(P, 0)
    return P.astype(np.int8)

def induced_from_c7sq(pts):
    n = len(pts)
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            if all(min((pts[i][k]-pts[j][k])%7, (pts[j][k]-pts[i][k])%7) <= 1 for k in range(2)):
                A[i, j] = A[j, i] = 1
    return A

def add_vertex(A, nbrs):
    n = A.shape[0]
    B = np.zeros((n + 1, n + 1), dtype=np.int8)
    B[:n, :n] = A
    for u in nbrs:
        B[n, u] = B[u, n] = 1
    return B

def del_edge(A, u, v):
    B = A.copy()
    B[u, v] = B[v, u] = 0
    return B

def del_verts(A, drop):
    keep = [i for i in range(A.shape[0]) if i not in drop]
    return A[np.ix_(keep, keep)].copy()

candidates = {}

# 1. And(3)^- (both edge orbits: rim edge (0,1) and spoke (0,4)) + And(3)+e
AND3 = graph_andrasfai(3)
candidates["And3_exact"] = AND3
candidates["And3_minus_rim"] = del_edge(AND3, 0, 1)
candidates["And3_minus_spoke"] = del_edge(AND3, 0, 4)
candidates["And3_plus_chord02"] = AND3.copy()
candidates["And3_plus_chord02"][0, 2] = candidates["And3_plus_chord02"][2, 0] = 1

# 2. C_7^c + 1 vertex (various asymmetric attachments!) & C_7 + 1 vertex
C7 = graph_c7()
C7c = complement(C7)
candidates["C7c_plus_leaf"] = add_vertex(C7c, [0])
candidates["C7c_plus_deg2_adj"] = add_vertex(C7c, [0, 2])      # adj in C7c
candidates["C7c_plus_deg2_non"] = add_vertex(C7c, [0, 1])      # non-adj in C7c
candidates["C7c_plus_deg3_clq"] = add_vertex(C7c, [0, 2, 4])   # triangle in C7c
candidates["C7c_plus_deg3_mix"] = add_vertex(C7c, [0, 1, 3])   # non-clique deg3
candidates["C7c_plus_deg4_mix"] = add_vertex(C7c, [0, 1, 2, 4])
candidates["C7_plus_deg2_non"] = add_vertex(C7, [0, 2])
candidates["C7_plus_deg3_ind"] = add_vertex(C7, [0, 2, 4])

# 3. Compact 12..15v high-A imperfect non-VT graphs & soliton strips
P13 = graph_paley(13)
candidates["Paley13_minus_1v"] = del_verts(P13, {0})            # 12v -> NV=7,056
candidates["Paley13_minus_1e"] = del_edge(P13, 0, 1)            # 13v -> NV=8,281
AND5 = graph_andrasfai(5)
candidates["And5_minus_1v"] = del_verts(AND5, {0})              # 13v -> NV=8,281
candidates["And5_minus_1e_rim"] = del_edge(AND5, 0, 1)          # 14v -> NV=9,604

# Compact soliton strips S_14 (12..15v):
# (a) C_5 x P_3 minus 1 corner = 14v (NV=9,604)
P3 = np.array([[0,1,0],[1,0,1],[0,1,0]], dtype=np.int8)
C5xP3 = graph_strong_prod(graph_c5(), P3)
candidates["C5xP3_15v"] = C5xP3                                 # 15v -> NV=11,025
candidates["C5xP3_minus_corner_14v"] = del_verts(C5xP3, {0})    # 14v -> NV=9,604
candidates["C5xP3_minus_mid_14v"] = del_verts(C5xP3, {1})       # 14v -> NV=9,604

# (b) C_7^2 asymmetric patches (12..15v):
# 2-row strip of C_7^2: rows {0,1} x cols {0..6} = 14v (this is C_7 x K_2, VT, skip; instead punch or bulge!)
pts_strip14_bulge = [(0, j) for j in range(7)] + [(1, j) for j in range(5)] + [(2, 1), (2, 3)]
candidates["C7sq_strip14_bulge"] = induced_from_c7sq(pts_strip14_bulge)

# 3-row strip with deep hole: rows {0,1,2} x cols {0..6} minus 7v = 14v
pts_s14_ring = [(0, j) for j in range(7)] + [(1, j) for j in (0, 2, 3, 5)] + [(2, j) for j in (0, 3, 5)]
candidates["C7sq_S14_asym"] = induced_from_c7sq(pts_s14_ring)

# C_7 x P_3 minus 7v asymmetric strip = 14v (keep full C_7 ring on row 0, 5 on row 1, 2 on row 2)
pts_s14_ladder = [(0, j) for j in range(7)] + [(1, j) for j in (0, 1, 2, 4, 5)] + [(2, 1), (2, 4)]
candidates["C7sq_S14_ladder"] = induced_from_c7sq(pts_s14_ladder)

# C_7 join C_5 (12v!) and C_7^c join C_5 (12v!) -> wait: join of two imperfect graphs!
def graph_join(A, B):
    nA, nB = A.shape[0], B.shape[0]
    J = np.ones((nA + nB, nA + nB), dtype=np.int8)
    J[:nA, :nA] = A
    J[nA:, nA:] = B
    np.fill_diagonal(J, 0)
    return J

candidates["C5_join_C7_12v"] = graph_join(graph_c5(), C7)       # 12v -> NV=7,056
candidates["C5_join_C7c_12v"] = graph_join(graph_c5(), C7c)     # 12v -> NV=7,056
candidates["And3_join_C5_13v"] = graph_join(AND3, graph_c5())   # 13v -> NV=8,281
candidates["K1_7_perfect_check"] = add_vertex(np.zeros((7, 7), dtype=np.int8), list(range(7)))

print(f"{'Name':24s} {'n':>3s} {'NV_k2':>6s} {'deg':>7s} {'a':>2s} {'w':>2s} {'th(H)':>7s} {'th(Hc)':>7s} {'A(H)':>7s} {'cf/a':>6s} {'g_imp':>6s} {'k2_UB/n':>8s}", flush=True)
print("-" * 105, flush=True)

rows = []
for name, A in candidates.items():
    n = A.shape[0]
    Ac = complement(A)
    degs = A.sum(axis=1)
    clq = all_maximal_cliques(A)
    ind = all_maximal_cliques(Ac)
    alpha = max(len(I) for I in ind)
    omega = max(len(C) for C in clq)
    thH = lovasz_theta_sdp(A)
    thHc = lovasz_theta_sdp(Ac)
    A_amp = thH * thHc / n
    cf_unif = weighted_chi_f(clq, np.ones(n)) / alpha
    g_imp = estimate_gamma_imp(A, clq, ind)
    k2_ub_per_v = A_amp * (THETA_C7 ** 2)
    print(f"{name:24s} {n:3d} {n*49*n:6d} {degs.min():2d}..{degs.max():<2d} {alpha:2d} {omega:2d} {thH:7.4f} {thHc:7.4f} {A_amp:7.4f} {cf_unif:6.4f} {g_imp:6.4f} {k2_ub_per_v:8.4f}", flush=True)
    rows.append((name, n, A_amp, g_imp, cf_unif))

print("\n=== Verify Theorem 4B.1 on Round 3 S_41 & H_40 Perron Eigenvectors ===", flush=True)
for fname, gname in [("r3_lb2_k1_s41.json", "S_41"), ("r3_lb2_k1_h40.json", "H_40")]:
    d = json.loads((OUT / fname).read_text())
    n = d["n_H"]
    M = np.zeros((n, n), dtype=np.float64)
    for u, m, v in d["best_rho_edges"]:
        M[u, v] += 1.0
    vals, vecs = np.linalg.eig(M.T)
    idx = int(np.argmax(np.abs(vals)))
    rho = float(np.abs(vals[idx]))
    y = np.abs(np.real(vecs[:, idx]))
    # Reconstruct H
    if gname == "S_41":
        pts = [p for p in itertools.product(range(7), repeat=2) if not (p[0] in (0, 1) and p[1] in (0, 1, 2, 3))]
    else:
        pts = [p for p in itertools.product(range(7), repeat=2) if max(min(p[0],7-p[0]), min(p[1],7-p[1])) >= 2]
    A = induced_from_c7sq(pts)
    clq = all_maximal_cliques(A)
    # Check max_{C} sum_{v in C} y_v and upper bound via primal chi_f on H_40/S_41?
    # Note: ind sets of S_41 could be many; instead compute alpha(H; z) directly or just check omega(H; y)
    # Actually let's check how many maximal cliques S_41 has (only ~40!) and solve bar_chi_f(H; x) on RIGHT eigenvector!
    vals_r, vecs_r = np.linalg.eig(M)
    idx_r = int(np.argmax(np.abs(vals_r)))
    x = np.abs(np.real(vecs_r[:, idx_r]))
    # bar_chi_f(H; x) uses cliques (only ~41!)
    bchif_x = weighted_chi_f(clq, x)
    # alpha(H; x) via exact branch-and-bound or MILP (tiny 41v!)
    from scipy.optimize import milp, LinearConstraint, Bounds
    edges_H = np.argwhere(np.triu(A, 1) > 0)
    A_e = np.zeros((len(edges_H), n))
    for r_i, (u, v) in enumerate(edges_H):
        A_e[r_i, u] = 1.0; A_e[r_i, v] = 1.0
    res_a = milp(-x, integrality=np.ones(n), bounds=Bounds(0, 1), constraints=LinearConstraint(A_e, -np.inf, 1.0))
    alpha_x = -float(res_a.fun)
    ratio_x = bchif_x / alpha_x
    print(f"  {gname}: exact rho = {rho:.6f}, bar_chi_f(H; x)/alpha(H; x) = {ratio_x:.6f} => Thm 4B.1 UB = {3.0 * ratio_x:.6f} (slack = {3.0*ratio_x - rho:.6f})", flush=True)
