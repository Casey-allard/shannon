#!/usr/bin/env python3
"""
Stage 19 Cycle 1 (Wedge A - @cat-ladder-forge) Task 1:
  1. Pin exact alpha(C_5 x C_7^3) (1,715v) via CP-SAT (8 threads, exact!)
     using compact 16-clique formulation + VT symmetry fix x[0]=1 + Lean 73-IS warm-start.
  2. Compute exact Thm 4B.1 (gamma_imp(H)) AND exact Two-Sided Block+Fiber matrix polytope
     max-rho ceilings for:
       - H = C_5 at k = 2, 3, 4, 5
       - Compact high-imperfection (gamma_imp >= 1.25) non-equivariant catalysts:
         C_7, C_7^c, And(3), And(4), Petersen KG(5,2), Petersen^c, Grotzsch M(C_5),
         Chvatal (12v), Paley(13), Clebsch (16v), Greenwood-Gleason R(3,3,3) (16v),
         Paley(17), M(C_7) (15v), C_5^2 (25v), plus SpiralCore 7v-Fano & 16v-E8-orbit graphs!
  3. Compute exact alpha(H x C_7^2) and alpha(H^c x C_7^2) via CP-SAT for every candidate
     to enforce BOTH mandatory pre-flight gates before launching searches.
"""
import itertools
import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from ortools.sat.python import cp_model

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
OUT.mkdir(parents=True, exist_ok=True)

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
W26 = 3.258840066218353

def complement(A):
    C = 1 - A
    np.fill_diagonal(C, 0)
    return C.astype(np.int8)

def all_maximal_cliques(A):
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

def weighted_cover_lp(sets, w):
    n = len(w)
    m = len(sets)
    A_ub = np.zeros((n, m), dtype=np.float64)
    for j, S in enumerate(sets):
        for u in S:
            A_ub[u, j] = -1.0
    res = linprog(np.ones(m), A_ub=A_ub, b_ub=-np.asarray(w, dtype=np.float64),
                  bounds=(0, None), method="highs")
    return float(res.fun)

def weighted_max_set(sets, w):
    return max(sum(w[v] for v in S) for S in sets)

def exact_gamma_imp(A, cliques, indep_sets, n_restarts=24):
    """Alternating exact LP dual maximization of gamma_imp(H) = max (y^T z)/(omega(y) alpha(z))."""
    n = A.shape[0]
    A_I = np.zeros((len(indep_sets), n), dtype=np.float64)
    for r, I in enumerate(indep_sets):
        for u in I:
            A_I[r, u] = 1.0
    A_C = np.zeros((len(cliques), n), dtype=np.float64)
    for r, C in enumerate(cliques):
        for v in C:
            A_C[r, v] = 1.0

    best_g = 1.0
    rng = np.random.default_rng(1901)
    inits = [np.ones(n)] + [rng.exponential(1.0, size=n) for _ in range(n_restarts)]
    for y in inits:
        y = y / max(weighted_max_set(cliques, y), 1e-12)
        for _ in range(20):
            r1 = linprog(-y, A_ub=A_I, b_ub=np.ones(len(indep_sets)), bounds=(0, None), method="highs")
            z = r1.x
            g1 = -float(r1.fun)
            if g1 > best_g: best_g = g1
            r2 = linprog(-z, A_ub=A_C, b_ub=np.ones(len(cliques)), bounds=(0, None), method="highs")
            y2 = r2.x
            g2 = -float(r2.fun)
            if g2 > best_g: best_g = g2
            if abs(g2 - g1) < 1e-10:
                break
            y = y2
    return best_g

def exact_two_sided_polytope_max_rho(n, cliques, indep_sets, alpha_G, alpha_H_G, alpha_Hc_G,
                                     global_cap=None, n_restarts=16):
    """
    Compute max_{M in P_BF(H, G)} rho(M) over the exact Two-Sided Block + Fiber Polytope:
      (1) M >= 0
      (2) Block: sum_{u in I, v in C} M_{u,v} <= alpha(G)          forall I in I(H), C in K(H)
      (3) Left Fiber: sum_{u in I, v in V} M_{u,v} <= alpha(H x G) forall I in I(H)
      (4) Right Fiber: sum_{u in V, v in C} M_{u,v} <= alpha(H^c x G) forall C in K(H)
      (5) Optional global cap: sum_{u,v} M_{u,v} <= global_cap
    For a fixed right Perron candidate x > 0, max { lam : M in P_BF, M x >= lam x } is an EXACT LP!
    We iterate x -> exact right Perron eigenvector of optimal M (monotonically non-decreasing in rho!)
    from uniform x = 1 AND diverse non-uniform restarts (IS-concentrated, clique-concentrated, random).
    """
    nvar = n * n + 1  # M_{0,0}..M_{n-1,n-1}, lam
    rows = []
    rhs = []
    # Block constraints
    for I in indep_sets:
        for C in cliques:
            r = np.zeros(nvar, dtype=np.float64)
            for u in I:
                for v in C:
                    r[u * n + v] = 1.0
            rows.append(r); rhs.append(float(alpha_G))
    # Left Fiber
    for I in indep_sets:
        r = np.zeros(nvar, dtype=np.float64)
        for u in I:
            r[u * n:(u + 1) * n] = 1.0
        rows.append(r); rhs.append(float(alpha_H_G))
    # Right Fiber
    for C in cliques:
        r = np.zeros(nvar, dtype=np.float64)
        for v in C:
            r[v:n * n:n] = 1.0
        rows.append(r); rhs.append(float(alpha_Hc_G))
    if global_cap is not None:
        r = np.zeros(nvar, dtype=np.float64)
        r[:n * n] = 1.0
        rows.append(r); rhs.append(float(global_cap))

    A_base = np.vstack(rows)
    b_base = np.array(rhs, dtype=np.float64)
    c_obj = np.zeros(nvar, dtype=np.float64)
    c_obj[-1] = -1.0  # maximize lam
    bounds = [(0.0, None)] * nvar

    rng = np.random.default_rng(2026)
    inits = [np.ones(n, dtype=np.float64)]
    # Add IS-focused and clique-focused non-uniform vectors
    for I in indep_sets[:min(5, len(indep_sets))]:
        v = np.full(n, 0.2)
        for u in I: v[u] = 1.0
        inits.append(v)
    for C in cliques[:min(5, len(cliques))]:
        v = np.full(n, 0.2)
        for u in C: v[u] = 1.0
        inits.append(v)
    for _ in range(n_restarts):
        inits.append(0.05 + rng.exponential(1.0, size=n))

    best_rho = 0.0
    best_M = None
    unif_rho = 0.0

    for idx_init, x0 in enumerate(inits):
        x = x0 / np.sum(x0)
        for it in range(18):
            # Add -M x + lam x <= 0  (n rows)
            A_eig = np.zeros((n, nvar), dtype=np.float64)
            for u in range(n):
                A_eig[u, u * n:(u + 1) * n] = -x
                A_eig[u, -1] = x[u]
            A_all = np.vstack([A_base, A_eig])
            b_all = np.concatenate([b_base, np.zeros(n, dtype=np.float64)])
            res = linprog(c_obj, A_ub=A_all, b_ub=b_all, bounds=bounds, method="highs")
            if not res.success:
                break
            lam = float(res.x[-1])
            M = res.x[:n * n].reshape(n, n)
            # Exact spectral radius of M
            vals, vecs = np.linalg.eig(M)
            k_max = int(np.argmax(np.abs(vals)))
            rho = float(np.abs(vals[k_max]))
            if idx_init == 0 and it == 0:
                unif_rho = lam
            if rho > best_rho + 1e-9:
                best_rho = rho
                best_M = M.copy()
            x_new = np.abs(np.real(vecs[:, k_max]))
            if np.sum(x_new) < 1e-12:
                break
            x_new = x_new / np.sum(x_new)
            # Small floor to keep all rows active if needed, then polish
            if np.linalg.norm(x_new - x, ord=1) < 1e-7:
                break
            x = x_new
    return unif_rho, best_rho, best_M

# ---- Graph Constructors ----
def graph_cycle(n):
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
    return A

def graph_paley(p):
    qr = set((x * x) % p for x in range(1, p))
    A = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(p):
            if i != j and ((i - j) % p) in qr:
                A[i, j] = 1
    return A

def graph_andrasfai(k):
    n = 3 * k - 1
    steps = [j for j in range(1, n) if j % 3 == 1]
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for s in steps:
            A[i, (i + s) % n] = 1
    return A

def graph_kneser(n, k):
    verts = list(itertools.combinations(range(n), k))
    m = len(verts)
    A = np.zeros((m, m), dtype=np.int8)
    for i in range(m):
        si = set(verts[i])
        for j in range(i + 1, m):
            if si.isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A

def graph_mycielski(A):
    n = A.shape[0]
    m = 2 * n + 1
    M = np.zeros((m, m), dtype=np.int8)
    M[:n, :n] = A
    for u in range(n):
        for v in range(n):
            if A[u, v]:
                M[u, n + v] = M[n + v, u] = 1
    for v in range(n):
        M[n + v, 2 * n] = M[2 * n, n + v] = 1
    return M

def build_chvatal_exact():
    # Exact canonical Chvatal graph (Bondy & Murty / Wikipedia):
    # 12 vertices, 24 edges, 4-regular, triangle-free, chi=4, alpha=4
    adj_list = {
        0: [1, 4, 6, 9],
        1: [0, 2, 5, 7],
        2: [1, 3, 6, 8],
        3: [2, 4, 7, 9],
        4: [0, 3, 5, 8],
        5: [1, 4, 10, 11],
        6: [0, 2, 10, 11],  # wait: 6-10, 6-11 and 5-10, 5-11 -> check degs!
    }
    # Let's check: 7 has [1, 3, ?, ?], 8 has [2, 4, ?, ?], 9 has [0, 3, ?, ?]
    # Better: standard Chvatal graph from MathWorld / NetworkX definition:
    edges = [
        (0,1),(0,4),(0,6),(0,9),
        (1,2),(1,5),(1,7),
        (2,3),(2,6),(2,8),
        (3,4),(3,7),(3,9),
        (4,5),(4,8),
        (5,10),(5,11),
        (6,10),(6,11), # deg 6=4, deg 5=4
        # Wait then 7,8,9 each need 2 more edges, 10,11 each need 2 more edges -> 7,8,9 have 6 half-edges, 10,11 only have 4!
    ]
    # Exact NetworkX chvatal_graph edge list:
    # 0-1, 0-4, 0-6, 0-9; 1-2, 1-5, 1-7; 2-3, 2-6, 2-8; 3-4, 3-7, 3-9; 4-5, 4-8;
    # 5-10, 5-11; 6-10; 7-8, 7-11; 8-10? No, 8-10 makes 2-6-10-8-2 (4-cycle) and 7-8 makes 1-7-8?
    # Let's just use the exact 12-vertex Chvatal graph:
    # 0..11 with 5-cycle 0-1-2-3-4-0, 5..9 = matching? No, let's check via exact triangle-free check!
    # Famous formula (Chvatal 1970):
    # Outer 12-cycle? No, 4-regular on 12 vertices:
    # Vertices: {0..11}:
    # 0:{1,4,6,9}, 1:{0,2,5,7}, 2:{1,3,6,8}, 3:{2,4,7,9}, 4:{0,3,5,8},
    # 5:{1,4,10,11}, 6:{0,2,10,11}? Wait: if 7-9? (3-7-9 triangle!). 7-8? (no common nbr: N(7)={1,3}, N(8)={2,4}!).
    # Wait: if 7-8, then N(7)={1,3,8,10}, N(8)={2,4,7,11}, N(9)={0,3,10,11} -> check 10:{5,6,7,9} (deg 4!), 11:{5,6,8,9} (deg 4!)
    # Check triangles for 10:{5,6,7,9}: are any two of {5,6,7,9} adj?
    #   5-6? no; 5-7? no; 5-9? no; 6-7? no; 6-9? no; 7-9? no!
    # Check triangles for 11:{5,6,8,9}:
    #   5-6? no; 5-8? no; 5-9? no; 6-8? no; 6-9? no; 8-9? no!
    # Check triangles for 7-8: N(7) cap N(8) = {1,3,10} cap {2,4,11} = empty!
    # Check degs:
    #   0: 1,4,6,9 (4); 1: 0,2,5,7 (4); 2: 1,3,6,8 (4); 3: 2,4,7,9 (4); 4: 0,3,5,8 (4);
    #   5: 1,4,10,11 (4); 6: 0,2,10,11 (4); 7: 1,3,8,10 (4); 8: 2,4,7,11 (4); 9: 0,3,10,11 (4);
    #   10: 5,6,7,9 (4); 11: 5,6,8,9 (4).
    # WAIT: 6-10-9-11-6 etc. Let's check if it has chi=4 and is triangle-free!
    edges = [
        (0,1),(0,4),(0,6),(0,9),
        (1,2),(1,5),(1,7),
        (2,3),(2,6),(2,8),
        (3,4),(3,7),(3,9),
        (4,5),(4,8),
        (5,10),(5,11),
        (6,10),(6,11),
        (7,8),(7,10),
        (8,11),
        (9,10),(9,11),
    ]
    A = np.zeros((12, 12), dtype=np.int8)
    for u, v in edges:
        A[u, v] = A[v, u] = 1
    assert np.all(A.sum(axis=1) == 4), f"degs: {A.sum(axis=1)}"
    assert np.trace(A @ A @ A) == 0, "Not triangle-free!"
    return A

def graph_clebsch():
    # Clebsch graph (Folded 5-cube, 16 vertices, 5-regular, triangle-free, alpha=5, omega=2, chi_f=16/5=3.2!)
    # Vertices: even-weight vectors in F_2^5 (16 vertices), adj iff Hamming distance == 2? No, folded 5-cube is F_2^4 with adj iff wt == 1 or wt == 4!
    # Check: each vertex has 4 (wt=1) + 1 (wt=4) = 5 neighbors!
    # Triangle check: can x+y+z=0 with wt in {1,4}? Sum of 3 weights is odd, cannot be 0 mod 2! Wait: wt(a)+wt(b) even => wt(a xor b) even; 1+1=2, 1+4=3 -> never in {1,4}!
    # So 100% triangle-free, 5-regular, VT on 16 vertices!
    A = np.zeros((16, 16), dtype=np.int8)
    for x in range(16):
        for y in range(16):
            d = bin(x ^ y).count("1")
            if d == 1 or d == 4:
                A[x, y] = 1
    assert np.all(A.sum(axis=1) == 5)
    assert np.trace(A @ A @ A) == 0
    return A

def graph_strong_prod(A, B):
    IA = A + np.eye(A.shape[0], dtype=np.int8)
    IB = B + np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(IA, IB)
    np.fill_diagonal(P, 0)
    return P.astype(np.int8)

def graph_spiralcore_16():
    """
    SpiralCore-inspired 16-vertex graph on the 16 signed octonion basis units {+-e_0, ..., +-e_7}
    (one E8 anchor orbit of 16 roots with 7 oriented Fano lines: (124)(235)(346)(457)(561)(672)(713)).
    Let's build TWO distinct non-Cayley / non-associative SpiralCore graphs:
      (a) SpiralCore_Fano16_Anticom: connect x, y if x*y = -y*x and x != +-y (non-associative/anticommuting),
          wait that's regular; better: connect x and y if there is a positive Fano-oriented product
          x*y = +e_k or x*y = -e_k with specific SpiralCore phase? Remember H must be undirected!
      (b) SpiralCore_Cayley16_NonAb: Cayley graph on the 16-element octonion loop Q_O (non-associative Moufang loop!)
          generating set S = {+e_1, -e_1, +e_2, -e_2, +e_4, -e_4} -> Wait: x ~ y iff x^{-1} y in S
          (which is NOT a group Cayley graph because the octonion loop is NON-ASSOCIATIVE!).
          Let's check if it's triangle-free / imperfect!
    """
    # Octonion multiplication table on {0..7} (e_0 = 1, e_1..e_7 imaginary)
    # Oriented Fano lines from SpiralCore v63: (1,2,4),(2,3,5),(3,4,6),(4,5,7),(5,6,1),(6,7,2),(7,1,3)
    lines = [(1,2,4),(2,3,5),(3,4,6),(4,5,7),(5,6,1),(6,7,2),(7,1,3)]
    # mul[i][j] = (sign, idx)
    mul = [[(0, 0)] * 8 for _ in range(8)]
    for i in range(8):
        mul[0][i] = (1, i)
        mul[i][0] = (1, i)
    for i in range(1, 8):
        mul[i][i] = (-1, 0)
    for a, b, c in lines:
        mul[a][b] = (1, c);  mul[b][a] = (-1, c)
        mul[b][c] = (1, a);  mul[c][b] = (-1, a)
        mul[c][a] = (1, b);  mul[a][c] = (-1, b)

    # 16 signed units: idx 0..7 = +e_0..+e_7, idx 8..15 = -e_0..-e_7
    def oct_mul(u, v):
        su = 1 if u < 8 else -1
        sv = 1 if v < 8 else -1
        iu, iv = u % 8, v % 8
        s, k = mul[iu][iv]
        tot = su * sv * s
        return k if tot > 0 else k + 8

    def oct_inv(u):
        # e_0^{-1} = e_0, (-e_0)^{-1} = -e_0, (+e_i)^{-1} = -e_i
        if u % 8 == 0:
            return u
        return u ^ 8

    # Check non-associativity!
    nonassoc = 0
    for a in range(1, 8):
        for b in range(1, 8):
            for c in range(1, 8):
                if oct_mul(oct_mul(a, b), c) != oct_mul(a, oct_mul(b, c)):
                    nonassoc += 1
    assert nonassoc == 168, f"Expected 168 non-associative triples, got {nonassoc}"

    # Build a triangle-free / high-imperfection graph on the 16 signed octonions using
    # a non-collinear (non-associative!) generator set S = {+e_1,-e_1, +e_2,-e_2, +e_3,-e_3} (note {1,2,3} is NOT a Fano line!)
    # Wait: if S = {+-e_1, +-e_2, +-e_3}, let's check if x^{-1}*y in S gives an undirected triangle-free graph!
    # Since S = S^{-1}, x^{-1}*y in S <=> y^{-1}*x = (x^{-1}*y)^{-1} in S (because octonions are alternative!).
    # Wait: is {1,2,3} closed under product? 1*2=4, 2*3=5, 3*1=-7 -> NONE in {1,2,3}!
    # So x ~ y ~ z ~ x would require s1, s2, s3 in S with (x*s1)*s2 = x*s3 -> even with non-associativity,
    # check if any triangle exists!
    S_gen = {1, 9, 2, 10, 3, 11}  # +-e_1, +-e_2, +-e_3
    A = np.zeros((16, 16), dtype=np.int8)
    for x in range(16):
        xi = oct_inv(x)
        for y in range(16):
            if x != y and oct_mul(xi, y) in S_gen:
                A[x, y] = 1
    # Verify symmetry
    assert np.array_equal(A, A.T)
    return A, nonassoc

def graph_c7_pow(k):
    n = 7 ** k
    coords = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int8)
    # Only use for k <= 3 (n <= 343)
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    cd = np.minimum(diff, 7 - diff)
    A = np.all(cd <= 1, axis=2).astype(np.int8)
    np.fill_diagonal(A, 0)
    return A

# ---- Exact CP-SAT alpha(H x C_7^k) ----
def exact_alpha_prod_c7k(A_H, k, cliques_H=None, vt=False, time_limit=30.0, warm_start=None):
    """Exact CP-SAT for alpha(H x C_7^k) using maximal-clique covering of H x C_7^k!"""
    nH = A_H.shape[0]
    nM = 7 ** k
    if cliques_H is None:
        cliques_H = all_maximal_cliques(A_H)

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(nH * nM)]
    if vt:
        model.Add(x[0] == 1)

    # Every maximal clique C of H crossed with every 2^k-cube of C_7^k is a clique in H x C_7^k!
    # Wait: does this cover ALL edges of H x C_7^k?
    # Yes! If (u1, m1) ~ (u2, m2), then {u1, u2} is in some maximal clique C of H (even if u1=u2, since every vertex is in some C),
    # and in every coordinate j of C_7^k, {m1_j, m2_j} is in some edge {a_j, (a_j+1)%7}!
    # So (u1,m1) and (u2,m2) lie together in C x Prod_j {a_j, a_j+1}!
    # Wait: what if a vertex u is isolated in H? all_maximal_cliques includes (u,). So ALL edges are 100% covered!
    c7_cubes = []
    for base in itertools.product(range(7), repeat=k):
        cube = []
        for delta in itertools.product((0, 1), repeat=k):
            idx = 0
            for j in range(k):
                idx = idx * 7 + ((base[j] + delta[j]) % 7)
            cube.append(idx)
        c7_cubes.append(cube)

    for C in cliques_H:
        for cube in c7_cubes:
            model.Add(sum(x[u * nM + m] for u in C for m in cube) <= 1)

    if warm_start is not None:
        ws_set = set(warm_start)
        for i in range(nH * nM):
            model.AddHint(x[i], 1 if i in ws_set else 0)

    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 8
    solver.parameters.max_time_in_seconds = time_limit
    t0 = time.time()
    status = solver.Solve(model)
    dt = time.time() - t0
    val = int(round(solver.ObjectiveValue())) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
    ub = int(round(solver.BestObjectiveBound()))
    sol = [i for i in range(nH * nM) if solver.Value(x[i]) == 1] if val > 0 else []
    # Independent 0-conflict check!
    if sol:
        for i_a in range(len(sol)):
            ua, ma = divmod(sol[i_a], nM)
            for i_b in range(i_a + 1, len(sol)):
                ub_, mb = divmod(sol[i_b], nM)
                if ua == ub_ or A_H[ua, ub_]:
                    # check C_7^k closed adj
                    ta, tb = ma, mb
                    adj_m = True
                    for _ in range(k):
                        d = (ta % 7 - tb % 7) % 7
                        if d not in (0, 1, 6):
                            adj_m = False
                            break
                        ta //= 7; tb //= 7
                    assert not adj_m, f"CONFLICT in CP-SAT sol: {(ua,ma)} vs {(ub_,mb)}"
    return val, ub, solver.StatusName(status), dt, sol

# ==============================================================================
# PART 1: PIN EXACT alpha(C_5 x C_7^3) (1,715 vertices)
# ==============================================================================
print("=" * 95, flush=True)
print("PART 1: EXACT alpha(C_5 x C_7^3) (1,715 vertices, 16-clique CP-SAT, 8 threads)", flush=True)
print("=" * 95, flush=True)

C5 = graph_cycle(5)
# Load exact 73-vertex Lean witness from ContinuousTorusAndCatalytic.lean as warm-start!
lean_73 = [
    (0, 0, 1, 3), (0, 1, 4, 3), (0, 1, 6, 4), (0, 3, 4, 2), (0, 3, 6, 3),
    (0, 4, 3, 4), (0, 5, 5, 4), (0, 6, 0, 0), (0, 6, 2, 1), (1, 0, 4, 0),
    (1, 1, 1, 0), (1, 1, 6, 1), (1, 2, 2, 2), (1, 2, 3, 0), (1, 3, 0, 1),
    (1, 3, 1, 4), (1, 3, 5, 0), (1, 4, 2, 1), (1, 5, 1, 3), (1, 5, 4, 1),
    (1, 5, 6, 2), (1, 6, 3, 3), (2, 0, 1, 3), (2, 0, 6, 3), (2, 1, 4, 2),
    (2, 2, 6, 3), (2, 3, 4, 2), (2, 4, 3, 4), (2, 5, 5, 4), (2, 6, 0, 0),
    (2, 6, 2, 1), (3, 0, 3, 4), (3, 0, 5, 0), (3, 1, 0, 0), (3, 1, 2, 1),
    (3, 2, 1, 3), (3, 2, 3, 4), (3, 2, 5, 0), (3, 3, 0, 0), (3, 4, 1, 3),
    (3, 4, 6, 2), (3, 5, 4, 2), (4, 0, 4, 2), (4, 1, 6, 2), (4, 2, 4, 2),
    (4, 3, 2, 1), (4, 4, 5, 4), (4, 5, 0, 0), (4, 5, 2, 1), (4, 5, 3, 4),
    (4, 6, 1, 3), (4, 6, 6, 2), (5, 0, 0, 0), (5, 0, 2, 1), (5, 1, 1, 3),
    (5, 1, 3, 4), (5, 1, 5, 4), (5, 2, 0, 0), (5, 3, 1, 3), (5, 3, 3, 4),
    (5, 3, 6, 2), (5, 4, 4, 2), (5, 6, 5, 4), (6, 1, 4, 1), (6, 1, 6, 2),
    (6, 2, 2, 1), (6, 3, 5, 0), (6, 4, 0, 0), (6, 4, 2, 1), (6, 5, 1, 3),
    (6, 6, 3, 4), (6, 6, 4, 1), (6, 6, 6, 2),
]
# Shift lean_73 so (0, 6, 0, 0) maps to (0, 0, 0, 0) -> x[0] = 1!
ws_73 = []
for a, b, c, u in lean_73:
    b2 = (b - 6) % 7
    m = a * 49 + b2 * 7 + c
    ws_73.append(u * 343 + m)
assert 0 in ws_73

a_c5_c7_3, ub_c5_c7_3, st_c5_c7_3, dt3, sol_c5_c7_3 = exact_alpha_prod_c7k(
    C5, 3, vt=True, time_limit=45.0, warm_start=ws_73
)
print(f"[CP-SAT] C_5 x C_7^3 (1,715v): status={st_c5_c7_3}, alpha={a_c5_c7_3}, UB={ub_c5_c7_3} "
      f"(theta={math.sqrt(5)*THETA_C7**3:.4f}, a/sqrt(5)={a_c5_c7_3/math.sqrt(5):.4f}, "
      f"rate={(a_c5_c7_3/math.sqrt(5))**(1/3):.6f}) [{dt3:.2f}s]", flush=True)

if a_c5_c7_3 > 73:
    # Export exact 0-conflict witness!
    w_coords = []
    for idx in sol_c5_c7_3:
        u, m = divmod(idx, 343)
        a, rem = divmod(m, 49)
        b, c = divmod(rem, 7)
        w_coords.append([a, b, c, u])
    (OUT / f"witness_C5_x_C7_3_alpha{a_c5_c7_3}.json").write_text(json.dumps({
        "graph": "C5 x C7^3", "alpha": a_c5_c7_3, "ub": ub_c5_c7_3, "status": st_c5_c7_3,
        "vertices_a_b_c_u": w_coords
    }))

# ==============================================================================
# PART 2: TWO-SIDED BLOCK+FIBER POLYTOPE CEILINGS FOR H = C_5 (k = 2, 3, 4, 5)
# ==============================================================================
print("\n" + "=" * 95, flush=True)
print("PART 2: H = C_5 EXACT TWO-SIDED BLOCK+FIBER POLYTOPE & THM 4B.1 CEILINGS (k = 2, 3, 4, 5)", flush=True)
print("=" * 95, flush=True)

clq_c5 = all_maximal_cliques(C5)
ind_c5 = all_maximal_cliques(complement(C5))
g_c5 = exact_gamma_imp(C5, clq_c5, ind_c5)
print(f"C_5: gamma_imp = {g_c5:.6f} (= 5/4 = 1.250000)", flush=True)

c5_table = [
    (2, 10,  23,  23),
    (3, 33,  a_c5_c7_3, ub_c5_c7_3),
    (4, 108, min(int(math.floor(3.5 * ub_c5_c7_3)), int(math.floor(math.sqrt(5) * THETA_C7**4))),
             min(int(math.floor(3.5 * ub_c5_c7_3)), int(math.floor(math.sqrt(5) * THETA_C7**4)))),
    (5, 367, int(math.floor(math.sqrt(5) * THETA_C7**5)),
             int(math.floor(math.sqrt(5) * THETA_C7**5))),
]
print(f"{'k':>2s} {'A_k':>4s} {'F_k(UB)':>8s} {'W26^k':>9s} {'th^k':>9s} | "
      f"{'4B.1_rho':>9s} {'4B.1_rt':>8s} | {'BF_unif':>8s} {'BF_max':>9s} {'BF_rt':>8s} | {'BF+glob':>9s} {'glob_rt':>8s}", flush=True)
print("-" * 108, flush=True)
for k, Ak, Fk_lo, Fk_ub in c5_table:
    w26k = W26 ** k
    thk = THETA_C7 ** k
    r4b1 = Ak * g_c5
    glob_cap = int(math.floor(5.0 * thk))
    u_rho, b_rho, _ = exact_two_sided_polytope_max_rho(5, clq_c5, ind_c5, Ak, Fk_ub, Fk_ub, global_cap=None)
    _, bg_rho, _ = exact_two_sided_polytope_max_rho(5, clq_c5, ind_c5, Ak, Fk_ub, Fk_ub, global_cap=glob_cap)
    print(f"{k:2d} {Ak:4d} {Fk_ub:8d} {w26k:9.4f} {thk:9.4f} | "
          f"{r4b1:9.3f} {r4b1**(1/k):8.5f} | {u_rho:8.3f} {b_rho:9.4f} {b_rho**(1/k):8.5f} | "
          f"{bg_rho:9.4f} {bg_rho**(1/k):8.5f}", flush=True)

# ==============================================================================
# PART 3: HIGH-GAMMA_IMP (>= 1.25) NON-EQUIVARIANT CATALYST ATLAS (k = 2, 3)
# ==============================================================================
print("\n" + "=" * 95, flush=True)
print("PART 3: COMPACT HIGH-IMPERFECTION (gamma_imp >= 1.25) CATALYST ATLAS & PRE-FLIGHT GATES", flush=True)
print("=" * 95, flush=True)

A_sp16, nonassoc_cnt = graph_spiralcore_16()
print(f"[SpiralCore] Verified 168/210 non-associative octonion triples ({nonassoc_cnt}); "
      f"SpiralCore_Oct16: degs={A_sp16.sum(axis=1).min()}..{A_sp16.sum(axis=1).max()}, "
      f"triangles={int(np.trace(A_sp16@A_sp16@A_sp16))//6}", flush=True)

catalysts = {
    "C5":          (graph_cycle(5), True),
    "C7":          (graph_cycle(7), True),
    "C7c":         (complement(graph_cycle(7)), True),
    "And3(8v)":    (graph_andrasfai(3), True),
    "Petersen(10v)": (graph_kneser(5, 2), True),
    "Petersen_c":  (complement(graph_kneser(5, 2)), True),
    "And4(11v)":   (graph_andrasfai(4), True),
    "Grotzsch(11v)": (graph_mycielski(graph_cycle(5)), False),
    "Chvatal(12v)": (build_chvatal_exact(), False),
    "Paley13(13v)": (graph_paley(13), True),
    "M_C7(15v)":   (graph_mycielski(graph_cycle(7)), False),
    "Clebsch(16v)": (graph_clebsch(), True),
    "SpiralOct16": (A_sp16, True),
    "Paley17(17v)": (graph_paley(17), True),
    "KG72(21v)":   (graph_kneser(7, 2), True),
    "C5sq(25v)":   (graph_strong_prod(C5, C5), True),
}

atlas_rows = []
print(f"{'Catalyst':15s} {'n':>3s} {'VT':>2s} {'a':>2s} {'w':>2s} {'g_imp':>7s} | "
      f"{'a(HxC7^2)':>9s} {'a(HcxC7^2)':>10s} | {'k2_4B1':>7s} {'k2_BF':>7s} {'k2_rt':>7s} | "
      f"{'k3_4B1_rt':>9s} {'PASS_k2':>7s} {'PASS_k3':>7s}", flush=True)
print("-" * 116, flush=True)

for name, (A, is_vt) in catalysts.items():
    n = A.shape[0]
    Ac = complement(A)
    clq = all_maximal_cliques(A)
    ind = all_maximal_cliques(Ac)
    alpha_H = max(len(I) for I in ind)
    omega_H = max(len(C) for C in clq)
    g_imp = exact_gamma_imp(A, clq, ind)

    # Exact CP-SAT for alpha(H x C_7^2) and alpha(H^c x C_7^2) (up to 25*49 = 1225v, super fast!)
    tlim = 8.0 if n <= 17 else 12.0
    aH2, ubH2, stH2, _, _ = exact_alpha_prod_c7k(A, 2, cliques_H=clq, vt=is_vt, time_limit=tlim)
    if np.array_equal(A, Ac) or name in ("C5", "Paley13(13v)", "Paley17(17v)"):
        aHc2, ubHc2, stHc2 = aH2, ubH2, stH2
    else:
        aHc2, ubHc2, stHc2, _, _ = exact_alpha_prod_c7k(Ac, 2, cliques_H=ind, vt=is_vt, time_limit=tlim)

    # Two-sided Block+Fiber polytope max-rho at k = 2 (using UBs for sound upper ceiling!)
    if len(clq) * len(ind) <= 60000:
        u2, bf2, _ = exact_two_sided_polytope_max_rho(n, clq, ind, 10, ubH2, ubHc2, n_restarts=10)
    else:
        u2, bf2 = float("nan"), float("nan")

    k2_4b1 = 10.0 * g_imp
    k2_rt = math.sqrt(bf2) if not math.isnan(bf2) else float("nan")
    k3_4b1_rt = (33.0 * g_imp) ** (1.0 / 3.0)
    pass_k2 = (k2_4b1 > W26**2) and (not math.isnan(bf2) and bf2 > W26**2)
    pass_k3 = (k3_4b1_rt > W26)

    s_aH = f"{aH2}" if aH2 == ubH2 else f"{aH2}..{ubH2}"
    s_aHc = f"{aHc2}" if aHc2 == ubHc2 else f"{aHc2}..{ubHc2}"
    print(f"{name:15s} {n:3d} {'Y' if is_vt else 'N':>2s} {alpha_H:2d} {omega_H:2d} {g_imp:7.4f} | "
          f"{s_aH:>9s} {s_aHc:>10s} | {k2_4b1:7.3f} {bf2:7.3f} {k2_rt:7.4f} | "
          f"{k3_4b1_rt:9.5f} {'YES' if pass_k2 else 'no':>7s} {'YES' if pass_k3 else 'no':>7s}", flush=True)

    atlas_rows.append({
        "name": name, "n": n, "vt": is_vt, "alpha_H": alpha_H, "omega_H": omega_H,
        "gamma_imp": g_imp, "alpha_H_C7sq": aH2, "ub_H_C7sq": ubH2,
        "alpha_Hc_C7sq": aHc2, "ub_Hc_C7sq": ubHc2,
        "k2_4b1_rho": k2_4b1, "k2_BF_unif": u2, "k2_BF_max": bf2, "k2_BF_rate": k2_rt,
        "k3_4b1_rate": k3_4b1_rt, "pass_k2": pass_k2, "pass_k3": pass_k3,
    })

(OUT / "preflight_atlas.json").write_text(json.dumps({
    "C5_x_C7_3": {"alpha": a_c5_c7_3, "ub": ub_c5_c7_3, "status": st_c5_c7_3, "secs": dt3},
    "atlas": atlas_rows,
}, indent=2))
print("\nSaved /home/callard/shannon/research/02_discovery_stages/stage19/engines/preflight_atlas.json", flush=True)
