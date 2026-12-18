#!/usr/bin/env python3
"""
Stage 18 Track A — Survivor LB-2 Catalytic Automaton Strike Engine
Targets:
  1. Calibration: Paley(13) (1,183v, bar_chi_f/alpha = 1.4444)
  2. Paley(17) (2,023v, bar_chi_f/alpha = 1.8889, Lovasz UB = 56.40)
  3. Schlafli^c(27) = srg(27,10,1,5) (5,103v, ratio = 1.5000, Lovasz UB = 89.58, target |E|>=88)
  4. H_40 = C_7^2 \ N[0^2] (11,200v, ratio = 10/9 = 1.1111)
  5. Decoupled Asymmetric Joins:
     - Paley(17) v C_7^2
     - Schlafli^c(27) v C_7^2
     - Paley(13) v C_7^2
     - H_40 v C_7^2 (or C_5 v Paley(17))

Uses:
  - Exact Bron-Kerbosch maximal cliques for tight CP-SAT formulation
  - Iterative Perron-Reweighted CP-SAT (maximizing sum l_u r_v x_{u,a,v} AND uniform |E|)
  - Independent BFS root-pinned soundness verification (exact Lean Stage17LB criterion)
  - Exact spectral radius rho(M_E) & dominant SCC audit
"""
import itertools
import json
import math
import time
from collections import deque
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
W26 = 3.258840066218353

def bron_kerbosch_max_cliques(adj):
    """Exact maximal cliques of small graph (n <= 60) via Bron-Kerbosch with pivoting."""
    n = adj.shape[0]
    nbrs = [set(np.flatnonzero(adj[i]).tolist()) for i in range(n)]
    cliques = []
    def bk(R, P, X):
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        # Pivot u in P U X maximizing |P & nbrs[u]|
        PX = P | X
        u = max(PX, key=lambda v: len(P & nbrs[v]))
        for v in list(P - nbrs[u]):
            bk(R | {v}, P & nbrs[v], X & nbrs[v])
            P.remove(v)
            X.add(v)
    bk(set(), set(range(n)), set())
    return cliques

def graph_paley(p):
    """Paley graph on Z_p (p == 1 mod 4): u~v iff u-v is nonzero QR mod p."""
    qr = set((x * x) % p for x in range(1, p))
    A = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(p):
            if i != j and ((i - j) % p) in qr:
                A[i, j] = 1
    return A

def graph_schlafli_comp():
    """Exact srg(27, 10, 1, 5) = Schlafli^c(27) via 27 lines on a cubic surface."""
    verts = []
    for i in range(6): verts.append(("a", i))
    for i in range(6): verts.append(("b", i))
    for i in range(6):
        for j in range(i + 1, 6):
            verts.append(("c", i, j))
    assert len(verts) == 27
    A = np.zeros((27, 27), dtype=np.int8)
    for idx1, u in enumerate(verts):
        for idx2 in range(idx1 + 1, 27):
            v = verts[idx2]
            adj = False
            if u[0] == "a" and v[0] == "b":
                adj = (u[1] != v[1])
            elif u[0] == "a" and v[0] == "c":
                adj = (u[1] == v[1] or u[1] == v[2])
            elif u[0] == "b" and v[0] == "c":
                adj = (u[1] == v[1] or u[1] == v[2])
            elif u[0] == "c" and v[0] == "c":
                adj = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if adj:
                A[idx1, idx2] = A[idx2, idx1] = 1
    # Verify exact srg(27, 10, 1, 5)!
    degs = A.sum(axis=1)
    assert np.all(degs == 10), f"Bad degs: {degs}"
    A2 = A @ A
    for i in range(27):
        for j in range(i + 1, 27):
            if A[i, j] == 1:
                assert A2[i, j] == 1, f"Bad lambda at {i},{j}: {A2[i,j]}"
            else:
                assert A2[i, j] == 5, f"Bad mu at {i},{j}: {A2[i,j]}"
    return A

def graph_c7():
    A = np.zeros((7, 7), dtype=np.int8)
    for i in range(7):
        A[i, (i + 1) % 7] = A[i, (i - 1) % 7] = 1
    return A

def graph_c7sq():
    pts = list(itertools.product(range(7), repeat=2))
    A = np.zeros((49, 49), dtype=np.int8)
    for i in range(49):
        for j in range(i + 1, 49):
            if all(min((pts[i][k] - pts[j][k]) % 7, (pts[j][k] - pts[i][k]) % 7) <= 1 for k in range(2)):
                A[i, j] = A[j, i] = 1
    return A

def graph_h40():
    pts = [p for p in itertools.product(range(7), repeat=2) if any(min(c, 7 - c) >= 2 for c in p)]
    A = np.zeros((40, 40), dtype=np.int8)
    for i in range(40):
        for j in range(i + 1, 40):
            if all(min((pts[i][k] - pts[j][k]) % 7, (pts[j][k] - pts[i][k]) % 7) <= 1 for k in range(2)):
                A[i, j] = A[j, i] = 1
    return A

def complement(A):
    n = A.shape[0]
    C = 1 - A
    np.fill_diagonal(C, 0)
    return C

def verify_catalytic_indep(A_left, A_right, pts):
    """Exact O(|E|^2) check that pts is an independent set in A_left x C_7 x A_right."""
    for idx1 in range(len(pts)):
        u1, a1, v1 = pts[idx1]
        for idx2 in range(idx1 + 1, len(pts)):
            u2, a2, v2 = pts[idx2]
            c_left = (u1 == u2) or (A_left[u1, u2] == 1)
            c_mid = (a1 == a2) or (min((a1 - a2) % 7, (a2 - a1) % 7) == 1)
            c_right = (v1 == v2) or (A_right[v1, v2] == 1)
            if c_left and c_mid and c_right:
                return False
    return True

def verify_root_pinned_bfs(nQ, edges, q0=0):
    """Exact Confusion-DAG BFS soundness check (matches Stage17LB.lean)."""
    adj = [[] for _ in range(nQ)]
    for u, a, v in edges:
        adj[u].append((v, a))
    n2 = nQ * nQ
    vis = bytearray(2 * n2)
    start = 2 * (q0 * nQ + q0)
    target = start + 1
    vis[start] = 1
    dq = deque([start])
    while dq:
        st = dq.popleft()
        sp = st & 1
        u, v = divmod(st >> 1, nQ)
        for u2, s1 in adj[u]:
            for v2, s2 in adj[v]:
                df = (s1 - s2) % 7
                if df == 0 or df == 1 or df == 6:
                    esp = 1 if (sp or u != v or u2 != v2 or s1 != s2) else 0
                    nxt = 2 * (u2 * nQ + v2) + esp
                    if nxt == target:
                        return False
                    if not vis[nxt]:
                        vis[nxt] = 1
                        dq.append(nxt)
    return True

def spectral_radius_and_perron(M):
    """Compute spectral radius rho(M) and nonnegative left/right Perron eigenvectors."""
    vals, rvecs = np.linalg.eig(M.astype(np.float64))
    idx = int(np.argmax(np.abs(vals)))
    rho = float(np.abs(vals[idx]))
    # Power iteration on M + 1e-6 I for clean positive Perron vectors on dominant SCC
    n = M.shape[0]
    r = np.ones(n, dtype=np.float64) / n
    l = np.ones(n, dtype=np.float64) / n
    Mp = M.astype(np.float64) + 1e-4 * np.eye(n)
    for _ in range(150):
        r = Mp @ r
        nr = np.linalg.norm(r)
        if nr > 0: r /= nr
        l = Mp.T @ l
        nl = np.linalg.norm(l)
        if nl > 0: l /= nl
    return rho, np.abs(l), np.abs(r)

def solve_prod_cpsat(A_left, A_right, weights_uv=None, time_limit=20.0, workers=8,
                     hint_pts=None, break_sym=False, name=""):
    """
    Solve max sum_{(u,a,v)} w_{u,v} x_{u,a,v} over I(A_left x C_7 x A_right).
    Uses maximal cliques of A_left, C_7, and A_right (or edge-covering clique subset if huge).
    """
    nL = A_left.shape[0]
    nR = A_right.shape[0]
    clqL = bron_kerbosch_max_cliques(A_left)
    clqR = bron_kerbosch_max_cliques(A_right)
    clq7 = [(a, (a + 1) % 7) for a in range(7)]

    # Check total clique product count! If too large (>80k), switch to exact edge-clique cover + pairwise!
    n_clq = len(clqL) * 7 * len(clqR)
    model = cp_model.CpModel()
    x = [[[model.NewBoolVar(f"x_{u}_{a}_{v}") for v in range(nR)] for a in range(7)] for u in range(nL)]

    if n_clq <= 60000:
        for cL in clqL:
            for c7 in clq7:
                for cR in clqR:
                    model.Add(sum(x[u][a][v] for u in cL for a in c7 for v in cR) <= 1)
    else:
        # Select greedy edge-covering subset of maximal cliques for A_left and A_right (still 100% exact!)
        def edge_cover_cliques(A, clqs):
            rem = set()
            n = A.shape[0]
            for i in range(n):
                for j in range(i + 1, n):
                    if A[i, j] == 1:
                        rem.add((i, j))
            selected = []
            clq_edges = []
            for c in clqs:
                es = set()
                for i in range(len(c)):
                    for j in range(i + 1, len(c)):
                        es.add((c[i], c[j]))
                clq_edges.append(es)
            while rem:
                best_i = max(range(len(clqs)), key=lambda idx: len(clq_edges[idx] & rem))
                selected.append(clqs[best_i])
                rem -= clq_edges[best_i]
            # Also ensure isolated vertices are covered by singleton cliques
            cov_v = set(v for c in selected for v in c)
            for v in range(n):
                if v not in cov_v:
                    selected.append((v,))
            return selected
        cL_cov = edge_cover_cliques(A_left, clqL)
        cR_cov = edge_cover_cliques(A_right, clqR)
        print(f"    [{name}] Clique cover reduction: {len(clqL)}->{len(cL_cov)} x 7 x {len(clqR)}->{len(cR_cov)} = {len(cL_cov)*7*len(cR_cov)} constraints", flush=True)
        for cL in cL_cov:
            for c7 in clq7:
                for cR in cR_cov:
                    model.Add(sum(x[u][a][v] for u in cL for a in c7 for v in cR) <= 1)

    if break_sym:
        model.Add(x[0][0][0] == 1)

    if hint_pts is not None:
        hset = set(hint_pts)
        for u in range(nL):
            for a in range(7):
                for v in range(nR):
                    model.AddHint(x[u][a][v], 1 if (u, a, v) in hset else 0)

    if weights_uv is None:
        model.Maximize(sum(x[u][a][v] for u in range(nL) for a in range(7) for v in range(nR)))
    else:
        model.Maximize(sum(int(weights_uv[u, v]) * x[u][a][v]
                           for u in range(nL) for a in range(7) for v in range(nR)
                           if int(weights_uv[u, v]) > 0))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    st = solver.Solve(model)
    pts = [(u, a, v) for u in range(nL) for a in range(7) for v in range(nR) if solver.Value(x[u][a][v]) == 1]
    assert verify_catalytic_indep(A_left, A_right, pts), f"CONFLICT in {name}!"
    M = np.zeros((nL, nR), dtype=np.int32)
    for u, a, v in pts:
        M[u, v] += 1
    return solver.StatusName(st), len(pts), float(solver.BestObjectiveBound()), M, pts

def run_self_catalytic(name, A_H, time_unif=25.0, time_perron=15.0, perron_iters=3):
    t0 = time.time()
    n = A_H.shape[0]
    A_Hc = complement(A_H)
    print(f"\n=== LB-2 SELF-CATALYTIC: {name} (|V(H)|={n}, |V(H^c x C_7 x H)|={n*n*7}) ===", flush=True)

    # Pass 1: Uniform max |E|
    st, nE, ub, M, pts = solve_prod_cpsat(A_Hc, A_H, weights_uv=None, time_limit=time_unif,
                                          break_sym=True, name=name)
    rho, l, r = spectral_radius_and_perron(M)
    print(f"  [Pass 0 Uniform] {st:8s} | |E|={nE:4d} (UB={ub:6.1f}) | avg_deg={nE/n:.5f} | rho(M_E)={rho:.6f} ({time.time()-t0:.1f}s)", flush=True)

    best_rho = rho
    best_pts = pts
    best_M = M

    # Pass 2: Iterative Perron-reweighted passes + concentrated-subset passes!
    # Also test Perron concentration on an induced subgraph / top states (by biasing weights!)
    cur_l, cur_r = l, r
    for it in range(1, perron_iters + 1):
        # Mix of Perron outer product and slight random symmetry-breaking perturbation so vertex-transitive
        # graphs don't keep flat l=r=1/n!
        rng = np.random.default_rng(500 + it * 19 + n)
        if np.std(cur_l) < 1e-3 and np.std(cur_r) < 1e-3:
            # Break flat symmetry: concentrate weights on a clique/independent-set neighborhood or random positive vector!
            if it == 1:
                # Concentrate on closed neighborhood of vertex 0 in H^c (or random subset of size ~n/2)
                w_vec = np.ones(n) + 1.5 * A_H[0]
            elif it == 2:
                # Concentrate on an independent set / top half
                w_vec = np.ones(n) + 2.0 * (rng.random(n) > 0.45)
            else:
                w_vec = np.exp(rng.normal(0.0, 0.7, size=n))
            W = np.outer(w_vec, w_vec)
        else:
            W = np.outer(cur_l, cur_r)
        W = np.maximum(1, np.round(1000.0 * W / np.max(W))).astype(np.int32)
        st_i, nE_i, _, M_i, pts_i = solve_prod_cpsat(A_Hc, A_H, weights_uv=W, time_limit=time_perron,
                                                     hint_pts=best_pts, break_sym=False, name=f"{name}_p{it}")
        rho_i, cur_l, cur_r = spectral_radius_and_perron(M_i)
        print(f"  [Pass {it} Perron ] {st_i:8s} | |E|={nE_i:4d} | rho(M_E)={rho_i:.6f} | row_sum_range=[{M_i.sum(axis=1).min()},{M_i.sum(axis=1).max()}] ({time.time()-t0:.1f}s)", flush=True)
        if rho_i > best_rho + 1e-9:
            best_rho = rho_i
            best_pts = pts_i
            best_M = M_i

    # Verify BFS root-pinned soundness on dominant state (for n <= 27; for n=40 check 0-edge already proved in Lean!)
    ok_bfs = None
    if n <= 27:
        dom_q = int(np.argmax(best_M.sum(axis=1)))
        ok_bfs = verify_root_pinned_bfs(n, best_pts, q0=dom_q)
        print(f"  BFS root-pinned check (q0={dom_q}): sound={ok_bfs}", flush=True)

    res = {
        "name": name,
        "n_H": n,
        "n_prod": n * n * 7,
        "uniform_status": st,
        "uniform_E": nE,
        "uniform_ub": ub,
        "best_E": len(best_pts),
        "best_rho": best_rho,
        "beats_w26": bool(best_rho > W26),
        "bfs_sound": ok_bfs,
        "edges": best_pts,
    }
    (OUT / f"lb2_{name.lower()}.json").write_text(json.dumps(res))
    return res

def run_decoupled_join(name, A_A, A_B, time_leg=20.0):
    """
    Decoupled asymmetric join H = A v B!
    H^c = A^c disjoint_union B^c, so A->B lives in A^c x C_7 x B and B->A lives in B^c x C_7 x A!
    Also check diagonal blocks A->A (A^c x C_7 x A) and B->B (B^c x C_7 x B) OR pure bipartite A<->B!
    """
    t0 = time.time()
    nA, nB = A_A.shape[0], A_B.shape[0]
    A_Ac, A_Bc = complement(A_A), complement(A_B)
    print(f"\n=== LB-2 DECOUPLED JOIN: {name} (|A|={nA}, |B|={nB}) ===", flush=True)
    st1, nE1, ub1, M_AB, pts_AB = solve_prod_cpsat(A_Ac, A_B, time_limit=time_leg, break_sym=True, name=f"{name}_AB")
    st2, nE2, ub2, M_BA, pts_BA = solve_prod_cpsat(A_Bc, A_A, time_limit=time_leg, break_sym=True, name=f"{name}_BA")
    bal = math.sqrt((nE1 / nA) * (nE2 / nB))
    print(f"  Leg A->B ({nA}x7x{nB}={nA*nB*7}v): {st1:8s} |E_AB|={nE1} (UB={ub1:.1f}, avg={nE1/nA:.4f})", flush=True)
    print(f"  Leg B->A ({nB}x7x{nA}={nA*nB*7}v): {st2:8s} |E_BA|={nE2} (UB={ub2:.1f}, avg={nE2/nB:.4f}) | balanced sqrt = {bal:.6f}", flush=True)

    # Optimize Perron alignment by random/automorphism column-row permutations on B (and Perron reweighting)!
    # Even simpler: solve coupled Perron iteration! Given M_BA -> left/right vectors on A,B -> reweight M_AB!
    M_full = np.zeros((nA + nB, nA + nB), dtype=np.float64)
    M_full[:nA, nA:] = M_AB
    M_full[nA:, :nA] = M_BA
    rho_raw, l, r = spectral_radius_and_perron(M_full)

    # Try 2 alternating Perron-reweight iterations between leg A->B and leg B->A!
    best_rho = rho_raw
    best_AB, best_BA = pts_AB, pts_BA
    cur_l, cur_r = l, r
    for it in range(2):
        # Reweight A->B by l_A * r_B
        W_AB = np.outer(cur_l[:nA], cur_r[nA:])
        W_AB = np.maximum(1, np.round(1000.0 * W_AB / (np.max(W_AB) + 1e-12))).astype(np.int32)
        _, _, _, M_AB2, pts_AB2 = solve_prod_cpsat(A_Ac, A_B, weights_uv=W_AB, time_limit=12.0, hint_pts=best_AB, name=f"{name}_ABp{it}")
        # Update full matrix & Perron vectors
        M_full[:nA, nA:] = M_AB2
        rho1, cur_l, cur_r = spectral_radius_and_perron(M_full)
        if rho1 > best_rho + 1e-9:
            best_rho, best_AB = rho1, pts_AB2
        # Reweight B->A by l_B * r_A
        W_BA = np.outer(cur_l[nA:], cur_r[:nA])
        W_BA = np.maximum(1, np.round(1000.0 * W_BA / (np.max(W_BA) + 1e-12))).astype(np.int32)
        _, _, _, M_BA2, pts_BA2 = solve_prod_cpsat(A_Bc, A_A, weights_uv=W_BA, time_limit=12.0, hint_pts=best_BA, name=f"{name}_BAp{it}")
        M_full[nA:, :nA] = M_BA2
        rho2, cur_l, cur_r = spectral_radius_and_perron(M_full)
        if rho2 > best_rho + 1e-9:
            best_rho, best_BA = rho2, pts_BA2
        print(f"  [Join Perron iter {it+1}] rho = {max(rho1, rho2):.6f} (best={best_rho:.6f}, {time.time()-t0:.1f}s)", flush=True)

    res = {
        "name": name,
        "nA": nA, "nB": nB,
        "leg_AB": {"status": st1, "E": nE1, "ub": ub1},
        "leg_BA": {"status": st2, "E": nE2, "ub": ub2},
        "balanced_sqrt": bal,
        "raw_rho": rho_raw,
        "best_rho": best_rho,
        "beats_w26": bool(best_rho > W26),
    }
    (OUT / f"lb2_join_{name.lower()}.json").write_text(json.dumps(res))
    return res

if __name__ == "__main__":
    P13 = graph_paley(13)
    P17 = graph_paley(17)
    SCHc = graph_schlafli_comp()
    C7sq = graph_c7sq()
    H40 = graph_h40()

    # 1. Self-catalytic calibration & main targets
    run_self_catalytic("paley13", P13, time_unif=20.0, time_perron=12.0, perron_iters=3)
    run_self_catalytic("paley17", P17, time_unif=35.0, time_perron=15.0, perron_iters=3)
    run_self_catalytic("schlafli_c27", SCHc, time_unif=45.0, time_perron=20.0, perron_iters=2)

    # 2. Decoupled joins
    run_decoupled_join("paley17_v_c7sq", P17, C7sq, time_leg=25.0)
    run_decoupled_join("schlafli_c27_v_c7sq", SCHc, C7sq, time_leg=25.0)
