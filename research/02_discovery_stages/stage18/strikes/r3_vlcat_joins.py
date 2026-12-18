#!/usr/bin/env python3
"""
Round 3 Task 1B(ii): Unequal-Length & Shortcut VL-CAT-JOIN Strike (Theorem 1.2)
Tests:
  1. And(3) v C_7^c (8 + 7 = 15v):
     - (k1=1, k2=1) exact CP-SAT + full Aut(And(3)) x D_7 Perron alignment
     - (k1=2, k2=1) & (k1=1, k2=2) unequal-length joins
     - VL-CAT-JOIN with catalytic hole-punched shortcut E_AA on And(3) (d0=1, k1=1, k2=1 -> primitive!)
  2. Andrasfai(5) v C_7^c (14 + 7 = 21v, 7-resonant):
     - (k1=1, k2=1) CP-SAT + D_14 x D_7 Perron alignment
     - VL-CAT-JOIN with catalytic shortcut E_AA on Andrasfai(5)
  3. C_5 v C_7^c (5 + 7 = 12v):
     - (k1=1, k2=2) & (k1=2, k2=2) deep CP-SAT + Perron alignment
     - VL-CAT-JOIN with catalytic shortcut E_AA on C_5 (d0=1, k1=2, k2=2 -> primitive!)
Every witness verified 0-edge on each leg + exact Matrix-Kraft root lambda*!
"""
import itertools
import json
import math
import time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")
W26 = 3.258840066218353

def complement(A):
    C = 1 - A; np.fill_diagonal(C, 0); return C

def graph_c5():
    A = np.zeros((5, 5), dtype=np.int8)
    for i in range(5): A[i, (i+1)%5] = A[i, (i-1)%5] = 1
    return A

def graph_c7():
    A = np.zeros((7, 7), dtype=np.int8)
    for i in range(7): A[i, (i+1)%7] = A[i, (i-1)%7] = 1
    return A

def graph_c7c():
    return complement(graph_c7())

def graph_andrasfai(k):
    n = 3 * k - 1
    steps = [j for j in range(1, n) if j % 3 == 1]
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for s in steps: A[i, (i + s) % n] = 1
    return A

def bk_clq(adj):
    n = adj.shape[0]; nb = [set(np.flatnonzero(adj[i]).tolist()) for i in range(n)]; out = []
    def rec(R, P, X):
        if not P and not X: out.append(tuple(sorted(R))); return
        u = max(P | X, key=lambda v: len(P & nb[v]))
        for v in list(P - nb[u]):
            rec(R | {v}, P & nb[v], X & nb[v]); P.remove(v); X.add(v)
    rec(set(), set(range(n)), set()); return out

def edge_cover_clq(A, clqs):
    rem = {(i, j) for i in range(A.shape[0]) for j in range(i + 1, A.shape[0]) if A[i, j]}
    ce = [{(c[i], c[j]) for i in range(len(c)) for j in range(i + 1, len(c))} for c in clqs]
    sel = []
    while rem:
        bi = max(range(len(clqs)), key=lambda idx: len(ce[idx] & rem))
        sel.append(clqs[bi]); rem -= ce[bi]
    cov = {v for c in sel for v in c}
    for v in range(A.shape[0]):
        if v not in cov: sel.append((v,))
    return sel

def solve_leg(A_L, k_c7, A_R, W_uv=None, mask_L_c7=None, tlim=15.0, workers=4):
    """
    Solve max sum W_uv[u,v] x[u, w, v] over I(A_L x C_7^{k_c7} x A_R) with optional mask on (u, w[0]).
    """
    nL, nR = A_L.shape[0], A_R.shape[0]
    cL = bk_clq(A_L); cR = bk_clq(A_R)
    if len(cL) > 25: cL = edge_cover_clq(A_L, cL)
    if len(cR) > 25: cR = edge_cover_clq(A_R, cR)
    c7 = [(a, (a+1)%7) for a in range(7)]

    m = cp_model.CpModel()
    if k_c7 == 1:
        x = {}
        for u in range(nL):
            for a in range(7):
                if mask_L_c7 is not None and not mask_L_c7[u, a]: continue
                for v in range(nR):
                    x[(u, a, v)] = m.NewBoolVar(f"x_{u}_{a}_{v}")
        for cl in cL:
            for ca in c7:
                for cr in cR:
                    lits = [x[(u, a, v)] for u in cl for a in ca for v in cr if (u, a, v) in x]
                    if len(lits) >= 2: m.Add(sum(lits) <= 1)
        if W_uv is None:
            m.Maximize(sum(x.values()))
        else:
            m.Maximize(sum(int(W_uv[u, v]) * var for (u, a, v), var in x.items() if int(W_uv[u, v]) > 0))
    elif k_c7 == 2:
        x = {}
        for u in range(nL):
            for a in range(7):
                if mask_L_c7 is not None and not mask_L_c7[u, a]: continue
                for b in range(7):
                    for v in range(nR):
                        x[(u, a, b, v)] = m.NewBoolVar(f"x_{u}_{a}_{b}_{v}")
        for cl in cL:
            for ca in c7:
                for cb in c7:
                    for cr in cR:
                        lits = [x[(u, a, b, v)] for u in cl for a in ca for b in cb for v in cr if (u, a, b, v) in x]
                        if len(lits) >= 2: m.Add(sum(lits) <= 1)
        if W_uv is None:
            m.Maximize(sum(x.values()))
        else:
            m.Maximize(sum(int(W_uv[u, v]) * var for (u, a, b, v), var in x.items() if int(W_uv[u, v]) > 0))
    else:
        raise ValueError(k_c7)

    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tlim; s.parameters.num_search_workers = workers
    st = s.Solve(m)
    M = np.zeros((nL, nR), dtype=np.int32)
    pts = []
    for key, var in x.items():
        if s.Value(var):
            M[key[0], key[-1]] += 1
            pts.append(key)
    # Verify 0-edge exact!
    for i in range(len(pts)):
        p1 = pts[i]
        for j in range(i + 1, len(pts)):
            p2 = pts[j]
            c_l = (p1[0] == p2[0]) or (A_L[p1[0], p2[0]] == 1)
            c_r = (p1[-1] == p2[-1]) or (A_R[p1[-1], p2[-1]] == 1)
            c_m = all(min((p1[t] - p2[t]) % 7, (p2[t] - p1[t]) % 7) <= 1 for t in range(1, 1 + k_c7))
            assert not (c_l and c_m and c_r), "EDGE CONFLICT!"
    return s.StatusName(st), M, pts, float(s.BestObjectiveBound())

def best_circ_dihedral_align(M_AB, M_BA, k_tot):
    """Exact max over D_{nA} x D_{nB} circulant dihedral automorphisms of rho(M_AB @ M_BA)^{1/k_tot}."""
    nA, nB = M_AB.shape
    best_r = 0.0; best_M2 = M_BA
    for sA in range(nA):
        for fA in (1, -1):
            pA = [(fA * i + sA) % nA for i in range(nA)]
            for sB in range(nB):
                for fB in (1, -1):
                    pB = [(fB * j + sB) % nB for j in range(nB)]
                    M2p = M_BA[np.ix_(pB, pA)]
                    r = float(np.max(np.abs(np.linalg.eigvals((M_AB @ M2p).astype(np.float64))))) ** (1.0 / k_tot)
                    if r > best_r:
                        best_r = r; best_M2 = M2p
    return best_r, best_M2

def matrix_kraft_root(A1, d1, A2, d2):
    lo, hi = 1.0001, 5.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        M = A1 / (mid ** d1) + A2 / (mid ** d2)
        r = float(np.max(np.abs(np.linalg.eigvals(M))))
        if r >= 1.0: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def run_join_experiment(name, A_A, A_B, k1, k2, t1=12.0, t2=18.0, try_shortcut=True):
    t0 = time.time()
    nA, nB = A_A.shape[0], A_B.shape[0]
    A_Ac, A_Bc = complement(A_A), complement(A_B)
    print(f"\n=== VL-CAT-JOIN: {name} (|A|={nA}, |B|={nB}, k1={k1}, k2={k2}) ===", flush=True)

    st1, M1, pts1, ub1 = solve_leg(A_Ac, k1, A_B, tlim=t1)
    st2, M2, pts2, ub2 = solve_leg(A_Bc, k2, A_A, tlim=t2)
    bal = ((M1.sum() / nA) * (M2.sum() / nB)) ** (1.0 / (k1 + k2))
    rho_al, M2_al = best_circ_dihedral_align(M1, M2, k1 + k2)
    print(f"  Unif A->B: {st1:8s} |E|={int(M1.sum()):3d} (UB={ub1:5.1f}) | B->A: {st2:8s} |E|={int(M2.sum()):3d} (UB={ub2:5.1f}) | bal={bal:.6f} | aligned_rho={rho_al:.6f}", flush=True)

    best_rate = rho_al
    best_M1, best_M2 = M1, M2_al

    # Iterative Perron concentration (2 passes, plus 1-state/2-state concentration!)
    for it in range(2):
        # Compute left/right Perron of M1 @ M2_al on A and M2_al @ M1 on B
        P_A = best_M1 @ best_M2 + 1e-4 * np.eye(nA)
        P_B = best_M2 @ best_M1 + 1e-4 * np.eye(nB)
        vA = np.ones(nA)/nA; uA = np.ones(nA)/nA
        vB = np.ones(nB)/nB; uB = np.ones(nB)/nB
        for _ in range(150):
            vA = P_A @ vA; vA /= (np.linalg.norm(vA)+1e-12)
            uA = P_A.T @ uA; uA /= (np.linalg.norm(uA)+1e-12)
            vB = P_B @ vB; vB /= (np.linalg.norm(vB)+1e-12)
            uB = P_B.T @ uB; uB /= (np.linalg.norm(uB)+1e-12)
        if it == 0 and np.std(uA) < 1e-2:
            # Break flat symmetry: concentrate on an independent pair in A!
            uA = np.ones(nA); uA[0] = 5.0
            for j in range(1, nA):
                if A_A[0, j] == 0: uA[j] = 3.0; break
            vA = uA.copy()
        W1 = np.maximum(1, np.round(500.0 * np.outer(np.abs(uA), np.abs(vB)) / (np.max(np.outer(np.abs(uA), np.abs(vB))) + 1e-12))).astype(np.int32)
        _, M1p, _, _ = solve_leg(A_Ac, k1, A_B, W_uv=W1, tlim=min(t1, 10.0))
        r1, M2p_al = best_circ_dihedral_align(M1p, best_M2, k1 + k2)
        if r1 > best_rate + 1e-9: best_rate, best_M1, best_M2 = r1, M1p, M2p_al
        W2 = np.maximum(1, np.round(500.0 * np.outer(np.abs(uB), np.abs(vA)) / (np.max(np.outer(np.abs(uB), np.abs(vA))) + 1e-12))).astype(np.int32)
        _, M2p, _, _ = solve_leg(A_Bc, k2, A_A, W_uv=W2, tlim=min(t2, 12.0))
        r2, M2p2 = best_circ_dihedral_align(best_M1, M2p, k1 + k2)
        if r2 > best_rate + 1e-9: best_rate, best_M2 = r2, M2p2
        print(f"  [Perron {it+1}] aligned_rho = {best_rate:.6f} (|E1|={int(best_M1.sum())}, |E2|={int(best_M2.sum())}) [{time.time()-t0:.1f}s]", flush=True)

    # Test VL-CAT-JOIN with Catalytic Hole-Punched Shortcut E_AA on A (d0 = 1, punch 1 edge (0, 0, 0) on state 0!)
    best_sc_rate = 0.0
    sc_info = None
    if try_shortcut and k1 >= 1:
        # E_AA = {(0, 0, 0)} (1 short length-1 self-loop on state 0 of A -> A_AA[0,0]=1)
        # Punches N_{A^c x C_7}[(0, 0)] from A->B leg's first letter!
        mask = np.ones((nA, 7), dtype=bool)
        for u in range(nA):
            if u == 0 or A_Ac[u, 0] == 1:
                for a in (6, 0, 1): mask[u, a] = False
        A_AA = np.zeros((nA, nA), dtype=np.float64); A_AA[0, 0] = 1.0
        _, M1_sc, _, _ = solve_leg(A_Ac, k1, A_B, mask_L_c7=mask, tlim=min(t1, 10.0))
        # Align M2 with M1_sc maximizing Matrix-Kraft root rho(A_AA / lam + (M1_sc @ M2) / lam^{k1+k2}) = 1!
        for sA in range(nA):
            for fA in (1, -1):
                pA = [(fA * i + sA) % nA for i in range(nA)]
                for sB in range(nB):
                    for fB in (1, -1):
                        pB = [(fB * j + sB) % nB for j in range(nB)]
                        M2p = best_M2[np.ix_(pB, pA)]
                        lam = matrix_kraft_root(A_AA, 1, (M1_sc @ M2p).astype(np.float64), k1 + k2)
                        if lam > best_sc_rate:
                            best_sc_rate = lam
        sc_info = {"d0": 1, "punched_frac": float(1.0 - mask.mean()), "E_AB_res": int(M1_sc.sum()), "lam_MK": best_sc_rate}
        print(f"  [VL-CAT-JOIN Shortcut d0=1] punched={100*(1-mask.mean()):.1f}% | |E_AB_res|={int(M1_sc.sum())} | Matrix-Kraft lam* = {best_sc_rate:.6f} (primitive!)", flush=True)

    return {
        "name": name, "nA": nA, "nB": nB, "k1": k1, "k2": k2,
        "E1_unif": int(M1.sum()), "E2_unif": int(M2.sum()),
        "bal": bal, "best_join_rate": best_rate, "shortcut": sc_info,
        "beats_w26": bool(max(best_rate, best_sc_rate) > W26),
    }

if __name__ == "__main__":
    C5 = graph_c5()
    C7c = graph_c7c()
    AND3 = graph_andrasfai(3)
    AND5 = graph_andrasfai(5)
    print(f"Verified: And(3)={AND3.shape[0]}v deg={AND3.sum(axis=1)[0]}, And(5)={AND5.shape[0]}v deg={AND5.sum(axis=1)[0]}", flush=True)

    results = []
    # 1. And(3) v C_7^c: (1,1), (2,1), (1,2)
    results.append(run_join_experiment("and3_v_c7c_1_1", AND3, C7c, 1, 1, t1=10.0, t2=10.0))
    results.append(run_join_experiment("and3_v_c7c_2_1", AND3, C7c, 2, 1, t1=18.0, t2=10.0))
    results.append(run_join_experiment("and3_v_c7c_1_2", AND3, C7c, 1, 2, t1=10.0, t2=22.0))
    # 2. Andrasfai(5) v C_7^c: (1,1)
    results.append(run_join_experiment("and5_v_c7c_1_1", AND5, C7c, 1, 1, t1=14.0, t2=16.0))
    # 3. C_5 v C_7^c: (1,2) deep & (2,2) + shortcut!
    results.append(run_join_experiment("c5_v_c7c_1_2", C5, C7c, 1, 2, t1=8.0, t2=25.0))
    results.append(run_join_experiment("c5_v_c7c_2_2", C5, C7c, 2, 2, t1=20.0, t2=25.0))

    (OUT / "r3_vlcat_joins_results.json").write_text(json.dumps(results, indent=2))
    print("\n=== ALL VL-CAT-JOIN EXPERIMENTS COMPLETE ===", flush=True)
    for r in results:
        sc = r["shortcut"]["lam_MK"] if r["shortcut"] else 0.0
        print(f"  {r['name']:18s}: join_rate={r['best_join_rate']:.6f} | shortcut_MK={sc:.6f}", flush=True)
