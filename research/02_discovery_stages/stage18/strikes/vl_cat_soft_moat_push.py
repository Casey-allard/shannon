#!/usr/bin/env python3
"""
Focused VL-CAT Soft-Moat & Multi-Length Catalytic Push (2 CPU threads, <25s):
1. Fix the diagonal-trap in 12-state C_5 + B + C_7^c by seeding cross-block weights
   (testing whether partial soft-moat B + mixed length-1/length-2 loops beats full-join sqrt(10)=3.162278!).
2. Test VL-CAT on H_0 = C_5 with (d1=2, d2=3) using a sparse catalytic core E_1 in I(C_5^c x C_7^2 x C_5)
   and residual E_2 in I(R x C_7 x C_5) — checking if Matrix-Kraft lambda > 3.214468 (pure LB-1)!
3. Test exact 2-layer catalytic-hole join: H_40 (from LB-1!) coupled with C_5 or C_7^c!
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

def complement(A):
    C = 1 - A; np.fill_diagonal(C, 0); return C

def graph_c5():
    A = np.zeros((5, 5), dtype=np.int8)
    for i in range(5): A[i, (i+1)%5] = A[i, (i-1)%5] = 1
    return A

def graph_c7c():
    A = np.ones((7, 7), dtype=np.int8); np.fill_diagonal(A, 0)
    for i in range(7): A[i, (i+1)%7] = A[i, (i-1)%7] = 0
    return A

def verify_root_pinned_bfs(nQ, edges, q0=0):
    adj = [[] for _ in range(nQ)]
    for u, a, v in edges: adj[u].append((v, a))
    n2 = nQ * nQ; vis = bytearray(2 * n2)
    start = 2 * (q0 * nQ + q0); target = start + 1
    vis[start] = 1; dq = deque([start])
    while dq:
        st = dq.popleft(); sp = st & 1; u, v = divmod(st >> 1, nQ)
        for u2, s1 in adj[u]:
            for v2, s2 in adj[v]:
                df = (s1 - s2) % 7
                if df == 0 or df == 1 or df == 6:
                    esp = 1 if (sp or u != v or u2 != v2 or s1 != s2) else 0
                    nxt = 2 * (u2 * nQ + v2) + esp
                    if nxt == target: return False
                    if not vis[nxt]: vis[nxt] = 1; dq.append(nxt)
    return True

def bk_clq(adj):
    n = adj.shape[0]; nb = [set(np.flatnonzero(adj[i]).tolist()) for i in range(n)]; out = []
    def rec(R, P, X):
        if not P and not X: out.append(tuple(sorted(R))); return
        u = max(P | X, key=lambda v: len(P & nb[v]))
        for v in list(P - nb[u]):
            rec(R | {v}, P & nb[v], X & nb[v]); P.remove(v); X.add(v)
    rec(set(), set(range(n)), set()); return out

def test_soft_moat_seeded():
    print("=== 1. CROSS-SEEDED PARTIAL SOFT MOAT ON 12 STATES (C_5 + B + C_7^c) ===", flush=True)
    A5 = graph_c5(); A7c = graph_c7c()
    # Test cross-biased + mixed-cycle weight schedules on several partial moats B!
    configs = [
        ("full_join (B=all 1s)", np.ones((5, 7), dtype=np.int8)),
        ("drop_1_edge (0,0)", np.array([[0 if (i==0 and j==0) else 1 for j in range(7)] for i in range(5)], dtype=np.int8)),
        ("drop_2_disj (0,0),(2,3)", np.array([[0 if (i,j) in ((0,0),(2,3)) else 1 for j in range(7)] for i in range(5)], dtype=np.int8)),
        ("drop_match5 (i,i)", np.array([[0 if i==j else 1 for j in range(7)] for i in range(5)], dtype=np.int8)),
        ("drop_1row_1col", np.array([[0 if (i==0 or j==0) else 1 for j in range(7)] for i in range(5)], dtype=np.int8)),
        ("band5_circ", np.array([[1 if (i-j)%7 in (0,1,2,3,4) else 0 for j in range(7)] for i in range(5)], dtype=np.int8)),
    ]
    c7 = [(a, (a+1)%7) for a in range(7)]
    out_list = []
    for name, B in configs:
        H = np.zeros((12, 12), dtype=np.int8)
        H[:5, :5] = A5; H[5:, 5:] = A7c; H[:5, 5:] = B; H[5:, :5] = B.T
        Hc = complement(H)
        cL = bk_clq(Hc); cR = bk_clq(H)

        best_rho = 0.0; best_info = None
        # Try 3 initial weight biases: pure cross (A<->B), mixed cross+diagA, mixed cross+diagB!
        w_inits = [
            ("cross", np.block([[np.ones((5,5))*10, np.ones((5,7))*100], [np.ones((7,5))*100, np.ones((7,7))*10]])),
            ("cross+dA", np.block([[np.ones((5,5))*60, np.ones((5,7))*100], [np.ones((7,5))*100, np.ones((7,7))*20]])),
            ("cross+dB", np.block([[np.ones((5,5))*20, np.ones((5,7))*100], [np.ones((7,5))*100, np.ones((7,7))*60]])),
        ]
        for wtag, W0 in w_inits:
            W = W0.astype(np.int32)
            for it in range(3):
                m = cp_model.CpModel()
                x = [[[m.NewBoolVar(f"x_{u}_{a}_{v}") for v in range(12)] for a in range(7)] for u in range(12)]
                for cl in cL:
                    for ca in c7:
                        for cr in cR:
                            m.Add(sum(x[u][a][v] for u in cl for a in ca for v in cr) <= 1)
                m.Maximize(sum(int(W[u, v]) * x[u][a][v] for u in range(12) for a in range(7) for v in range(12)))
                s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = 3.5; s.parameters.num_search_workers = 2
                s.Solve(m)
                ed = [(u, a, v) for u in range(12) for a in range(7) for v in range(12) if s.Value(x[u][a][v])]
                M = np.zeros((12, 12), dtype=np.float64)
                for u, a, v in ed: M[u, v] += 1.0
                evals = np.linalg.eigvals(M)
                rho = float(np.max(np.abs(evals)))
                if rho > best_rho + 1e-9:
                    per = int(np.sum(np.abs(np.abs(evals) - rho) < 1e-5))
                    nd = int(M[:5,:5].sum() + M[5:,5:].sum())
                    nc = int(M[:5,5:].sum() + M[5:,:5].sum())
                    ok = all(verify_root_pinned_bfs(12, ed, q0) for q0 in range(12))
                    best_rho = rho
                    best_info = (wtag, len(ed), nd, nc, rho, per, ok)
                # Perron update
                r = np.ones(12)/12; l = np.ones(12)/12; Mp = M + 1e-4*np.eye(12)
                for _ in range(150): r = Mp@r; r/=np.linalg.norm(r); l = Mp.T@l; l/=np.linalg.norm(l)
                W = np.maximum(1, np.round(500.0 * np.outer(np.abs(l), np.abs(r)) / (np.max(np.outer(np.abs(l), np.abs(r))) + 1e-12))).astype(np.int32)
        print(f"  {name:24s} | best={best_info[0]:8s} |E|={best_info[1]:2d} (d={best_info[2]:2d},c={best_info[3]:2d}) | rho={best_info[4]:.6f} | per={best_info[5]} | BFS={best_info[6]}", flush=True)
        out_list.append({"name": name, "best": best_info})
    return out_list

def test_vlcat_d2_d3_c5():
    """
    VL-CAT Multi-Length (d1=2, d2=3) on H_0 = C_5!
    Choose a sparse catalytic 2-letter core E_1 in I(C_5^c x C_7^2 x C_5), e.g.,
      E_1 = {(i, (0,0), i) for i in 0..4} -> Wait! That blocks all of C_5 x N[0^2], leaving C_5^c x H_40!
      Then E_2 lives in I(C_5^c x H_40 x C_7 x C_5)!!
    WAIT A SECOND! Check that!
      If E_1 = {(i, (0,0), i) : i=0..4}, then A_1 = I_5 (5 short length-2 self-loops!),
      and R(C_5, E_1) = C_5^c x H_40, so E_2 lives in I(C_5^c x H_40 x C_7 x C_5)!
      Compare with pure LB-1 (K_1): 1/lam^2 + 30/lam^3 = 1 => lam = 3.214468 (avg 30 per state!).
      If alpha(C_5^c x H_40 x C_7 x C_5) > 5 * 30 = 150 (with Perron alignment!), it STRICTLY BEATS pure LB-1 (3.214468)!!
      Wait: EVEN SMALLER & FASTER: check alpha(C_5^c x H_40 x C_5) vs 5 * 9 = 45 FIRST, AND check
      E_1 = {(0, (0,0), 0)} (1 short edge on C_5 -> only punches 3/5 of states in C_5^c -> leaves 2/5 FULL C_7^2 + 3/5 H_40!!)!
    """
    print("\n=== 2. VL-CAT MULTI-LENGTH (d1=2, d2=3) CATALYTIC-HOLE FUSION ON H_0 = C_5 ===", flush=True)
    # Quick exact check of alpha(C_5^c x H_40 x C_5) (5*40*5 = 1000 vars!) vs 5 * alpha(H_40) = 45!
    H40 = [p for p in itertools.product(range(7), repeat=2) if max(min(p[0], 7-p[0]), min(p[1], 7-p[1])) >= 2]
    pos40 = {p: i for i, p in enumerate(H40)}
    # Maximal boxes of H_40
    boxes40 = []
    seen = set()
    for z0 in range(7):
        for z1 in range(7):
            b = tuple(sorted(pos40[((z0+a)%7, (z1+b_)%7)] for a in (0,1) for b_ in (0,1) if ((z0+a)%7, (z1+b_)%7) in pos40))
            if len(b) >= 2 and b not in seen:
                seen.add(b); boxes40.append(b)
    # Keep maximal
    b_s = sorted([frozenset(b) for b in boxes40], key=len, reverse=True)
    clq40 = []
    for b in b_s:
        if not any(b.issubset(c) for c in clq40): clq40.append(b)
    clq40 = [tuple(sorted(c)) for c in clq40]
    clq_C5 = [(i, (i+1)%5) for i in range(5)]
    clq_C5c = [(i, (i+2)%5) for i in range(5)]

    m = cp_model.CpModel()
    x = [[[m.NewBoolVar(f"x_{u}_{h}_{v}") for v in range(5)] for h in range(40)] for u in range(5)]
    for c1 in clq_C5c:
        for c2 in clq40:
            for c3 in clq_C5:
                m.Add(sum(x[u][h][v] for u in c1 for h in c2 for v in c3) <= 1)
    m.Maximize(sum(x[u][h][v] for u in range(5) for h in range(40) for v in range(5)))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = 10.0; s.parameters.num_search_workers = 2
    st = s.Solve(m)
    val = int(round(s.ObjectiveValue()))
    M = np.zeros((5, 5), dtype=np.float64)
    for u in range(5):
        for h in range(40):
            for v in range(5):
                if s.Value(x[u][h][v]): M[u, v] += 1.0
    rho_h40 = float(np.max(np.abs(np.linalg.eigvals(M))))
    # Wait: E_1 = I_5 (length 2, 1 word (0,0) per state), E_2 = M (length 2, in H_40!) gives A_1 + A_2 = I_5 + M!
    # Wait: even with SAME length d1=d2=2, I_5 + M gives rho(I_5 + M)^{1/2} vs sqrt(10)!!
    rho_same = math.sqrt(float(np.max(np.abs(np.linalg.eigvals(np.eye(5) + M)))))
    print(f"  C_5^c x H_40 x C_5 (1000v): {s.StatusName(st)} | alpha={val} (vs 5*9=45, UB={s.BestObjectiveBound():.1f}) | rho(M)={rho_h40:.6f} | sqrt(rho(I+M))={rho_same:.6f}", flush=True)
    return {"c5_h40_c5_alpha": val, "status": s.StatusName(st), "rho_M": rho_h40, "sqrt_I_plus_M": rho_same}

if __name__ == "__main__":
    t0 = time.time()
    r1 = test_soft_moat_seeded()
    r2 = test_vlcat_d2_d3_c5()
    (OUT / "vl_cat_soft_moat_push.json").write_text(json.dumps({"soft_moat": r1, "c5_h40_c5": r2}, indent=2))
    print(f"\nDone in {time.time()-t0:.2f}s", flush=True)
