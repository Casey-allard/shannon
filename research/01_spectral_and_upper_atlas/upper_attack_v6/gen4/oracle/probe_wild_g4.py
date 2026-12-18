#!/usr/bin/env python3
"""
Gen 4 Phase B — Probes W4-P1, W4-P2, W4-P3 for `@theorist-wild`:
  - W4-P1: Non-Abelian & broken-triangle q-covers stability check (q in {2,3,4,5,6,8}):
           (a) connected chain q-covers (single-swap chain + single-cycle swap),
           (b) 50 (30 at q=6, 20 at q=8) random connected non-Abelian permutation q-covers.
  - W4-P2: (a) Per-slice degree (d_{+2}, d_{-2}, d_{+3}, d_{-3}), Theorem W10.2(1) slice-weight
               sums (W_{+2}, W_{-2}, W_{+3}, W_{-3}), fraction of vertices with d_{+-2} <= 2,
               and local bipartite expansion sigma_2/sigma_1 of B_{t, t+2} on S3(k=2), S4(k=3),
               S5(k=4), S5_lin(k=4);
           (b) Local-search maximization of |H|/(theta(H)*theta(C_7)) over diam >= 3 induced
               subgraphs H subset C_7^3 admitting f: H -> C_7^c (singleton-fiber indep sets in C_7^4).
  - W4-P3: Exact step-by-step Theorem W9.1 (gamma_k, D_rad, D_loop, g(2), g(3)) profile across:
           (a) ALL steps k=1->2->3->4->5 of nonlinear S5 (367 pts),
           (b) ALL critical steps of U_5 (kappa=0.20), (7,2) witness (kappa=0.2857, ratio=0.9917),
               and (6,2) witness (kappa=0.3333, ratio=0.8534) via exact Cayley primal-dual LP!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import deque
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/wild")
import verify_gen3_phase_d as w3d
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/oracle")
import probe_spectrum_g3_s1 as s1


THETA7 = lh.THETA_C7_EXACT
G2_STAR = 1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
G3_STAR = 1.0 / (1.0 + 2.0 * math.cos(math.pi / 7.0))
C_G2 = (2.0 / THETA7) * (1.0 - abs(math.cos(4 * math.pi / 7)) / abs(math.cos(6 * math.pi / 7)))
C_G3 = (2.0 / THETA7) * (1.0 + math.cos(2 * math.pi / 7) / abs(math.cos(6 * math.pi / 7)))
COS_TAB = 2.0 * np.cos(2.0 * math.pi * np.arange(7) / 7.0)


def solve_theta_fast(adj: np.ndarray) -> float:
    n = adj.shape[0]
    if n <= 1:
        return float(n)
    edges = np.argwhere(np.triu(adj, 1) > 0)
    if len(edges) == 0:
        return float(n)
    X = cp.Variable((n, n), PSD=True)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), [cp.trace(X) == 1.0, X[edges[:, 0], edges[:, 1]] == 0.0])
    if n <= 60:
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    else:
        prob.solve(solver=cp.SCS, eps=1e-5, max_iters=3500, verbose=False)
    assert prob.status in ("optimal", "optimal_inaccurate")
    return float(prob.value)


def build_perm_cover_c7c(q: int, sigmas: List[List[int]], taus: List[List[int]]) -> np.ndarray:
    N = 7 * q
    adj = np.zeros((N, N), dtype=np.int64)
    for t in range(7):
        t2 = (t + 2) % 7
        t3 = (t + 3) % 7
        for i in range(q):
            u = t * q + i
            v2 = t2 * q + sigmas[t][i]
            v3 = t3 * q + taus[t][i]
            adj[u, v2] = adj[v2, u] = 1
            adj[u, v3] = adj[v3, u] = 1
    return adj


def is_connected(adj: np.ndarray) -> bool:
    n = adj.shape[0]
    seen = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v in np.where(adj[u] > 0)[0]:
            iv = int(v)
            if iv not in seen:
                seen.add(iv)
                stack.append(iv)
    return len(seen) == n


def graph_diameter(adj: np.ndarray) -> int:
    n = adj.shape[0]
    if n <= 1:
        return 0
    nbrs = [np.where(adj[u] > 0)[0].tolist() for u in range(n)]
    diam = 0
    for s in range(n):
        dist = [-1] * n
        dist[s] = 0
        dq = deque([s])
        cnt = 1
        while dq:
            u = dq.popleft()
            du = dist[u]
            if du > diam:
                diam = du
            for v in nbrs[u]:
                if dist[v] == -1:
                    dist[v] = du + 1
                    cnt += 1
                    dq.append(v)
        if cnt < n:
            return 999  # disconnected
    return diam


# =============================================================================
# Probe W4-P1: Non-Abelian & Broken-Triangle q-Covers Stability (q=2..8)
# =============================================================================

def run_w4_p1() -> Dict[str, Any]:
    print("=== Probe W4-P1: Connected Chain & Random Non-Abelian q-Covers (q=2,3,4,5,6,8) ===")
    t0 = time.perf_counter()
    rng = np.random.default_rng(404)
    rows = []

    for q in [2, 3, 4, 5, 6, 8]:
        tq = time.perf_counter()
        id_q = list(range(q))
        N = 7 * q

        # (a1) Connected chain cover: join copy i and i+1 via single +2 swap at t = i % 7
        # Note: for q=8, i=0..6 puts (i, i+1) at t=0..6 (each t has a single transposition!)
        sigs_chain = [id_q.copy() for _ in range(7)]
        taus_chain = [id_q.copy() for _ in range(7)]
        for i in range(q - 1):
            t_slot = i % 7
            # Compose swap (i, i+1) into sigs_chain[t_slot]
            a, b = sigs_chain[t_slot][i], sigs_chain[t_slot][i + 1]
            sigs_chain[t_slot][i], sigs_chain[t_slot][i + 1] = b, a
        A_chain = build_perm_cover_c7c(q, sigs_chain, taus_chain)
        assert is_connected(A_chain)
        th_chain = solve_theta_fast(A_chain)
        rat_chain = N / (th_chain * THETA7)

        # (a2) Single-edge cyclic swap: sigmas[0] = (0 1 ... q-1), all others id (breaks only q triangles!)
        sigs_cyc1 = [id_q.copy() for _ in range(7)]
        sigs_cyc1[0] = [(i + 1) % q for i in range(q)]
        A_cyc1 = build_perm_cover_c7c(q, sigs_cyc1, [id_q.copy() for _ in range(7)])
        assert is_connected(A_cyc1)
        th_cyc1 = solve_theta_fast(A_cyc1)
        rat_cyc1 = N / (th_cyc1 * THETA7)

        # (a3) Minimal-junction chain: alternate swaps (0,1)(2,3)... at t=0 and (1,2)(3,4)... at t=1
        sigs_alt = [id_q.copy() for _ in range(7)]
        for i in range(0, q - 1, 2):
            sigs_alt[0][i], sigs_alt[0][i + 1] = sigs_alt[0][i + 1], sigs_alt[0][i]
        for i in range(1, q - 1, 2):
            sigs_alt[1][i], sigs_alt[1][i + 1] = sigs_alt[1][i + 1], sigs_alt[1][i]
        A_alt = build_perm_cover_c7c(q, sigs_alt, [id_q.copy() for _ in range(7)])
        assert is_connected(A_alt)
        th_alt = solve_theta_fast(A_alt)
        rat_alt = N / (th_alt * THETA7)

        # (b) Random connected permutation q-covers
        n_samp = 50 if q <= 5 else (30 if q == 6 else 18)
        rand_rats = []
        tries = 0
        while len(rand_rats) < n_samp and tries < n_samp * 20:
            tries += 1
            sigs = [rng.permutation(q).tolist() for _ in range(7)]
            taus = [rng.permutation(q).tolist() for _ in range(7)]
            A_r = build_perm_cover_c7c(q, sigs, taus)
            if not is_connected(A_r):
                continue
            th_r = solve_theta_fast(A_r)
            rand_rats.append(N / (th_r * THETA7))

        dt = time.perf_counter() - tq
        rec = {
            "q": q,
            "N": N,
            "chain_path_ratio": rat_chain,
            "single_cycle_swap_ratio": rat_cyc1,
            "alt_chain_ratio": rat_alt,
            "n_random": len(rand_rats),
            "rand_min": float(np.min(rand_rats)),
            "rand_med": float(np.median(rand_rats)),
            "rand_max": float(np.max(rand_rats)),
            "elapsed_s": dt,
        }
        rows.append(rec)
        print(
            f"  q={q} (N={N:2d}): chain={rat_chain:.6f}, alt_chain={rat_alt:.6f}, "
            f"1-cyc_swap={rat_cyc1:.6f} | rand({len(rand_rats)}): "
            f"min={rec['rand_min']:.6f}, med={rec['rand_med']:.6f}, max={rec['rand_max']:.6f} ({dt:.2f}s)"
        )

    return {"rows": rows, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe W4-P2: Nonlinear Slice-Degree/Expansion Anatomy + Local-Search Max in C_7^3
# =============================================================================

def run_w4_p2(wits: Dict[str, np.ndarray], A7: np.ndarray) -> Dict[str, Any]:
    print("\n=== Probe W4-P2(a): Per-Slice Degree, W10.2(1) Weights & Bipartite Expansion ===")
    t0 = time.perf_counter()
    anatomy = []

    for name, k in [("S3", 2), ("S4", 3), ("S5_lin", 4), ("S5", 4)]:
        tc = time.perf_counter()
        S = wits[name]
        # Extract singleton-fiber U_k^{(1)} and f: U_k^{(1)} -> Z_7
        proj_map: Dict[Tuple[int, ...], List[int]] = {}
        for row in S:
            key = tuple(int(v) for v in row[:k])
            proj_map.setdefault(key, []).append(int(row[k]))
        U1_list, f_list = [], []
        for key, vals in sorted(proj_map.items()):
            if len(vals) == 1:
                U1_list.append(key)
                f_list.append(vals[0])
        U1 = np.array(U1_list, dtype=np.int64)
        f = np.array(f_list, dtype=np.int64)
        adj = w3d.induced_adj_strong_product(U1, [A7] * k)

        if name == "S5_lin":
            th, _, M = w3d.exact_cayley_lovasz_3d(U1, [A7] * k)
        else:
            th, _, M = w3d.solve_lovasz_primal_dual_sparse(adj)

        # Compute per-vertex degrees and W10.2(1) dual-weight sums into t+2, t-2, t+3, t-3
        nU = len(U1)
        deg_p2, deg_m2, deg_p3, deg_m3 = [], [], [], []
        W_p2, W_m2, W_p3, W_m3 = [], [], [], []
        for x in range(nU):
            tx = f[x]
            nbrs = np.where(adj[x] > 0)[0]
            fn = (f[nbrs] - tx) % 7
            # Verify no +-1 or 0 neighbors!
            assert not np.any((fn == 0) | (fn == 1) | (fn == 6))
            for d_val, d_arr, w_arr in [(2, deg_p2, W_p2), (5, deg_m2, W_m2), (3, deg_p3, W_p3), (4, deg_m3, W_m3)]:
                sub = nbrs[fn == d_val]
                d_arr.append(int(len(sub)))
                w_arr.append(float(np.sum(M[x, sub])))

        deg_2_all = deg_p2 + deg_m2
        deg_3_all = deg_p3 + deg_m3
        frac_d2_le2 = float(np.mean([d <= 2 for d in deg_2_all]))
        frac_d2_eq0 = float(np.mean([d == 0 for d in deg_2_all]))
        W2_all = W_p2 + W_m2
        W3_all = W_p3 + W_m3

        # Local bipartite expansion sigma_2 / sigma_1 of biadjacency B_{t, t+2}
        sv_ratios = []
        for t in range(7):
            idx_a = np.where(f == t)[0]
            idx_b = np.where(f == (t + 2) % 7)[0]
            if len(idx_a) >= 2 and len(idx_b) >= 2:
                B = adj[np.ix_(idx_a, idx_b)].astype(np.float64)
                sv = np.linalg.svd(B, compute_uv=False)
                if sv[0] > 1e-12:
                    sv_ratios.append(float(sv[1] / sv[0]))

        rec = {
            "name": name,
            "k": k,
            "U1_size": nU,
            "theta": th,
            "ratio": nU / (th * THETA7),
            "deg_pm2_mean": float(np.mean(deg_2_all)),
            "deg_pm2_min_max": [int(min(deg_2_all)), int(max(deg_2_all))],
            "deg_pm3_mean": float(np.mean(deg_3_all)),
            "deg_pm3_min_max": [int(min(deg_3_all)), int(max(deg_3_all))],
            "frac_d_pm2_le_2": frac_d2_le2,
            "frac_d_pm2_eq_0": frac_d2_eq0,
            "W_pm2_mean_min_max": [float(np.mean(W2_all)), float(np.min(W2_all)), float(np.max(W2_all))],
            "W_pm3_mean_min_max": [float(np.mean(W3_all)), float(np.min(W3_all)), float(np.max(W3_all))],
            "bip_sv2_over_sv1_mean_min_max": [float(np.mean(sv_ratios)), float(np.min(sv_ratios)), float(np.max(sv_ratios))],
            "elapsed_s": time.perf_counter() - tc,
        }
        anatomy.append(rec)
        print(
            f"  [{name:6s} k={k}, |U1|={nU:3d}] ratio={rec['ratio']:.6f} | "
            f"d_+-2: mean={rec['deg_pm2_mean']:.2f} {rec['deg_pm2_min_max']} (<=2: {100*frac_d2_le2:.1f}%), "
            f"d_+-3: mean={rec['deg_pm3_mean']:.2f} {rec['deg_pm3_min_max']} | "
            f"W_+-2={rec['W_pm2_mean_min_max'][0]:.4f} [{rec['W_pm2_mean_min_max'][1]:.3f},{rec['W_pm2_mean_min_max'][2]:.3f}] (vs {G2_STAR:.4f}), "
            f"W_+-3={rec['W_pm3_mean_min_max'][0]:.4f} (vs {G3_STAR:.4f}) | "
            f"bip s2/s1={rec['bip_sv2_over_sv1_mean_min_max'][0]:.4f} ({rec['elapsed_s']:.2f}s)"
        )

    # Part (b): Local-search maximizing |H|/(theta(H)*theta(C_7)) over induced H subset C_7^3 admitting f: H -> C_7^c
    print("\n=== Probe W4-P2(b): Local-Search Max |H|/(theta(H)*theta(C_7)) inside C_7^3 (f: H -> C_7^c) ===")
    tb = time.perf_counter()
    rng = np.random.default_rng(4242)
    # Precompute C_7^3 adjacency (343 x 343)
    pts3 = np.indices((7, 7, 7)).reshape(3, -1).T
    A3_full = w3d.induced_adj_strong_product(pts3, [A7, A7, A7])
    nbrs3 = [np.where(A3_full[u] > 0)[0] for u in range(343)]

    def is_valid_c7c_coloring(verts: List[int], colors: Dict[int, int]) -> bool:
        for u in verts:
            cu = colors[u]
            for v in nbrs3[u]:
                if v in colors:
                    d = abs(cu - colors[v])
                    d = min(d, 7 - d)
                    if d <= 1:
                        return False
        return True

    def greedy_colored_subset(target_n: int) -> Tuple[List[int], Dict[int, int]]:
        order = rng.permutation(343)
        colors: Dict[int, int] = {}
        verts: List[int] = []
        # Try to keep slices roughly balanced and dense!
        for u in order:
            if len(verts) >= target_n:
                break
            u = int(u)
            forb_c = set()
            for v in nbrs3[u]:
                if int(v) in colors:
                    cv = colors[int(v)]
                    forb_c.add(cv); forb_c.add((cv + 1) % 7); forb_c.add((cv - 1) % 7)
            avail = [c for c in range(7) if c not in forb_c]
            if avail:
                c_pick = int(rng.choice(avail))
                colors[u] = c_pick
                verts.append(u)
        return verts, colors

    def eval_H(verts: List[int]) -> float:
        sub = A3_full[np.ix_(verts, verts)]
        th = solve_theta_fast(sub)
        return len(verts) / (th * THETA7)

    # Also test induced subgraphs of S4 (dropping vertices to maximize ratio!) and greedy subgraphs of size 14..56
    best_by_size = []
    # 1. Start from S4 singleton-fiber projection (102 pts) and also S4's 3D slices
    S4 = wits["S4"]
    s4_idx_map = {}
    for row in S4:
        u = int(row[0] * 49 + row[1] * 7 + row[2])
        s4_idx_map.setdefault(u, []).append(int(row[3]))
    s4_sing_v = [u for u, vs in s4_idx_map.items() if len(vs) == 1]
    s4_sing_c = {u: s4_idx_map[u][0] for u in s4_sing_v}

    # Test target sizes 14, 21, 28, 35, 42, 49 (Clarabel exact <= 56!) with greedy + local-search (vertex swap / recolor / add)
    best_overall = {"ratio": 0.0}
    for sz in [14, 21, 28, 35, 42, 49]:
        best_sz_rat = 0.0
        best_sz_v = None
        best_sz_c = None
        # Try 12 greedy starts + 3 random subsets of S4 of size sz
        starts = [greedy_colored_subset(sz) for _ in range(12)]
        for _ in range(3):
            pick = rng.choice(s4_sing_v, size=min(sz, len(s4_sing_v)), replace=False).tolist()
            starts.append((pick, {u: s4_sing_c[u] for u in pick}))

        # Pick best start and run 25 local-search moves (swap one vertex or add a vertex)
        scored_starts = [(eval_H(v), v, c) for (v, c) in starts]
        scored_starts.sort(key=lambda x: x[0], reverse=True)
        cur_rat, cur_v, cur_c = scored_starts[0]
        cur_v = list(cur_v)
        cur_c = dict(cur_c)

        for step in range(25):
            # Try replacing a random vertex with a random non-member that has a valid color (preferring high degree!)
            drop_i = int(rng.integers(0, len(cur_v)))
            u_drop = cur_v[drop_i]
            c_old = cur_c.pop(u_drop)
            # Pick 5 random outside vertices and choose the one with highest degree into cur_v
            best_cand = None
            best_deg = -1
            for _ in range(15):
                u_new = int(rng.integers(0, 343))
                if u_new in cur_c or u_new == u_drop:
                    continue
                forb_c = set()
                d_in = 0
                for nb in nbrs3[u_new]:
                    inb = int(nb)
                    if inb in cur_c:
                        d_in += 1
                        cv = cur_c[inb]
                        forb_c.add(cv); forb_c.add((cv + 1) % 7); forb_c.add((cv - 1) % 7)
                avail = [c for c in range(7) if c not in forb_c]
                if avail and d_in > best_deg:
                    best_deg = d_in
                    best_cand = (u_new, int(rng.choice(avail)))
            if best_cand is None:
                cur_c[u_drop] = c_old
                continue
            u_new, c_new = best_cand
            cur_v[drop_i] = u_new
            cur_c[u_new] = c_new
            new_rat = eval_H(cur_v)
            if new_rat > cur_rat + 1e-6:
                cur_rat = new_rat
            else:
                cur_c.pop(u_new)
                cur_v[drop_i] = u_drop
                cur_c[u_drop] = c_old

        assert is_valid_c7c_coloring(cur_v, cur_c)
        subA = A3_full[np.ix_(cur_v, cur_v)]
        diam = graph_diameter(subA)
        avg_d = float(np.mean(np.sum(subA, axis=1)))
        rec_sz = {"n": len(cur_v), "best_ratio": cur_rat, "diam": diam, "avg_deg": avg_d}
        best_by_size.append(rec_sz)
        if cur_rat > best_overall["ratio"]:
            best_overall = {"ratio": cur_rat, "n": len(cur_v), "diam": diam, "avg_deg": avg_d}
        print(f"  |H|={len(cur_v):2d}: best |H|/(th*th7)={cur_rat:.6f}, diam={diam}, avg_deg={avg_d:.2f}")

    # Also test 3D dense greedy maximal H (size ~70..105) from 15 random greedy independent sets of C_7^4
    dense_trials = []
    for _ in range(8):
        v, c = greedy_colored_subset(110)
        # Keep maximal size
        subA = A3_full[np.ix_(v, v)]
        th = solve_theta_fast(subA)
        rat = len(v) / (th * THETA7)
        dense_trials.append({"n": len(v), "ratio": rat, "diam": graph_diameter(subA), "avg_deg": float(np.mean(np.sum(subA, axis=1)))})
    dense_trials.sort(key=lambda x: x["ratio"], reverse=True)
    print(f"  Maximal greedy H in C_7^3 (8 trials): best n={dense_trials[0]['n']}, ratio={dense_trials[0]['ratio']:.6f}, diam={dense_trials[0]['diam']}, avg_deg={dense_trials[0]['avg_deg']:.2f} ({time.perf_counter()-tb:.2f}s)")

    return {
        "anatomy": anatomy,
        "c7_3_local_search": best_by_size,
        "c7_3_maximal_greedy": dense_trials[:3],
        "s4_reference_singleton_ratio": anatomy[1]["ratio"],
        "elapsed_s": time.perf_counter() - t0,
    }


# =============================================================================
# Probe W4-P3: Full W9.1 g(2)-Profile on S5 (ALL steps 1..5) & Linear U_5, (7,2), (6,2)
# =============================================================================

def cayley_w91_step(P_prev: Optional[np.ndarray], P_next: np.ndarray, k_sub: int) -> Dict[str, Any]:
    """
    Exact machine-precision W9.1 step G_{U_k} -> G_{U_{k+1}} where BOTH U_k and U_{k+1}
    are bijective with F_7^{k_sub} (k_sub <= 5), adding one linear coordinate f(y) = -p_new . y mod 7!
      - If P_prev is None: G_{U_k} = C_7^{k_sub} (exact M_k = Phi_1^{\otimes k_sub}!).
      - Otherwise: solve exact Cayley Bochner LP for M_k on U_k.
      - Solve exact Cayley primal LP for X_{k+1} on U_{k+1} (from dual of Bochner LP!).
      - Compute EXACT g(0), g(1), g(2), g(3), D_rad, D_loop, residual!
    """
    t0 = time.perf_counter()
    N = 7 ** k_sub
    r_next = P_next.shape[0]
    n_next = k_sub + r_next
    n_prev = n_next - 1

    # 1. Exact M_k on {0} U E(G_{U_k}) (in F_7^{k_sub} coordinates)
    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    if P_prev is None or P_prev.shape[0] == 0:
        th_prev = THETA7 ** k_sub
        # Edges of C_7^{k_sub}: all nonzero ternary y in {-1, 0, 1}^{k_sub}
        tern = np.array(list(itertools.product([-1, 0, 1], repeat=k_sub)), dtype=np.int64)
        nz = np.any(tern != 0, axis=1)
        edges_prev = tern[nz]
        M_prev_map = {tuple(int(v) for v in (0,) * k_sub): 1.0}
        for y in edges_prev:
            wt = int(np.sum(y != 0))
            M_prev_map[tuple(int(v) for v in (y % 7))] = c1 ** wt
    else:
        pairs_prev = s1.count_edges_subspace(P_prev)
        grid = s1.get_symm_grid(k_sub)
        Gmat = np.array(pairs_prev, dtype=np.int8)
        dots = (grid.astype(np.int16) @ Gmat.T.astype(np.int16)) % 7
        C_mat = COS_TAB[dots]
        res_d = linprog(-2.0 * np.ones(len(pairs_prev)), A_ub=-C_mat, b_ub=np.ones(len(grid)), bounds=(None, None), method="highs")
        assert res_d.success
        th_prev = float(N) / (1.0 + 2.0 * float(np.sum(res_d.x)))
        M_prev_map = {tuple(int(v) for v in (0,) * k_sub): 1.0}
        for p_idx, y in enumerate(pairs_prev):
            yv = tuple(int(v) % 7 for v in y)
            nyv = tuple((-int(v)) % 7 for v in y)
            M_prev_map[yv] = float(res_d.x[p_idx])
            M_prev_map[nyv] = float(res_d.x[p_idx])

    # 2. Exact primal X_{k+1} on U_{k+1} via primal Bochner LP!
    # Wait: Primal LP in Fourier weights p(xi) >= 0 (xi in symm grid, p(0) + 2 sum_{xi>0} p(xi) = 1,
    # and X(g) = p(0) + sum_{xi>0} 2 cos(2pi xi.g/7) p(xi) == 0 for all g in pairs_next, MAXIMIZE N * p(0))
    # IS THE EXACT DUAL OF THE DUAL BOCHNER LP!
    # Even better: linprog's `res.ineqlin.marginals` from the DUAL Bochner LP DIRECTLY gives the exact
    # primal Fourier weights p(xi) >= 0 in ZERO extra solve time!!
    pairs_next = s1.count_edges_subspace(P_next)
    grid = s1.get_symm_grid(k_sub)
    Gmat_n = np.array(pairs_next, dtype=np.int8)
    dots_n = (grid.astype(np.int16) @ Gmat_n.T.astype(np.int16)) % 7
    C_mat_n = COS_TAB[dots_n]
    res_n = linprog(-2.0 * np.ones(len(pairs_next)), A_ub=-C_mat_n, b_ub=np.ones(len(grid)), bounds=(None, None), method="highs")
    assert res_n.success
    th_next = float(N) / (1.0 + 2.0 * float(np.sum(res_n.x)))

    # Extract primal Fourier weights q_i = -marginals_i >= 0 (since A_ub x <= b_ub has marginals <= 0!)
    # Verify: sum q_i == 1 + 2 sum y_opt = N / th_next, and (-C_mat_n.T @ q) == -2 => C_mat_n.T @ q == 2!
    # Wait: normalize p_i = q_i / sum(q) (so sum p_i = 1 -> X(0) = 1/N? Careful about 0 vs xi != 0 multiplicity!):
    # Check directly: in Dual LP: max 1 + 2 sum y_p s.t. 1 + C_mat_n @ y >= 0, i.e., -C_mat_n @ y <= 1.
    # Its dual is: min sum_i q_i  s.t. q >= 0, -C_mat_n.T @ q = -2 * 1 <=> C_mat_n.T @ q = 2 * 1!
    # Wait: in C_mat_n, row 0 has C_mat_n[0, p] = 2 (cos(0)=1 -> 2*1=2)!
    # Wait: so C_mat_n.T @ q = 2 * 1 means: 2 q_0 + sum_{i > 0} 2 cos(2pi xi_i . g / 7) q_i = 2!
    # Wait: that says X(g) = q_0 + sum_{i>0} cos(...) q_i = 1?! NO! Let's check the sign!
    # Dual objective was min (-2)^T y -> dual constraint is (-C_mat_n)^T (-q) = -2 => C_mat_n^T q = -2!
    # Check: row 0 has C_mat_n[0, p] = +2, so 2 q_0 + sum_{i>0} 2 cos(2pi xi_i . g / 7) q_i = -2?!
    # No! Wait: in primal Bochner LP:
    # We minimize f = -2^T y s.t. -C y <= 1. Dual variables u >= 0 (u = -marginals >= 0):
    # Dual problem is max -1^T u s.t. (-C)^T (-u) = -2 => C^T u = -2? Wait:
    # Standard form: min c^T y s.t. A y <= b => Dual: max -b^T u s.t. A^T u = -c, u >= 0!
    # Here c = -2, A = -C, b = 1 => -A^T u = c => C^T u = -2? No: A^T u = -c => -C^T u = +2 => C^T u = -2?!
    # Wait: at optimality, y_opt gives 1 + C y >= 0, and if 1 + C[0] y = 1 + 2 sum y > 1 > 0, then row 0 is NOT binding so u_0 = 0!
    # AHA!! Row 0 is NOT binding (1 + 2 sum y > 0), so u_0 = 0, AND sum_{i > 0} 2 cos(2pi xi_i . g / 7) u_i = -2!!
    # Divide by 2: 1 + sum_{i > 0} cos(2pi xi_i . g / 7) u_i = 0!!
    # So putting p(0) = 1 and p(xi_i) = p(-xi_i) = u_i / 2 (for i > 0):
    #   p(0) + sum_{i > 0} (p(xi_i) + p(-xi_i)) cos(2pi xi_i . g / 7) = 1 + sum_{i > 0} u_i cos(...) = 0!!
    # AND p(0) + 2 sum_{i > 0} p(xi_i) = 1 + sum_{i > 0} u_i = 1 + 2 sum y_opt = N / th_next!!
    # Divide everything by S_norm = 1 + sum_{i > 0} u_i = N / th_next!
    # Then X_{k+1}(y) = (1 / (N * S_norm)) * [1 + sum_{i > 0} u_i cos(2pi xi_i . y / 7)]!
    # CHECK: X_{k+1}(0) = (1 + sum u_i) / (N * S_norm) = 1 / N!
    #        X_{k+1}(g) = 0 for all edges g!
    #        sum_{y in F_7^k} X_{k+1}(y) = N * (1 / (N * S_norm)) = 1 / S_norm = th_next / N => <J, X> = N * th_next / N = th_next!!
    u = np.maximum(-res_n.ineqlin.marginals, 0.0)
    S_norm = 1.0 + float(np.sum(u))
    assert abs(float(N) / S_norm - th_next) < 1e-6, f"Primal-dual mismatch: {N/S_norm} vs {th_next}"
    nz_u = np.where(u > 1e-12)[0]
    u_nz = u[nz_u]
    xi_nz = grid[nz_u]  # (nnz, k_sub)

    # Verify X_{k+1}(g) == 0 on all edges of G_{U_{k+1}}!
    if len(pairs_next) > 0:
        d_chk = (Gmat_n.astype(np.int16) @ xi_nz.T.astype(np.int16)) % 7
        edge_vals = 1.0 + (0.5 * COS_TAB[d_chk]) @ u_nz
        assert float(np.max(np.abs(edge_vals))) < 1e-7, f"Primal edge residual: {np.max(np.abs(edge_vals))}"

    # 3. Compute exact g(d) for d = 0..6 via N * sum_{y in supp(M_prev), f(y)=d} M_prev(y) * X_{k+1}(y)!
    # New coordinate added at this step is row (r_next - 1) of P_next: f(y) = (-P_next[-1] . y) mod 7!
    p_new = P_next[-1]
    y_keys = list(M_prev_map.keys())
    Y_arr = np.array(y_keys, dtype=np.int16)  # (|supp|, k_sub)
    m_vals = np.array([M_prev_map[k] for k in y_keys], dtype=np.float64)
    # Evaluate N * X_{k+1}(y) = (1 / S_norm) * (1 + sum_i u_i cos(2pi xi_i . y / 7))
    d_y = (Y_arr @ xi_nz.T.astype(np.int16)) % 7
    nx_vals = (1.0 + (0.5 * COS_TAB[d_y]) @ u_nz) / S_norm
    f_vals = (-Y_arr @ p_new.astype(np.int16)) % 7

    g_arr = np.zeros(7, dtype=np.float64)
    for d in range(7):
        mask = (f_vals == d)
        g_arr[d] = float(np.sum(m_vals[mask] * nx_vals[mask]))

    gamma_k = th_next / (th_prev * THETA7)
    sum_g = float(np.sum(g_arr))
    d_rad = sum_g / THETA7 - gamma_k
    d_loop = 1.0 - sum_g / THETA7
    res_err = abs((gamma_k + d_rad + d_loop) - 1.0)
    assert abs(g_arr[0] - 1.0) < 1e-8 and abs(g_arr[1]) < 1e-7 and abs(g_arr[6]) < 1e-7

    return {
        "step": f"{n_prev}->{n_next}",
        "th_prev": th_prev,
        "th_next": th_next,
        "gamma_k": gamma_k,
        "D_rad": d_rad,
        "D_loop": d_loop,
        "g0": float(g_arr[0]),
        "g1": float(0.5 * (g_arr[1] + g_arr[6])),
        "g2": float(0.5 * (g_arr[2] + g_arr[5])),
        "g3": float(0.5 * (g_arr[3] + g_arr[4])),
        "W10_4_lb": max(C_G2 * max(0.0, G2_STAR - 0.5 * (g_arr[2] + g_arr[5])), C_G3 * max(0.0, G3_STAR - 0.5 * (g_arr[3] + g_arr[4]))),
        "err": res_err,
        "elapsed_s": time.perf_counter() - t0,
    }


def run_w4_p3(wits: Dict[str, np.ndarray], A7: np.ndarray) -> Dict[str, Any]:
    print("\n=== Probe W4-P3: Full Multi-Step W9.1 g(2)-Profile ===")
    t0 = time.perf_counter()

    # Part (a): Linear witnesses via exact Cayley W9.1:
    # 1. U_5 (n=5, r=1, k=4, kappa=0.20): P = [[2, 2, 3, 6]] (step 4->5)
    # 2. (7, 2) witness (n=7, r=2, k=5, kappa=0.2857, ratio=0.991692): P = [[1, 3, 0, 3, 5], [2, 3, 2, 0, 3]] (steps 5->6->7)
    # 3. (6, 2) witness (n=6, r=2, k=4, kappa=0.3333, ratio=0.853356): P = [[5, 5, 4, 5], [1, 1, 3, 5]] (steps 4->5->6)
    lin_profiles = {}
    lin_specs = [
        ("U_5 (kappa=0.20)", 4, np.array([[2, 2, 3, 6]], dtype=np.int64)),
        ("(7,2) best (kappa=0.2857)", 5, np.array([[1, 3, 0, 3, 5], [2, 3, 2, 0, 3]], dtype=np.int64)),
        ("(6,2) best (kappa=0.3333)", 4, np.array([[5, 5, 4, 5], [1, 1, 3, 5]], dtype=np.int64)),
    ]
    for label, k_sub, P_full in lin_specs:
        steps = []
        for s in range(P_full.shape[0]):
            P_prev = P_full[:s] if s > 0 else None
            P_next = P_full[: s + 1]
            st = cayley_w91_step(P_prev, P_next, k_sub)
            steps.append(st)
            print(
                f"  [{label:26s} {st['step']}] gamma={st['gamma_k']:.6f}, D_rad={st['D_rad']:.6f}, "
                f"D_loop={st['D_loop']:.6f} | g(2)={st['g2']:.6f} (vs {G2_STAR:.6f}), "
                f"g(3)={st['g3']:.6f} (vs {G3_STAR:.6f}) | W10.4_lb={st['W10_4_lb']:.6f} (err={st['err']:.1e})"
            )
        lin_profiles[label] = steps

    # Part (b): Nonlinear S5 (d=5, |S|=367) ALL steps k=1->2->3->4->5!
    print("  --- Nonlinear S5 (d=5, |S|=367) ALL steps k=1->2->3->4->5 ---")
    S5 = wits["S5"]
    U_list = [np.unique(S5[:, :k], axis=0) for k in range(1, 6)]
    # Solve primal-dual for k=1..5 (note k=1,2 are full C_7, C_7^2 -> exact closed form; k=5 is indep set!)
    # For k=3 (|U|=330) and k=4 (|U|=362): solve primal-dual via SCS!
    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    phi1 = np.zeros((7, 7))
    for a in range(7):
        phi1[a, a] = 1.0
        phi1[a, (a + 1) % 7] = phi1[a, (a - 1) % 7] = c1

    th_u = {}
    X_u = {}
    M_u = {}
    for k in range(1, 6):
        Uk = U_list[k - 1]
        m = len(Uk)
        if k == 1:
            th_u[1] = THETA7
            M_u[1] = phi1[np.ix_(Uk[:, 0], Uk[:, 0])]
            # Primal X of C_7: circulant with 0 on +-1
            _, X_u[1], _ = w3d.solve_lovasz_primal_dual_sparse(w3d.induced_adj_strong_product(Uk, [A7]))
        elif k == 2:
            th_u[2] = THETA7 ** 2
            M_u[2] = phi1[np.ix_(Uk[:, 0], Uk[:, 0])] * phi1[np.ix_(Uk[:, 1], Uk[:, 1])]
            # Exact primal X = X_1 \otimes X_1!
            X_u[2] = X_u[1][np.ix_(Uk[:, 0], Uk[:, 0])] * X_u[1][np.ix_(Uk[:, 1], Uk[:, 1])]
        elif k == 5:
            th_u[5] = float(m)
            X_u[5] = np.ones((m, m)) / float(m)
            M_u[5] = np.eye(m)
        else:
            ts = time.perf_counter()
            adj_k = w3d.induced_adj_strong_product(Uk, [A7] * k)
            # Use SCS eps=1e-5 max_iters=4500 for 330/362 vertices (~12s each!)
            edges = np.argwhere(np.triu(adj_k, 1) > 0)
            Xvar = cp.Variable((m, m), PSD=True)
            c_tr = cp.trace(Xvar) == 1.0
            c_ed = Xvar[edges[:, 0], edges[:, 1]] == 0.0
            prob = cp.Problem(cp.Maximize(cp.sum(Xvar)), [c_tr, c_ed])
            prob.solve(solver=cp.SCS, eps=1e-5, max_iters=4500, verbose=False)
            assert prob.status in ("optimal", "optimal_inaccurate")
            th_k = float(prob.value)
            Xv = 0.5 * (Xvar.value + Xvar.value.T)
            y_e = np.asarray(c_ed.dual_value, dtype=float)
            best_eig, B_best = -1e9, None
            for scale in (0.5, -0.5, 1.0, -1.0):
                B_try = th_k * np.eye(m)
                B_try[edges[:, 0], edges[:, 1]] = scale * y_e
                B_try[edges[:, 1], edges[:, 0]] = scale * y_e
                me = float(np.linalg.eigvalsh(B_try - np.ones((m, m))).min())
                if me > best_eig:
                    best_eig, B_best = me, B_try
            th_u[k], X_u[k], M_u[k] = th_k, Xv, B_best / th_k
            print(f"    Solved S5 k={k} (|U|={m}) primal-dual SDP: th={th_k:.4f}, min_eig(B-J)={best_eig:.2e} ({time.perf_counter()-ts:.2f}s)")

    s5_steps = []
    for k in range(1, 5):
        Uk = U_list[k - 1]
        Uk1 = U_list[k]
        # Map each row of Uk1[:, :k] to parent index in Uk
        par_map = {tuple(int(v) for v in row): i for i, row in enumerate(Uk)}
        par_idx = np.array([par_map[tuple(int(v) for v in row[:k])] for row in Uk1], dtype=np.int64)
        t_coord = Uk1[:, k]
        # Aggregate X_{k+1} into 7x7 slice-pair matrices projected to U_k:
        # g(d) = sum_{a, b in U_{k+1}, t_b - t_a == d (mod 7)} M_k[par(a), par(b)] * X_{k+1}[a, b]
        # Notice M_k[par(a), par(b)] is just M_pull = M_k[np.ix_(par_idx, par_idx)]!
        M_pull = M_u[k][np.ix_(par_idx, par_idx)]
        prod_MX = M_pull * X_u[k + 1]
        dt_mat = (t_coord[None, :] - t_coord[:, None]) % 7
        g_arr = np.array([float(np.sum(prod_MX[dt_mat == d])) for d in range(7)])
        gamma_k = th_u[k + 1] / (th_u[k] * THETA7)
        sum_g = float(np.sum(g_arr))
        d_rad = sum_g / THETA7 - gamma_k
        d_loop = 1.0 - sum_g / THETA7
        g2 = 0.5 * (g_arr[2] + g_arr[5])
        g3 = 0.5 * (g_arr[3] + g_arr[4])
        st = {
            "step": f"{k}->{k+1}",
            "U_k": len(Uk),
            "U_k1": len(Uk1),
            "th_k": th_u[k],
            "th_k1": th_u[k + 1],
            "gamma_k": gamma_k,
            "D_rad": d_rad,
            "D_loop": d_loop,
            "g0": float(g_arr[0]),
            "g1": float(0.5 * (g_arr[1] + g_arr[6])),
            "g2": float(g2),
            "g3": float(g3),
            "W10_4_lb": max(C_G2 * max(0.0, G2_STAR - g2), C_G3 * max(0.0, G3_STAR - g3)),
            "err": abs((gamma_k + d_rad + d_loop) - 1.0),
        }
        s5_steps.append(st)
        print(
            f"  [S5 {st['step']} |U|:{st['U_k']:3d}->{st['U_k1']:3d}] gamma={st['gamma_k']:.6f}, "
            f"D_rad={st['D_rad']:.6f}, D_loop={st['D_loop']:.6f} | "
            f"g(1)={st['g1']:.2e}, g(2)={st['g2']:.6f}, g(3)={st['g3']:.6f} | W10.4_lb={st['W10_4_lb']:.6f}"
        )

    prod_gamma = float(np.prod([st["gamma_k"] for st in s5_steps]))
    rho_s5 = 367.0 / (THETA7 ** 5)
    print(f"  S5 telescoping check: prod_gamma={prod_gamma:.6f} vs rho_S5={rho_s5:.6f} (diff={abs(prod_gamma - rho_s5):.2e})")

    return {
        "linear_profiles": lin_profiles,
        "S5_full_profile": s5_steps,
        "S5_prod_gamma": prod_gamma,
        "S5_rho_true": rho_s5,
        "elapsed_s": time.perf_counter() - t0,
    }


def main() -> None:
    t0 = time.perf_counter()
    suite = lh.load_benchmarks(verify_alpha=False)
    wits = lh.load_witnesses(verify=False)
    A7 = suite["C7"].A

    r1 = run_w4_p1()
    r2 = run_w4_p2(wits, A7)
    r3 = run_w4_p3(wits, A7)

    out = {
        "elapsed_s": time.perf_counter() - t0,
        "W4_P1": r1,
        "W4_P2": r2,
        "W4_P3": r3,
    }
    out_path = Path(__file__).with_name("probe_wild_g4_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all W4-P1/P2/P3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
