#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 1, Probe 7 (`wc_s23_p7_twisted_k72_maps_and_geom_beatty.py`)

TWISTED NONLINEAR K_{7/2} FUNCTION-GRAPH MAPS f: Z_7^{d-1} -> Z_7 + GEOMETRIC-CHAIN BEATTY LADDER!

1. By Thm C-K72-Circular-Hom, any pure K_{7/2} function graph {(x', f(x')) : x' in B} in C_7^d
   is an independent set B of the conflict graph H_f on Z_7^{d-1} where:
     u ~_{H_f} v  <=>  u ~_{C_7^{d-1}} v  AND  |f(u) - f(v)|_{Lee, 7} <= 1.
   Tests GENUINELY NONLINEAR maps f: Z_7^4 -> Z_7 (N = 2,401 vertices -> C_7^5, targeting >= 368!):
     (a) Linear baseline: f(x) = c . x mod 7 (e.g. c=(1,1,2,2), (1,2,3,1), etc.)
     (b) Quadratic twists: f(x) = c . x + x^T Q x mod 7
     (c) Legendre-cubic step twists: f(x) = c . x + sum a_i x_i^3 + b (c'.x)^3 mod 7
     (d) Nonlinear lookup twists: f(x) = g_1(x_1) + g_2(x_2) + g_3(x_3) + g_4(x_4) mod 7
         & coupled-pair twists: f(x) = h(x_1, x_2) + h(x_3, x_4) mod 7 (plus irrational-slope Beatty!)
     (e) Direct fast local-search / CP-SAT on the SPARSEST conflict graphs H_f (and also checks
         whether any nonlinear f produces a SPARSE 2,401v conflict graph with avg_deg < 28 or alpha > 367!).

2. Exact Geometric-Chain Beatty Quasi-Lattice Ladder:
   Certifies exact 0-conflict cyclic Beatty witnesses across d = 1..6 (d=1: 3, d=2: 10, d=3: 31,
   d=4: 105 [w=(1,3,10,31)!], plus searches max 0-conflict M in d=5, 6 around geometric chains!).
"""
import json
import math
import os
import time
import numpy as np
from ortools.sat.python import cp_model

from wc_s23_p6_beatty_korobov_nonlinear_primal import verify_is_exact, discrete_beatty_conflicts
from wc_s23_p6b_beatty_maxdist_and_nonlinear_warp import score_cyclic_batch

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_c"


def build_c7_4_edges():
    r"""Precompute all directed/undirected edges of C_7^4 (2,401 vertices, 80-regular -> 96,040 edges)."""
    N = 7 ** 4
    pts = np.array(list(np.ndindex((7, 7, 7, 7))), dtype=np.int8)  # (2401, 4)
    offs = [(a-1, b-1, c-1, d-1) for a, b, c, d in np.ndindex((3, 3, 3, 3)) if (a, b, c, d) != (1, 1, 1, 1)]
    u_list = []
    v_list = []
    base = np.arange(N, dtype=np.int32)
    x0, x1, x2, x3 = pts[:, 0].astype(np.int32), pts[:, 1].astype(np.int32), pts[:, 2].astype(np.int32), pts[:, 3].astype(np.int32)
    for da, db, dc, dd in offs:
        v = ((x0 + da) % 7) * 343 + ((x1 + db) % 7) * 49 + ((x2 + dc) % 7) * 7 + ((x3 + dd) % 7)
        mask = base < v
        u_list.append(base[mask])
        v_list.append(v[mask])
    U = np.concatenate(u_list)
    V = np.concatenate(v_list)
    return pts, U, V


def conflict_graph_stats(f_vals, U, V):
    r"""Given f_vals (int8 array of len 2401 in 0..6), return (n_edges, avg_deg, min_deg, max_deg, adj_mask)."""
    diff = np.abs(f_vals[U].astype(np.int16) - f_vals[V].astype(np.int16))
    lee = np.minimum(diff, 7 - diff)
    keep = (lee <= 1)
    eu = U[keep]
    ev = V[keep]
    deg = np.bincount(eu, minlength=2401) + np.bincount(ev, minlength=2401)
    return int(eu.size), float(deg.mean()), int(deg.min()), int(deg.max()), eu, ev


def fast_greedy_and_local_is(N, eu, ev, n_trials=20, seed=0):
    r"""Fast randomized minimum-degree greedy + 1-2 swap local search on conflict graph H_f (2,401v)."""
    adj = [[] for _ in range(N)]
    for u, v in zip(eu.tolist(), ev.tolist()):
        adj[u].append(v); adj[v].append(u)
    adj_sets = [set(nb) for nb in adj]
    rng = np.random.default_rng(seed)
    best_S = []
    for tr in range(n_trials):
        deg = np.array([len(nb) for nb in adj], dtype=np.int32)
        alive = np.ones(N, dtype=bool)
        S = []
        # Randomized min-degree greedy!
        while True:
            cand = np.nonzero(alive)[0]
            if cand.size == 0:
                break
            d_c = deg[cand]
            mn = int(d_c.min())
            pool = cand[d_c <= mn + (1 if tr > 0 else 0)]
            u = int(pool[rng.integers(0, pool.size)])
            S.append(u)
            alive[u] = False
            for w in adj[u]:
                if alive[w]:
                    alive[w] = False
                    for z in adj[w]:
                        if alive[z]:
                            deg[z] -= 1
        # Fast (1, 2)-swap polish!
        in_S = np.zeros(N, dtype=bool)
        in_S[S] = True
        conflict_cnt = np.zeros(N, dtype=np.int32)
        for u in S:
            for w in adj[u]:
                conflict_cnt[w] += 1
        improved = True
        while improved:
            improved = False
            # Try adding any deg-0 vertex
            z0 = np.nonzero((~in_S) & (conflict_cnt == 0))[0]
            if z0.size > 0:
                u = int(z0[0])
                in_S[u] = True
                for w in adj[u]: conflict_cnt[w] += 1
                improved = True
                continue
            # Try (1, 2)-swap: pick u in S, check if N(u) intersect {conflict_cnt == 1} has a non-edge!
            S_cur = np.nonzero(in_S)[0]
            rng.shuffle(S_cur)
            for u in S_cur.tolist():
                cands = [w for w in adj[u] if (not in_S[w]) and conflict_cnt[w] == 1]
                if len(cands) < 2:
                    continue
                found = None
                for a in range(len(cands)):
                    wa = cands[a]
                    for b in range(a + 1, len(cands)):
                        wb = cands[b]
                        if wb not in adj_sets[wa]:
                            found = (wa, wb)
                            break
                    if found is not None:
                        break
                if found is not None:
                    wa, wb = found
                    in_S[u] = False
                    for w in adj[u]: conflict_cnt[w] -= 1
                    in_S[wa] = True
                    for w in adj[wa]: conflict_cnt[w] += 1
                    in_S[wb] = True
                    for w in adj[wb]: conflict_cnt[w] += 1
                    improved = True
                    break
        S_final = np.nonzero(in_S)[0].tolist()
        if len(S_final) > len(best_S):
            best_S = S_final
    return best_S


def test_twisted_k72_maps():
    print("=== (1) TWISTED NONLINEAR K_{7/2} FUNCTION-GRAPH MAPS f: Z_7^4 -> Z_7 (C_7^5!) ===", flush=True)
    pts, U, V = build_c7_4_edges()
    x0, x1, x2, x3 = [pts[:, j].astype(np.int64) for j in range(4)]
    rng = np.random.default_rng(2026)

    # First check ALL inequivalent linear slopes c in {0..6}^4 (only 3^4 ~ 81 normalized!)
    best_lin = []
    for c0 in (0, 1, 2, 3):
        for c1 in range(c0, 4):
            for c2 in range(c1, 4):
                for c3 in range(c2, 4):
                    if c0 == c1 == c2 == c3 == 0: continue
                    f = (c0 * x0 + c1 * x1 + c2 * x2 + c3 * x3) % 7
                    ne, adeg, mnd, mxd, eu, ev = conflict_graph_stats(f.astype(np.int8), U, V)
                    best_lin.append((adeg, (c0, c1, c2, c3), ne, f.astype(np.int8)))
    best_lin.sort(key=lambda r: r[0])
    print("  Top 5 SPARSEST Linear K_{7/2} maps f(x) = c.x mod 7:", flush=True)
    lin_res = []
    for adeg, c, ne, f in best_lin[:5]:
        _, _, _, _, eu, ev = conflict_graph_stats(f, U, V)
        S = fast_greedy_and_local_is(2401, eu, ev, n_trials=15, seed=1)
        print(f"    linear c={c}: avg_deg={adeg:.2f} (|E|={ne:,}) -> greedy+12swap IS={len(S)}", flush=True)
        lin_res.append({"type": "linear", "c": list(c), "avg_deg": adeg, "is_lb": len(S)})

    # Now scan 4 GENUINELY NONLINEAR families on Z_7^4 -> Z_7 (1,000 random per family -> pick sparsest!)
    # Note: for random f, expected avg_deg = 80 * (3/7) = 34.29! Linear min is ~28-30!
    # Can a NONLINEAR map achieve avg_deg < linear min OR higher alpha(H_f) (> 367)?!
    families = {}

    # Family A: Quadratic f(x) = c.x + x^T Q x mod 7 around best linear slopes
    best_quad = (999.0, None, None)
    for _ in range(1500):
        c = rng.integers(0, 7, size=4)
        Q = rng.integers(0, 7, size=(4, 4))
        # Evaluate vectorized
        f = (c[0]*x0 + c[1]*x1 + c[2]*x2 + c[3]*x3
             + Q[0,0]*x0*x0 + Q[1,1]*x1*x1 + Q[2,2]*x2*x2 + Q[3,3]*x3*x3
             + Q[0,1]*x0*x1 + Q[0,2]*x0*x2 + Q[0,3]*x0*x3
             + Q[1,2]*x1*x2 + Q[1,3]*x1*x3 + Q[2,3]*x2*x3) % 7
        ne, adeg, mnd, mxd, _, _ = conflict_graph_stats(f.astype(np.int8), U, V)
        if adeg < best_quad[0]:
            best_quad = (adeg, (c.tolist(), Q.tolist()), f.astype(np.int8))
    _, _, mnd, mxd, eu, ev = conflict_graph_stats(best_quad[2], U, V)
    Sq = fast_greedy_and_local_is(2401, eu, ev, n_trials=20, seed=2)
    print(f"  Best Quadratic (1500 trials): avg_deg={best_quad[0]:.2f} (deg in [{mnd},{mxd}]) -> IS={len(Sq)}", flush=True)
    families["quadratic"] = {"avg_deg": best_quad[0], "min_deg": mnd, "max_deg": mxd, "is_lb": len(Sq)}

    # Family B: Legendre-cubic step twist f(x) = c.x + sum a_i x_i^3 + b (c2.x)^3 mod 7
    best_cub = (999.0, None, None)
    x_cub = [(x ** 3) % 7 for x in (x0, x1, x2, x3)]
    for _ in range(1500):
        c = rng.integers(0, 7, size=4)
        a = rng.integers(0, 7, size=4)
        b = int(rng.integers(0, 7))
        c2 = rng.integers(0, 7, size=4)
        lin2 = (c2[0]*x0 + c2[1]*x1 + c2[2]*x2 + c2[3]*x3) % 7
        f = (c[0]*x0 + c[1]*x1 + c[2]*x2 + c[3]*x3
             + a[0]*x_cub[0] + a[1]*x_cub[1] + a[2]*x_cub[2] + a[3]*x_cub[3]
             + b * ((lin2 ** 3) % 7)) % 7
        ne, adeg, mnd, mxd, _, _ = conflict_graph_stats(f.astype(np.int8), U, V)
        if adeg < best_cub[0]:
            best_cub = (adeg, (c.tolist(), a.tolist(), b, c2.tolist()), f.astype(np.int8))
    _, _, mnd, mxd, eu, ev = conflict_graph_stats(best_cub[2], U, V)
    Sc = fast_greedy_and_local_is(2401, eu, ev, n_trials=20, seed=3)
    print(f"  Best Legendre-Cubic (1500 trials): avg_deg={best_cub[0]:.2f} (deg in [{mnd},{mxd}]) -> IS={len(Sc)}", flush=True)
    families["legendre_cubic"] = {"avg_deg": best_cub[0], "min_deg": mnd, "max_deg": mxd, "is_lb": len(Sc)}

    # Family C: Additive nonlinear lookup f(x) = g_0(x_0) + g_1(x_1) + g_2(x_2) + g_3(x_3) mod 7
    # Note: g_j : Z_7 -> Z_7 can be ANY of 7^7 maps (including Beatty-step & non-linear)!
    best_add = (999.0, None, None)
    for _ in range(3000):
        g = rng.integers(0, 7, size=(4, 7))
        f = (g[0, x0] + g[1, x1] + g[2, x2] + g[3, x3]) % 7
        ne, adeg, mnd, mxd, _, _ = conflict_graph_stats(f.astype(np.int8), U, V)
        if adeg < best_add[0]:
            best_add = (adeg, g.tolist(), f.astype(np.int8))
    # Coordinate polish on the 28 entries of g to MINIMIZE avg_deg of H_f!!
    g_cur = np.array(best_add[1], dtype=np.int64)
    cur_d = best_add[0]
    for _ in range(5):
        imp = False
        for ax in range(4):
            for v in range(7):
                old = g_cur[ax, v]
                for cand in range(7):
                    if cand == old: continue
                    g_cur[ax, v] = cand
                    f = (g_cur[0, x0] + g_cur[1, x1] + g_cur[2, x2] + g_cur[3, x3]) % 7
                    _, adeg, _, _, _, _ = conflict_graph_stats(f.astype(np.int8), U, V)
                    if adeg < cur_d - 1e-9:
                        cur_d = adeg; old = cand; imp = True
                g_cur[ax, v] = old
        if not imp:
            break
    f_add = ((g_cur[0, x0] + g_cur[1, x1] + g_cur[2, x2] + g_cur[3, x3]) % 7).astype(np.int8)
    _, adeg, mnd, mxd, eu, ev = conflict_graph_stats(f_add, U, V)
    Sa = fast_greedy_and_local_is(2401, eu, ev, n_trials=25, seed=4)
    print(f"  Polished Additive Nonlinear g_0+g_1+g_2+g_3: avg_deg={adeg:.2f} (deg in [{mnd},{mxd}]) -> IS={len(Sa)} | g={g_cur.tolist()}", flush=True)
    families["additive_nonlin"] = {"avg_deg": adeg, "min_deg": mnd, "max_deg": mxd, "is_lb": len(Sa), "g": g_cur.tolist()}

    # Family D: Irrational-slope Beatty function map f(x) = floor(7 * frac(a . x + phi)) mod 7!
    best_bf = (999.0, None, None)
    for _ in range(2000):
        a = rng.uniform(0.0, 1.0, size=4)
        phi = rng.uniform(0.0, 1.0)
        u = (a[0]*x0 + a[1]*x1 + a[2]*x2 + a[3]*x3 + phi) % 1.0
        f = np.floor(7.0 * u).astype(np.int8) % 7
        ne, adeg, mnd, mxd, _, _ = conflict_graph_stats(f, U, V)
        if adeg < best_bf[0]:
            best_bf = (adeg, (a.tolist(), phi), f)
    _, adeg, mnd, mxd, eu, ev = conflict_graph_stats(best_bf[2], U, V)
    Sb = fast_greedy_and_local_is(2401, eu, ev, n_trials=25, seed=5)
    print(f"  Best Irrational-Beatty f(x)=floor(7*frac(a.x+phi)): avg_deg={adeg:.2f} (deg in [{mnd},{mxd}]) -> IS={len(Sb)}", flush=True)
    families["beatty_func"] = {"avg_deg": adeg, "min_deg": mnd, "max_deg": mxd, "is_lb": len(Sb)}

    # Also test the ACTUAL certified d=5 M=367 pure K_{7/2} function graph's conflict graph avg_deg for comparison!
    w367_path = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_d5_func_367.txt"
    if os.path.exists(w367_path):
        pts5 = np.loadtxt(w367_path, dtype=np.int8)
        # Check how many distinct (x0,x1,x2,x3) projections (should be 367!)
        # Build partial f on 367 vertices and check its algebraic degree mod 7 (Wait: it's only defined on 367/2401 points!)
        print(f"  [Reference: certified d=5 M=367 pure K_7/2 func graph has {len(pts5)} points in C_7^5]", flush=True)

    # Also test FULL-SUPPORT linear slopes (all 4 coords != 0, e.g. L_343 family!) & small nonlinear twists!
    print("  Full-support linear slopes c (all c_i != 0) & small quadratic/cubic twists:", flush=True)
    for c in [(1, 1, 2, 2), (1, 1, 2, 3), (1, 2, 2, 3), (1, 2, 3, 3)]:
        f = ((c[0]*x0 + c[1]*x1 + c[2]*x2 + c[3]*x3) % 7).astype(np.int8)
        ne, adeg, mnd, mxd, eu, ev = conflict_graph_stats(f, U, V)
        S = fast_greedy_and_local_is(2401, eu, ev, n_trials=20, seed=10)
        print(f"    full-lin c={c}: avg_deg={adeg:.2f} -> greedy+12swap IS={len(S)}", flush=True)
        lin_res.append({"type": "full_linear", "c": list(c), "avg_deg": adeg, "is_lb": len(S)})

    # Test CP-SAT cavity healing on d=4 M=109 4-conflict nonlinear-bin Beatty crystal!
    from wc_s23_p6c_prime_beatty_and_cpsat_heal import tune_nonlinear_bins, cpsat_cavity_heal_c7_4
    nb_c, _, nb_pts = tune_nonlinear_bins(109, [1, 17, 20, 31], [0, 0, 0, 0], n_iters=600, seed=99)
    print(f"\n  [d=4 M=109 Beatty w=[1,17,20,31]] nonlinear-bin confl={nb_c}", flush=True)
    best_m4, _ = cpsat_cavity_heal_c7_4(nb_pts, target_size=109, keep_fracs=(0.70, 0.55, 0.40), time_limit=8.0)
    families["d4_109_beatty_cpsat_heal"] = {"nonlin_confl": nb_c, "cpsat_best_M": best_m4}

    return {"linear_top5": lin_res, "nonlinear_families": families}


def geometric_chain_beatty_ladder():
    print("\n=== (2) EXACT 0-CONFLICT CYCLIC BEATTY QUASI-LATTICE LADDER (d = 1..6) ===", flush=True)
    # Test exact M = 105 in d = 4 with w = [1, 3, 10, 31], plus find largest 0-conflict M in d = 4, 5, 6!
    res = []
    # Exact verified d = 1..4
    for (d, M, w) in [
        (1, 3, [1]),
        (2, 10, [1, 3]),
        (3, 31, [1, 3, 9]),
        (4, 105, [1, 3, 10, 31]),
    ]:
        c, pts = discrete_beatty_conflicts(M, w)
        ok, vc = verify_is_exact(pts, d)
        assert c == 0 and ok and vc == 0, f"Failed d={d} M={M} w={w}: c={c}"
        if d == 1:
            cd_val = 7.0 / 3.0
        else:
            md, ds, nv, thr = score_cyclic_batch(M, np.array([w], dtype=np.int64))
            cd_val = float(7.0 * md[0] / M)
        print(f"  [EXACT 0-CONFLICT] d={d}: M={M:4d} (M^(1/d)={M**(1/d):.5f}), w={w}, cont_d={cd_val:.4f}", flush=True)
        res.append({"d": d, "M": M, "w": w, "cont_d": cd_val, "confl": 0})

    # Search d=4 M=106, 107 with geometric-chain seeds + exhaustive nearby!
    for M in [106, 107]:
        # Exhaustive over w1 in [2..5], w2 in [8..15], w3 in [25..42]!
        ws = [[1, a, b, c] for a in range(2, 6) for b in range(8, 16) for c in range(25, 43)]
        W = np.array(ws, dtype=np.int64)
        md, ds, nv, thr = score_cyclic_batch(M, W)
        top = np.lexsort((-md, ds))[:40]
        best_c = 999; best_w = None; best_md = 0
        for idx in top:
            c, _ = discrete_beatty_conflicts(M, W[idx])
            if c < best_c:
                best_c = c; best_w = W[idx].tolist(); best_md = int(md[idx])
            if c == 0:
                break
        print(f"  [d=4 M={M} geom-cone] best_confl={best_c}, cont_d={7.0*best_md/M:.4f}, w={best_w}", flush=True)
        res.append({"d": 4, "M": M, "w": best_w, "cont_d": float(7.0 * best_md / M), "confl": best_c})

    # Search d=5 geometric-chain cone for largest 0-conflict M in [335..368]!
    rng = np.random.default_rng(314)
    for M in [335, 340, 343, 350, 355, 367, 368]:
        # Sample 100k vectors in the geometric-chain band:
        # w0=1, w1 in [2..4], w2 in [8..13], w3 in [25..42], w4 in [85..135]
        # PLUS Korobov a^k mod M!
        W_g = np.ones((100000, 5), dtype=np.int64)
        W_g[:, 1] = rng.integers(2, 5, size=100000)
        W_g[:, 2] = rng.integers(8, 15, size=100000)
        W_g[:, 3] = rng.integers(24, 46, size=100000)
        W_g[:, 4] = rng.integers(80, 145, size=100000)
        md, ds, nv, thr = score_cyclic_batch(M, W_g)
        top = np.lexsort((-md, ds))[:15]
        best_c = 10**9; best_w = None; best_md = 0; best_ds = 0
        for idx in top:
            c, pts = discrete_beatty_conflicts(M, W_g[idx])
            if c < best_c:
                best_c = c; best_w = W_g[idx].tolist(); best_md = int(md[idx]); best_ds = int(ds[idx])
            if c == 0:
                ok, vc = verify_is_exact(pts, 5)
                assert ok and vc == 0
                break
        tag = " *** 0-CONFLICT EXACT!! ***" if best_c == 0 else ""
        print(f"  [d=5 M={M} geom-cone] best_confl={best_c:3d}, cont_d={7.0*best_md/M:.4f} (ds={best_ds}), w={best_w}{tag}", flush=True)
        res.append({"d": 5, "M": M, "w": best_w, "cont_d": float(7.0 * best_md / M), "confl": best_c})

    # Search d=6 geometric-chain cone for M in [1050, 1089, 1109, 1110]!
    for M in [1050, 1089, 1109, 1110]:
        W_g = np.ones((80000, 6), dtype=np.int64)
        W_g[:, 1] = rng.integers(2, 5, size=80000)
        W_g[:, 2] = rng.integers(8, 14, size=80000)
        W_g[:, 3] = rng.integers(26, 44, size=80000)
        W_g[:, 4] = rng.integers(85, 145, size=80000)
        W_g[:, 5] = rng.integers(280, 440, size=80000)
        md, ds, nv, thr = score_cyclic_batch(M, W_g)
        top = np.lexsort((-md, ds))[:10]
        best_c = 10**9; best_w = None; best_md = 0; best_ds = 0
        for idx in top:
            c, pts = discrete_beatty_conflicts(M, W_g[idx])
            if c < best_c:
                best_c = c; best_w = W_g[idx].tolist(); best_md = int(md[idx]); best_ds = int(ds[idx])
            if c == 0:
                break
        tag = " *** 0-CONFLICT EXACT!! ***" if best_c == 0 else ""
        print(f"  [d=6 M={M} geom-cone] best_confl={best_c:3d}, cont_d={7.0*best_md/M:.4f} (ds={best_ds}), w={best_w}{tag}", flush=True)
        res.append({"d": 6, "M": M, "w": best_w, "cont_d": float(7.0 * best_md / M), "confl": best_c})
    return res


def main():
    t0 = time.time()
    r1 = test_twisted_k72_maps()
    r2 = geometric_chain_beatty_ladder()
    out_path = os.path.join(OUT_DIR, "wc_s23_p7_twisted_k72_and_geom_beatty.json")
    with open(out_path, "w") as f:
        json.dump({"twisted_k72": r1, "geom_beatty": r2}, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
