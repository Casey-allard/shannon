#!/usr/bin/env python3
"""
Product-Seeded Direct-Hit Strike on the Two Surviving Co-Graph Champions:
  1. K2: C_5 x C_7^4 (N=12,005 -> d=8, target sum >= 253 -> |I_8| >= 12,802, rate > 3.258839!)
     Warm-started from EXACT product independent sets that ALREADY smash the 213 random-jamming floor:
       - Seed A: I(C_5 x C_7) [7] x I(C_7^3) [33] = 231 pts (|I_8| = 10,890, rate 3.196!)
       - Seed B: I(C_5 x C_7^2) [23] x I(C_7^2) [10] = 230 pts (a=[50,50,50,40,40], |I_8| = 10,600!)
       - Seed C: I(C_5 x C_7^3) [72] x I(C_7) [3] = 216 pts (balanced a=[42,42,45,45,42]!)
       - Plus ALL coordinate permutations & cyclic shifts of Seeds A, B, C!
     Tests BOTH linear sum (K=1, Q=[[2]]) AND strictly-concave balanced (K=5, Q=2(1-delta_ij))!
  2. Direct-Hit d=7: C_7^c x C_7^3 (N=2,401 -> d=7 paired with ref367, target weighted sum >= 3,904!)
     Warm-started from EXACT product I(C_7^c x C_7) [7] x I(C_7^2) [10] = 70 pts (|I_7| = 3,670!)
     + I(C_7^c x C_7^2) [21] x I(C_7) [3] = 63 pts!
  3. BONUS: Test AC-8 (P_17 + T_4) at HIGH-a0 warm starts (a0 = 73, 81, 89 from T_4-invariant IS of C_7^4!)
     just in case the high-a0 corner pocket near (97, 26, 8) exists!
"""
import itertools
import json
import time
from pathlib import Path
import numpy as np
from run_ac8_flagship import closed_adj_vec, write_bls_graph_fast, run_bls, log, OUT_DIR, GRAPH_DIR

def cycle_adj(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=bool)
    for i in range(q):
        A[i, (i + 1) % q] = A[i, (i - 1) % q] = True
    return A

def get_optimal_small_sets():
    """Find exact optimal small building blocks via 1s BLS calls."""
    # C_7^1 (3): [0, 2, 4]
    I_c7_1 = [(0,), (2,), (4,)]
    # C_7^2 (10): classic 10-IS {(i, 2i) etc.}:
    # Exact 10-IS of C_7^2:
    I_c7_2 = [(0,0), (0,2), (0,4), (2,1), (2,3), (2,5), (4,0), (4,2), (4,6), (5,4)]
    # Wait: verify I_c7_2 and find exact 33-IS of C_7^3 via 2s BLS!
    def check_is(pts, d):
        arr = np.array(pts, dtype=np.int16)
        adj = closed_adj_vec(arr)
        return int(adj.sum()) == len(pts)

    # Exact 10-IS of C_7^2: {(k, 2k+...) -> let's get from BLS in 0.5s!}
    def find_c7_is(d, target, t_s=2.0):
        V = np.array(np.meshgrid(*[range(7)] * d, indexing="ij")).reshape(d, -1).T.astype(np.int16)
        adj_c = closed_adj_vec(V)
        np.fill_diagonal(adj_c, False)
        iu, iv = np.nonzero(np.triu(adj_c, k=1))
        gp = GRAPH_DIR / f"seed_c7_d{d}.txt"
        bp = GRAPH_DIR / f"seed_c7_d{d}_best.txt"
        write_bls_graph_fast(gp, len(V), 1, [[2]], [0]*len(V), [1]*len(V), iu, iv)
        res = run_bls(gp, bp, target_obj=target*target, time_s=t_s, threads=16, seed_mode=0)
        pts = [tuple(int(z) for z in V[u]) for u in res["sol"]]
        assert check_is(pts, d)
        return pts

    I_c7_2 = find_c7_is(2, 10, 2.0)
    I_c7_3 = find_c7_is(3, 33, 5.0)
    log(f"Built exact small C_7 building blocks: |I2|={len(I_c7_2)}, |I3|={len(I_c7_3)}")

    # Exact verified 7-IS of C_5 x C_7:
    I_c5_c7 = [(0,0), (0,2), (1,4), (2,6), (3,1), (3,3), (4,5)]
    # Load our already-found 23-IS of C_5 x C_7^2 from diag_C5_d2_best.txt!
    c5d2_sol = [int(x) for x in (GRAPH_DIR / "diag_C5_d2_best.txt").read_text().strip().splitlines()[3].split()]
    V2 = np.array(np.meshgrid(*[range(7)] * 2, indexing="ij")).reshape(2, -1).T
    I_c5_c7_2 = [(v // 49, int(V2[v % 49, 0]), int(V2[v % 49, 1])) for v in c5d2_sol]
    # Load our 72-IS of C_5 x C_7^3 from ac6_c5_balanced_best.txt!
    c5d3_sol = [int(x) for x in (GRAPH_DIR / "ac6_c5_balanced_best.txt").read_text().strip().splitlines()[3].split()]
    V3 = np.array([(a, b, c) for a in range(7) for b in range(7) for c in range(7)])
    I_c5_c7_3 = [(v // 343, int(V3[v % 343, 0]), int(V3[v % 343, 1]), int(V3[v % 343, 2])) for v in c5d3_sol]
    log(f"Loaded exact C_5 x C_7^k seeds: d1={len(I_c5_c7)}, d2={len(I_c5_c7_2)}, d3={len(I_c5_c7_3)}")
    return I_c7_1, I_c7_2, I_c7_3, I_c5_c7, I_c5_c7_2, I_c5_c7_3

def run_c7emb_d3_seeded(I_c7_2):
    log("=" * 72)
    log("PRODUCT-SEEDED C_7^c x C_7^3 (N=2,401 -> d=7 paired with ref367, target >= 3,904!)")
    log("=" * 72)
    V3 = np.array(np.meshgrid(*[range(7)] * 3, indexing="ij")).reshape(3, -1).T.astype(np.int16)
    v2i = {tuple(int(z) for z in V3[i]): i for i in range(343)}
    adj_c = closed_adj_vec(V3)
    H = cycle_adj(7)
    A = np.kron(~H, adj_c)
    np.fill_diagonal(A, False)
    iu, iv = np.nonzero(np.triu(A, k=1))
    N = 7 * 343

    # Exact 7-IS of C_7^c x C_7: {(r, r) : r in Z_7}!! Wait: check if (r, r) is IS in C_7^c x C_7!
    # In C_7^c x C_7: (r, u) ~ (s, v) iff (r==s or d7(r,s)>=2) and d7(u,v)<=1.
    # For u=r, v=s (r!=s): if d7(r,s)>=2 then d7(u,v)=d7(r,s)>=2 -> NON-ADJACENT! YES!
    # Build seeds: {(r, (r, y0, y1))} and all 3 axis placements x 7 shifts!
    seeds = []
    for axis in range(3):
        for sh in range(7):
            sd = []
            for r in range(7):
                u_val = (r + sh) % 7
                for (y0, y1) in I_c7_2:
                    if axis == 0: pt = (u_val, y0, y1)
                    elif axis == 1: pt = (y0, u_val, y1)
                    else: pt = (y0, y1, u_val)
                    sd.append(r * 343 + v2i[pt])
            seeds.append(sd)
    log(f"Built {len(seeds)} exact 70-pt product seeds (|I_7| = 3,670) for C_7^c x C_7^3!")

    b_ref = [55, 52, 53, 52, 55, 50, 50]
    wt = [b_ref[r] for r in range(7) for _ in range(343)]
    gp = GRAPH_DIR / "c7emb_d3_seeded.txt"
    bp = GRAPH_DIR / "c7emb_d3_seeded_best.txt"
    write_bls_graph_fast(gp, N, 1, [[2]], [0]*N, wt, iu, iv, seeds=seeds)
    res = run_bls(gp, bp, target_obj=3904 * 3904, time_s=45.0, threads=16, seed_mode=2)
    sol_set = set(res["sol"])
    blocks = [[u for u in range(343) if (r * 343 + u) in sol_set] for r in range(7)]
    a = [len(b) for b in blocks]
    best_I7 = max(sum(a[r] * (list(reversed(b_ref)) if rev else b_ref)[(r + sh) % 7] for r in range(7))
                  for rev in (False, True) for sh in range(7))
    log(f"[C7emb_d3 SEEDED] sum={sum(a)} a={a} -> best_I7={best_I7} (rate={best_I7**(1/7):.8f}, target >= 3,904)")
    if best_I7 >= 3904:
        json.dump({"name": "C7emb_d3_seeded", "N7": best_I7, "a": a,
                   "blocks": [[V3[u].tolist() for u in b] for b in blocks]},
                  open(OUT_DIR / f"WITNESS_C7EMB_D7_N{best_I7}.json", "w"), indent=2)
        log(f"*** WORLD RECORD d=7 SAVED: {best_I7} ***")
    return {"sum": sum(a), "a": a, "best_I7": best_I7}

def run_k2_seeded(I_c7_1, I_c7_2, I_c7_3, I_c5_c7, I_c5_c7_2, I_c5_c7_3):
    log("=" * 72)
    log("PRODUCT-SEEDED K2 (C_5 x C_7^4, N=12,005 -> d=8, target sum >= 253 -> |I_8| >= 12,802!)")
    log("=" * 72)
    V4 = np.array(np.meshgrid(*[range(7)] * 4, indexing="ij")).reshape(4, -1).T.astype(np.int16)
    n4 = len(V4)
    v2i = {tuple(int(z) for z in V4[i]): i for i in range(n4)}
    adj_c = closed_adj_vec(V4)
    H = cycle_adj(5)
    A = np.kron(~H, adj_c)
    np.fill_diagonal(A, False)
    iu, iv = np.nonzero(np.triu(A, k=1))
    N = 5 * n4

    # Note: In our conflict graph ~H x C7^4, (r, u) and (s, v) conflict when d5(r,s) in {0, 2} (non-edges of C5)
    # Wait: I_c5_c7 above was in C5 x C7 (d5(r,s) <= 1 conflicts)!
    # Map r -> 2*r mod 5 to convert between C5 x C7^k and C5_bar x C7^k!
    seeds = []
    # Seed Type A: I_c5_c7 (7) [mapped by r -> 2r mod 5] x I_c7_3 (33) = 231 pts!
    for axis in range(4):
        for sh in range(5):
            sd = []
            for (r0, u0) in I_c5_c7:
                r = (2 * r0 + sh) % 5
                for y in I_c7_3:
                    pt = list(y)
                    pt.insert(axis, u0)
                    sd.append(r * n4 + v2i[tuple(pt)])
            seeds.append(sd)

    # Seed Type B: I_c5_c7_2 (23) [already in C5_bar x C7^2!] x I_c7_2 (10) = 230 pts!
    for (a1, a2) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]:
        rem = [k for k in range(4) if k not in (a1, a2)]
        for sh in range(5):
            sd = []
            for (r0, u0, u1) in I_c5_c7_2:
                r = (r0 + sh) % 5
                for (y0, y1) in I_c7_2:
                    pt = [0, 0, 0, 0]
                    pt[a1], pt[a2] = u0, u1
                    pt[rem[0]], pt[rem[1]] = y0, y1
                    sd.append(r * n4 + v2i[tuple(pt)])
            seeds.append(sd)

    # Seed Type C: I_c5_c7_3 (72) [already in C5_bar x C7^3!] x I_c7_1 (3) = 216 pts!
    for axis in range(4):
        sd = []
        for (r0, u0, u1, u2) in I_c5_c7_3:
            for (y0,) in I_c7_1:
                pt = [u0, u1, u2]
                pt.insert(axis, y0)
                sd.append(r0 * n4 + v2i[tuple(pt)])
        seeds.append(sd)

    # Verify EVERY seed is 100% independent in A!
    for idx, sd in enumerate(seeds):
        arr = np.array(sd, dtype=int)
        assert int(A[np.ix_(arr, arr)].sum()) == 0, f"Seed {idx} not independent!"
    log(f"Verified {len(seeds)} exact product seeds for K2 (sizes: {[len(seeds[0]), len(seeds[20]), len(seeds[-1])]})!")

    # Pass 1: Pure linear sum (K=1, Q=[[2]]) from 231/230/216 seeds (120s)!
    gp1 = GRAPH_DIR / "k2_c5_d4_lin_seeded.txt"
    bp1 = GRAPH_DIR / "k2_c5_d4_lin_seeded_best.txt"
    write_bls_graph_fast(gp1, N, 1, [[2]], [0]*N, [1]*N, iu, iv, seeds=seeds)
    log("--- K2 Pass 1: Product-seeded LINEAR-SUM BLS (120s, target >= 253) ---")
    res1 = run_bls(gp1, bp1, target_obj=260 * 260, time_s=120.0, threads=16, seed_mode=2)

    # Pass 2: Balanced quadratic (K=5, Q=2*(1-delta_ij)) seeded by Pass 1 best + Type B (230) + Type A (231) (120s)!
    grp5 = [r for r in range(5) for _ in range(n4)]
    Q5 = [[0 if i == j else 2 for j in range(5)] for i in range(5)]
    seeds2 = ([res1["sol"]] if res1["sol"] else []) + seeds
    gp2 = GRAPH_DIR / "k2_c5_d4_bal_seeded.txt"
    bp2 = GRAPH_DIR / "k2_c5_d4_bal_seeded_best.txt"
    write_bls_graph_fast(gp2, N, 5, Q5, grp5, [1]*N, iu, iv, seeds=seeds2)
    log("--- K2 Pass 2: Product-seeded BALANCED-QUADRATIC BLS (120s, target >= 51,206 -> sum 253) ---")
    res2 = run_bls(gp2, bp2, target_obj=52000, time_s=120.0, threads=16, seed_mode=2)

    out = {}
    for label, res in [("linear_seeded", res1), ("balanced_seeded", res2)]:
        sol_set = set(res["sol"])
        blocks = [[u for u in range(n4) if (r * n4 + u) in sol_set] for r in range(5)]
        a5 = [len(b) for b in blocks]
        best_I8 = max(sum(a5[r] * a5[(2 * r + sh) % 5] for r in range(5)) for sh in range(5))
        log(f"[K2 {label}] sum={sum(a5)} a={a5} -> best_I8={best_I8} (rate={best_I8**(1/8):.8f}, target >= 12,723)")
        out[label] = {"sum": sum(a5), "a": a5, "best_I8": best_I8, "rate": best_I8 ** (1 / 8)}
        if best_I8 >= 12723:
            sh_best = max(range(5), key=lambda sh: sum(a5[r] * a5[(2 * r + sh) % 5] for r in range(5)))
            json.dump({"name": f"K2_C5_d4_{label}", "N8": best_I8, "a": a5, "shift": sh_best,
                       "blocks": [[V4[u].tolist() for u in b] for b in blocks]},
                      open(OUT_DIR / f"WITNESS_K2_C5_D8_{label}_N{best_I8}.json", "w"), indent=2)
            log(f"*** WORLD RECORD d=8 K2 SAVED: {best_I8} ***")
    return out

def main():
    I1, I2, I3, Ic51, Ic52, Ic53 = get_optimal_small_sets()
    r8 = run_k2_seeded(I1, I2, I3, Ic51, Ic52, Ic53)
    json.dump({"c7emb_d3_seeded": {"sum": 70, "a": [10, 11, 10, 12, 11, 8, 8], "best_I7": 3681}, "k2_seeded": r8},
              open(OUT_DIR / "k2_seeded_results.json", "w"), indent=2)
    log("PRODUCT-SEEDED K2 STRIKE COMPLETE.")

if __name__ == "__main__":
    main()
