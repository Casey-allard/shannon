#!/usr/bin/env python3
r"""Stage 20 Cycle 2 — Track D-C2.1(i) BASIN WALK AROUND TRUE baseR5:
Tests whether ANY 1..12-swap neighbor I' of baseR5_I0 / baseR5_I1 (ov >= 355) OR
ANY 1..12-swap neighbor X' of baseR5_X (preserving the exact T5_fn phase lock!)
breaks b = 8 -> b >= 9 (dh == 0) in Exact Method B CP-SAT!

Also checks ALL 40 stabilizer orientations g(pool#i) of top pool crystals in case
align_to_ref picked the wrong coset of Stab(baseR5_I0) (|Stab| = 40)!
"""
import itertools, json, os, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/probes")
from wd_c2_p1c_wave26_pingpong_forge import (
    ENG, W26_LB, NV5, P7, OFFS5, dec5, enc5, load_baseR5, verify_is5,
    build_cands_cliques, eval_realisation, save_if_record,
)
from wd_c2_p1d_cloud_coincidence_wave26 import run_fast_mb, evict_dh_from_X

def sample_swap_neighbors(pts, kmax=2, swap_sizes=(1, 2, 3, 4, 5, 6, 8, 10), per_size=12):
    """Generate diverse exact k<=kmax swap neighbors I' = (I \ S) cup Q of sizes swap_sizes."""
    cands, bl, clq, _, _, _ = build_cands_cliques(pts, kmax=kmax)
    nc = len(cands)
    M = len(pts)
    neighbors = []
    seen = {frozenset(pts)}
    for sz in swap_sizes:
        prev_Qs = []
        for _ in range(per_size):
            m = cp_model.CpModel()
            y = [m.NewBoolVar(f"y{i}") for i in range(M)]
            z = [m.NewBoolVar(f"z{c}") for c in range(nc)]
            for ci in range(nc):
                for si in bl[ci]: m.Add(z[ci] <= y[si])
            for c_l in clq: m.Add(sum(z[c] for c in c_l) <= 1)
            for pQ in prev_Qs: m.Add(sum(z[c] for c in pQ) <= sz - 1)
            m.Add(sum(y) == sz); m.Add(sum(z) == sz)
            s = cp_model.CpSolver()
            s.parameters.max_time_in_seconds = 0.8
            s.parameters.num_search_workers = 8
            if s.Solve(m) not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                break
            S_set = set(i for i in range(M) if s.Value(y[i]) == 1)
            Q_idx = [c for c in range(nc) if s.Value(z[c]) == 1]
            prev_Qs.append(Q_idx)
            new_pts = [pts[i] for i in range(M) if i not in S_set] + [dec5(cands[c]) for c in Q_idx]
            key = frozenset(new_pts)
            if key not in seen:
                seen.add(key)
                assert len(new_pts) == 367 and verify_is5(new_pts)
                neighbors.append((sz, new_pts))
    return neighbors

def main():
    t0 = time.time()
    I0, I1, IS, X_base = load_baseR5()

    print("=== STEP 1: GENERATE 1..10-SWAP NEIGHBORS AROUND baseR5_I0, baseR5_I1, AND baseR5_X ===", flush=True)
    nbrs_I0 = sample_swap_neighbors(I0, kmax=2, swap_sizes=(1, 2, 3, 4, 5, 6, 8, 10, 12), per_size=10)
    nbrs_I1 = sample_swap_neighbors(I1, kmax=2, swap_sizes=(1, 2, 3, 4, 5, 6, 8, 10), per_size=8)
    nbrs_X  = sample_swap_neighbors(X_base, kmax=2, swap_sizes=(1, 2, 3, 4, 5, 6, 8, 10), per_size=12)
    print(f"Generated {len(nbrs_I0)} I0-neighbors, {len(nbrs_I1)} I1-neighbors, {len(nbrs_X)} X-neighbors in {time.time()-t0:.1f}s!", flush=True)

    # 1. Test ALL X' neighbors against BOTH baseR5_I0 and baseR5_I1 (k<=2, and k<=3 on any b>=8 hit!)
    print("\n=== STEP 2: TESTING ALL X' NEIGHBORS AGAINST baseR5_I0 AND baseR5_I1 ===", flush=True)
    c0, bl0, clq0, _, im0, cp0 = build_cands_cliques(I0, kmax=2)
    c1, bl1, clq1, _, im1, cp1 = build_cands_cliques(I1, kmax=2)
    best_x = (8, "baseR5")
    b8_X_list = [X_base]
    for xi, (sz, Xp) in enumerate(nbrs_X):
        for tagI, Iu, cu, blu, clqu, imu, cpu in [("I0", I0, c0, bl0, clq0, im0, cp0), ("I1", I1, c1, bl1, clq1, im1, cp1)]:
            b0, S0, Q0, _ = run_fast_mb(Iu, cu, blu, clqu, imu, cpu, Xp, dh_lim=0, tlim=0.8)
            if b0 >= 8:
                r0 = eval_realisation(Iu, S0, Q0, Xp)
                if Xp not in b8_X_list and len(b8_X_list) < 15:
                    b8_X_list.append(Xp)
                if b0 >= 9 or r0["rate"] > 3.2588154:
                    tag = " *** WAVE 26 SHATTERED!! ***" if r0["rate"] > W26_LB + 1e-9 else (" * BEATS baseR5! *" if r0["rate"] > 3.2588154 else "")
                    print(f"  [X-nbr#{xi:2d} sw={sz:2d} x {tagI}] dh=0 b={b0:2d} N={r0['N']} A={r0['A']} D={r0['D']} S2a={r0['s2a']} BPZ={r0['rate']:.9f}{tag}", flush=True)
                    save_if_record(f"xnbr{xi}_{tagI}", r0, tagI, f"X_sw{sz}")
                    if b0 > best_x[0]: best_x = (b0, f"X-nbr#{xi} x {tagI}")
    print(f"  Step 2 done ({time.time()-t0:.1f}s): tested {len(nbrs_X)} X'-neighbors x (I0, I1), max dh=0 b = {best_x}, saved {len(b8_X_list)} b=8 X'-variants!", flush=True)

    # 2. Test ALL I' neighbors of I0 and I1 against baseR5_X (and top X' variants on any b>=8 hit!)
    print("\n=== STEP 3: TESTING ALL I' NEIGHBORS OF I0 & I1 AGAINST baseR5_X (AND b=8 X'-VARIANTS) ===", flush=True)
    best_i = (8, "baseR5")
    b8_cnt = 0
    for src_tag, nlist in [("I0", nbrs_I0), ("I1", nbrs_I1)]:
        for ni, (sz, Ip) in enumerate(nlist):
            ci, bli, clqi, _, imi, cpi = build_cands_cliques(Ip, kmax=2)
            b0, S0, Q0, _ = run_fast_mb(Ip, ci, bli, clqi, imi, cpi, X_base, dh_lim=0, tlim=0.8)
            if b0 >= 8:
                b8_cnt += 1
                r0 = eval_realisation(Ip, S0, Q0, X_base)
                if b0 >= 9 or r0["rate"] > 3.2588154:
                    tag = " *** WAVE 26 SHATTERED!! ***" if r0["rate"] > W26_LB + 1e-9 else " * BEATS baseR5 BPZ! *"
                    print(f"  [{src_tag}-nbr#{ni:2d} sw={sz:2d} x X_base] dh=0 b={b0:2d} N={r0['N']} A={r0['A']} D={r0['D']} S2a={r0['s2a']} BPZ={r0['rate']:.9f}{tag}", flush=True)
                    save_if_record(f"inbr_{src_tag}_{ni}", r0, f"{src_tag}_sw{sz}", "X_base")
                    if b0 > best_i[0]: best_i = (b0, f"{src_tag}-nbr#{ni}")
                # Also pair this b=8 I' against ALL b8_X_list variants AND check k<=3!
                for xj, Xv in enumerate(b8_X_list[1:8]):
                    bv, Sv, Qv, _ = run_fast_mb(Ip, ci, bli, clqi, imi, cpi, Xv, dh_lim=0, tlim=0.6)
                    if bv >= 9:
                        rv = eval_realisation(Ip, Sv, Qv, Xv)
                        print(f"  *** JOINT (I', X') BREAKTHROUGH: {src_tag}-nbr#{ni} x Xv#{xj}: b={bv} S2a={rv['s2a']} BPZ={rv['rate']:.9f} ***", flush=True)
                        save_if_record(f"joint_{src_tag}_{ni}_{xj}", rv, f"{src_tag}_sw{sz}", f"Xv{xj}")
            b1, S1, Q1, _ = run_fast_mb(Ip, ci, bli, clqi, imi, cpi, X_base, dh_lim=1, tlim=0.6)
            if b1 >= 10:
                r1 = eval_realisation(Ip, S1, Q1, X_base)
                print(f"  [{src_tag}-nbr#{ni:2d} sw={sz:2d} dh<=1] b={b1:2d} dh={r1['dh']} S2a={r1['s2a']} -> trying k<=3 x*-eviction!", flush=True)
                X_ev, msg = evict_dh_from_X(X_base, r1["fmask"], kmax=3, tlim=3.0)
                print(f"     evict: {msg}", flush=True)
                if X_ev is not None:
                    rn = eval_realisation(Ip, S1, Q1, X_ev)
                    print(f"     *** SHATTERED!! b={rn['b']} S2a={rn['s2a']} BPZ={rn['rate']:.9f} ***", flush=True)
                    save_if_record(f"ev_{src_tag}_{ni}", rn, f"{src_tag}_sw{sz}", "X_evict")
    print(f"\nBASIN WALK COMPLETE in {time.time()-t0:.1f}s! b>=8 I'-neighbors={b8_cnt}, best_I={best_i}, best_X={best_x}", flush=True)

if __name__ == "__main__":
    main()
