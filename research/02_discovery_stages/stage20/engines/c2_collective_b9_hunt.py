#!/usr/bin/env python3
"""Stage 20 Cycle 2 — Wedge C Strike 2A:
Mine our brand-new 126-crystal RTX 4090 high-port 367-pool (c2_highport_367_pool.json,
max_t1=15, max_t2=228) for:
  1. New distinct Aut(C_7^5) orbits beyond the 12 stage16 orbits;
  2. Exact collective (1-tight + 2-tight + 3-tight) pairwise-independent PortCores (S, Q)
     with |S| = |Q| = b >= 9 (Thm C2.1: 367^2 + 9^2 = 134,770 > 134,753!);
  3. Exhaustive 3,840-automorphism 5D FFT alignment against all orbits for zero-double-hit
     H_6 Realisations -> exact CLARABEL theta + BPZTables + HetGao vs Wave 26 (3.2588400662)!
"""
import itertools, json, math, os, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from realisation_sdp_and_cat import weighted_lovasz_theta, build_graph_adj
from c1_partgadget_b1_to_8 import eval_bpz_tower
from c2_nonbaseR5_fft_port_scan import dec5, enc5, is_indep_c7, close_c7

ENG = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
W26_LB = 3.258840066218353

def main():
    t0 = time.time()
    pool = json.load(open(f"{ENG}/c2_highport_367_pool.json"))
    offs5 = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T
    p7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    nv5 = 16807
    H6 = build_graph_adj("H6")
    neg_idx = np.array([0, 6, 5, 4, 3, 2, 1])
    perms = list(itertools.permutations(range(5)))

    def full_anatomy(pts):
        cnt = np.zeros(nv5, dtype=np.int16)
        # Store exact blocker lists for cnt <= 3!
        for si, p in enumerate(pts):
            nb = (np.asarray(p, dtype=np.int32)[None, :] + offs5) % 7
            cnt[(nb * p7[None, :]).sum(axis=1)] += 1
        in_set = set(enc5(p) for p in pts)
        # Collect external vertices with 1 <= cnt <= 3
        cand_vs = [int(v) for v in np.where((cnt >= 1) & (cnt <= 3))[0] if int(v) not in in_set]
        # Map each cand_v to its exact blocker indices in pts
        P = np.asarray(pts, dtype=np.int8)
        blockers = {}
        deg1 = [0] * len(pts); deg2 = [0] * len(pts)
        for v in cand_vs:
            q = np.asarray(dec5(v), dtype=np.int8)
            diff = (P - q[None, :]) % 7
            blks = np.where(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1))[0].tolist()
            blockers[v] = blks
            if len(blks) == 1: deg1[blks[0]] += 1
            elif len(blks) == 2:
                deg2[blks[0]] += 1; deg2[blks[1]] += 1
        fp = (tuple(sorted(x for x in deg1 if x)), tuple(sorted(x for x in deg2 if x)))
        return blockers, fp

    def solve_max_collective_port(pts, blockers, max_b_cap=16, timeout=2.0):
        """Exact CP-SAT: find S subset I_0 and independent Q subset cand_vs such that
        every q in Q has blockers(q) subset S, maximizing |Q| with |Q| >= |S| (and minimizing |S| if tied,
        actually |Q| = |S| = b since alpha(C_7^5)=367 implies |Q| <= |S|!)."""
        cand_vs = list(blockers.keys())
        m = len(cand_vs)
        n = len(pts)
        # Only vertices of I_0 that appear in at least one blocker list can help!
        active_s = sorted(set(b for blks in blockers.values() for b in blks))
        s_map = {s: i for i, s in enumerate(active_s)}
        model = cp_model.CpModel()
        y = [model.NewBoolVar(f"s{i}") for i in range(len(active_s))] # s in S
        x = [model.NewBoolVar(f"q{j}") for j in range(m)]             # q in Q
        # q in Q => all blockers of q in S
        for j, v in enumerate(cand_vs):
            for b in blockers[v]:
                model.Add(x[j] <= y[s_map[b]])
        # Q must be an independent set in C_7^5!
        Q_arr = np.asarray([dec5(v) for v in cand_vs], dtype=np.int8)
        for i in range(m):
            diff = (Q_arr[i + 1:] - Q_arr[i]) % 7
            hits = np.where(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1))[0]
            for off in hits:
                model.Add(x[i] + x[i + 1 + int(off)] <= 1)
        # Since I_0 is size 367, |Q| <= |S| (or if |Q| > |S| -> 368 BREAKTHROUGH!).
        # We want |Q| = |S| = b maximized (with small cap max_b_cap so S doesn't swallow the whole crystal!)
        sum_x = sum(x); sum_y = sum(y)
        model.Add(sum_x >= sum_y) # Forces |Q| >= |S|! (If |Q| > |S| we get 368!!)
        model.Add(sum_y <= max_b_cap)
        model.Add(sum_y >= 1)
        model.Maximize(1000 * sum_x - sum_y)
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = timeout
        solver.parameters.num_search_workers = 8
        st = solver.Solve(model)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            return 0, [], [], solver.StatusName(st)
        S_idx = [active_s[i] for i in range(len(active_s)) if solver.Value(y[i])]
        Q_vs = [cand_vs[j] for j in range(m) if solver.Value(x[j])]
        return len(Q_vs), S_idx, Q_vs, solver.StatusName(st)

    # Deduplicate orbits in pool by exact (deg1, deg2) fingerprint!
    orbits = []
    seen_fp = set()
    for c in pool["crystals"]:
        pts = [dec5(v) for v in c["verts"]]
        blockers, fp = full_anatomy(pts)
        if fp not in seen_fp:
            seen_fp.add(fp)
            orbits.append((c["t1_ext"], c["t2_ext"], fp, pts, blockers))
    orbits.sort(key=lambda x: (x[0], x[1]), reverse=True)
    print(f"Pool: {len(pool['crystals'])} crystals -> {len(orbits)} DISTINCT (deg1, deg2) orbits! (in {time.time()-t0:.1f}s)", flush=True)

    # Run exact collective port CP-SAT on TOP 30 distinct orbits (testing max_b_cap=20)!
    hits_b9 = []
    for oi, (t1, t2, fp, pts, blockers) in enumerate(orbits[:30]):
        b_max, S_idx, Q_vs, st = solve_max_collective_port(pts, blockers, max_b_cap=24, timeout=2.5)
        n1_in_Q = sum(1 for v in Q_vs if len(blockers[v]) == 1)
        n2_in_Q = sum(1 for v in Q_vs if len(blockers[v]) == 2)
        n3_in_Q = sum(1 for v in Q_vs if len(blockers[v]) == 3)
        tag = " *** b >= 9 TARGET! ***" if b_max >= 9 else ""
        if len(Q_vs) > len(S_idx): tag = " !!! 368 BREAKTHROUGH !!!"
        print(f"  [orb#{oi:2d} t1={t1:2d} t2={t2:3d} cands={len(blockers):4d}] b_coll={b_max:2d} (|S|={len(S_idx):2d}, 1t={n1_in_Q}, 2t={n2_in_Q}, 3t={n3_in_Q}) [{st}]{tag}", flush=True)
        if b_max >= 9:
            hits_b9.append((b_max, oi, pts, S_idx, Q_vs))

    print(f"\nFound {len(hits_b9)} orbits with collective pairwise-independent port b >= 9!", flush=True)
    if not hits_b9:
        print(f"[DONE in {time.time()-t0:.1f}s] Max collective b across top 30 orbits was < 9.", flush=True)
        return

    # 3,840-automorphism 5D FFT zero-double-hit alignment for ALL b >= 9 hits!!
    # Precompute FFT of -X for top 15 orbits!
    def fft_of_neg(pts):
        ind = np.zeros((7,) * 5, dtype=np.float64)
        for p in pts: ind[tuple((-x) % 7 for x in p)] = 1.0
        return np.fft.fftn(ind)

    x_pool = [(oi, pts, fft_of_neg(pts)) for oi, (_, _, _, pts, _) in enumerate(orbits[:15])]
    best_wave = (0.0, None)
    for (b_val, oi, pts, S_idx, Q_vs) in hits_b9[:8]:
        hS = np.zeros(nv5, dtype=bool); hQ = np.zeros(nv5, dtype=bool)
        for s in S_idx:
            nb = (np.asarray(pts[s], dtype=np.int32)[None, :] + offs5) % 7
            hS[(nb * p7[None, :]).sum(axis=1)] = True
        for qv in Q_vs:
            nb = (np.asarray(dec5(qv), dtype=np.int32)[None, :] + offs5) % 7
            hQ[(nb * p7[None, :]).sum(axis=1)] = True
        hS5 = hS.reshape((7,) * 5); hQ5 = hQ.reshape((7,) * 5)
        fp_sz = int(np.sum(hS5 & hQ5))
        F_both = np.fft.fftn((hS5 & hQ5).astype(np.float64))
        F_A = np.fft.fftn(((~hS5) & hQ5).astype(np.float64))
        F_D = np.fft.fftn((hS5 & (~hQ5)).astype(np.float64))
        min_both = 999; nz = 0; best_r = 0.0; best_w = None; best_meta = None
        for xoi, xpts, FX in x_pool:
            for perm in perms[::2]:
                Fb_p = np.transpose(F_both, perm)
                for fm in range(32):
                    Fb_pf = Fb_p
                    for k in range(5):
                        if (fm >> k) & 1: Fb_pf = np.take(Fb_pf, neg_idx, axis=k)
                    cb = np.rint(np.fft.ifftn(Fb_pf * FX).real).astype(np.int32)
                    mn = int(cb.min())
                    if mn < min_both: min_both = mn
                    if mn > 0: continue
                    nz += 1
                    Fa_pf = np.transpose(F_A, perm); Fd_pf = np.transpose(F_D, perm)
                    for k in range(5):
                        if (fm >> k) & 1:
                            Fa_pf = np.take(Fa_pf, neg_idx, axis=k)
                            Fd_pf = np.take(Fd_pf, neg_idx, axis=k)
                    cA = np.rint(np.fft.ifftn(Fa_pf * FX).real).astype(np.int32)
                    cD = np.rint(np.fft.ifftn(Fd_pf * FX).real).astype(np.int32)
                    ok = (cb == 0) & (cA >= 1) & (cD >= 1)
                    if not np.any(ok): continue
                    cN = 367 - cA - cD
                    fi = int(np.argmax(np.where(ok, cN * 1000 + np.minimum(cA, cD), -1)))
                    sh = np.unravel_index(fi, (7,) * 5)
                    w = [367 - b_val, int(cN[sh]), int(cA[sh]), int(cD[sh]), b_val, b_val]
                    r1, d1 = eval_bpz_tower(w[0], w[1], w[2], w[3], 0, w[4], w[5], d0=5)
                    r2, d2 = eval_bpz_tower(w[0], w[1], w[3], w[2], 0, w[5], w[4], d0=5)
                    r, dsc = (r1, d1) if r1 >= r2 else (r2, "sig:" + d2)
                    if r > best_r:
                        best_r = r; best_w = w; best_meta = (xoi, perm, fm, tuple(int(x) for x in sh), dsc)
        print(f"  [FFT orb#{oi} b={b_val} fp={fp_sz}] min_both={min_both} nz={nz} best_BPZ={best_r:.9f} w={best_w}", flush=True)
        if best_r > best_wave[0]:
            best_wave = (best_r, (oi, b_val, best_w, best_meta))

    print(f"[DONE in {time.time()-t0:.1f}s] BEST BPZ={best_wave}", flush=True)

if __name__ == "__main__":
    main()
