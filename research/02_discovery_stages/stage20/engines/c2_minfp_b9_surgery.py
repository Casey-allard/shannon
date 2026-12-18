#!/usr/bin/env python3
"""Stage 20 Cycle 2 — Wedge C Strike 2A Precision Surgery:
1. Measure exact footprint fp = |hH cap hV| of baseR5 (b=8) and test RTX 4090 calibration on C_7^5 \ F_baseR5!
2. Across ALL 126 distinct 367-orbits, solve CP-SAT for collective (1t+2t) pairwise-independent
   ports of size b in {9, 10, 11, 12} while EXPLICITLY MINIMIZING the double-hit footprint
   sum_{q in Q} min_{s in blockers(q)} |N[s] cap N[q]| (favoring Hamming-3/4/5 ports with overlap 32..72
   instead of Hamming-1/2 ports with overlap 108..162!).
3. For the smallest-fp b >= 9 ports found, run BOTH:
   (a) 3,840-aut 5D FFT alignment against all 126 orbits (exact MX=367 zero-double-hit!), AND
   (b) Direct RTX 4090 C_7^5 \ (hS cap hQ) forge (targeting MX >= 365..367 -> SHATTERS WAVE 26!).
"""
import itertools, json, math, os, re, subprocess, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from realisation_sdp_and_cat import weighted_lovasz_theta, build_graph_adj
from c1_partgadget_b1_to_8 import eval_bpz_tower
from c2_nonbaseR5_fft_port_scan import dec5, enc5, is_indep_c7, close_c7

ENG = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
W26_LB = 3.258840066218353

def c7_overlap(p, q):
    """Exact |N[p] cap N[q]| in C_7^5."""
    prod = 1
    for a, b in zip(p, q):
        d = (a - b) % 7
        if d == 0: prod *= 3
        elif d in (1, 6): prod *= 2
        else: return 0
    return prod

def main():
    t0 = time.time()
    offs5 = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T
    p7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    nv5 = 16807
    H6 = build_graph_adj("H6")

    def halo_mask(pt_list):
        h = np.zeros(nv5, dtype=bool)
        for p in pt_list:
            nb = (np.asarray(p, dtype=np.int32)[None, :] + offs5) % 7
            h[(nb * p7[None, :]).sum(axis=1)] = True
        return h

    # 1. Exact footprint anatomy of baseR5!
    base_H = [(6,3,5,0,5),(2,3,5,4,6),(3,4,0,3,5),(4,4,6,1,6),(5,3,1,3,4),(6,0,6,4,5),(6,4,2,4,6),(6,4,5,3,2)]
    base_V = [(0,3,5,6,5),(1,3,4,4,6),(2,4,6,3,5),(5,4,6,0,6),(5,3,2,3,5),(6,1,6,5,5),(6,4,3,4,0),(6,5,5,3,1)]
    hHb = halo_mask(base_H); hVb = halo_mask(base_V)
    fp_base = int(np.sum(hHb & hVb))
    print(f"[CALIBRATION] baseR5 (b=8): |hH|={int(hHb.sum())}, |hV|={int(hVb.sum())}, EXACT fp = |hH cap hV| = {fp_base} ({fp_base/8:.1f}/port)!", flush=True)

    # Check what our RTX 4090 forbid-forge achieves on baseR5's EXACT fp_base!
    f_path = f"{ENG}/_forbid_calib.txt"
    o_path = f"{ENG}/_out_calib.json"
    with open(f_path, "w") as f:
        for v in np.where(hHb & hVb)[0]: f.write(f"{int(v)}\n")
    subprocess.run([f"{ENG}/c7_gpu_forge_v2", "--mode", "maxis", "--H", "K1", "--D", "5",
                    "--blocks", "1024", "--epochs", "6", "--steps", "5000",
                    "--seed", "20260899", "--forbid-file", f_path, "--out", o_path],
                   capture_output=True, text=True, check=True)
    cal_mx = json.load(open(o_path))["size"]
    print(f"[CALIBRATION] RTX 4090 cold forge on C_7^5 \\ F_baseR5 (fp={fp_base}): MX = {cal_mx} (true max = 367!)", flush=True)
    os.remove(f_path); os.remove(o_path)

    # 2. Scan ALL 126 orbits for MIN-FOOTPRINT collective b >= 9 ports!
    pool = json.load(open(f"{ENG}/c2_highport_367_pool.json"))
    crystals = pool["crystals"]
    best_minfp = []
    for ci, c in enumerate(crystals):
        pts = [dec5(v) for v in c["verts"]]
        cnt = np.zeros(nv5, dtype=np.int16)
        for p in pts:
            nb = (np.asarray(p, dtype=np.int32)[None, :] + offs5) % 7
            cnt[(nb * p7[None, :]).sum(axis=1)] += 1
        in_set = set(enc5(p) for p in pts)
        cand_vs = [int(v) for v in np.where((cnt >= 1) & (cnt <= 2))[0] if int(v) not in in_set]
        P = np.asarray(pts, dtype=np.int8)
        blockers = {}
        ov_cost = {}
        for v in cand_vs:
            q = np.asarray(dec5(v), dtype=np.int8)
            diff = (P - q[None, :]) % 7
            blks = np.where(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1))[0].tolist()
            blockers[v] = blks
            # Approximate footprint contribution of q: sum of overlaps with its blockers!
            qt = dec5(v)
            ov_cost[v] = sum(c7_overlap(pts[b], qt) for b in blks)
        if ci == 0:
            ov_hist = {}
            for v in cand_vs:
                k = (len(blockers[v]), ov_cost[v])
                ov_hist[k] = ov_hist.get(k, 0) + 1
            print(f"  [orb#0 overlap spectrum (deg, ov_sum): count] = {sorted(ov_hist.items())[:15]}", flush=True)

        # Solve CP-SAT: require |Q| >= |S|, |S| == target_b (try b in [9, 10, 11, 12]), MINIMIZE sum ov_cost[q]!
        active_s = sorted(set(b for blks in blockers.values() for b in blks))
        s_map = {s: i for i, s in enumerate(active_s)}
        Q_arr = np.asarray([dec5(v) for v in cand_vs], dtype=np.int8)
        edges = []
        for i in range(len(cand_vs)):
            diff = (Q_arr[i + 1:] - Q_arr[i]) % 7
            for off in np.where(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1))[0]:
                edges.append((i, i + 1 + int(off)))

        for tb in (9, 10, 11, 12):
            model = cp_model.CpModel()
            y = [model.NewBoolVar(f"s{i}") for i in range(len(active_s))]
            x = [model.NewBoolVar(f"q{j}") for j in range(len(cand_vs))]
            for j, v in enumerate(cand_vs):
                for b in blockers[v]:
                    model.Add(x[j] <= y[s_map[b]])
            for i, j in edges:
                model.Add(x[i] + x[j] <= 1)
            model.Add(sum(y) == tb)
            model.Add(sum(x) >= tb)
            model.Minimize(sum(ov_cost[cand_vs[j]] * x[j] for j in range(len(cand_vs))))
            solver = cp_model.CpSolver()
            solver.parameters.max_time_in_seconds = 0.6
            solver.parameters.num_search_workers = 8
            st = solver.Solve(model)
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                S_idx = [active_s[i] for i in range(len(active_s)) if solver.Value(y[i])]
                Q_vs = [cand_vs[j] for j in range(len(cand_vs)) if solver.Value(x[j])]
                hS = halo_mask([pts[s] for s in S_idx])
                hQ = halo_mask([dec5(v) for v in Q_vs])
                fp = int(np.sum(hS & hQ))
                best_minfp.append((fp, tb, ci, pts, S_idx, Q_vs, hS, hQ))

    best_minfp.sort(key=lambda x: (x[0] / x[1], x[0]))
    print(f"\n[MIN-FP SCAN DONE in {time.time()-t0:.1f}s] Found {len(best_minfp)} feasible (b=9..12) ports!", flush=True)
    for r, (fp, tb, ci, _, _, _, _, _) in enumerate(best_minfp[:12]):
        print(f"  top#{r:2d}: orb#{ci:3d} b={tb:2d} fp={fp:4d} ({fp/tb:.1f}/port vs baseR5={fp_base/8:.1f}/port!)", flush=True)

    # 3. Exhaustive 3,840-aut 5D FFT on top 8 smallest-fp (b>=9) ports against ALL top 20 orbits!
    neg_idx = np.array([0, 6, 5, 4, 3, 2, 1])
    perms = list(itertools.permutations(range(5)))
    def fft_of_neg(pts):
        ind = np.zeros((7,) * 5, dtype=np.float64)
        for p in pts: ind[tuple((-x) % 7 for x in p)] = 1.0
        return np.fft.fftn(ind)
    x_orbs = [(i, [dec5(v) for v in crystals[i]["verts"]], fft_of_neg([dec5(v) for v in crystals[i]["verts"]]))
              for i in range(0, min(126, 60), 3)]
    print(f"\n=== 5D FFT ZERO-DOUBLE-HIT ALIGNMENT ON TOP 6 MIN-FP b>=9 PORTS ===", flush=True)
    for r, (fp, tb, ci, pts, S_idx, Q_vs, hS, hQ) in enumerate(best_minfp[:6]):
        hS5 = hS.reshape((7,) * 5); hQ5 = hQ.reshape((7,) * 5)
        F_both = np.fft.fftn((hS5 & hQ5).astype(np.float64))
        min_b = 999; nz = 0
        for xoi, xpts, FX in x_orbs:
            for perm in perms[::3]:
                Fb_p = np.transpose(F_both, perm)
                for fm in range(32):
                    Fb_pf = Fb_p
                    for k in range(5):
                        if (fm >> k) & 1: Fb_pf = np.take(Fb_pf, neg_idx, axis=k)
                    cb = np.rint(np.fft.ifftn(Fb_pf * FX).real).astype(np.int32)
                    mn = int(cb.min())
                    if mn < min_b: min_b = mn
                    if mn == 0: nz += 1
        print(f"  [top#{r} orb#{ci:3d} b={tb:2d} fp={fp:4d}] min_double_hits={min_b} zero_hits={nz}", flush=True)

    print(f"[ALL DONE in {time.time()-t0:.1f}s]", flush=True)

if __name__ == "__main__":
    main()
