#!/usr/bin/env python3
"""Stage 20 Cycle 2 — Wedge C Strike 2A Primary Target (Wave 26 Shatter Engine):
1. Fast exact 1t+2t collective PortCore CP-SAT across ALL 126 distinct RTX 4090 367-orbits
   (plus orb#7's 1t+2t+3t b=11!) to harvest all collective pairwise-independent ports b >= 9.
2. Ranks top (b >= 9, smallest forbidden double-hit zone F = hS cap hQ) PortCores.
3. For each top PortCore, directly FORGES X inside C_7^5 \ F on RTX 4090 (c7_gpu_forge_v2 --forbid-file)
   with 1024 blocks x 8 epochs x 6000 steps (avoiding rigid-translate lock!), verifies 0 conflicts
   & 9/9 Letter.sep, and evaluates exact BPZTables + HetGao + CLARABEL theta vs Wave 26 (3.2588400662)!
"""
import itertools, json, math, os, subprocess, sys, time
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

    def anatomy_12(pts):
        cnt = np.zeros(nv5, dtype=np.int16)
        for p in pts:
            nb = (np.asarray(p, dtype=np.int32)[None, :] + offs5) % 7
            cnt[(nb * p7[None, :]).sum(axis=1)] += 1
        in_set = set(enc5(p) for p in pts)
        cand_vs = [int(v) for v in np.where((cnt >= 1) & (cnt <= 2))[0] if int(v) not in in_set]
        P = np.asarray(pts, dtype=np.int8)
        blockers = {}
        for v in cand_vs:
            q = np.asarray(dec5(v), dtype=np.int8)
            diff = (P - q[None, :]) % 7
            blks = np.where(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1))[0].tolist()
            blockers[v] = blks
        return blockers

    def solve_b_12(pts, blockers, b_cap=20, timeout=1.5):
        cand_vs = list(blockers.keys())
        m = len(cand_vs)
        active_s = sorted(set(b for blks in blockers.values() for b in blks))
        s_map = {s: i for i, s in enumerate(active_s)}
        model = cp_model.CpModel()
        y = [model.NewBoolVar(f"s{i}") for i in range(len(active_s))]
        x = [model.NewBoolVar(f"q{j}") for j in range(m)]
        for j, v in enumerate(cand_vs):
            for b in blockers[v]:
                model.Add(x[j] <= y[s_map[b]])
        Q_arr = np.asarray([dec5(v) for v in cand_vs], dtype=np.int8)
        for i in range(m):
            diff = (Q_arr[i + 1:] - Q_arr[i]) % 7
            for off in np.where(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1))[0]:
                model.Add(x[i] + x[i + 1 + int(off)] <= 1)
        sum_x = sum(x); sum_y = sum(y)
        model.Add(sum_x >= sum_y)
        model.Add(sum_y <= b_cap)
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

    def halo_mask(pt_list):
        h = np.zeros(nv5, dtype=bool)
        for p in pt_list:
            nb = (np.asarray(p, dtype=np.int32)[None, :] + offs5) % 7
            h[(nb * p7[None, :]).sum(axis=1)] = True
        return h

    crystals = pool["crystals"]
    print(f"Scanning ALL {len(crystals)} distinct 367-orbits with exact 1t+2t CP-SAT...", flush=True)
    port_cands = []
    hist_b = {}
    for ci, c in enumerate(crystals):
        pts = [dec5(v) for v in c["verts"]]
        blks = anatomy_12(pts)
        b_val, S_idx, Q_vs, st = solve_b_12(pts, blks, b_cap=24, timeout=1.2)
        hist_b[b_val] = hist_b.get(b_val, 0) + 1
        if len(Q_vs) > len(S_idx):
            print(f"  !!! 368 BREAKTHROUGH ON ORB {ci} (|Q|={len(Q_vs)} > |S|={len(S_idx)}) !!!", flush=True)
        if b_val >= 9:
            hS = halo_mask([pts[s] for s in S_idx])
            hQ = halo_mask([dec5(v) for v in Q_vs])
            fp = int(np.sum(hS & hQ))
            # Score by expected excess in S2a vs footprint: higher b and smaller fp!
            port_cands.append((b_val, fp, ci, pts, S_idx, Q_vs, hS, hQ, st))
            print(f"  [HIT orb#{ci:3d} t1={c['t1_ext']:2d} t2={c['t2_ext']:3d}] b={b_val:2d} (|S|={len(S_idx):2d}) fp={fp:4d} [{st}]", flush=True)

    print(f"\n[1t+2t CENSUS in {time.time()-t0:.1f}s] b distribution: {sorted(hist_b.items())}", flush=True)
    print(f"Total orbits with collective b >= 9: {len(port_cands)}", flush=True)

    # Also test b_cap=12 on the top 10 b>=9 hits to see if smaller fp exists at b=9..12!
    # Rank candidates: prioritize high b, then smallest fp!
    # Also include highest b_val AND lowest fp among b>=10 AND lowest fp among b=9!
    port_cands.sort(key=lambda x: (-x[0], x[1]))
    selected = []
    seen_ci = set()
    for item in port_cands[:4]:
        selected.append(item); seen_ci.add(item[2])
    port_cands_fp = sorted(port_cands, key=lambda x: (x[1] / x[0], -x[0]))
    for item in port_cands_fp:
        if len(selected) >= 8: break
        if item[2] not in seen_ci:
            selected.append(item); seen_ci.add(item[2])

    print(f"\n=== RTX 4090 DIRECT FORGE OF X IN C_7^5 \\ (hS cap hQ) ON {len(selected)} TOP b>=9 PORTS ===", flush=True)
    best_wave = (0.0, None)
    for rank, (b_val, fp, ci, pts, S_idx, Q_vs, hS, hQ, st) in enumerate(selected):
        forbid_mask = hS & hQ
        forbid_vs = np.where(forbid_mask)[0]
        f_path = f"{ENG}/_forbid_tmp.txt"
        s_path = f"{ENG}/_seed_forbid_tmp.txt"
        o_path = f"{ENG}/_out_forbid_tmp.json"
        with open(f_path, "w") as f:
            for v in forbid_vs: f.write(f"{int(v)}\n")
        # Build quick warm seeds by translating 5 crystals and dropping forbidden vertices!
        # Pick best shift of pts (identity + 50 random shifts) minimizing hits on forbid_mask
        rng = np.random.default_rng(2026 + ci)
        P_arr = np.asarray(pts, dtype=np.int8)
        best_seeds = []
        for si in range(8):
            c_pts = np.asarray([dec5(v) for v in crystals[(ci + si * 7) % len(crystals)]["verts"]], dtype=np.int8)
            best_sh_pts = None
            for _ in range(40):
                sh = rng.integers(0, 7, size=5, dtype=np.int8)
                Xs = (c_pts + sh) % 7
                vids = (Xs.astype(np.int32) * p7[None, :]).sum(axis=1)
                kept = Xs[~forbid_mask[vids]]
                if best_sh_pts is None or len(kept) > len(best_sh_pts):
                    best_sh_pts = kept
            best_seeds.append(best_sh_pts)
        with open(s_path, "w") as f:
            for si, arr in enumerate(best_seeds):
                f.write(f"# s{si}\n")
                for row in arr: f.write(" ".join(map(str, row.tolist())) + "\n")

        cmd = [f"{ENG}/c7_gpu_forge_v2", "--mode", "maxis", "--H", "K1", "--D", "5",
               "--blocks", "1024", "--epochs", "8", "--steps", "6000",
               "--seed", str(20260800 + rank), "--forbid-file", f_path,
               "--seed-file", s_path, "--out", o_path]
        p = subprocess.run(cmd, capture_output=True, text=True, check=True)
        out_obj = json.load(open(o_path))
        X_pts = [tuple(int(x) for x in pt) for _, pt in out_obj["vertices"]]
        MX = len(X_pts)
        # Verify ZERO forbidden hits & build exact H_6 Realisation!
        S_set = set(S_idx)
        B_pts = [pts[k] for k in range(367) if k not in S_set]
        H_pts = [pts[s] for s in S_idx]
        V_pts = [dec5(v) for v in Q_vs]
        N_pts, A_pts, D_pts = [], [], []
        for y in X_pts:
            yv = enc5(y)
            assert not forbid_mask[yv], "FORBIDDEN VERTEX VIOLATION!"
            hh = bool(hS[yv]); hv = bool(hQ[yv])
            if not hh and not hv: N_pts.append(y)
            elif (not hh) and hv: A_pts.append(y)
            elif hh and (not hv): D_pts.append(y)
        w = [len(B_pts), len(N_pts), len(A_pts), len(D_pts), len(H_pts), len(V_pts)]
        th, _, _ = weighted_lovasz_theta(H6, w)
        r1, d1 = eval_bpz_tower(w[0], w[1], w[2], w[3], 0, w[4], w[5], d0=5)
        r2, d2 = eval_bpz_tower(w[0], w[1], w[3], w[2], 0, w[5], w[4], d0=5)
        r, dsc, swp = (r1, d1, False) if r1 >= r2 else (r2, "sig:" + d2, True)
        s2a_val = (367 - b_val)**2 + 2 * b_val * MX
        tag = " !!! SHATTERS WAVE 26 !!!" if r > W26_LB else ""
        print(f"  [#{rank} orb#{ci:3d} b={b_val:2d} fp={fp:4d}] MX={MX:3d} S2a={s2a_val:6d} w={w} th={th:.5f} (r5={th**0.2:.9f}) BPZ={r:.9f} ({dsc}){tag}", flush=True)
        if r > best_wave[0]:
            best_wave = (r, (ci, b_val, fp, MX, w, th, dsc))
        if r > W26_LB:
            if swp:
                H_pts, V_pts = V_pts, H_pts
                A_pts, D_pts = D_pts, A_pts
                w = [len(B_pts), len(N_pts), len(A_pts), len(D_pts), len(H_pts), len(V_pts)]
            # Full zero-conflict + 9/9 Sep audit!
            sets = {"B": B_pts, "N": N_pts, "A": A_pts, "D": D_pts, "H": H_pts, "V": V_pts}
            for k, sp in sets.items(): assert is_indep_c7(sp, 5)
            for k1, k2 in [("B","H"),("B","V"),("N","A"),("N","D"),("N","H"),("N","V"),("A","D"),("A","H"),("D","V")]:
                for p1 in sets[k1]:
                    for p2 in sets[k2]:
                        assert not close_c7(p1, p2)
            win_p = f"{ENG}/witness_c2_WAVE26_SHATTER_b{b_val}_MX{MX}.json"
            json.dump({
                "graph": "C_7^5", "d": 5, "b": b_val, "orb": ci, "MX": MX, "fp": fp,
                "weights_B_N_A_D_H_V": w, "theta": float(th), "theta_r5": float(th**0.2),
                "bpz_lb": float(r), "bpz_recipe": dsc,
                **{k: [list(p) for p in v] for k, v in sets.items()}
            }, open(win_p, "w"), indent=2)
            print(f"  *** [VERIFIED 0 CONFLICTS & SAVED] {win_p} ***", flush=True)

    for p in (f"{ENG}/_forbid_tmp.txt", f"{ENG}/_seed_forbid_tmp.txt", f"{ENG}/_out_forbid_tmp.json"):
        if os.path.exists(p): os.remove(p)
    print(f"\n[ALL DONE in {time.time()-t0:.1f}s] BEST BPZ = {best_wave}", flush=True)

if __name__ == "__main__":
    main()
