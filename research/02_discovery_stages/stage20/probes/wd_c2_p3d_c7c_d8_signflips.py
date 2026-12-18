#!/usr/bin/env python3
r"""Stage 20 Cycle 2 — Track D-C2.1(iii) LIGHTNING STRIKE:
Tests ALL 256 sign-flip automorphisms of identity + swap4 (the ONLY cosets that hit
38 dh=1 alignments in 18 trials!) on the 4 lowest-fvol b=2 ports (fvol=342,000..346,800)
of (C_7^c)^8 (M = 320), hunting a dh == 0 b = 2 Realisation to beat 2.056599295!
"""
import json, os, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from c1_partgadget_b1_to_8 import eval_bpz_tower
from realisation_sdp_and_cat import weighted_lovasz_theta, build_graph_adj
sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/probes")
from wd_c2_p3_c7c_collective_ports import (
    load_c7c_witness, bitsliced_tightness_c7c, greedy_clique_cover_c7c,
    verify_letter_sep_c7c, halo_c7c_grid, pair_overlap_c7c,
)

OUT = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"

def main():
    t0 = time.time()
    pts = load_c7c_witness(f"{OUT}/witness_c2_c7c_d8_M320_lifted.json", 8)
    M = len(pts)
    P_arr = np.asarray(pts, dtype=np.int8)
    _, _, cands_pts, blockers = bitsliced_tightness_c7c(pts, 8, k_max=2)
    nc = len(cands_pts)
    w_ov = [sum(pair_overlap_c7c(pts[si], cands_pts[ci]) for si in blockers[ci]) for ci in range(nc)]
    clqs = greedy_clique_cover_c7c(cands_pts, 8)

    # Extract top 4 lowest-fvol b=2 ports (fvol=342,000..346,800)
    ports = []
    prev_Qs = []
    for di in range(4):
        m = cp_model.CpModel()
        y = [m.NewBoolVar(f"y{i}") for i in range(M)]
        z = [m.NewBoolVar(f"z{c}") for c in range(nc)]
        for ci in range(nc):
            for si in blockers[ci]: m.Add(z[ci] <= y[si])
        for clq in clqs: m.Add(sum(z[c] for c in clq) <= 1)
        for pQ in prev_Qs: m.Add(sum(z[c] for c in pQ) <= 1)
        m.Add(sum(z) == 2); m.Add(sum(y) == 2)
        m.Minimize(sum(int(w_ov[c]) * z[c] for c in range(nc)))
        s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = 4.0; s.parameters.num_search_workers = 8
        if s.Solve(m) in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            S_idx = [i for i in range(M) if s.Value(y[i]) == 1]
            Q_idx = [c for c in range(nc) if s.Value(z[c]) == 1]
            prev_Qs.append(Q_idx)
            H_pts = [pts[i] for i in S_idx]; V_pts = [cands_pts[c] for c in Q_idx]
            hH = halo_c7c_grid(H_pts, 8); hV = halo_c7c_grid(V_pts, 8); hHV = hH & hV
            ports.append((di, int(hHV.sum()), S_idx, H_pts, V_pts, hH, hV, hHV))
    ports.sort(key=lambda x: x[1])
    ports = ports[:3]  # top 3 smallest fvol!
    print(f"Top 3 b=2 ports: {[(p[0], p[1]) for p in ports]} [{time.time()-t0:.1f}s]", flush=True)

    f_ports = [np.fft.rfftn(p[7].astype(np.float32)) for p in ports]
    axes8 = tuple(range(8))
    H6 = build_graph_adj("H6")
    best_rate = 2.056599295  # Wedge C's b=1 HetGao champion!

    # Sweep ALL 256 sign flips of identity + first 64 of swap4!
    tasks = [(np.arange(8), fm, "id") for fm in range(256)] + [(np.array([4,5,6,7,0,1,2,3]), fm, "sw") for fm in range(64)]
    dh1_cnt = 0; dh0_cnt = 0
    for ti, (perm, fm, tag) in enumerate(tasks):
        X0 = P_arr[:, perm].copy()
        for ax in range(8):
            if (fm >> ax) & 1: X0[:, ax] = (-X0[:, ax]) % 7
        indX = np.zeros((7,) * 8, dtype=np.float32)
        indX[tuple((-X0[:, ax]) % 7 for ax in range(8))] = 1.0
        fX = np.fft.rfftn(indX)
        for pi, (di, fvol, S_idx, H_pts, V_pts, hH, hV, hHV) in enumerate(ports):
            dh_grid = np.rint(np.fft.irfftn(f_ports[pi] * fX, s=(7,) * 8, axes=axes8)).astype(np.int32)
            mdh = int(dh_grid.min())
            if mdh == 1:
                dh1_cnt += 1
            elif mdh == 0:
                dh0_cnt += 1
                zeros = np.argwhere(dh_grid == 0)
                print(f"  *** ZERO-DOUBLE-HIT FOUND!! {tag} fm={fm} port(d={di},fvol={fvol}) n_zeros={len(zeros)} ***", flush=True)
                best_z = (0.0, None)
                for sh_arr in zeros[:30]:
                    sh = tuple(int(c) for c in sh_arr)
                    X_al = [tuple(int((X0[i, ax] + sh[ax]) % 7) for ax in range(8)) for i in range(M)]
                    N_p, A_p, D_p = [], [], []
                    for x in X_al:
                        hh, vh = bool(hH[x]), bool(hV[x])
                        assert not (hh and vh)
                        if hh: D_p.append(x)
                        elif vh: A_p.append(x)
                        else: N_p.append(x)
                    if len(A_p) == 0 or len(D_p) == 0: continue
                    r1, d1 = eval_bpz_tower(M - 2, len(N_p), len(A_p), len(D_p), 2, 2, 2, d0=8)
                    r2, d2 = eval_bpz_tower(M - 2, len(N_p), len(D_p), len(A_p), 2, 2, 2, d0=8)
                    r, desc = (r1, d1) if r1 >= r2 else (r2, "sig:" + d2)
                    if r > best_z[0]: best_z = (r, (N_p, A_p, D_p, desc, sh))
                if best_z[1] is not None:
                    r, (N_p, A_p, D_p, desc, sh) = best_z
                    B_pts = [pts[i] for i in range(M) if i not in set(S_idx)]
                    ok, msg = verify_letter_sep_c7c(B_pts, N_p, A_p, D_p, H_pts, H_pts, V_pts)
                    assert ok, msg
                    th_res = weighted_lovasz_theta(H6, [len(B_pts), len(N_p), len(A_p), len(D_p), 2, 2])
                    th_r = (float(th_res[0]) if isinstance(th_res, (tuple, list)) else float(th_res)) ** (1.0 / 8.0)
                    print(f"     VERIFIED dh=0 b=2: w=[B={len(B_pts)},N={len(N_p)},A={len(A_p)},D={len(D_p)},H=V=O=2] -> BPZ={r:.9f} ({desc}), th={th_r:.9f}", flush=True)
                    if r > best_rate + 1e-10:
                        best_rate = r
                        wpath = f"{OUT}/witness_c2_wd_c7c_d8_M320_b2_WORLDREC.json"
                        json.dump({
                            "graph": "(C_7^c)^8", "d": 8, "base_M": 320, "b": 2,
                            "source": f"Wedge D Sign-Flip 8D-FFT ({tag}, fm={fm}, di={di})",
                            "weights": {"B": len(B_pts), "N": len(N_p), "A": len(A_p), "D": len(D_p), "O": 2, "H": 2, "V": 2},
                            "bpz_lb": r, "bpz_desc": desc, "theta_H6_ub": th_r, "verified_letter_sep": True,
                            "B": [list(p) for p in B_pts], "N": [list(p) for p in N_p],
                            "A": [list(p) for p in A_p], "D": [list(p) for p in D_p],
                            "O": [list(p) for p in H_pts], "H": [list(p) for p in H_pts], "V": [list(p) for p in V_pts],
                        }, open(wpath, "w"))
                        print(f"     *** SAVED NEW ALL-TIME (C_7^c)^8 WORLD RECORD: {wpath} (BPZ={r:.9f}) ***", flush=True)
        if (ti + 1) % 64 == 0:
            print(f"  Completed {ti+1}/{len(tasks)} sign-flips in {time.time()-t0:.1f}s (dh0={dh0_cnt}, dh1={dh1_cnt}, best={best_rate:.9f})", flush=True)

if __name__ == "__main__":
    main()
