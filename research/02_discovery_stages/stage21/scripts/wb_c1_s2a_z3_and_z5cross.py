#!/usr/bin/env python3
"""Stage 21 Cycle 1 — Wedge B Strike 2A (Part 6 — PURE PRIMAL Wave-27 Strikes on C_7^5!):
1. TRUE Two-Sided I_W-Split CP-SAT at k <= 3 (dh = 0, 1) on (g(ref367), ref367) for ALL 4 twists
   g in {320, 351, 416, 447} (tests simultaneous 2-sided k<=3 swaps off I_W = T5(ref367), strictly
   stronger than Wall 33C's 1-sided fixed-I0 test!).
2. Cross-crystal Two-Sided I_W-Split across ALL distinct Z_5-invariant 367-crystals (ref367 + new Z_5 hits!).
3. Unique Order-3 subgroup Z_3 = <(0,1,2)> <= B_5 (|N_{B_5}(Z_3)| = 96, 32 normalizer cosets!):
   Run C++ Metropolis SA on Q_{Z_3}^{ind} hunting >=367 / >=368 Z_3-crystals + normalizer S_1 amplification!
"""
import json, os, subprocess, sys, time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c1_s2a_b5_subgroup_census import (
    B5_ELEMS, B5_IDX, MUL_TAB, INV_TAB, ALL_PTS, P7, OFFS5, NV5,
    enc5, dec5, gen_closure, build_orbit_graph, load_baseR5, b5_apply_pt, find_affine_stabilizer
)
from wb_c1_s2a_equivariant_wave27 import (
    verify_realisation_5d, partition_X, eval_realisation_bpz
)
from wb_c1_s2a_z5_s1_amplification import get_s1_cloud
from wb_c1_s2a_z5_twosided_eval import run_twosided_iw_split

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"
TMP_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/.tmp_work"
os.makedirs(TMP_DIR, exist_ok=True)
W26_LB = 3.258840066218353

def main():
    t0 = time.time()
    gen5 = B5_IDX[((1, 2, 3, 4, 0), 0)]
    Z5 = gen_closure([gen5])
    _, _, _, X05, XH5, XV5 = load_baseR5()
    baseX_raw = X05 + XH5 + XV5
    c_baseX, st_baseX = find_affine_stabilizer(baseX_raw)
    baseX_centered = [tuple((p[j] - c_baseX[j]) % 7 for j in range(5)) for p in baseX_raw]
    st_lin = sorted(gi for gi, _ in st_baseX)
    conj_h = next(h for h in range(3840) if sorted(int(MUL_TAB[MUL_TAB[h, g], INV_TAB[h]]) for g in st_lin) == list(Z5))
    baseX_z5 = [b5_apply_pt(B5_ELEMS[conj_h], p) for p in baseX_centered]

    results = {"twosided_k3_ref367": [], "z3_sa": {}}

    # 1. TRUE Two-Sided I_W-Split at kmax = 3 on (g(ref367), ref367) for g in {416, 447, 320, 351}!
    print("=== 1. TRUE TWO-SIDED I_W-SPLIT AT k <= 3 ON (g(ref367), ref367) ===", flush=True)
    for gi in [416, 447, 320, 351]:
        gX = [b5_apply_pt(B5_ELEMS[gi], p) for p in baseX_z5]
        for dh_lim, tlim in [(0, 45.0), (1, 30.0)]:
            t1 = time.time()
            b, info = run_twosided_iw_split(gX, baseX_z5, kmax=3, dh_lim=dh_lim, tlim=tlim)
            el = time.time() - t1
            rec = {"twist": gi, "kmax": 3, "dh_lim": dh_lim, "b": b, "sec": round(el, 2)}
            if info:
                B_p, H_p, V_p, sn = info
                N_p, A_p, D_p, DH_p = partition_X(baseX_z5, H_p, V_p)
                verify_realisation_5d(B_p, H_p, V_p, N_p, A_p, D_p)
                s2a, bpz = eval_realisation_bpz(len(B_p), len(N_p), len(A_p), len(D_p), len(H_p), len(V_p))
                w = [len(B_p), len(N_p), len(A_p), len(D_p), 0, len(H_p), len(V_p)]
                rec.update({"status": sn, "dh_actual": len(DH_p), "w": w, "s2a": s2a, "bpz": round(bpz, 9)})
                print(f"  [twist={gi} k<=3 dh<={dh_lim}] {sn} b={b} dh={len(DH_p)} w={w} s2a={s2a} bpz={bpz:.9f} ({el:.1f}s)", flush=True)
                if bpz > W26_LB or (len(DH_p) == 0 and b >= 9) or s2a > 134753:
                    print(f"  !!! PRIMAL WAVE 27 / d=10 BREAKTHROUGH: twist={gi} b={b} dh={len(DH_p)} s2a={s2a} bpz={bpz:.9f} !!!", flush=True)
                    with open(f"{OUT_DIR}/witness_wb_c1_twosided_k3_g{gi}_b{b}_dh{len(DH_p)}.json", "w") as f:
                        json.dump({"meta": rec, "B": [list(p) for p in B_p], "H": [list(p) for p in H_p],
                                   "V": [list(p) for p in V_p], "N": [list(p) for p in N_p],
                                   "A": [list(p) for p in A_p], "D": [list(p) for p in D_p]}, f)
            else:
                print(f"  [twist={gi} k<=3 dh<={dh_lim}] NO_SOL ({el:.1f}s)", flush=True)
            results["twosided_k3_ref367"].append(rec)

    # 2. Unique Order-3 subgroup Z_3 = <(1,2,0,3,4)> <= B_5 (|N_{B_5}(Z_3)| = 96, 32 normalizer cosets!)
    print("\n=== 2. UNIQUE ORDER-3 SUBGROUP Z_3 = <(1,2,0,3,4)> (|N(Z_3)| = 96) ===", flush=True)
    gen3 = B5_IDX[((1, 2, 0, 3, 4), 0)]
    Z3 = gen_closure([gen3])
    assert len(Z3) == 3
    ind_orbs3, weights3, adj3 = build_orbit_graph(Z3)
    n3 = len(ind_orbs3)
    w_hist3 = {}
    for w in weights3: w_hist3[w] = w_hist3.get(w, 0) + 1
    edges3 = [(u, v) for u in range(n3) for v in adj3[u] if u < v]
    print(f"  Q_{{Z_3}}^ind: n={n3} orbs, w_hist={w_hist3}, edges={len(edges3)}", flush=True)

    gpath = f"{TMP_DIR}/qz3.txt"
    opath = f"{TMP_DIR}/qz3_out.txt"
    bpath = f"{TMP_DIR}/z3_forge"
    with open(gpath, "w") as f:
        f.write(f"{n3} {len(edges3)}\n")
        f.write(" ".join(str(w) for w in weights3) + "\n")
        for u, v in edges3: f.write(f"{u} {v}\n")
    env = os.environ.copy(); env["TMPDIR"] = TMP_DIR
    subprocess.run(["g++", "-O3", "-march=native", "-pthread",
                    "/home/callard/shannon/research/02_discovery_stages/stage21/scripts/wb_c1_s2a_z5_cpp_forge.cpp",
                    "-o", bpath], check=True, env=env)
    try:
        # 12 threads x 15 restarts x 1,000,000 steps = 180M steps (~30s!)
        subprocess.run([bpath, gpath, opath, "367", "12", "1000000", "15"], check=True)
        with open(opath) as f:
            hdr = f.readline().split()
            best_M3 = int(hdr[0]); n_hits3 = int(hdr[1])
            sols3 = [list(map(int, line.split())) for line in f]
    finally:
        for p_rm in (bpath, gpath, opath):
            if os.path.exists(p_rm): os.remove(p_rm)

    print(f"  [Z_3 SA Forge] Best M={best_M3}, hits >= 367: {n_hits3}", flush=True)
    results["z3_sa"] = {"n_orbs": n3, "w_hist": w_hist3, "best_M": best_M3, "n_hits_ge_367": n_hits3}
    if sols3:
        for si, parts in enumerate(sols3[:5]):
            pts = [dec5(v) for u in parts[2:] for v in ind_orbs3[u]]
            s1 = get_s1_cloud(pts)
            _, stX = find_affine_stabilizer(pts)
            stab_s1 = len(find_affine_stabilizer(s1)[1]) if (len(s1) > 0 and len(s1) % 7 != 0) else -1
            print(f"    [Z_3 Hit #{si}] M={len(pts)}, |Stab(X)|={len(stX)}, |S1|={len(s1)}, |Stab(S1)|={stab_s1}", flush=True)
            with open(f"{OUT_DIR}/witness_wb_c1_Z3_hit{si}_M{len(pts)}.json", "w") as f:
                json.dump({"M": len(pts), "stab_X": len(stX), "s1_len": len(s1), "stab_S1": stab_s1, "points": [list(p) for p in pts]}, f)

    with open(f"{OUT_DIR}/wb_c1_s2a_z3_and_k3_twosided.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"[DONE 2A-Part6] Elapsed {time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
