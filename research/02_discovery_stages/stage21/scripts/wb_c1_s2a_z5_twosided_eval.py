#!/usr/bin/env python3
"""Stage 21 Cycle 1 — Wedge B Strike 2A (Part 4 — C++ Q_{Z_5}^ind Harvest + TRUE Two-Sided I_W-Split!):
1. Exports Q_{Z_5}^{ind} (3,269 orbits) and runs our C++ multi-threaded bit-sliced (1,1)/(2,1) Tabu/SA
   forge (`wb_c1_s2a_z5_cpp_forge.cpp`, binary compiled inside `.tmp_work` and deleted immediately!).
2. Deduplicates ALL discovered Z_5-invariant >=367 crystals under N_{B_5}(Z_5) x Z_7 (diag shifts).
3. Runs the **TRUE TWO-SIDED I_W-SPLIT CP-SAT** (which recovers baseR5's EXACT b=8, dh=0 on
   (T5(ref367), ref367)!) across ALL harvested Z_5-crystals & all 7 normalizer twists g in N(Z_5)\\Z_5,
   directly hunting b >= 9, dh = 0 (or BPZ > Wave 26)!
"""
import json, os, subprocess, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c1_s2a_b5_subgroup_census import (
    B5_ELEMS, B5_IDX, MUL_TAB, INV_TAB, ALL_PTS, P7, OFFS5, NV5,
    enc5, dec5, gen_closure, build_orbit_graph, load_baseR5, b5_apply_pt, find_affine_stabilizer
)
from wb_c1_s2a_equivariant_wave27 import (
    verify_realisation_5d, partition_X, eval_realisation_bpz
)
from wb_c1_s2a_z5_s1_amplification import get_s1_cloud

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"
TMP_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/.tmp_work"
os.makedirs(TMP_DIR, exist_ok=True)
W26_LB = 3.258840066218353

def run_twosided_iw_split(IW_pts, X_pts, kmax=2, dh_lim=0, tlim=10.0):
    """TRUE TWO-SIDED I_W-SPLIT CP-SAT!
    Given two 367-crystals (I_W, X):
      Construct I_0 = (I_W \ H0) u V0 and I_1 = (I_W \ H1) u V1 (both 367-sets, using k<=kmax externals of I_W!)
      where H0, H1 subset I_W and V0, V1 subset ext(I_W) are DISJOINT swaps:
        H = I_0 \ I_1 = H1 u V0,   V = I_1 \ I_0 = H0 u V1,   B = I_W \ (H0 u H1)!
      (Note: forcing H0 cap H1 = empty and V0 cap V1 = empty is WLOG because any shared swap
       just changes the reference I_W!)
      Check: B u H = (I_W \ H0) u V0 = I_0 (size 367), B u V = (I_W \ H1) u V1 = I_1 (size 367),
      |H| = |H1| + |V0| = |H1| + |H0| = |H0| + |V1| = |V| = b!!
      And zero double-hit: X cap N[H] cap N[V] <= dh_lim!
    THIS EXACTLY RECOVERS baseR5 (b = 8, dh = 0) ON (T5(ref367), ref367)!
    """
    imap = {enc5(p): i for i, p in enumerate(IW_pts)}
    occ = np.zeros(NV5, dtype=np.int16)
    bl = [[] for _ in range(NV5)]
    for i, p in enumerate(IW_pts):
        nb = (np.asarray(p, dtype=np.int16)[None, :] + OFFS5) % 7
        for u in (nb.astype(np.int32) * P7[None, :]).sum(axis=1):
            ui = int(u)
            occ[ui] += 1
            if occ[ui] <= kmax + 1:
                bl[ui].append(i)
    cands = [int(v) for v in range(NV5) if (v not in imap) and 1 <= occ[v] <= kmax]
    nc = len(cands)
    if nc == 0:
        return 0, None
    cpos = {v: i for i, v in enumerate(cands)}
    blockers = [bl[v] for v in cands]

    # Conflict graph among cands -> greedy cliques
    c_adj = [set() for _ in range(nc)]
    for i, v in enumerate(cands):
        pt = ALL_PTS[v]
        nb = (pt[None, :] + OFFS5) % 7
        for u in (nb.astype(np.int32) * P7[None, :]).sum(axis=1):
            j = cpos.get(int(u))
            if j is not None and j > i:
                c_adj[i].add(j); c_adj[j].add(i)
    uncov = set((i, j) for i in range(nc) for j in c_adj[i] if i < j)
    cliques = []
    for u in sorted(range(nc), key=lambda z: -len(c_adj[z])):
        nbs = [v for v in c_adj[u] if (min(u, v), max(u, v)) in uncov]
        while nbs:
            v0 = max(nbs, key=lambda v: len(c_adj[v]))
            clq = [u, v0]
            pool = c_adj[u] & c_adj[v0]
            while pool:
                nxt = max(pool, key=lambda w: len(c_adj[w] & pool))
                clq.append(nxt); pool = pool & c_adj[nxt]
            cliques.append(clq)
            for a in range(len(clq)):
                for b in range(a + 1, len(clq)):
                    uncov.discard((min(clq[a], clq[b]), max(clq[a], clq[b])))
            nbs = [v for v in nbs if (min(u, v), max(u, v)) in uncov]

    # Hits from X_pts to IW and cands
    xhI = [[] for _ in range(len(X_pts))]
    xhC = [[] for _ in range(len(X_pts))]
    for xi, xp in enumerate(X_pts):
        nb = (np.asarray(xp, dtype=np.int16)[None, :] + OFFS5) % 7
        for u in (nb.astype(np.int32) * P7[None, :]).sum(axis=1):
            ui = int(u)
            ii = imap.get(ui)
            if ii is not None: xhI[xi].append(ii)
            ci = cpos.get(ui)
            if ci is not None: xhC[xi].append(ci)

    m = cp_model.CpModel()
    h0 = [m.NewBoolVar(f"h0_{i}") for i in range(len(IW_pts))]
    h1 = [m.NewBoolVar(f"h1_{i}") for i in range(len(IW_pts))]
    v0 = [m.NewBoolVar(f"v0_{c}") for c in range(nc)]
    v1 = [m.NewBoolVar(f"v1_{c}") for c in range(nc)]

    # ALLOW h0[i] and h1[i] to BOTH be 1 (double-replacement of I_W's S5 -> H and V, as in baseR5!!)!
    # Allow v0[c] and v1[c] to be disjoint (WLOG if both 1, that vertex belongs to B, not H/V)
    for c in range(nc):
        m.Add(v0[c] + v1[c] <= 1)
        for si in blockers[c]:
            m.Add(v0[c] <= h0[si])
            m.Add(v1[c] <= h1[si])
    for clq in cliques:
        m.Add(sum(v0[c] for c in clq) <= 1)
        m.Add(sum(v1[c] for c in clq) <= 1)

    m.Add(sum(v0) == sum(h0))
    m.Add(sum(v1) == sum(h1))

    # Exact symmetric difference ports:
    # For i in I_W: i in H = I_0 \ I_1 iff (h0[i]=0 AND h1[i]=1); i in V = I_1 \ I_0 iff (h0[i]=1 AND h1[i]=0).
    # For c in ext: c in H iff v0[c]=1; c in V iff v1[c]=1.
    iw_inH = [m.NewBoolVar(f"iwH_{i}") for i in range(len(IW_pts))]
    iw_inV = [m.NewBoolVar(f"iwV_{i}") for i in range(len(IW_pts))]
    for i in range(len(IW_pts)):
        # iw_inH[i] == (1 - h0[i]) * h1[i]
        m.Add(iw_inH[i] <= h1[i])
        m.Add(iw_inH[i] <= 1 - h0[i])
        m.Add(iw_inH[i] >= h1[i] - h0[i])
        # iw_inV[i] == h0[i] * (1 - h1[i])
        m.Add(iw_inV[i] <= h0[i])
        m.Add(iw_inV[i] <= 1 - h1[i])
        m.Add(iw_inV[i] >= h0[i] - h1[i])

    dh_vs = []
    for xi in range(len(X_pts)):
        if xhI[xi] or xhC[xi]:
            inH = m.NewBoolVar(f"inH_{xi}")
            inV = m.NewBoolVar(f"inV_{xi}")
            for ii in xhI[xi]:
                m.Add(iw_inH[ii] <= inH)
                m.Add(iw_inV[ii] <= inV)
            for ci in xhC[xi]:
                m.Add(v0[ci] <= inH)
                m.Add(v1[ci] <= inV)
            if dh_lim == 0:
                m.Add(inH + inV <= 1)
            else:
                dv = m.NewBoolVar(f"dh_{xi}")
                m.Add(inH + inV <= 1 + dv)
                dh_vs.append(dv)
    if dh_lim > 0 and dh_vs:
        m.Add(sum(dh_vs) <= dh_lim)

    # b = |H| = sum(iw_inH) + sum(v0) = |V|!
    b_expr = sum(iw_inH) + sum(v0)
    m.Maximize(b_expr)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tlim
    s.parameters.num_search_workers = 8
    st = s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        b = int(round(s.ObjectiveValue()))
        B_pts = [IW_pts[i] for i in range(len(IW_pts)) if s.Value(h0[i]) == 0 and s.Value(h1[i]) == 0]
        H_pts = ([IW_pts[i] for i in range(len(IW_pts)) if s.Value(iw_inH[i]) == 1] +
                 [dec5(cands[c]) for c in range(nc) if s.Value(v0[c]) == 1])
        V_pts = ([IW_pts[i] for i in range(len(IW_pts)) if s.Value(iw_inV[i]) == 1] +
                 [dec5(cands[c]) for c in range(nc) if s.Value(v1[c]) == 1])
        return b, (B_pts, H_pts, V_pts, s.StatusName(st))
    return 0, None

def main():
    t0 = time.time()
    gen5 = B5_IDX[((1, 2, 3, 4, 0), 0)]
    Z5 = gen_closure([gen5])
    Z5_arr = np.array(Z5, dtype=np.int32)
    conj = MUL_TAB[MUL_TAB[np.arange(3840)[:, None], np.array([gen5])[None, :]], INV_TAB[:, None]]
    norm40 = [int(g) for g in np.nonzero(np.isin(conj, Z5_arr).all(axis=1))[0]]
    coset_reps = []
    seen = set(Z5)
    for g in norm40:
        if g not in seen:
            coset_reps.append(g)
            for h in Z5: seen.add(int(MUL_TAB[g, h]))

    ind_orbs, weights, adj = build_orbit_graph(Z5)
    n = len(ind_orbs)

    # First verify CALIBRATION: two-sided I_W-split on (T5(ref367), ref367) MUST hit b = 8, dh = 0!
    _, _, _, X05, XH5, XV5 = load_baseR5()
    baseX_raw = X05 + XH5 + XV5
    c_baseX, st_baseX = find_affine_stabilizer(baseX_raw)
    baseX_centered = [tuple((p[j] - c_baseX[j]) % 7 for j in range(5)) for p in baseX_raw]
    st_lin = sorted(gi for gi, _ in st_baseX)
    conj_h = next(h for h in range(3840) if sorted(int(MUL_TAB[MUL_TAB[h, g], INV_TAB[h]]) for g in st_lin) == list(Z5))
    baseX_z5 = [b5_apply_pt(B5_ELEMS[conj_h], p) for p in baseX_centered]

    print("=== CALIBRATION: TRUE TWO-SIDED I_W-SPLIT ON (g(ref367), ref367) ===", flush=True)
    for gi in [320, 351, 416, 447]:
        gX = [b5_apply_pt(B5_ELEMS[gi], p) for p in baseX_z5]
        b, info = run_twosided_iw_split(gX, baseX_z5, kmax=2, dh_lim=0, tlim=10.0)
        if info:
            B_p, H_p, V_p, sn = info
            N_p, A_p, D_p, DH_p = partition_X(baseX_z5, H_p, V_p)
            verify_realisation_5d(B_p, H_p, V_p, N_p, A_p, D_p)
            s2a, bpz = eval_realisation_bpz(len(B_p), len(N_p), len(A_p), len(D_p), len(H_p), len(V_p))
            print(f"  Cal twist g={gi}: b={b} ({sn}), dh={len(DH_p)}, w=[{len(B_p)},{len(N_p)},{len(A_p)},{len(D_p)},0,{len(H_p)},{len(V_p)}], s2a={s2a}, bpz={bpz:.9f}", flush=True)

    # Export Q_{Z_5}^{ind} to TMP_DIR/qz5.txt + baseX_z5 seed to TMP_DIR/qz5_seed.txt and run C++ SA forge!
    gpath = f"{TMP_DIR}/qz5.txt"
    spath = f"{TMP_DIR}/qz5_seed.txt"
    opath = f"{TMP_DIR}/qz5_sols.txt"
    bpath = f"{TMP_DIR}/z5_forge"
    baseX_enc = set(enc5(p) for p in baseX_z5)
    seed_orbs = [u for u in range(n) if ind_orbs[u][0] in baseX_enc]
    assert sum(weights[u] for u in seed_orbs) == 367
    with open(spath, "w") as f:
        f.write(" ".join(str(u) for u in seed_orbs) + "\n")
    edges = [(u, v) for u in range(n) for v in adj[u] if u < v]
    with open(gpath, "w") as f:
        f.write(f"{n} {len(edges)}\n")
        f.write(" ".join(str(w) for w in weights) + "\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
    print(f"\n=== RUNNING C++ METROPOLIS SA + (2,1) FORGE ON Q_{{Z_5}}^ind ({n} orbs, {len(edges)} edges) ===", flush=True)
    env = os.environ.copy()
    env["TMPDIR"] = TMP_DIR
    subprocess.run(["g++", "-O3", "-march=native", "-pthread",
                    "/home/callard/shannon/research/02_discovery_stages/stage21/scripts/wb_c1_s2a_z5_cpp_forge.cpp",
                    "-o", bpath], check=True, env=env)
    try:
        # 16 threads x 35 restarts x 1,500,000 SA steps = 840M steps (~55-70s!)
        subprocess.run([bpath, gpath, opath, "367", "16", "1500000", "35", spath], check=True)
    finally:
        for p_rm in (bpath, gpath, spath):
            if os.path.exists(p_rm):
                os.remove(p_rm)

    # Parse all discovered >=367 solutions!
    raw_sols = []
    with open(opath) as f:
        header = f.readline().split()
        best_M = int(header[0]); n_raw = int(header[1])
        for line in f:
            parts = list(map(int, line.split()))
            raw_sols.append((parts[0], parts[2:]))
    os.remove(opath)
    print(f"[C++ Forge] Best M={best_M}, raw >=367 solutions={len(raw_sols)}", flush=True)

    # Deduplicate solutions under N_{B_5}(Z_5) (40) x diag-shifts (7) = 280 symmetries!
    def canon_z5_crystal(pts):
        best = None
        for dsh in range(7):
            sh = [tuple((p[j] + dsh) % 7 for j in range(5)) for p in pts]
            for gi in [0] + coset_reps:
                g = B5_ELEMS[gi]
                # Since set is Z_5-invariant, just apply coset rep!
                c = tuple(sorted(b5_apply_pt(g, p) for p in sh))
                if best is None or c < best:
                    best = c
        return best

    ref_can = canon_z5_crystal(baseX_z5)
    distinct = {}
    for M_val, orb_ids in raw_sols:
        pts = [dec5(v) for u in orb_ids for v in ind_orbs[u]]
        assert len(pts) == M_val
        if M_val >= 368:
            print(f"!!! MASSIVE BREAKTHROUGH: M={M_val} Z_5-INVARIANT SET IN C_7^5 !!!", flush=True)
            with open(f"{OUT_DIR}/witness_wb_c1_c7_5_M{M_val}_Z5.json", "w") as f:
                json.dump({"M": M_val, "points": [list(p) for p in pts]}, f)
        can = canon_z5_crystal(pts)
        if can not in distinct:
            distinct[can] = (M_val, pts)

    print(f"[Z_5 Census] Distinct N(Z_5)xZ_7 orbits of >=367 Z_5-crystals: {len(distinct)} (includes ref367: {ref_can in distinct})", flush=True)

    # Evaluate TRUE TWO-SIDED I_W-SPLIT on EVERY distinct crystal across ALL 7 normalizer twists!
    eval_recs = []
    for idx, (can, (M_val, pts)) in enumerate(sorted(distinct.items(), key=lambda kv: -kv[1][0])):
        is_ref = (can == ref_can)
        s1 = get_s1_cloud(pts)
        s1_set = set(s1)
        _, stX = find_affine_stabilizer(pts)
        stab_s1 = len(find_affine_stabilizer(s1)[1]) if (len(s1) > 0 and len(s1) % 7 != 0) else -1
        best_b = 0; best_tw = None; best_bpz = 0.0; best_s2a = 0; best_w = None; best_shs1 = 0
        for gi in coset_reps:
            gX = [b5_apply_pt(B5_ELEMS[gi], p) for p in pts]
            sh_s1 = len(s1_set & set(get_s1_cloud(gX)))
            if sh_s1 > best_shs1: best_shs1 = sh_s1
            if sh_s1 == 0 and idx >= 15:
                continue  # Still test top 15 fully!
            b, info = run_twosided_iw_split(gX, pts, kmax=2, dh_lim=0, tlim=6.0)
            if b >= 8:
                # Re-run with kmax=3 to check b >= 9!
                b3, info3 = run_twosided_iw_split(gX, pts, kmax=3, dh_lim=0, tlim=15.0)
                if b3 > b: b, info = b3, info3
            if b > best_b and info is not None:
                best_b = b; best_tw = gi
                B_p, H_p, V_p, sn = info
                N_p, A_p, D_p, DH_p = partition_X(pts, H_p, V_p)
                assert len(DH_p) == 0
                s2a, bpz = eval_realisation_bpz(len(B_p), len(N_p), len(A_p), len(D_p), len(H_p), len(V_p))
                best_s2a, best_bpz = s2a, bpz
                best_w = [len(B_p), len(N_p), len(A_p), len(D_p), 0, len(H_p), len(V_p)]
                if b >= 9 or bpz > W26_LB:
                    verify_realisation_5d(B_p, H_p, V_p, N_p, A_p, D_p)
                    print(f"  !!! WAVE 27 BREAKTHROUGH: crystal#{idx} twist={gi} b={b} w={best_w} s2a={s2a} bpz={bpz:.9f} !!!", flush=True)
                    with open(f"{OUT_DIR}/witness_wb_c1_Z5_WAVE27_c{idx}_b{b}.json", "w") as f:
                        json.dump({
                            "crystal_idx": idx, "twist": gi, "b": b, "w": best_w, "s2a": s2a, "bpz": bpz,
                            "B": [list(p) for p in B_p], "H": [list(p) for p in H_p],
                            "V": [list(p) for p in V_p], "N": [list(p) for p in N_p],
                            "A": [list(p) for p in A_p], "D": [list(p) for p in D_p],
                        }, f)
        rec = {
            "idx": idx, "M": M_val, "is_ref367": is_ref,
            "stab_X": len(stX), "s1_len": len(s1), "stab_S1": stab_s1,
            "max_shared_S1": best_shs1, "best_b_dh0": best_b, "best_twist": best_tw,
            "best_w": best_w, "best_s2a": best_s2a, "best_bpz": round(best_bpz, 9),
        }
        eval_recs.append(rec)
        print(f"  [Z5 #{idx:2d}{' REF' if is_ref else ' NEW'}] M={M_val} |StabX|={len(stX):2d} |S1|={len(s1):2d} |StabS1|={stab_s1:2d} max_shS1={best_shs1:2d} 2side_b={best_b} bpz={best_bpz:.7f}", flush=True)

    with open(f"{OUT_DIR}/wb_c1_s2a_z5_twosided_results.json", "w") as f:
        json.dump({"best_M": best_M, "n_raw": len(raw_sols), "n_distinct": len(distinct), "crystals": eval_recs}, f, indent=2)
    print(f"[DONE Z_5 C++ Forge + Two-Sided Split] Total time {time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
