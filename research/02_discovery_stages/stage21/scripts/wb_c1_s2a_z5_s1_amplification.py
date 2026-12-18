#!/usr/bin/env python3
"""Stage 21 Cycle 1 — Wedge B Strike 2A (Part 3 — TRUE baseR5 Mechanism!):
Our exact calibration (#task-169 + Stage 5 Track 1A) revealed that:
  - baseR5's X (= ref367) has |Stab(X)| = 5 (unique cyclic Z_5 <= S_5, NOT 40!),
  - while its 1-tight cloud S_1(X) has |Stab(S_1(X))| = 40 = |N_{B_5}(Z_5)| (8-fold amplification!).
  - Furthermore, 367 = 2 + 73*5 (and 368 = 3 + 73*5!), so Q_{Z_5}^{ind} has only ~3,297 orbits!

This script attacks Q_{Z_5}^{ind} directly (plus |K|=10 and |K|=6 classes):
  1. Exact CP-SAT test for a Z_5-invariant 368-set (3 diagonal + 73 size-5 orbits)!
  2. Harvest up to 20 DISTINCT (Hamming-separated / non-isomorphic to ref367) Z_5-invariant
     367-crystals X on Q_{Z_5}^{ind} (both diag={0,2} and diag={0,3} classes!).
  3. For EVERY harvested Z_5-invariant 367-crystal X (and ref367 calibration):
     - Measure exact |Stab(X)|, |S_1(X)|, |Stab(S_1(X))| (symmetry amplification ratio!),
     - Test ALL 7 normalizer twists g(X) (g in N_{B_5}(Z_5) \ Z_5, order 40!) for:
       (a) shared S_1(g(X)) cap S_1(X) count,
       (b) exact Method B CP-SAT (k <= 3, dh = 0, 1) targeting b >= 9, dh = 0 (or BPZ > Wave 26)!
"""
import itertools, json, os, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from c1_partgadget_b1_to_8 import eval_bpz_tower
sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c1_s2a_b5_subgroup_census import (
    B5_ELEMS, B5_IDX, MUL_TAB, INV_TAB, ALL_PTS, P7, OFFS5, NV5,
    enc5, dec5, gen_closure, build_orbit_graph, load_baseR5, b5_apply_pt, find_affine_stabilizer
)
from wb_c1_s2a_equivariant_wave27 import (
    verify_realisation_5d, partition_X, eval_realisation_bpz
)

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"
W26_LB = 3.258840066218353

def run_method_b(I_pts, X_pts, kmax=3, dh_lim=0, tlim=10.0):
    """Exact collective-port Method B CP-SAT on (I_pts, X_pts):
    Fix I = I_pts (367v) and X = X_pts (367v), find max b = |H| = |V| over all k<=kmax tight
    externals of I such that I' = (I \ H) u V is a 367-IS and |X cap N[H] cap N[V]| <= dh_lim!"""
    imap = {enc5(p): i for i, p in enumerate(I_pts)}
    occ = np.zeros(NV5, dtype=np.int16)
    bl = [[] for _ in range(NV5)]
    for i, p in enumerate(I_pts):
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

    # Hits from X_pts to I and cands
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
    y = [m.NewBoolVar(f"y{i}") for i in range(len(I_pts))]
    z = [m.NewBoolVar(f"z{c}") for c in range(nc)]
    for ci in range(nc):
        for si in blockers[ci]:
            m.Add(z[ci] <= y[si])
    for clq in cliques:
        m.Add(sum(z[c] for c in clq) <= 1)
    m.Add(sum(z) == sum(y))

    dh_vs = []
    for xi in range(len(X_pts)):
        if xhI[xi] and xhC[xi]:
            hh = m.NewBoolVar(f"h{xi}")
            vh = m.NewBoolVar(f"v{xi}")
            for ii in xhI[xi]: m.Add(y[ii] <= hh)
            for ci in xhC[xi]: m.Add(z[ci] <= vh)
            if dh_lim == 0:
                m.Add(hh + vh <= 1)
            else:
                dv = m.NewBoolVar(f"dh{xi}")
                m.Add(hh + vh <= 1 + dv)
                dh_vs.append(dv)
    if dh_lim > 0 and dh_vs:
        m.Add(sum(dh_vs) <= dh_lim)
    m.Maximize(sum(z))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tlim
    s.parameters.num_search_workers = 8
    st = s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        b = int(round(s.ObjectiveValue()))
        H_pts = [I_pts[i] for i in range(len(I_pts)) if s.Value(y[i]) == 1]
        B_pts = [I_pts[i] for i in range(len(I_pts)) if s.Value(y[i]) == 0]
        V_pts = [dec5(cands[c]) for c in range(nc) if s.Value(z[c]) == 1]
        return b, (B_pts, H_pts, V_pts, s.StatusName(st))
    return 0, None

def get_s1_cloud(pts):
    """Return list of all 1-tight external vertices of pts in C_7^5."""
    pset = set(enc5(p) for p in pts)
    occ = np.zeros(NV5, dtype=np.int16)
    for p in pts:
        nb = (np.asarray(p, dtype=np.int16)[None, :] + OFFS5) % 7
        occ[(nb.astype(np.int32) * P7[None, :]).sum(axis=1)] += 1
    return [dec5(int(v)) for v in np.nonzero(occ == 1)[0] if int(v) not in pset]

def main():
    t0 = time.time()
    # Construct the unique cyclic Z_5 = <(1,2,3,4,0)> <= B_5!
    gen5 = B5_IDX[((1, 2, 3, 4, 0), 0)]
    Z5 = gen_closure([gen5])
    assert len(Z5) == 5

    # Find full normalizer N_{B_5}(Z_5) (order 40!) and 7 non-trivial coset reps!
    Z5_arr = np.array(Z5, dtype=np.int32)
    conj = MUL_TAB[MUL_TAB[np.arange(3840)[:, None], np.array([gen5])[None, :]], INV_TAB[:, None]]
    norm40 = [int(g) for g in np.nonzero(np.isin(conj, Z5_arr).all(axis=1))[0]]
    assert len(norm40) == 40
    coset_reps = []
    seen = set(Z5)
    for g in norm40:
        if g not in seen:
            coset_reps.append(g)
            for h in Z5:
                seen.add(int(MUL_TAB[g, h]))
    assert len(coset_reps) == 7
    print(f"[Z_5] |Z_5|=5, |N_{{B_5}}(Z_5)|=40, {len(coset_reps)} non-trivial normalizer cosets.", flush=True)

    # Build Q_{Z_5}^{ind}
    ind_orbs, weights, adj = build_orbit_graph(Z5)
    n = len(ind_orbs)
    diag_orbs = [u for u in range(n) if weights[u] == 1]
    orbs5 = [u for u in range(n) if weights[u] == 5]
    print(f"[Q_{{Z_5}}^ind] Total internally-independent orbits: {n} ({len(diag_orbs)} diag weight-1, {len(orbs5)} weight-5) in {time.time()-t0:.2f}s", flush=True)

    # Build greedy clique cover of Q_{Z_5}^{ind} ONCE (reused for 368 test and multi-crystal harvest!)
    t1 = time.time()
    uncov = set((u, v) for u in range(n) for v in adj[u] if u < v)
    cliques = []
    for u in sorted(range(n), key=lambda z: -len(adj[z])):
        nbs = [v for v in adj[u] if (min(u, v), max(u, v)) in uncov]
        while nbs:
            v0 = max(nbs, key=lambda v: len(adj[v]))
            clq = [u, v0]
            pool = adj[u] & adj[v0]
            while pool:
                nxt = max(pool, key=lambda w: len(adj[w] & pool))
                clq.append(nxt); pool = pool & adj[nxt]
            cliques.append(clq)
            for a in range(len(clq)):
                for b in range(a + 1, len(clq)):
                    uncov.discard((min(clq[a], clq[b]), max(clq[a], clq[b])))
            nbs = [v for v in nbs if (min(u, v), max(u, v)) in uncov]
    print(f"[Q_{{Z_5}}^ind] Built {len(cliques)} greedy cliques in {time.time()-t1:.2f}s", flush=True)

    # Map diagonal vertices (a,a,a,a,a) -> orbit index
    diag_map = {dec5(ind_orbs[u][0])[0]: u for u in diag_orbs}
    # Check baseR5_X in this frame (re-centered to (0,0,0,0,0)!)
    _, _, _, X05, XH5, XV5 = load_baseR5()
    baseX_raw = X05 + XH5 + XV5
    c_baseX, st_baseX = find_affine_stabilizer(baseX_raw)
    baseX_centered = [tuple((p[j] - c_baseX[j]) % 7 for j in range(5)) for p in baseX_raw]
    # Verify baseX_centered is Z_5-invariant (Wait: check which conjugate of Z_5 stabilizes baseX!)
    st_lin = sorted(gi for gi, _ in st_baseX)
    print(f"[baseR5_X] Centered at {c_baseX}, |Stab|={len(st_lin)}, lin_stab={st_lin}, Z_5={list(Z5)}", flush=True)
    # Find conjugation h in B_5 mapping st_lin -> Z_5
    conj_h = None
    for h in range(3840):
        mapped = sorted(int(MUL_TAB[MUL_TAB[h, g], INV_TAB[h]]) for g in st_lin)
        if mapped == list(Z5):
            conj_h = h; break
    assert conj_h is not None
    baseX_z5 = [b5_apply_pt(B5_ELEMS[conj_h], p) for p in baseX_centered]
    baseX_enc = set(enc5(p) for p in baseX_z5)
    baseX_orbs = [u for u in range(n) if ind_orbs[u][0] in baseX_enc]
    assert sum(weights[u] for u in baseX_orbs) == 367
    baseX_diag = [dec5(ind_orbs[u][0])[0] for u in baseX_orbs if weights[u] == 1]
    print(f"[baseR5_X] Mapped into canonical Z_5 frame: {len(baseX_orbs)} orbits, diag={baseX_diag}, |S1|={len(get_s1_cloud(baseX_z5))}", flush=True)

    # First check ALL 7 normalizer twists of ref367 itself (calibration!)
    print("\n=== CALIBRATION: ref367 (= baseR5_X) under all 7 normalizer twists g in N(Z_5)\\Z_5 ===", flush=True)
    s1_ref = set(get_s1_cloud(baseX_z5))
    for gi in coset_reps:
        gX = [b5_apply_pt(B5_ELEMS[gi], p) for p in baseX_z5]
        s1_g = set(get_s1_cloud(gX))
        sh_s1 = len(s1_ref & s1_g)
        ov = len(set(baseX_z5) & set(gX))
        b0, info0 = run_method_b(gX, baseX_z5, kmax=2, dh_lim=0, tlim=5.0)
        print(f"  twist g={gi:4d} {B5_ELEMS[gi]}: |gX cap X|={ov:3d}, |S1 cap S1|={sh_s1:2d}/{len(s1_ref)}, MethodB(k<=2,dh=0) b={b0}", flush=True)

    # TEST 1: Does a Z_5-invariant 368-set exist? (WLOG diag = {0, 2, 4} + 73 size-5 orbits!)
    print("\n=== TEST 1: Z_5-INVARIANT 368-SET (diag={0,2,4} + 73 weight-5 orbits) ===", flush=True)
    m368 = cp_model.CpModel()
    x = [m368.NewBoolVar(f"o{u}") for u in range(n)]
    for clq in cliques:
        m368.Add(sum(x[u] for u in clq) <= 1)
    # Fix diag = {0, 2, 4} (unique up to D_7 on C_7!)
    for a in range(7):
        m368.Add(x[diag_map[a]] == (1 if a in (0, 2, 4) else 0))
    m368.Add(sum(x[u] for u in orbs5) >= 73)
    m368.Maximize(sum(x[u] for u in orbs5))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 60.0
    s.parameters.num_search_workers = 8
    t2 = time.time()
    st368 = s.Solve(m368)
    print(f"[Z_5 368-test] Status={s.StatusName(st368)} in {time.time()-t2:.2f}s", flush=True)
    if st368 in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        pts368 = [dec5(v) for u in range(n) if s.Value(x[u]) == 1 for v in ind_orbs[u]]
        print(f"!!! MASSIVE WORLD BREAKTHROUGH: Z_5-INVARIANT M={len(pts368)} SET IN C_7^5 FOUND !!!", flush=True)
        with open(f"{OUT_DIR}/witness_wb_c1_c7_5_M{len(pts368)}_Z5.json", "w") as f:
            json.dump({"M": len(pts368), "points": [list(p) for p in pts368]}, f)

    # TEST 2: Harvest DISTINCT Z_5-invariant 367-crystals across BOTH diag types {0, 2} and {0, 3}!
    # For each crystal X: exclude all 8 normalizer images g(X) from future solutions via Hamming cut >= 10 orbits!
    print("\n=== TEST 2: HARVEST DISTINCT Z_5-INVARIANT 367-CRYSTALS & NORMALIZER S_1-AMPLIFICATION ===", flush=True)
    # Precompute normalizer action on orbit indices 0..n-1
    v_to_orb = {}
    for u, orb in enumerate(ind_orbs):
        for v in orb: v_to_orb[v] = u
    norm_orb_maps = []
    for gi in [0] + coset_reps:
        g = B5_ELEMS[gi]
        mp = [v_to_orb[enc5(b5_apply_pt(g, dec5(ind_orbs[u][0])))] for u in range(n)]
        norm_orb_maps.append(mp)

    harvested = []
    # Seed exclusion with ref367 and all its normalizer images (plus Z_7 diag shifts? Fixing diag={0,2} or {0,3} fixes shift!)
    for diag_pair in [(0, 2), (0, 3)]:
        print(f"\n--- Harvesting diag={diag_pair} (need 73 weight-5 orbits -> 367) ---", flush=True)
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"o{u}") for u in range(n)]
        for clq in cliques:
            m.Add(sum(x[u] for u in clq) <= 1)
        for a in range(7):
            m.Add(x[diag_map[a]] == (1 if a in diag_pair else 0))
        m.Add(sum(x[u] for u in orbs5) == 73)

        # Exclude ref367's orbit images if diag matches!
        def add_exclude(orb_list):
            for mp in norm_orb_maps:
                img = [mp[u] for u in orb_list if weights[mp[u]] == 5]
                # Require differing in at least 4 weight-5 orbits (20 vertices!) to force genuinely new basins
                m.Add(sum(x[u] for u in img) <= 69)

        # Try up to 12 diverse crystals per diag_pair!
        for trial in range(12):
            s = cp_model.CpSolver()
            s.parameters.max_time_in_seconds = 35.0
            s.parameters.num_search_workers = 8
            s.parameters.random_seed = 100 + trial * 17
            t3 = time.time()
            st = s.Solve(m)
            sname = s.StatusName(st)
            if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                print(f"  [diag={diag_pair} trial={trial}] {sname} in {time.time()-t3:.2f}s -> stopping this diag class.", flush=True)
                break
            chosen = [u for u in range(n) if s.Value(x[u]) == 1]
            pts = [dec5(v) for u in chosen for v in ind_orbs[u]]
            assert len(pts) == 367
            s1 = get_s1_cloud(pts)
            s1_set = set(s1)
            # Check exact stabilizer of X and of S_1(X)!
            _, stX = find_affine_stabilizer(pts)
            stab_s1_sz = len(find_affine_stabilizer(s1)[1]) if (len(s1) > 0 and len(s1) % 7 != 0) else -1
            # Test ALL 7 normalizer twists!
            best_b0 = 0; best_tw = None; best_s1_ov = 0; best_bpz = 0.0; best_s2a = 0
            for gi in coset_reps:
                gX = [b5_apply_pt(B5_ELEMS[gi], p) for p in pts]
                s1_g = set(get_s1_cloud(gX))
                sh_s1 = len(s1_set & s1_g)
                if sh_s1 > best_s1_ov: best_s1_ov = sh_s1
                # Run fast exact Method B (k<=2 first, then k<=3 if promising!)
                b0, info0 = run_method_b(gX, pts, kmax=2, dh_lim=0, tlim=4.0)
                if b0 >= 7:
                    b0_k3, info3 = run_method_b(gX, pts, kmax=3, dh_lim=0, tlim=10.0)
                    if b0_k3 > b0:
                        b0, info0 = b0_k3, info3
                if b0 > best_b0:
                    best_b0 = b0; best_tw = gi
                    if info0 is not None:
                        B_p, H_p, V_p, _ = info0
                        N_p, A_p, D_p, DH_p = partition_X(pts, H_p, V_p)
                        assert len(DH_p) == 0
                        s2a, bpz = eval_realisation_bpz(len(B_p), len(N_p), len(A_p), len(D_p), len(H_p), len(V_p))
                        best_s2a, best_bpz = s2a, bpz
                        if b0 >= 9 or bpz > W26_LB:
                            verify_realisation_5d(B_p, H_p, V_p, N_p, A_p, D_p)
                            print(f"    !!! WAVE 27 BREAKTHROUGH: diag={diag_pair} trial={trial} twist={gi} b={b0} s2a={s2a} bpz={bpz:.9f} !!!", flush=True)
                            with open(f"{OUT_DIR}/witness_wb_c1_Z5_WAVE27_b{b0}.json", "w") as f:
                                json.dump({
                                    "diag": list(diag_pair), "trial": trial, "twist": gi, "b": b0,
                                    "s2a": s2a, "bpz": bpz,
                                    "B": [list(p) for p in B_p], "H": [list(p) for p in H_p],
                                    "V": [list(p) for p in V_p], "N": [list(p) for p in N_p],
                                    "A": [list(p) for p in A_p], "D": [list(p) for p in D_p],
                                }, f)
            # Also check overlap with ref367 (is it a genuinely new Z_5-crystal?!)
            ov_ref = max(len(set(pts) & set(b5_apply_pt(B5_ELEMS[gi], p) for p in baseX_z5)) for gi in [0] + coset_reps)
            rec = {
                "diag": list(diag_pair), "trial": trial, "sec": round(time.time()-t3, 2),
                "stab_X": len(stX), "s1_len": len(s1), "stab_S1": stab_s1_sz,
                "max_shared_S1": best_s1_ov, "best_b_dh0": best_b0, "best_twist": best_tw,
                "best_s2a": best_s2a, "best_bpz": round(best_bpz, 9), "ov_ref367_N40": ov_ref,
            }
            harvested.append(rec)
            print(f"  [diag={diag_pair} #{trial:2d}] |Stab(X)|={len(stX):2d} |S1|={len(s1):2d} |Stab(S1)|={stab_s1_sz:2d} max_shS1={best_s1_ov:2d} best_b(dh=0)={best_b0} bpz={best_bpz:.7f} ov_ref={ov_ref}/367 ({rec['sec']}s)", flush=True)
            add_exclude(chosen)

    with open(f"{OUT_DIR}/wb_c1_s2a_z5_harvest.json", "w") as f:
        json.dump({"st368": s.StatusName(st368), "harvested": harvested}, f, indent=2)
    print(f"[DONE Z_5 Strike 2A] Harvested {len(harvested)} Z_5-invariant 367-crystals in {time.time()-t0:.1f}s!", flush=True)

if __name__ == "__main__":
    main()
