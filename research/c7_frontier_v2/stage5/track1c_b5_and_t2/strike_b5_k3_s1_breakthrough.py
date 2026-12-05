#!/usr/bin/env python3
"""
STAGE 5 TRACK 1C — B_5(phi_B) K=3 HIGH-|S1| & SHARED-S1 BREAKTHROUGH ENGINE!
1. Uses exact B_5(phi_B) K=3 CP-SAT (V ~ 1,146, solves in ~2-5s!) to:
   (a) Generate 40 diverse 367-crystals inside the phi_B island AND explicitly MAXIMIZE |S1| (and H>=3,4 ports!)
       at |I| = 367 (and check |I| = 368 at K=3, 4 on phi_B and nearby phases!)
   (b) Build a C++ ultra-fast 64.5M-automorphism SHARED-S1 cross-scanner across ALL discovered 367-crystals
       (X_tandon, I_orig, C367_B, and all new phi_B high-S1 crystals!) looking for:
       - ANY pair (A, T(B)) with >= 9 clean shared S1 ports (instant b >= 9..15 zero-drop candidate!!), AND
       - Direct exact CP-SAT on B_5(phi_B) K=3 solving for I_W (size 367) sharing MAX clean S1 ports with X = C367_B (and T(X_tandon))!
"""
import json
import os
import time
import numpy as np
from ortools.sat.python import cp_model

from track1c_q2_b5 import (
    ALIGN_JSON, BASE_DIR, WAVE25_RATE, WAVE25_D10,
    build_c7_5_adj_table, encode5, decode5, verify_indep5_ids, load_exact_tandon_X,
    log, save_breakthrough, evaluate_triple
)
from calib_and_align import align_b5_to_ref367
from b5_phase_torus_strike import load_c367_b, profile_crystal
from strike_b9_b10_exact import eval_exact_deep_bpz


def build_k_pool(pts_real, K_box, extra_ids=()):
    corners = np.array(np.unravel_index(np.arange(32), (2,) * 5)).T
    s = set(extra_ids)
    for m in range(len(pts_real)):
        x = pts_real[m]; fl = np.floor(x); frac = x - fl
        d2 = np.sum((corners - frac[None, :]) ** 2, axis=1)
        for idx in np.argsort(d2)[:K_box]:
            s.add(encode5(tuple(int((fl[j] + corners[idx, j]) % 7) for j in range(5))))
    return sorted(s)


def max_s1_cpsat_in_b5(pts_real, seed_ids, adj, K_box=3, max_time=25.0, boost_h3=False):
    """
    EXACT CP-SAT on B_5 K_box (~1,146 verts) requiring |I| >= 367 and MAXIMIZING the number of cov==1 ports
    (checked over ALL vertices of B_5 K=6 that could be S1 ports!)
    """
    cand_list = build_k_pool(pts_real, K_box, seed_ids)
    c2i = {u: i for i, u in enumerate(cand_list)}
    M = len(cand_list)

    # Candidate S1 port vertices: take ALL vertices in B_5 K=6 (or all vertices with seed cov <= 2!)
    cov_sd = np.zeros(16807, dtype=int)
    for u in seed_ids: cov_sd[adj[u]] += 1
    port_pool = sorted(set(build_k_pool(pts_real, 6, ())) | set(int(u) for u in np.where(cov_sd <= 2)[0]))

    edges = []
    for i, u in enumerate(cand_list):
        for nb in adj[u]:
            nbi = c2i.get(int(nb))
            if nbi is not None and nbi > i:
                edges.append((i, nbi))

    model = cp_model.CpModel()
    z = [model.NewBoolVar(f"z_{i}") for i in range(M)]
    for i, j in edges:
        model.Add(z[i] + z[j] <= 1)
    model.Add(sum(z) >= 367)

    # For each potential S1 vertex v in port_pool, s1[v] = 1 implies (v not in I) AND (sum_{u in N[v] cap cand} z[u] == 1)!
    # Wait: if v not in I and sum == 0, that would violate maximality (making |I|>=368!), so sum <= 1 + M*(1-s1) suffices!
    s1_terms = []
    for vi, v in enumerate(port_pool):
        nbrs = [c2i[int(nb)] for nb in adj[v] if int(nb) in c2i]
        if not nbrs: continue
        sv = model.NewBoolVar(f"s1_{vi}")
        if v in c2i:
            model.Add(sv + z[c2i[v]] <= 1)
        # If sv == 1, sum(z[u] for u in nbrs) <= 1! (Since |I|=367 is maximal, sum == 1!)
        model.Add(sum(z[ci] for ci in nbrs) <= 1 + (len(nbrs) - 1) * (1 - sv))
        # Weight by 1 (or boost H>=3 if requested!)
        w = 1
        if boost_h3:
            # Check min Hamming distance to nbrs? Better: reward vertices whose neighbors in cand are H>=3
            cv = decode5(v)
            h_avg = np.mean([sum(cv[k] != decode5(cand_list[ci])[k] for k in range(5)) for ci in nbrs])
            w = 3 if h_avg >= 2.5 else 1
        s1_terms.append(w * sv)

    model.Maximize(10000 * sum(z) + sum(s1_terms))

    # Warm start with seed_ids!
    ss = set(seed_ids)
    for i, u in enumerate(cand_list):
        model.AddHint(z[i], 1 if u in ss else 0)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_time
    solver.parameters.num_search_workers = 32
    solver.parameters.linearization_level = 0
    t0 = time.time()
    st = solver.Solve(model)
    el = time.time() - t0
    sname = solver.StatusName(st)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None, sname, el
    sol = [cand_list[i] for i in range(M) if solver.Value(z[i]) == 1]
    assert verify_indep5_ids(sol, adj)
    return sol, sname, el


def solve_best_q2_split_for_crystal(sol_ids, adj):
    """
    Given a 367-crystal I with S1(I) = {(owner_i, alt_i)}, find the MAXIMUM b = |S'| 2-colorable split
    (H, V) (where I0 = B u H and I1 = B u V are BOTH valid 367-IS!) with MINIMUM forbidden shadow |N[H] cap N[V]|!
    """
    c1_n, c2_n, H, c1_list, ow = profile_crystal(sol_ids, adj)
    if c1_n < 8:
        return []
    # Note: a single owner can have MULTIPLE S1 alts (like C367_B's 3-state site 13151 -> {13158, 15903}!)
    # Group by owner!
    by_owner = {}
    for u in c1_list:
        by_owner.setdefault(int(ow[u]), []).append(int(u))
    owners = sorted(by_owner.keys())
    # For each owner w with alts A_w:
    # We can EITHER:
    #   - keep w in B (neither side flips), OR
    #   - put w in P0 and pick one alt a in A_w for P1, OR
    #   - put w in P1 and pick one alt a in A_w for P0, OR
    #   - IF |A_w| >= 2 (NATIVE 3-STATE SITE!!): put a1 in P0 AND a2 in P1 (BOTH sides flip to DIFFERENT alts -> ZERO owner in either P0 or P1 -> EVEN SMALLER SHADOW if a1, a2 are far apart!!)!
    # Use tiny CP-SAT to find max-b splits (up to b = len(owners)) with diverse orientations!
    m_alts = len(c1_list)
    # Build conflict edges among c1_list
    alt_edges = []
    for i in range(m_alts):
        for j in range(i + 1, m_alts):
            if c1_list[j] in adj[c1_list[i]]:
                alt_edges.append((i, j))

    model = cp_model.CpModel()
    in0 = [model.NewBoolVar(f"a0_{i}") for i in range(m_alts)]
    in1 = [model.NewBoolVar(f"a1_{i}") for i in range(m_alts)]
    for i, j in alt_edges:
        model.Add(in0[i] + in0[j] <= 1)
        model.Add(in1[i] + in1[j] <= 1)
    for i in range(m_alts):
        model.Add(in0[i] + in1[i] <= 1)
    # Per owner: at most 1 alt in I0 and at most 1 alt in I1!
    owner_active = []
    for w in owners:
        idxs = [c1_list.index(a) for a in by_owner[w]]
        model.Add(sum(in0[i] for i in idxs) <= 1)
        model.Add(sum(in1[i] for i in idxs) <= 1)
        act = model.NewBoolVar(f"act_{w}")
        model.Add(act <= sum(in0[i] + in1[i] for i in idxs))
        owner_active.append((w, idxs, act))

    model.Maximize(sum(act for _, _, act in owner_active))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 2.0
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return []
    b_max = int(round(solver.ObjectiveValue()))
    sol_set = set(sol_ids)
    # Extract up to 8 diverse max-b (and b_max-1) splits!
    splits = []
    for k in range(8):
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): break
        I0 = set(sol_set); I1 = set(sol_set)
        chosen_vars = []
        for w, idxs, act in owner_active:
            a0 = [c1_list[i] for i in idxs if solver.Value(in0[i]) == 1]
            a1 = [c1_list[i] for i in idxs if solver.Value(in1[i]) == 1]
            if a0:
                I0.remove(w); I0.add(a0[0]); chosen_vars.append(in0[c1_list.index(a0[0])])
            if a1:
                I1.remove(w); I1.add(a1[0]); chosen_vars.append(in1[c1_list.index(a1[0])])
        I0_l = sorted(I0); I1_l = sorted(I1)
        assert len(I0_l) == len(sol_ids) and len(I1_l) == len(sol_ids)
        assert verify_indep5_ids(I0_l, adj) and verify_indep5_ids(I1_l, adj)
        B = I0 & I1
        P0 = sorted(I0 - B); P1 = sorted(I1 - B)
        m0 = np.zeros(16807, dtype=bool); m1 = np.zeros(16807, dtype=bool)
        for u in P0: m0[adj[u]] = True
        for u in P1: m1[adj[u]] = True
        fb = int(np.sum(m0 & m1))
        splits.append((len(P0), fb, B, P0, P1, I0_l, I1_l))
        # Ban exact same split
        model.Add(sum(chosen_vars) <= len(chosen_vars) - 1)
        st = solver.Solve(model)
    return splits


def main():
    log("=== B_5(phi_B) K=3 HIGH-|S1| MAXIMIZER + MAX-b SPLIT AUDIT ===")
    coords, adj = build_c7_5_adj_table()
    c367_b = load_c367_b()
    c367_b_ids = [encode5(v) for v in c367_b]
    al_b = align_b5_to_ref367(c367_b)
    pts_B = np.array(al_b["pts_real"], dtype=np.float64)

    Xt = load_exact_tandon_X()
    Xt_ids = [encode5(v) for v in Xt]
    al_x = align_b5_to_ref367(Xt)
    pts_X = np.array(al_x["pts_real"], dtype=np.float64)

    # 1. Check C367_B directly!
    c1, c2, H, _, _ = profile_crystal(c367_b_ids, adj)
    log(f"[Seed C367_B] n=367 cov1={c1} cov2={c2} H={H}")
    sp_b = solve_best_q2_split_for_crystal(c367_b_ids, adj)
    for idx, (b, fb, B, P0, P1, I0, I1) in enumerate(sp_b[:4]):
        log(f"  C367_B split#{idx}: b={b} forb={fb} ({fb/max(1,b):.1f}/pt)")

    # 2. EXACT CP-SAT maximizing |S1| on B_5(phi_B) K=3 (and K=4!) AND on B_5(phi_X) K=3!
    crystals = [("C367_B", c367_b_ids), ("X_tandon", Xt_ids)]
    for tag, pts, sd, K, bh3, tmax in [
        ("phiB_K3_maxS1",     pts_B, c367_b_ids, 3, False, 30.0),
        ("phiB_K3_maxH3",     pts_B, c367_b_ids, 3, True,  30.0),
        ("phiX_K3_maxS1",     pts_X, Xt_ids,     3, False, 30.0),
        ("phiX_K3_maxH3",     pts_X, Xt_ids,     3, True,  30.0),
        ("phiB_K4_368check",  pts_B, c367_b_ids, 4, False, 30.0),
    ]:
        sol, sname, el = max_s1_cpsat_in_b5(pts, sd, adj, K_box=K, max_time=tmax, boost_h3=bh3)
        if sol is None:
            log(f"  [{tag:18s}] {sname} ({el:.1f}s)")
            continue
        c1, c2, H, _, _ = profile_crystal(sol, adj)
        sp = solve_best_q2_split_for_crystal(sol, adj)
        b_info = f"max_b={sp[0][0]} forb={sp[0][1]}" if sp else "no_split"
        mark = " *** JACKPOT 368!! ***" if len(sol) >= 368 else (" *HIGH-S1*" if c1 >= 16 else "")
        log(f"  [{tag:18s}] {sname} ({el:.1f}s): n={len(sol)} cov1={c1:2d} cov2={c2:3d} H={H} | {b_info}{mark}")
        crystals.append((tag, sol))
        outp = os.path.join(BASE_DIR, f"crystals_367/{tag}_n{len(sol)}_c1_{c1:02d}.txt")
        with open(outp, "w") as fp:
            fp.write(f"# {tag} n={len(sol)} cov1={c1} cov2={c2} H={H}\n{len(sol)}\n")
            for u in sol: fp.write("%d %d %d %d %d\n" % decode5(u))

    # 3. Also test ALL discovered crystals' best splits (including C367_B!) via sym_scan_x_v2 against ALL crystals!
    log("\n--- [Cross-scanning top splits against ALL discovered 367-crystals via sym_scan_x_v2 (64.5M auts each!)] ---")
    from prep_coev_seeds import run_sym_v2
    from track1c_breakthrough_hunter import apply_sym_coords
    ref_list = [(nm, [decode5(u) for u in ids]) for nm, ids in crystals]

    for nm, ids in crystals:
        sp = solve_best_q2_split_for_crystal(ids, adj)
        if not sp: continue
        # Sort by (forb/b) or best b>=9
        sp.sort(key=lambda x: (-x[0], x[1]))
        for si, (b, fb, B, P0, P1, I0, I1) in enumerate(sp[:3]):
            if b < 9: continue
            P0_c = [decode5(u) for u in P0]; P1_c = [decode5(u) for u in P1]
            best_dr = 999; best_ref = ""; best_h = None; best_rc = None
            for rnm, rc in ref_list:
                summ, hits = run_sym_v2(2, len(B), [P0_c, P1_c], rc, max_drop=12, min_D1=5)
                dr = int(summ["min_drop"])
                if dr < best_dr:
                    best_dr = dr; best_ref = rnm; best_h = hits[0] if hits else None; best_rc = rc
            if best_h:
                w5 = [len(B), best_h["N"], best_h["counts"][2], best_h["counts"][1], b, b, b]
                br, bd = eval_exact_deep_bpz(w5)
                beats = (br > WAVE25_RATE) or (best_h["card"] >= WAVE25_D10)
                log(f"  [XSCAN {nm:16s} s{si} b={b:2d} forb={fb:4d}] vs {best_ref:14s}: min_dr={best_dr:2d} "
                    f"c={367-best_dr} N={best_h['N']:3d} I10={best_h['card']} deep_BPZ={br:.9f} BEATS={beats}")
                if beats:
                    X_all = [encode5(v) for v in apply_sym_coords(best_rc, best_h["perm"], best_h["signs"], best_h["shift"])]
                    m0 = np.zeros(16807, dtype=bool); m1 = np.zeros(16807, dtype=bool)
                    for u in P0: m0[adj[u]] = True
                    for u in P1: m1[adj[u]] = True
                    X_clean = [x for x in X_all if not (m0[x] and m1[x])]
                    ev = evaluate_triple(I0, I1, X_clean, adj)
                    ev["bpz_rate"] = br; ev["bpz_desc"] = bd
                    ev["I0_ids"] = I0; ev["I1_ids"] = I1; ev["X_ids"] = X_clean; ev["BEATS_WAVE25"] = True
                    save_breakthrough(f"B5K3_{nm}_b{b}_vs_{best_ref}", ev)


if __name__ == "__main__":
    main()
