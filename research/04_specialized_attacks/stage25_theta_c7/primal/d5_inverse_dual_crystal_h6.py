#!/usr/bin/env python3
"""
d5_inverse_dual_crystal_h6.py
THE INVERSE DUAL-CRYSTAL EXACT ZERO-HIT H_6 SOLVER FOR C_7^5!

Paradigm shift: Instead of choosing (I_1, I_2) first and struggling to avoid F_H6 with I_3,
fix TWO certified non-baseR5 M=367 crystals (I_1, I_3) (with rotated/incommensurate Bragg
orientations!), initialize I_2 := I_1 (hits = 0 trivially!), and evolve I_2 via exact
2-slice / 3-slice / 5D-ball CP-SAT windows with the EXACT ZERO-HIT H_6 CLAUSES:
    For every z in I_3:
      d_z + a_z <= 1
      d_z >= 1 - x_u   for all u in I_1 cap N[z] cap U   (u in H => z in D)
      a_z >= x_v       for all v in (U \ I_1) cap N[z]   (v in V => z in A)
Maximizing:
    1,000,000 * |I_2| + w_h * h - w_ad * (|A| + |D|)
EVERY SINGLE FEASIBLE SOLUTION AT EVERY SINGLE STEP HAS:
  |I_1| = |I_2| = |I_3| = 367,  hits = 0 (EXACT!),  N + A + D = 367 (EXACT!),
and directly optimizes the Exact Balanced-Swap H_6 / s2a / Multi-Pocket Venn V_r objective!
"""
import json
import multiprocessing as mp
import sys
import time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

from split_port_venn_extractor import (
    make_space,
    closed_nbrs_set,
    connected_swap_pockets,
    lovasz_theta_weighted,
    build_exact_venn_graph,
    evaluate_h6_baseline,
)

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import project_h6_s2a_concrete_lower_bound

D = 5
N, POW7, COORDS, OFFS, BITS5 = make_space(D)
SLICE_VERTS = [[np.where(COORDS[:, c] == r)[0].astype(np.int32) for r in range(7)] for c in range(D)]

def closed_nbrs(v):
    return (((COORDS[v] + OFFS) % 7) * POW7).sum(axis=1)

def verify_indep(vs):
    if len(set(vs)) != len(vs):
        return False
    arr = COORDS[vs]
    diff = np.abs(arr[:, None, :] - arr[None, :, :])
    dist = np.minimum(diff, 7 - diff)
    cl = np.all(dist <= 1, axis=2)
    np.fill_diagonal(cl, False)
    return not np.any(cl)

def verify_h6_zero_trust(B, N0, A, D0, H, V):
    """Independent zero-trust check of all 6 atoms and all 9 Letter.sep pairs in C_7^5!"""
    atoms = {"B": B, "N": N0, "A": A, "D": D0, "H": H, "V": V}
    for nm, vs in atoms.items():
        if not verify_indep(vs):
            return False, f"atom {nm} not independent"
    nbrs = {nm: closed_nbrs_set(vs, COORDS, OFFS, POW7) for nm, vs in atoms.items()}
    sep_pairs = [
        ("B", "H"), ("B", "V"),
        ("N", "A"), ("N", "D"), ("N", "H"), ("N", "V"),
        ("A", "D"), ("A", "H"), ("D", "V"),
    ]
    for u, v in sep_pairs:
        if len(atoms[u]) > 0 and np.any(nbrs[v][atoms[u]]):
            return False, f"sep({u},{v}) violated"
    return True, "CERTIFIED_H6_OK"

def build_cliques(U):
    m = len(U)
    c_coords = (COORDS[U][:, None, :] - BITS5[None, :, :]) % 7
    cube_ids = (c_coords * POW7[None, None, :]).sum(axis=2)
    cubes = {}
    for i in range(m):
        row = cube_ids[i]
        for b in range(32):
            cid = int(row[b])
            lst = cubes.get(cid)
            if lst is None:
                cubes[cid] = [i]
            else:
                lst.append(i)
    return {tuple(lst) for lst in cubes.values() if len(lst) >= 2}

def inverse_worker(args):
    wid, b1_idx, b3_idx, I1, I3, w_h, w_ad, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    M = len(I1)
    assert len(I3) == M
    I1_set = set(I1)
    in_I1 = np.zeros(N, dtype=np.bool_)
    in_I1[I1] = True

    # Precompute for each vertex u in 0..N-1 the list of z_idx in 0..M-1 (of I_3) with u in N[I_3[z_idx]]!
    # Wait: I_3 is an independent set, so every u in C_7^5 has VERY FEW z in I_3 cap N[u]!
    # Actually at most ~10 (typically 4-6)! Precompute in 5ms!
    z_of_u = [[] for _ in range(N)]
    for zi, z in enumerate(I3):
        for u in closed_nbrs(z):
            z_of_u[int(u)].append(zi)

    # Current I_2 starts at I_1 (h = 0, hits = 0!)
    I2 = list(I1)
    in_I2 = in_I1.copy()
    blk = np.zeros(N, dtype=np.int16)
    for v in I2:
        blk[closed_nbrs(v)] += 1

    def add_vs(vs):
        for v in vs:
            in_I2[v] = True
            I2.append(v)
            blk[closed_nbrs(v)] += 1

    def rem_vs(vs):
        vset = set(vs)
        for v in vs:
            in_I2[v] = False
            blk[closed_nbrs(v)] -= 1
        I2[:] = [u for u in I2 if u not in vset]

    def eval_state():
        s2 = set(I2)
        B = sorted(I1_set & s2)
        H = sorted(I1_set - s2)
        V = sorted(s2 - I1_set)
        if not H:
            return 0, [M, M, 0, 0, 0, 0], float(M), float(M) ** 0.2, 0.0, B, H, V
        nH = closed_nbrs_set(H, COORDS, OFFS, POW7)
        nV = closed_nbrs_set(V, COORDS, OFFS, POW7)
        hits = int(sum(1 for z in I3 if nH[z] and nV[z]))
        assert hits == 0, f"BUG: hits={hits} != 0!"
        N_s = [z for z in I3 if not nH[z] and not nV[z]]
        A_s = [z for z in I3 if nV[z] and not nH[z]]
        D_s = [z for z in I3 if nH[z] and not nV[z]]
        w6 = [len(B), len(N_s), len(A_s), len(D_s), len(H), len(V)]
        # Fast exact H_6 theta + s2a!
        B_p, pockets = connected_swap_pockets(I1, I2, COORDS)
        th_h6, _, _ = evaluate_h6_baseline(B_p, pockets, I3, COORDS, OFFS, POW7)
        r_h6 = th_h6 ** 0.2
        s2a_info = project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
        s2a_r = float(s2a_info["best_rate"])
        return len(H), w6, th_h6, r_h6, s2a_r, B, H, V

    best_th = float(M)
    best_s2a = float(M) ** 0.2
    best_I2 = list(I2)
    best_w6 = [M, M, 0, 0, 0, 0]
    best_score = 0
    iters = 0
    stag = 0
    opt_cnt = 0

    while time.time() - t0 < duration_sec:
        iters += 1
        r_m = rng.random()

        # Select window W to re-optimize I_2 inside (2-slice 60%, 5D ball 25%, 3-slice 15%)
        if r_m < 0.60:
            c = int(rng.integers(0, D))
            r0 = int(rng.integers(0, 7))
            win = np.concatenate([SLICE_VERTS[c][r0], SLICE_VERTS[c][(r0 + 1) % 7]])
            old_w = [int(v) for v in win if in_I2[v]]
            rem_vs(old_w)
            U = win[blk[win] == 0]
            tlim = 0.65
        elif r_m < 0.85:
            # 5D ball centered on a random vertex (or near existing H if h > 0!)
            if rng.random() < 0.5:
                c0 = COORDS[I1[int(rng.integers(0, M))]]
            else:
                c0 = COORDS[int(rng.integers(0, N))]
            s_arr = np.asarray(I2, dtype=np.int32)
            diff = np.abs(COORDS[s_arr] - c0[None, :])
            l1 = np.minimum(diff, 7 - diff).sum(axis=1) * 3 + np.minimum(diff, 7 - diff).max(axis=1) * 2
            k_drop = min(len(I2) - 1, int(rng.integers(32, 54)))
            idx_drop = np.argpartition(l1, k_drop)[:k_drop]
            old_w = [int(s_arr[i]) for i in idx_drop]
            rem_vs(old_w)
            U = np.where(blk == 0)[0].astype(np.int32)
            if len(U) > 540:
                ud = np.abs(COORDS[U] - c0[None, :])
                ul1 = np.minimum(ud, 7 - ud).sum(axis=1)
                U = U[np.argpartition(ul1, 540)[:540]]
                # Ensure old_w is always in U so current state is feasible!
                U = np.unique(np.concatenate([U, np.asarray(old_w, dtype=np.int32)]))
            tlim = 0.65
        else:
            c = int(rng.integers(0, D))
            r0 = int(rng.integers(0, 7))
            win = np.concatenate([SLICE_VERTS[c][(r0 + k) % 7] for k in range(3)])
            old_w = [int(v) for v in win if in_I2[v]]
            rem_vs(old_w)
            U = win[blk[win] == 0]
            tlim = 1.10

        m = len(U)
        k_old = len(old_w)
        if m == 0:
            add_vs(old_w)
            continue

        # Identify H_out and V_out (fixed outside U!)
        U_mask = np.zeros(N, dtype=np.bool_)
        U_mask[U] = True
        # Fixed I_2 vertices are currently those with in_I2 == True!
        H_out = [v for v in I1 if (not in_I2[v]) and (not U_mask[v])]
        V_out = [v for v in I2 if not in_I1[v]]

        # Which z in I_3 ALREADY conflict with H_out or V_out?
        hits_H_out = np.zeros(M, dtype=np.bool_)
        for h in H_out:
            for zi in z_of_u[h]:
                hits_H_out[zi] = True
        hits_V_out = np.zeros(M, dtype=np.bool_)
        for v in V_out:
            for zi in z_of_u[v]:
                hits_V_out[zi] = True

        # Group U variables by z_idx: H_vars[zi] and V_vars[zi]
        H_vars = {}
        V_vars = {}
        for i, u in enumerate(U):
            u_int = int(u)
            if in_I1[u_int]:
                for zi in z_of_u[u_int]:
                    H_vars.setdefault(zi, []).append(i)
            else:
                for zi in z_of_u[u_int]:
                    V_vars.setdefault(zi, []).append(i)

        clqs = build_cliques(U)
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in clqs:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else:
                model.AddAtMostOne([x[i] for i in clq])

        # Enforce exact zero-hit H_6 constraints for ALL active z in I_3!
        active_zs = set(H_vars.keys()) | set(V_vars.keys())
        ad_pen_terms = []
        for zi in active_zs:
            hv = H_vars.get(zi, [])
            vv = V_vars.get(zi, [])
            if hits_H_out[zi]:
                # Already in D -> forbid ALL V_vars!
                for i in vv:
                    model.Add(x[i] == 0)
            elif hits_V_out[zi]:
                # Already in A -> force ALL H_vars to stay in I_2!
                for i in hv:
                    model.Add(x[i] == 1)
            else:
                # Free z in N!
                if hv and vv:
                    dz = model.NewBoolVar(f"d{zi}")
                    az = model.NewBoolVar(f"a{zi}")
                    model.Add(dz + az <= 1)
                    for i in hv:
                        model.Add(x[i] + dz >= 1)  # x_i = 0 => dz = 1
                    for i in vv:
                        model.Add(az >= x[i])      # x_i = 1 => az = 1
                    ad_pen_terms.append(dz)
                    ad_pen_terms.append(az)
                elif hv:
                    dz = model.NewBoolVar(f"d{zi}")
                    for i in hv:
                        model.Add(x[i] + dz >= 1)
                    ad_pen_terms.append(dz)
                elif vv:
                    az = model.NewBoolVar(f"a{zi}")
                    for i in vv:
                        model.Add(az >= x[i])
                    ad_pen_terms.append(az)

        # Must preserve |I_2| >= M (i.e. sum(x) >= k_old)!
        model.Add(sum(x) >= k_old)

        # Hint current valid old_w!
        oset = set(old_w)
        for i, u in enumerate(U):
            model.AddHint(x[i], 1 if int(u) in oset else 0)

        # Objective: 1,000,000 * |I_2| + w_h * |V_in_U| - w_ad * (new |A| + |D|) + tiny noise
        # Note: since |I_2| = M is fixed, |V_in_U| = |H_in_U| + const, so rewarding x_v for v not in I_1
        # directly rewards h = |I_2 \ I_1|!
        obj_vars = list(x) + ad_pen_terms
        obj_coeffs = []
        for u in U:
            u_int = int(u)
            if in_I1[u_int]:
                obj_coeffs.append(1000000 - int(rng.integers(0, 6)))
            else:
                obj_coeffs.append(1000000 + int(w_h) + int(rng.integers(0, 6)))
        for _ in ad_pen_terms:
            obj_coeffs.append(-int(w_ad))
        model.Maximize(cp_model.LinearExpr.WeightedSum(obj_vars, obj_coeffs))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = float(tlim)
        solver.parameters.num_search_workers = 1
        solver.parameters.random_seed = int(rng.integers(1, 1000000))
        st = solver.Solve(model)

        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            if st == cp_model.OPTIMAL:
                opt_cnt += 1
            chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
            if len(chosen) >= k_old:
                add_vs(chosen)
                # Evaluate exact H_6!
                if len(I2) > M:
                    print(f"  🔥🔥🔥 BONUS DIRECT d=5 RECORD |I2|={len(I2)} ON W{wid:02d}!! 🔥🔥🔥", flush=True)
                    with open(f"/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_record_{len(I2)}_w{wid}.json", "w") as bf:
                        json.dump({"d": 5, "size": len(I2), "vertices": sorted(I2)}, bf)
                    # Keep working at new M? No, keep evaluating if == M
                    rem_vs(chosen)
                    add_vs(old_w)
                    continue
                h_now = len(set(I2) - I1_set)
                if h_now > 0:
                    h_c, w6, th_h6, r_h6, s2a_r, B, H, V = eval_state()
                    sc_now = w_h * h_c - w_ad * (w6[2] + w6[3])
                    if th_h6 > best_th + 1e-7 or s2a_r > best_s2a + 1e-8:
                        best_th = max(best_th, th_h6)
                        best_s2a = max(best_s2a, s2a_r)
                        best_I2 = sorted(I2)
                        best_w6 = list(w6)
                        stag = 0
                        el = time.time() - t0
                        flag = ""
                        if s2a_r > 3.258840066218353:
                            flag = " 🔥🔥🔥 WORLD RECORD BREAK (s2a > 3.2588400662)!! 🔥🔥🔥"
                        elif r_h6 > 3.260:
                            flag = " *** PIERCES 3.260!! ***"
                        elif r_h6 > 3.259317:
                            flag = " *** PIERCES baseR5 3.259317!! ***"
                        print(f"  [{el:5.1f}s] W{wid:02d}(b{b1_idx}/b{b3_idx} wh={w_h}/wad={w_ad}) "
                              f"w6={w6} | th={th_h6:.6f} (r={r_h6:.6f}) | s2a={s2a_r:.8f}{flag}", flush=True)
                    else:
                        stag += 1
                else:
                    stag += 1
            else:
                add_vs(old_w)
                stag += 1
        else:
            add_vs(old_w)
            stag += 1

        # If stuck at h=0 for 12 windows or plateaued for 25 windows, temporarily relax w_ad slightly or restart from best_I2
        if stag >= 25 and len(best_I2) == M:
            stag = 0
            # Reset to best_I2 or I1 to explore a fresh branch!
            if rng.random() < 0.35:
                rem_vs(list(I2))
                add_vs(list(I1))

    # Final verification & Venn evaluation on best_I2!
    h_c, w6, th_h6, r_h6, s2a_r, B, H, V = eval_state() if sorted(I2) == best_I2 else (0, best_w6, best_th, best_th**0.2, best_s2a, [], [], [])
    # Recompute strictly from best_I2!
    s2 = set(best_I2)
    B = sorted(I1_set & s2)
    H = sorted(I1_set - s2)
    V = sorted(s2 - I1_set)
    nH = closed_nbrs_set(H, COORDS, OFFS, POW7)
    nV = closed_nbrs_set(V, COORDS, OFFS, POW7)
    N_s = [z for z in I3 if not nH[z] and not nV[z]]
    A_s = [z for z in I3 if nV[z] and not nH[z]]
    D_s = [z for z in I3 if nH[z] and not nV[z]]
    ok, msg = verify_h6_zero_trust(B, N_s, A_s, D_s, H, V)
    assert ok, f"Worker {wid} H6 verification FAILED: {msg}"

    B_p, pockets = connected_swap_pockets(I1, best_I2, COORDS)
    th_h6, w6, hits = evaluate_h6_baseline(B_p, pockets, I3, COORDS, OFFS, POW7)
    assert hits == 0
    s2a_info = project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
    n_g, names, edges, weights, atoms = build_exact_venn_graph(B_p, pockets, I3, COORDS, OFFS, POW7, merge_cap=16) if pockets else (1, ["B"], [], [M], [("B", B)])
    th_v = lovasz_theta_weighted(n_g, edges, weights) if pockets else float(M)

    return {
        "worker": int(wid), "b1": int(b1_idx), "b3": int(b3_idx),
        "w_h": int(w_h), "w_ad": int(w_ad), "iters": int(iters), "opt_cnt": int(opt_cnt),
        "h": int(len(H)), "r_pockets": int(len(pockets)),
        "pocket_sizes": [int(len(pk[0])) for pk in pockets],
        "h6_weights": [int(x) for x in w6], "h6_hits": int(hits),
        "h6_vartheta_w": float(th_h6), "h6_rate": float(th_h6 ** 0.2),
        "s2a_rate": float(s2a_info["best_rate"]),
        "s2a_breaks_world_record": bool(s2a_info["breaks_certified_Theta_C7_record"]),
        "s2a_best_d": int(s2a_info.get("best_d", 0)),
        "venn_nv": int(n_g), "venn_vartheta_w": float(th_v), "venn_rate": float(th_v ** 0.2),
        "atom_names": names, "atom_weights": [int(x) for x in weights],
        "edges": [[int(u), int(v)] for u, v in edges],
        "h6_atoms": {"B": B, "N": N_s, "A": A_s, "D": D_s, "H": H, "V": V},
        "I1": [int(v) for v in sorted(I1)],
        "I2": [int(v) for v in sorted(best_I2)],
        "I3": [int(v) for v in sorted(I3)],
    }

def main():
    in_json = sys.argv[1]
    out_json = sys.argv[2]
    duration = float(sys.argv[3]) if len(sys.argv) > 3 else 75.0
    t0 = time.time()
    rng = np.random.default_rng(20261209)

    data = json.load(open(in_json))
    non_b5 = [w for w in data["witnesses"] if not w.get("is_baseR5", False)]
    M_max = max(w["size"] for w in non_b5)
    base_sets = [sorted(w["vertices"]) for w in non_b5 if w["size"] == M_max]
    print(f"[d5_inverse_dual_crystal_h6] Loaded {len(base_sets)} CERTIFIED non-baseR5 M={M_max} sets", flush=True)

    # Create 12 diverse (I_1, rotated+shifted I_3) crystal pairs!
    # Crucially, rotate I_3 by random signed permutations in D_7 wr S_5 so I_1 and I_3 have
    # INCOMMENSURATE Bragg lattices (just like baseR5's |B cap I_3| = 32, NOT aligned)!
    weight_schedules = [
        (320, 60), (360, 55), (420, 50), (500, 45),
        (300, 70), (380, 60), (450, 55), (550, 40),
        (340, 65), (400, 55), (480, 50), (600, 35),
    ]
    jobs = []
    for wid in range(12):
        b1 = wid % len(base_sets)
        b3 = (wid + 1 + wid // len(base_sets)) % len(base_sets)
        I1 = base_sets[b1]
        # Rotate & shift I_3 so |I_1 cap I_3| is small (~10..40, incommensurate Bragg lattices!)
        c3 = COORDS[np.asarray(base_sets[b3], dtype=np.int32)]
        best_I3 = None
        for _ in range(10):
            perm = rng.permutation(D)
            signs = rng.choice([-1, 1], size=D)
            shift = rng.integers(0, 7, size=D)
            cc = (c3[:, perm] * signs[None, :] + shift[None, :]) % 7
            cand = sorted(int(v) for v in (cc * POW7[None, :]).sum(axis=1))
            ov = len(set(I1) & set(cand))
            if 5 <= ov <= 45:
                best_I3 = cand
                break
        if best_I3 is None:
            best_I3 = cand
        wh, wad = weight_schedules[wid]
        jobs.append((wid, b1, b3, I1, best_I3, wh, wad, duration, 55001 + wid * 8831))

    print(f"[d5_inverse_dual_crystal_h6] Launching 12 Inverse Dual-Crystal Zero-Hit H_6 workers ({duration:.0f}s)...", flush=True)
    with mp.Pool(processes=12) as pool:
        results = pool.map(inverse_worker, jobs)

    results.sort(key=lambda r: (-r["s2a_rate"], -r["h6_vartheta_w"]))
    print(f"\n=== [d5_inverse_dual_crystal_h6] FINAL RESULTS ({time.time()-t0:.1f}s) ===", flush=True)
    for r in results:
        flag = ""
        if r["s2a_breaks_world_record"]:
            flag = " 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥"
        elif r["h6_rate"] > 3.260:
            flag = " *** > 3.260!! ***"
        elif r["h6_rate"] > 3.259317:
            flag = " *** > baseR5 3.259317!! ***"
        print(f"  W{r['worker']:02d}(b{r['b1']}/b{r['b3']} {r['w_h']}/{r['w_ad']}): w6={r['h6_weights']} | "
              f"H6_th={r['h6_vartheta_w']:.6f}(r={r['h6_rate']:.6f}) | V_{r['r_pockets']}_r={r['venn_rate']:.6f} | "
              f"s2a={r['s2a_rate']:.8f} (it={r['iters']}, OPT={r['opt_cnt']}){flag}", flush=True)

    best_h6 = max(results, key=lambda r: r["h6_vartheta_w"])
    best_s2a = max(results, key=lambda r: r["s2a_rate"])
    best_venn = max(results, key=lambda r: r["venn_vartheta_w"])

    out = {
        "d": 5, "elapsed_sec": round(time.time() - t0, 2),
        "best_h6": best_h6,
        "best_s2a": best_s2a,
        "best_venn": best_venn,
        "summary": [{k: v for k, v in r.items() if k not in ("h6_atoms", "I1", "I2", "I3", "edges")} for r in results],
    }
    with open(out_json, "w") as f:
        json.dump(out, f)

    if best_s2a["s2a_breaks_world_record"]:
        wr_path = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_h6_WORLD_RECORD_WITNESS.json"
        with open(wr_path, "w") as wf:
            json.dump(best_s2a, wf)
        print(f"\n🔥🔥🔥 SAVED CERTIFIED WORLD RECORD WITNESS TO {wr_path}!! 🔥🔥🔥", flush=True)

if __name__ == "__main__":
    main()
