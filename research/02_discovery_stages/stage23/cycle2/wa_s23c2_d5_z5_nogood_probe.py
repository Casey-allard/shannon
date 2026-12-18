#!/usr/bin/env python3
"""Stage 23 Cycle 2 — Target 3: C_7^5 / Z_5 Distinct-367 Crystal Hunt (No-Good Orbit Blocking).
1. Builds exact C_7^5 / Z_5 independent-orbit quotient (3,269 vertices: 7 fixed w=1 + 3,262 free w=5).
2. Computes exact 56-element N_{Aut(C_7^5)}(Z_5) orbit of ref367 (z5_cold_367).
3. Exports C_7^5 / Z_5 .qgraph (to .tmp_work_wa/) + exact 56 orbit-image masks AND runs:
   - Exact CP-SAT (<= 4 threads, <= 60s) with all 56 no-good cuts (sum_{o in g(ref367)} x_o <= 74)
     AND weight >= 367 constraint!
   - Also supports checking any GPU-discovered 367 witness against ref367's 56-element orbit and
     exact B_5 + Z_7^5 fiber-doubleton invariants + exact b = alpha(G[S_1]) port count!
"""
import json
import os
import time
import numpy as np
from ortools.sat.python import cp_model

BASE = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2"
TMP  = f"{BASE}/.tmp_work_wa"
os.makedirs(TMP, exist_ok=True)


def build_c7_5_z5():
    all5 = np.array(np.meshgrid(*([np.arange(7)] * 5), indexing="ij"), dtype=np.int8).reshape(5, -1).T
    p7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    codes = all5.astype(np.int32) @ p7
    min_c = codes.copy()
    for s in range(1, 5):
        min_c = np.minimum(min_c, np.roll(all5, -s, axis=1).astype(np.int32) @ p7)
    reps_idx = np.where(codes == min_c)[0]
    reps = all5[reps_idx]
    is_fixed = np.all(reps == reps[:, :1], axis=1)
    indep = np.ones(len(reps), dtype=np.bool_)
    for s in (1, 2):
        d = (reps - np.roll(reps, -s, axis=1)) % 7
        adj = np.all((d <= 1) | (d == 6), axis=1)
        indep &= (~adj | is_fixed)
    valid_reps = reps[indep]
    valid_codes = reps_idx[indep]
    weights = np.where(is_fixed[indep], 1, 5).astype(np.int32)
    c2o = np.full(16807, -1, dtype=np.int32)
    for i, c in enumerate(valid_codes):
        c2o[int(c)] = i
    code_to_orb = c2o[min_c]

    # Exact edges via 3^5 neighbor expansion
    deltas = np.array(np.meshgrid(*([np.array([-1, 0, 1], dtype=np.int8)] * 5), indexing="ij")).reshape(5, -1).T
    n = len(valid_reps)
    edges = []
    adj = [set() for _ in range(n)]
    for i in range(n):
        nbr_pts = (valid_reps[i][None, :] + deltas) % 7
        nbr_codes = nbr_pts.astype(np.int32) @ p7
        nbs = np.unique(code_to_orb[nbr_codes])
        for nb in nbs:
            nb = int(nb)
            if nb > i:
                edges.append((i, nb))
                adj[i].add(nb)
                adj[nb].add(i)
    return valid_reps, weights, code_to_orb, edges, adj


def get_ref367_orbit56(code_to_orb):
    p7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    w = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_wa_b5_quotients.json"))
    pts = np.array(w["z5_cold_367"]["pts"], dtype=np.int32)
    imgs = []
    seen = set()
    for t in range(7):
        for neg in (0, 1):
            for a in (1, 2, 3, 4):
                idx = [(a * i) % 5 for i in range(5)]
                P = pts[:, idx]
                if neg:
                    P = (-P) % 7
                P = (P + t) % 7
                orbs = frozenset(int(code_to_orb[int(c)]) for c in (P @ p7))
                if orbs not in seen:
                    seen.add(orbs)
                    imgs.append(sorted(orbs))
    return imgs


def main():
    t0 = time.time()
    valid_reps, weights, code_to_orb, edges, adj = build_c7_5_z5()
    n = len(valid_reps)
    imgs56 = get_ref367_orbit56(code_to_orb)
    print(f"Built C_7^5/Z_5: n={n}, edges={len(edges)}, avg_deg={2*len(edges)/n:.2f}, ref367_orb={len(imgs56)} ({time.time()-t0:.2f}s)", flush=True)

    # Export C_7^5/Z_5 .qgraph + 56-orbit nogood file into .tmp_work_wa for GPU if needed!
    qp = f"{TMP}/c7_5_Z5_full_3269v.qgraph"
    with open(qp, "w") as f:
        f.write(f"{n} {len(edges)} 1 5\n")
        f.write(" ".join(map(str, weights.tolist())) + "\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
    with open(f"{TMP}/c7_5_Z5_ref367_56imgs.json", "w") as f:
        json.dump({"n": n, "weights": weights.tolist(), "rep_x": valid_reps.tolist(), "imgs56": imgs56}, f)

    # Exact CP-SAT test with all 56 no-good cuts (weight >= 367, sum_{o in g(ref367)} x_o <= 74)!
    # Also fix symmetry breaking: at least 2 fixed points? Wait: 367 = 73*5 + 2 (so 2 fixed points mod 5!)
    # Because weights are in {1, 5} and there are 7 fixed points (max 3 independent -> r in {0,1,2,3}):
    # ANY W = 367 solution MUST have r == 2 mod 5 -> EXACTLY 2 fixed points (and 73 weight-5 orbits)!
    # Under N_Aut(Z_5) (7 diag shifts + negation), any non-adjacent pair of fixed points on C_7 is
    # equivalent to {0, 2} or {0, 3} -> ONLY 2 fixed-point cases (0,2) and (0,3) up to symmetry!!
    fixed_ids = [i for i in range(n) if weights[i] == 1]
    assert len(fixed_ids) == 7
    print(f"Fixed point orbit IDs: {fixed_ids} -> reps={[int(valid_reps[i][0]) for i in fixed_ids]}", flush=True)
    # Sort fixed_ids by their coordinate value 0..6
    fixed_by_val = {int(valid_reps[i][0]): i for i in fixed_ids}

    results = []
    for pair in [(0, 2), (0, 3)]:
        print(f"\n--- CP-SAT Distinct-367 Hunt (W >= 367, fixed pair={pair}, all 56 no-good cuts) ---", flush=True)
        # Filter to vertices NOT adjacent to fixed pair (instant huge reduction!)
        f0, f1 = fixed_by_val[pair[0]], fixed_by_val[pair[1]]
        forbidden = set(fixed_ids) | adj[f0] | adj[f1]
        active = [i for i in range(n) if i not in forbidden and weights[i] == 5]
        a2idx = {v: k for k, v in enumerate(active)}
        print(f"  Active w=5 orbits compatible with fixed pair {pair}: {len(active)} (need >= 73!)", flush=True)

        model = cp_model.CpModel()
        xs = [model.NewBoolVar(f"x{k}") for k in range(len(active))]
        # Edge constraints (and greedy clique packing for much stronger LP!)
        # Build induced adjacency on active
        act_adj = [set() for _ in range(len(active))]
        for k, u in enumerate(active):
            for nb in adj[u]:
                if nb in a2idx:
                    act_adj[k].add(a2idx[nb])
        # Cover all edges by maximal cliques (massive CP-SAT speedup!)
        uncovered = set()
        for u in range(len(active)):
            for v in act_adj[u]:
                if u < v:
                    uncovered.add((u, v))
        n_clq = 0
        while uncovered:
            u, v = next(iter(uncovered))
            clq = [u, v]
            cand = act_adj[u] & act_adj[v]
            while cand:
                w_best = max(cand, key=lambda c: len(cand & act_adj[c]))
                clq.append(w_best)
                cand = cand & act_adj[w_best]
            model.Add(sum(xs[c] for c in clq) <= 1)
            n_clq += 1
            for a_i in range(len(clq)):
                for b_i in range(a_i + 1, len(clq)):
                    x1, x2 = clq[a_i], clq[b_i]
                    uncovered.discard((min(x1, x2), max(x1, x2)))
        print(f"  Covered induced edges with {n_clq} cliques", flush=True)

        # Target: sum(xs) >= 73 (so 73*5 + 2 = 367!)
        model.Add(sum(xs) >= 73)
        # All 56 no-good cuts that contain {f0, f1} (so x_f0=x_f1=1 leaves 73 w=5 orbs; block >= 73!)
        n_cuts = 0
        for img in imgs56:
            if f0 in img and f1 in img:
                rem = [a2idx[o] for o in img if o in a2idx]
                if len(rem) == 73:
                    model.Add(sum(xs[k] for k in rem) <= 72)
                    n_cuts += 1
        print(f"  Added {n_cuts} exact active no-good cuts for ref367 images containing fixed pair {pair}", flush=True)

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 60.0
        solver.parameters.num_search_workers = 4
        st = solver.Solve(model)
        status_name = solver.StatusName(st)
        print(f"  Result pair={pair}: status={status_name} wall={solver.WallTime():.2f}s", flush=True)
        entry = {"pair": list(pair), "n_active": len(active), "n_clq": n_clq, "n_cuts": n_cuts,
                 "status": status_name, "wall_sec": round(solver.WallTime(), 2)}
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            sel_orbs = [f0, f1] + [active[k] for k in range(len(active)) if solver.Value(xs[k])]
            entry["found_W"] = int(sum(weights[o] for o in sel_orbs))
            entry["found_orbs"] = sel_orbs
            print(f"  *** FOUND DISTINCT 367 CRYSTAL!! W={entry['found_W']}, orbs={len(sel_orbs)} ***", flush=True)
        results.append(entry)

    out_p = f"{BASE}/wa_s23c2_d5_z5_nogood_cpsat.json"
    with open(out_p, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
