#!/usr/bin/env python3
"""Large Neighborhood Search (LNS) with exact OR-Tools CP-SAT on A2GR graphs (e.g. 16,807 cosets)."""
import os
import random
import subprocess
import sys
import time
from ortools.sat.python import cp_model
from solve_mwis import load_a2gr


def lns_optimize(gpath, init_reps_file, out_reps_file, rounds=30, unfreeze_k=40, time_per_round=4.0, seed=42):
    g = load_a2gr(gpath)
    M = g["M"]
    weights = g["weights"]
    adj = g["adj"]
    rep_to_idx = {r: i for i, r in enumerate(g["reps"])}

    init_reps = [int(x) for x in open(init_reps_file).read().split()]
    cur_sol = [rep_to_idx[r] for r in init_reps if r in rep_to_idx]
    cur_set = set(cur_sol)
    cur_wt = sum(weights[i] for i in cur_sol)
    print(f"[LNS] Loaded M={M} E={g['edge_cnt']} init_size={len(cur_sol)} init_wt={cur_wt}")

    rng = random.Random(seed)
    best_sol = list(cur_sol)
    best_wt = cur_wt

    for rnd in range(rounds):
        t0 = time.time()
        # Alternate between: (a) random subset, (b) clustered around a random center vertex (close in graph / 2-hop),
        # and (c) high-degree / dense void region
        mode = rnd % 3
        sol_list = list(cur_sol)
        if mode == 0 or len(sol_list) <= unfreeze_k:
            unfrozen = set(rng.sample(sol_list, min(unfreeze_k, len(sol_list))))
        elif mode == 1:
            # Pick a random vertex in V \ cur_set (a blocked point) and unfreeze all cur_sol within 2 hops!
            center = rng.randrange(M)
            # 1-hop blockers in cur_sol, then expand
            unfrozen = set(u for u in adj[center] if u in cur_set)
            # Add nearest in cur_sol via shared blocked neighbors
            cands = list(unfrozen)
            while len(unfrozen) < unfreeze_k and cands:
                u = rng.choice(cands)
                # Find other sol elements sharing blocked neighbors with u
                nbrs_u = adj[u]
                for _ in range(40):
                    w = rng.choice(list(nbrs_u))
                    for z in adj[w]:
                        if z in cur_set and z not in unfrozen:
                            unfrozen.add(z)
                            cands.append(z)
                            if len(unfrozen) >= unfreeze_k:
                                break
                    if len(unfrozen) >= unfreeze_k:
                        break
                if len(unfrozen) < unfreeze_k:
                    break
            while len(unfrozen) < min(unfreeze_k, len(sol_list)):
                unfrozen.add(rng.choice(sol_list))
        else:
            # Unfreeze around a randomly picked sol vertex u: pick sol vertices sharing 2-tight/blocked neighbors with u
            u0 = rng.choice(sol_list)
            scores = {}
            for w in adj[u0]:
                for z in adj[w]:
                    if z in cur_set:
                        scores[z] = scores.get(z, 0) + 1
            ranked = sorted(sol_list, key=lambda z: scores.get(z, 0), reverse=True)
            unfrozen = set(ranked[:unfreeze_k])

        fixed = cur_set - unfrozen
        # Compute vertices NOT adjacent to any vertex in fixed
        blocked_by_fixed = set(fixed)
        for f in fixed:
            blocked_by_fixed.update(adj[f])
        # Wait: unfrozen vertices MUST not be in blocked_by_fixed (already independent of fixed!)
        # Residual pool U = [0..M-1] \ blocked_by_fixed
        U = [v for v in range(M) if v not in blocked_by_fixed]
        u_map = {v: i for i, v in enumerate(U)}
        nu = len(U)
        fixed_wt = sum(weights[f] for f in fixed)
        old_unfrozen_wt = sum(weights[u] for u in unfrozen)

        # Build induced CP-SAT on U
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"u_{i}") for i in range(nu)]
        e_sub = 0
        for i, v in enumerate(U):
            for w in adj[v]:
                if w > v and w in u_map:
                    j = u_map[w]
                    model.AddBoolOr([x[i].Not(), x[j].Not()])
                    e_sub += 1
        model.Maximize(sum(weights[U[i]] * x[i] for i in range(nu)))
        for i, v in enumerate(U):
            model.AddHint(x[i], 1 if v in unfrozen else 0)

        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 10
        solver.parameters.max_time_in_seconds = time_per_round
        status = solver.Solve(model)
        st_name = solver.StatusName(status)

        if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            new_sub = [U[i] for i in range(nu) if solver.Value(x[i]) == 1]
            new_sub_wt = sum(weights[v] for v in new_sub)
            new_tot_wt = fixed_wt + new_sub_wt
            # Always move on equal or better weight (diversification!)
            if new_tot_wt >= cur_wt:
                cur_set = fixed | set(new_sub)
                cur_sol = list(cur_set)
                cur_wt = new_tot_wt
                if cur_wt > best_wt:
                    best_wt = cur_wt
                    best_sol = list(cur_sol)
                    with open(out_reps_file, "w") as f:
                        for idx in best_sol:
                            f.write(f"{g['reps'][idx]}\n")
                    print(
                        f"  [LNS rnd={rnd:2d} NEW BEST!] |U|={nu} e={e_sub} "
                        f"{st_name} {old_unfrozen_wt}->{new_sub_wt} => total={best_wt} (size={len(best_sol)}) [{time.time()-t0:.2f}s]"
                    )
                elif rnd % 5 == 0:
                    print(
                        f"  [LNS rnd={rnd:2d}] |U|={nu:4d} e={e_sub:5d} {st_name:8s} "
                        f"wt={cur_wt} best={best_wt} [{time.time()-t0:.2f}s]"
                    )
        # Adaptive unfreeze size if |U| was very small or huge
        if nu < 150 and unfreeze_k < 80:
            unfreeze_k += 4
        elif nu > 1400 and unfreeze_k > 25:
            unfreeze_k -= 4

    with open(out_reps_file, "w") as f:
        for idx in best_sol:
            f.write(f"{g['reps'][idx]}\n")
    print(f"[LNS DONE] best_wt={best_wt} best_size={len(best_sol)} -> {out_reps_file}")
    return best_wt, best_sol


if __name__ == "__main__":
    gpath = sys.argv[1]
    init_r = sys.argv[2]
    out_r = sys.argv[3]
    rounds = int(sys.argv[4]) if len(sys.argv) > 4 else 30
    k_unf = int(sys.argv[5]) if len(sys.argv) > 5 else 42
    tlim = float(sys.argv[6]) if len(sys.argv) > 6 else 4.0
    lns_optimize(gpath, init_r, out_r, rounds=rounds, unfreeze_k=k_unf, time_per_round=tlim)
