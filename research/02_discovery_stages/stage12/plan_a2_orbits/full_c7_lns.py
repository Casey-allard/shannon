#!/usr/bin/env python3
"""Exact CP-SAT Large Neighborhood Search in full C_7^d starting from algebraic coset/orbit seeds."""
import itertools
import os
import random
import sys
import time
from ortools.sat.python import cp_model
from verify_witness import save_witness, verify_points


def build_pow7_and_deltas(d):
    pow7 = [7**i for i in range(d)]
    deltas = []
    for t in itertools.product((0, 1, 6), repeat=d):
        deltas.append(t)
    return pow7, deltas


def idx_to_pt(idx, d):
    pt = []
    for _ in range(d):
        pt.append(idx % 7)
        idx //= 7
    return tuple(pt)


def pt_to_idx(pt, pow7):
    return sum(pt[i] * pow7[i] for i in range(len(pow7)))


def closed_nbrs(idx, d, pow7, deltas):
    pt = idx_to_pt(idx, d)
    out = []
    for del_v in deltas:
        z = 0
        for i in range(d):
            z += ((pt[i] + del_v[i]) % 7) * pow7[i]
        out.append(z)
    return out


def lns_full_graph(seed_txt, d, out_prefix, rounds=40, unfreeze_k=220, time_per_round=6.0, seed=123):
    pts = [[int(x) for x in line.split()] for line in open(seed_txt) if line.strip()]
    d_chk, n_init, edges = verify_points(pts, d)
    assert edges == 0, f"Seed invalid: {edges} edges!"
    pow7, deltas = build_pow7_and_deltas(d)
    N = 7**d

    cur_set = set(pt_to_idx(p, pow7) for p in pts)
    best_set = set(cur_set)
    best_n = len(best_set)
    print(f"[FULL-LNS d={d}] Seed={os.path.basename(seed_txt)} M_init={n_init} N={N}")

    # Precompute blocked counts for cur_set
    blocked_cnt = [0] * N
    for u in cur_set:
        for z in closed_nbrs(u, d, pow7, deltas):
            blocked_cnt[z] += 1

    rng = random.Random(seed)

    for rnd in range(rounds):
        t0 = time.time()
        cur_list = list(cur_set)
        mode = rnd % 3
        if mode == 0:
            # Unfreeze 1 or 2 consecutive slices on a random axis -> tests slice-asymmetry redistribution!
            ax = rng.randrange(d)
            s0 = rng.randrange(7)
            slices = {s0} if (rnd % 6 == 0) else {s0, (s0 + 1) % 7}
            unfrozen = [u for u in cur_list if idx_to_pt(u, d)[ax] in slices]
            if len(unfrozen) > 350:
                unfrozen = rng.sample(unfrozen, 350)
        elif mode == 1:
            # Unfreeze points near a random center in Z_7^d (within L_inf <= 2)
            center = idx_to_pt(rng.randrange(N), d)
            scored = []
            for u in cur_list:
                pu = idx_to_pt(u, d)
                dist2 = sum(min(abs(pu[i] - center[i]), 7 - abs(pu[i] - center[i])) ** 2 for i in range(d))
                scored.append((dist2, u))
            scored.sort()
            unfrozen = [u for _, u in scored[:unfreeze_k]]
        else:
            unfrozen = rng.sample(cur_list, min(unfreeze_k, len(cur_list)))

        unfrozen_set = set(unfrozen)
        # Decrement blocked_cnt for unfrozen
        for u in unfrozen:
            for z in closed_nbrs(u, d, pow7, deltas):
                blocked_cnt[z] -= 1

        U = [v for v in range(N) if blocked_cnt[v] == 0]
        nu = len(U)
        u_map = {v: i for i, v in enumerate(U)}

        # Build exact CP-SAT on U
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x_{i}") for i in range(nu)]
        e_sub = 0
        for i, v in enumerate(U):
            for z in closed_nbrs(v, d, pow7, deltas):
                if z > v and z in u_map:
                    model.AddBoolOr([x[i].Not(), x[u_map[z]].Not()])
                    e_sub += 1
        model.Maximize(sum(x))
        for i, v in enumerate(U):
            model.AddHint(x[i], 1 if v in unfrozen_set else 0)

        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 10
        solver.parameters.max_time_in_seconds = time_per_round
        status = solver.Solve(model)
        st_name = solver.StatusName(status)

        accepted = False
        if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            new_sub = [U[i] for i in range(nu) if solver.Value(x[i]) == 1]
            if len(new_sub) >= len(unfrozen):
                # Commit new_sub
                for v in new_sub:
                    for z in closed_nbrs(v, d, pow7, deltas):
                        blocked_cnt[z] += 1
                cur_set = (cur_set - unfrozen_set) | set(new_sub)
                accepted = True
                if len(cur_set) > best_n:
                    best_n = len(cur_set)
                    best_set = set(cur_set)
                    best_pts = [idx_to_pt(v, d) for v in sorted(best_set)]
                    save_witness(best_pts, d, f"{out_prefix}_M{best_n}", meta={"round": rnd, "seed": seed_txt})
                    print(
                        f"  [FULL-LNS rnd={rnd:2d} NEW BEST!] mode={mode} unf={len(unfrozen)}-> {len(new_sub)} "
                        f"|U|={nu} e={e_sub} {st_name} => M={best_n} [{time.time()-t0:.2f}s]"
                    )
                elif rnd % 5 == 0:
                    print(
                        f"  [FULL-LNS rnd={rnd:2d}] mode={mode} |U|={nu} e={e_sub} {st_name} "
                        f"M={len(cur_set)} best={best_n} [{time.time()-t0:.2f}s]"
                    )

        if not accepted:
            # Restore unfrozen
            for u in unfrozen:
                for z in closed_nbrs(u, d, pow7, deltas):
                    blocked_cnt[z] += 1

    best_pts = [idx_to_pt(v, d) for v in sorted(best_set)]
    txt_p, _ = save_witness(best_pts, d, f"{out_prefix}_M{best_n}", meta={"seed": seed_txt})
    print(f"[FULL-LNS DONE] best M={best_n} -> {txt_p}")
    return best_n


if __name__ == "__main__":
    seed_file = sys.argv[1]
    d = int(sys.argv[2])
    out_pref = sys.argv[3]
    rounds = int(sys.argv[4]) if len(sys.argv) > 4 else 40
    uk = int(sys.argv[5]) if len(sys.argv) > 5 else 220
    tl = float(sys.argv[6]) if len(sys.argv) > 6 else 5.0
    lns_full_graph(seed_file, d, out_pref, rounds=rounds, unfreeze_k=uk, time_per_round=tl)
