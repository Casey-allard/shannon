#!/usr/bin/env python3
"""
Shard A — Phase 3: Trap-Free {2,3,4,5}^5 Shifts ([2,2,2,2,3], [2,2,2,3,3], [2,2,3,3,3], [2,3,3,3,3])
Zero 4D-flat C_7^4 trap! Runs K=2,4,8 Phason-SAT on k5_trapfree_candidates.json +
deep Large-Window Free-Universe CP-SAT LNS on all 4 canonical trap-free shifts (10 threads).
"""
import json
import time
from pathlib import Path
import numpy as np

from run_k5_phason_sat import (
    ALL_PTS, POW7, TARGET_B, OUT_DIR,
    reconstruct_lattice_pts, build_Sv_mask, build_phason_candidates,
    solve_mis_cpsat, verify_k5_witness, save_breakthrough_if_any
)

TRAPFREE_CANON = [
    (2, 2, 2, 2, 3),
    (2, 2, 2, 3, 3),
    (2, 2, 3, 3, 3),
    (2, 3, 3, 3, 3),
]


def canon_v(v):
    return tuple(sorted(min(x, 7 - x) for x in v))


def greedy_plus_12_seed(Sv_mask, Sv_ids, seed=123):
    """Fast randomized multi-start greedy seed on 16,807-vert G_v^(5)."""
    rng = np.random.default_rng(seed)
    Sv_pts = ALL_PTS[Sv_ids]
    best = []
    for trial in range(12):
        blocked = np.zeros(16807, dtype=np.bool_)
        perm = rng.permutation(16807)
        sol = []
        for u in perm:
            if not blocked[u]:
                sol.append(int(u))
                blocked[u] = True
                nbrs = ((ALL_PTS[u][None, :] + Sv_pts) % 7) @ POW7
                blocked[nbrs] = True
        if len(sol) > len(best):
            best = sol
    return best


def large_window_lns(init_sol, v, Sv_mask, Sv_ids, label,
                     n_rounds=65, time_per_round=5.0, num_workers=10, seed=909):
    """Large-window Free-Universe CP-SAT LNS targeting |F| in [500, 1400] (50..70 free sites!)."""
    rng = np.random.default_rng(seed)
    Sv_pts = ALL_PTS[Sv_ids]
    cur = sorted(set(int(x) for x in init_sol))
    best = list(cur)
    print(f"  [TrapFree-LNS:{label}] Start b={len(cur)} v={list(v)} ({n_rounds} rounds)", flush=True)

    for rd in range(1, n_rounds + 1):
        b_cur = len(cur)
        mode = rd % 4
        if mode == 0:
            # Spatial ball unfreeze
            c_pt = rng.integers(0, 7, size=5)
            cur_pts = ALL_PTS[cur]
            diff = np.minimum(np.abs(cur_pts - c_pt[None, :]), 7 - np.abs(cur_pts - c_pt[None, :]))
            l2 = (diff * diff).sum(axis=1)
            n_free = int(rng.integers(45, min(70, b_cur - 25)))
            fixed = [cur[i] for i in np.argsort(l2)[n_free:]]
        elif mode == 1:
            # 3-slice hyperplane unfreeze along a random coordinate
            coord = int(rng.integers(0, 5))
            s0 = int(rng.integers(0, 7))
            unfr = {s0, (s0 + 1) % 7, (s0 + 2) % 7}
            fixed = [u for u in cur if ALL_PTS[u, coord] not in unfr]
            if len(fixed) < 35:
                keep = rng.choice(b_cur, size=min(45, b_cur - 20), replace=False)
                fixed = [cur[i] for i in keep]
        else:
            # Large random unfreeze: freeze only 36..54 vertices!
            n_keep = int(rng.integers(max(32, b_cur - 68), max(40, b_cur - 44)))
            keep = rng.choice(b_cur, size=n_keep, replace=False)
            fixed = [cur[i] for i in keep]

        blocked = np.zeros(16807, dtype=np.bool_)
        fixed_pts = ALL_PTS[fixed]
        blocked[fixed] = True
        nbrs = ((fixed_pts[:, None, :] + Sv_pts[None, :, :]) % 7) @ POW7
        blocked[nbrs.ravel()] = True
        free_ids = np.flatnonzero(~blocked)

        fixed_set = set(fixed)
        rem_cur = [u for u in cur if u not in fixed_set]
        if len(free_ids) > 1550:
            rng.shuffle(rem_cur)
            while len(free_ids) > 1350 and len(rem_cur) > 25:
                u_add = rem_cur.pop()
                fixed.append(u_add)
                blocked[u_add] = True
                blocked[((ALL_PTS[u_add][None, :] + Sv_pts) % 7) @ POW7] = True
                free_ids = np.flatnonzero(~blocked)

        need_min = b_cur - len(fixed)
        cur_set = set(cur)
        tl = time_per_round if len(free_ids) <= 950 else time_per_round * 1.8
        sub_sol, st, el = solve_mis_cpsat(
            free_ids, Sv_mask,
            time_limit=tl, num_workers=num_workers, lin_level=0,
            warm_set=cur_set, bonus_out_set=cur_set, lower_bound_hint=need_min,
        )
        if not sub_sol:
            continue
        new_full = sorted(set(fixed) | set(sub_sol))
        changed = len(set(new_full) - cur_set)
        if len(new_full) > len(best):
            verify_k5_witness(new_full, v, check_d9=False)
            best = list(new_full)
            cur = list(new_full)
            print(f"    [TrapFree-LNS:{label} rd={rd:2d}] *** NEW BEST b={len(best)} *** (|F|={len(free_ids)}, fix={len(fixed)}, chg={changed}, {st}, {el:.2f}s)", flush=True)
            if save_breakthrough_if_any(best, v, f"TrapFreeLNS_{label}_rd{rd}"):
                return best
        elif len(new_full) >= b_cur and changed > 0:
            cur = list(new_full)
            if rd % 12 == 0 or changed >= 28:
                print(f"    [TrapFree-LNS:{label} rd={rd:2d}] tunnel b={len(new_full)} (best={len(best)}, |F|={len(free_ids)}, fix={len(fixed)}, chg={changed}, {st}, {el:.2f}s)", flush=True)
    return best


def main():
    t0 = time.time()
    tf_path = OUT_DIR / "k5_trapfree_candidates.json"
    with open(tf_path) as f:
        cands = json.load(f)

    print(f"=== SHARD A PHASE 3: Trap-Free {{2,3,4,5}}^5 Phason-SAT ({len(cands)} cands) + Large-Window LNS ===", flush=True)
    Sv_cache = {}
    best_by_canon = {}

    # Phason-SAT on top 25 trap-free lattice candidates
    for idx, c in enumerate(cands[:25], 1):
        v_tup = tuple(c["v"])
        if v_tup not in Sv_cache:
            Sv_cache[v_tup] = build_Sv_mask(v_tup)
        Sv_mask, Sv_ids = Sv_cache[v_tup]
        pts = reconstruct_lattice_pts(c)
        phi0 = np.array(c["best_phi"], dtype=np.float64)

        U2 = build_phason_candidates(pts, phi0, K=2)
        sol2, st2, _ = solve_mis_cpsat(U2, Sv_mask, time_limit=2.5, num_workers=10)
        U4 = build_phason_candidates(pts, phi0, K=4)
        sol4, st4, _ = solve_mis_cpsat(U4, Sv_mask, time_limit=5.0, num_workers=10, warm_set=set(sol2))
        best_sol = sol4 if len(sol4) >= len(sol2) else sol2
        b8 = 0
        if len(best_sol) >= 92:
            U8 = build_phason_candidates(pts, phi0, K=8)
            sol8, st8, _ = solve_mis_cpsat(U8, Sv_mask, time_limit=8.0, num_workers=10, warm_set=set(best_sol))
            b8 = len(sol8)
            if b8 > len(best_sol):
                best_sol = sol8

        verify_k5_witness(best_sol, v_tup, check_d9=False)
        save_breakthrough_if_any(best_sol, v_tup, f"TrapFreePhason_{c['desc']}")
        cv = canon_v(v_tup)
        if cv not in best_by_canon or len(best_sol) > len(best_by_canon[cv][2]):
            best_by_canon[cv] = (c["desc"], v_tup, best_sol)
        print(f"[{idx:2d}/25] N={c['N']:3d} {c['desc']:<32s} v={c['v']} canon={list(cv)} K1={c['k1_greedy']:2d} -> K2={len(sol2):3d} K4={len(sol4):3d} K8={b8:3d}", flush=True)

    # Ensure ALL 4 canonical trap-free shifts get deep Large-Window LNS!
    lns_out = []
    for ci, cv in enumerate(TRAPFREE_CANON, 1):
        if cv in best_by_canon:
            label, v_tup, seed_sol = best_by_canon[cv]
        else:
            v_tup = cv
            if v_tup not in Sv_cache:
                Sv_cache[v_tup] = build_Sv_mask(v_tup)
            seed_sol = greedy_plus_12_seed(*Sv_cache[v_tup], seed=500 + ci)
            label = f"cold_greedy_{cv}"

        if v_tup not in Sv_cache:
            Sv_cache[v_tup] = build_Sv_mask(v_tup)
        Sv_mask, Sv_ids = Sv_cache[v_tup]
        tl0 = time.time()
        best_sol = large_window_lns(seed_sol, v_tup, Sv_mask, Sv_ids, label=label, n_rounds=65, time_per_round=4.5, num_workers=10, seed=7000 + ci * 131)
        ver = verify_k5_witness(best_sol, v_tup, check_d9=False)
        lns_out.append({
            "canon": list(cv),
            "v": list(v_tup),
            "label": label,
            "seed_b": len(seed_sol),
            "final_b": len(best_sol),
            "N9": ver["N9"],
            "rate9": round(ver["rate9"], 6),
            "elapsed_s": round(time.time() - tl0, 1),
            "best_sol": best_sol,
        })
        print(f"  => [TRAPFREE DONE] canon={list(cv)} v={list(v_tup)}: {len(seed_sol)} -> {len(best_sol)} (N9={ver['N9']}, rate={ver['rate9']:.6f}) in {time.time()-tl0:.1f}s", flush=True)
        with open(OUT_DIR / "k5_trapfree_lns_results.json", "w") as f:
            json.dump(lns_out, f, indent=2)
        if len(best_sol) >= TARGET_B:
            break

    print(f"\n=== SHARD A PHASE 3 COMPLETE | elapsed={time.time()-t0:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
