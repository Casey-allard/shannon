#!/usr/bin/env python3
"""
Shard B — Attack 3: Free-Universe CP-SAT LNS on BOTH Q_{-I} (~7,700 antipodal pairs -> target 83 => a=166)
AND Full 16,450-vertex G_{sigma^2}^(5) (target a >= 165), seeded from Berry-Phase Phason-SAT + C++ ILS quotients!
"""
import itertools
import json
import time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

from run_k6_berry_phason import (
    ALL_PTS, POW7, SIG2_PERM, SIGM2_PERM, TARGET_A, OUT_DIR,
    build_valid_k6_mask, build_k6_subgraph_adj, extract_cliques_and_edges,
    solve_k6_mis_cpsat, verify_k6_witness, save_k6_breakthrough_if_any
)

BOX243 = np.array(list(itertools.product([-1, 0, 1], repeat=5)), dtype=np.int32)  # (243, 5)
SIG2_IDS = (ALL_PTS[:, SIG2_PERM] @ POW7).astype(np.int32)
SIGM2_IDS = (ALL_PTS[:, SIGM2_PERM] @ POW7).astype(np.int32)
NEGI_IDS = (((-ALL_PTS) % 7) @ POW7).astype(np.int32)


def mark_k6_blocked(fixed_ids, valid_mask):
    """Mark all vertices u in Z_7^5 that are invalid OR in fixed_ids OR adjacent in G_{sigma^2}^(5) to fixed_ids."""
    blocked = ~valid_mask.copy()
    if len(fixed_ids) == 0:
        return blocked
    fixed_ids = np.asarray(fixed_ids, dtype=np.int32)
    blocked[fixed_ids] = True
    # Centers to expand by {-1,0,1}^5: u, sigma^2(u), sigma^{-2}(u)
    c0 = ALL_PTS[fixed_ids]
    c1 = ALL_PTS[SIG2_IDS[fixed_ids]]
    c2 = ALL_PTS[SIGM2_IDS[fixed_ids]]
    centers = np.vstack([c0, c1, c2])  # (3k, 5)
    nbrs = ((centers[:, None, :] + BOX243[None, :, :]) % 7) @ POW7  # (3k, 243)
    blocked[nbrs.ravel()] = True
    return blocked


def build_negi_pairs(valid_mask):
    """Build exact list of valid self-loop-free antipodal pairs {u, -u} with u < -u."""
    pairs = []
    v2pair = np.full(16807, -1, dtype=np.int32)
    for u in range(16807):
        if not valid_mask[u]:
            continue
        nu = int(NEGI_IDS[u])
        if u >= nu or not valid_mask[nu]:
            continue
        # Check u not adjacent to -u in G_{sigma^2}^(5)
        pu = ALL_PTS[u]
        pnu = ALL_PTS[nu]
        ps2 = ALL_PTS[SIG2_IDS[nu]]
        psm2 = ALL_PTS[SIGM2_IDS[nu]]
        ok = True
        for q in (pnu, ps2, psm2):
            d = (pu - q) % 7
            dc = np.where(d > 3, d - 7, d)
            if np.all(np.abs(dc) <= 1):
                ok = False
                break
        if ok:
            pid = len(pairs)
            pairs.append((u, nu))
            v2pair[u] = pid
            v2pair[nu] = pid
    return pairs, v2pair


def solve_negi_pair_lns(init_z7_ids, pairs, valid_mask, label="Q_negI",
                        n_rounds=60, time_per_round=4.5, num_workers=16, seed=2026):
    """
    Free-Universe CP-SAT LNS directly on the antipodal pair quotient Q_{-I}!
    Target: >= 83 independent pairs => a = 166 => N10 = 137,780 (rate 3.2653)!
    """
    rng = np.random.default_rng(seed)
    pair_u = np.array([p[0] for p in pairs], dtype=np.int32)
    pair_nu = np.array([p[1] for p in pairs], dtype=np.int32)
    u2pid = {p[0]: i for i, p in enumerate(pairs)}

    # Convert init_z7_ids (antipodal-symmetric set!) to pair indices
    cur_pairs = sorted(set(u2pid[min(u, int(NEGI_IDS[u]))] for u in init_z7_ids if min(u, int(NEGI_IDS[u])) in u2pid))
    best_pairs = list(cur_pairs)
    print(f"  [LNS-Q_negI:{label}] Start {len(cur_pairs)} pairs (a={2*len(cur_pairs)}) across {len(pairs)} total pairs", flush=True)

    for rd in range(1, n_rounds + 1):
        p_cur = len(cur_pairs)
        # Freeze ~40..56 pairs so free pair universe has ~250..850 pairs!
        mode = rd % 3
        if mode == 0:
            # Spatial hole around random center c
            c_pt = rng.integers(0, 7, size=5)
            pts_c = ALL_PTS[pair_u[cur_pairs]]
            diff = np.minimum(np.abs(pts_c - c_pt[None, :]), 7 - np.abs(pts_c - c_pt[None, :]))
            l2 = (diff * diff).sum(axis=1)
            n_free = int(rng.integers(24, min(42, p_cur)))
            order = np.argsort(l2)
            fixed_p = [cur_pairs[i] for i in order[n_free:]]
        else:
            n_keep = int(rng.integers(max(30, p_cur - 44), max(38, p_cur - 22)))
            keep = rng.choice(p_cur, size=n_keep, replace=False)
            fixed_p = [cur_pairs[i] for i in keep]

        # Expand fixed_p to Z_7^5 vertices and compute blocked mask
        fixed_verts = []
        for pid in fixed_p:
            fixed_verts.append(int(pair_u[pid]))
            fixed_verts.append(int(pair_nu[pid]))
        blocked = mark_k6_blocked(fixed_verts, valid_mask)
        # A pair pid is free iff NEITHER pair_u[pid] NOR pair_nu[pid] is blocked!
        free_mask = (~blocked[pair_u]) & (~blocked[pair_nu])
        free_pids = np.flatnonzero(free_mask)

        # Cap free_pids <= 950 by freezing extra pairs from cur_pairs\fixed_p
        fixed_set = set(fixed_p)
        rem_cur = [pid for pid in cur_pairs if pid not in fixed_set]
        if len(free_pids) > 950:
            rng.shuffle(rem_cur)
            while len(free_pids) > 850 and len(rem_cur) > 15:
                pid_add = rem_cur.pop()
                fixed_p.append(pid_add)
                b_add = mark_k6_blocked([int(pair_u[pid_add]), int(pair_nu[pid_add])], valid_mask)
                blocked |= b_add
                free_mask = (~blocked[pair_u]) & (~blocked[pair_nu])
                free_pids = np.flatnonzero(free_mask)

        # Build induced pair-adjacency matrix on free_pids
        # Pair i ~ Pair j iff u_i ~ u_j OR u_i ~ -u_j in G_{sigma^2}^(5)!
        fu = pair_u[free_pids]
        fnu = pair_nu[free_pids]
        pts_u = ALL_PTS[fu]
        pts_nu = ALL_PTS[fnu]

        def close_m(A, B):
            d = (A[:, None, :] - B[None, :, :]) % 7
            dc = np.where(d > 3, d - 7, d)
            return np.all(np.abs(dc) <= 1, axis=2)

        adj = (
            close_m(pts_u, pts_u)
            | close_m(pts_u, pts_u[:, SIG2_PERM])
            | close_m(pts_u, pts_u[:, SIGM2_PERM])
            | close_m(pts_u, pts_nu)
            | close_m(pts_u, pts_nu[:, SIG2_PERM])
            | close_m(pts_u, pts_nu[:, SIGM2_PERM])
        )
        adj |= adj.T
        np.fill_diagonal(adj, False)

        t0 = time.time()
        cliques, edges = extract_cliques_and_edges(adj)
        model = cp_model.CpModel()
        nf = len(free_pids)
        x = [model.NewBoolVar(f"p{i}") for i in range(nf)]
        for cl in cliques:
            model.Add(sum(x[i] for i in cl) <= 1)
        for a_i, b_i in edges:
            model.Add(x[a_i] + x[b_i] <= 1)

        need_min = p_cur - len(fixed_p)
        model.Add(sum(x) >= need_min)
        cur_set = set(cur_pairs)
        for i, pid in enumerate(free_pids):
            model.AddHint(x[i], 1 if int(pid) in cur_set else 0)
        SCALE = 10000
        coeffs = [SCALE + (0 if int(pid) in cur_set else 1) for pid in free_pids]
        model.Maximize(sum(c * xi for c, xi in zip(coeffs, x)))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = time_per_round if nf <= 650 else time_per_round * 1.8
        solver.parameters.num_search_workers = num_workers
        solver.parameters.linearization_level = 0
        status = solver.Solve(model)
        el = time.time() - t0
        st = solver.StatusName(status)

        if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            sub_p = [int(free_pids[i]) for i in range(nf) if solver.Value(x[i]) == 1]
            new_p = sorted(set(fixed_p) | set(sub_p))
            changed = len(set(new_p) - cur_set)
            if len(new_p) > len(best_pairs):
                lifted = [int(pair_u[pid]) for pid in new_p] + [int(pair_nu[pid]) for pid in new_p]
                ver = verify_k6_witness(lifted)
                best_pairs = list(new_p)
                cur_pairs = list(new_p)
                print(
                    f"    [LNS-Q_negI:{label} rd={rd:2d}] *** NEW BEST {len(new_p)} pairs => a={ver['a']} "
                    f"(N10={ver['N10']}, rate={ver['rate10']:.6f}) *** (|F|={nf}, fix={len(fixed_p)}, chg={changed}, {st}, {el:.2f}s)",
                    flush=True,
                )
                if save_k6_breakthrough_if_any(lifted, f"LNS_QnegI_{label}_rd{rd}"):
                    return lifted
            elif len(new_p) >= p_cur and changed > 0:
                cur_pairs = list(new_p)
                if rd % 10 == 0 or changed >= 12:
                    print(f"    [LNS-Q_negI:{label} rd={rd:2d}] tunnel {len(new_p)} pairs (a={2*len(new_p)}, |F|={nf}, fix={len(fixed_p)}, chg={changed}, {st}, {el:.2f}s)", flush=True)

    return sorted([int(pair_u[pid]) for pid in best_pairs] + [int(pair_nu[pid]) for pid in best_pairs])


def solve_full_k6_lns(init_z7_ids, valid_mask, label="Full_K6",
                      n_rounds=60, time_per_round=5.0, num_workers=16, seed=3030):
    """Free-Universe CP-SAT LNS directly on the FULL 16,450-vertex G_{sigma^2}^(5)!"""
    rng = np.random.default_rng(seed)
    cur = sorted(set(int(u) for u in init_z7_ids))
    best = list(cur)
    print(f"  [LNS-Full:{label}] Start a={len(cur)} on full 16,450-vert G_{{sigma^2}}^(5) ({n_rounds} rounds)", flush=True)

    for rd in range(1, n_rounds + 1):
        a_cur = len(cur)
        mode = rd % 4
        if mode == 0:
            c_pt = rng.integers(0, 7, size=5)
            pts_c = ALL_PTS[cur]
            diff = np.minimum(np.abs(pts_c - c_pt[None, :]), 7 - np.abs(pts_c - c_pt[None, :]))
            l2 = (diff * diff).sum(axis=1)
            n_free = int(rng.integers(36, min(68, a_cur)))
            order = np.argsort(l2)
            fixed = [cur[i] for i in order[n_free:]]
        elif mode == 1:
            # Unfreeze an antipodal pair cluster or 2-slice window
            coord = int(rng.integers(0, 5))
            s0 = int(rng.integers(0, 7))
            s1 = (s0 + 1) % 7
            fixed = [u for u in cur if ALL_PTS[u, coord] not in (s0, s1)]
            if len(fixed) < 75:
                keep = rng.choice(a_cur, size=min(100, a_cur - 25), replace=False)
                fixed = [cur[i] for i in keep]
        else:
            n_keep = int(rng.integers(max(80, a_cur - 68), max(95, a_cur - 38)))
            keep = rng.choice(a_cur, size=n_keep, replace=False)
            fixed = [cur[i] for i in keep]

        blocked = mark_k6_blocked(fixed, valid_mask)
        free_ids = np.flatnonzero(~blocked)

        fixed_set = set(fixed)
        rem_cur = [u for u in cur if u not in fixed_set]
        if len(free_ids) > 1250:
            rng.shuffle(rem_cur)
            while len(free_ids) > 1050 and len(rem_cur) > 25:
                u_add = rem_cur.pop()
                fixed.append(u_add)
                blocked |= mark_k6_blocked([u_add], valid_mask)
                free_ids = np.flatnonzero(~blocked)

        need_min = a_cur - len(fixed)
        cur_set = set(cur)
        tl = time_per_round if len(free_ids) <= 750 else time_per_round * 1.8
        sub_sol, st, el = solve_k6_mis_cpsat(
            free_ids, time_limit=tl, num_workers=num_workers,
            warm_set=cur_set, bonus_out_set=cur_set, lb_hint=need_min
        )
        if not sub_sol:
            continue
        new_full = sorted(set(fixed) | set(sub_sol))
        changed = len(set(new_full) - cur_set)
        if len(new_full) > len(best):
            ver = verify_k6_witness(new_full)
            best = list(new_full)
            cur = list(new_full)
            print(
                f"    [LNS-Full:{label} rd={rd:2d}] *** NEW BEST a={ver['a']} (N10={ver['N10']}, rate={ver['rate10']:.6f}) *** "
                f"(|F|={len(free_ids)}, fix={len(fixed)}, chg={changed}, {st}, {el:.2f}s)",
                flush=True,
            )
            if save_k6_breakthrough_if_any(best, f"LNS_Full_{label}_rd{rd}"):
                return best
        elif len(new_full) >= a_cur and changed > 0:
            cur = list(new_full)
            if rd % 10 == 0 or changed >= 20:
                print(f"    [LNS-Full:{label} rd={rd:2d}] tunnel a={len(new_full)} (best={len(best)}, |F|={len(free_ids)}, fix={len(fixed)}, chg={changed}, {st}, {el:.2f}s)", flush=True)

    return best


def main():
    t0 = time.time()
    valid_mask = build_valid_k6_mask()
    pairs, _ = build_negi_pairs(valid_mask)
    print(f"=== SHARD B ATTACK 3: Free-Universe CP-SAT LNS on Q_negI ({len(pairs)} pairs) & Full K6 (16,450 verts) ===", flush=True)

    seeds = {}
    q_path = OUT_DIR / "k6_quotient_results.json"
    if q_path.exists():
        with open(q_path) as f:
            for rec in json.load(f):
                seeds[rec["name"]] = rec["vertices_ids"]
    b_path = OUT_DIR / "k6_berry_phason_results.json"
    if b_path.exists():
        with open(b_path) as f:
            bd = json.load(f)
            if bd.get("best_sol"):
                seeds["BerryPhason"] = bd["best_sol"]
    r_path = OUT_DIR / "ref367_sigma_k6_seeds.json"
    if r_path.exists():
        with open(r_path) as f:
            rd = json.load(f)
            if rd.get("full_ids"):
                seeds["ref367_sigma146"] = rd["full_ids"]
            if rd.get("negi_ids"):
                seeds["ref367_negi140"] = rd["negi_ids"]

    lns_results = []

    # 1. Run Q_{-I} Free-Universe CP-SAT LNS from Q_negI (71 pairs=142) and ref367_negi140 (70 pairs=140)
    for sname in ("Q_negI", "ref367_negi140"):
        if sname in seeds and len(seeds[sname]) > 0:
            t1 = time.time()
            sol = solve_negi_pair_lns(seeds[sname], pairs, valid_mask, label=sname, n_rounds=65, time_per_round=4.5, num_workers=10)
            ver = verify_k6_witness(sol)
            lns_results.append({"mode": f"Q_negI_from_{sname}", **ver, "elapsed_s": round(time.time() - t1, 1), "vertices_ids": sol})
            with open(OUT_DIR / "k6_lns_results.json", "w") as f:
                json.dump(lns_results, f, indent=2)
            if ver["a"] >= TARGET_A:
                break

    # 2. Run Full 16,450-vertex Free-Universe CP-SAT LNS from ref367_sigma146 (melting 5-cycles!) AND best Q_negI output!
    if not any(r["a"] >= TARGET_A for r in lns_results):
        full_seeds = []
        if "ref367_sigma146" in seeds:
            full_seeds.append(("ref367_sigma146", seeds["ref367_sigma146"]))
        # Best Q_negI LNS result (completely non-sigma-invariant!)
        if lns_results:
            best_negi = max(lns_results, key=lambda r: r["a"])
            full_seeds.append((best_negi["mode"], best_negi["vertices_ids"]))
        elif "Q_negI" in seeds:
            full_seeds.append(("Q_negI", seeds["Q_negI"]))

        for rank, (sname, sverts) in enumerate(full_seeds, 1):
            t1 = time.time()
            sol = solve_full_k6_lns(sverts, valid_mask, label=f"top{rank}_{sname}", n_rounds=70, time_per_round=5.0, num_workers=10, seed=4000 + rank * 97)
            ver = verify_k6_witness(sol)
            lns_results.append({"mode": f"Full_from_{sname}", **ver, "elapsed_s": round(time.time() - t1, 1), "vertices_ids": sol})
            with open(OUT_DIR / "k6_lns_results.json", "w") as f:
                json.dump(lns_results, f, indent=2)
            if ver["a"] >= TARGET_A:
                break

    out_path = OUT_DIR / "k6_lns_results.json"
    with open(out_path, "w") as f:
        json.dump(lns_results, f, indent=2)
    best_a = max((r["a"] for r in lns_results), default=0)
    print(f"\n=== SHARD B ATTACK 3 COMPLETE | Best a={best_a} (N10={5*best_a*best_a}, rate={(5*best_a*best_a)**0.1:.6f}) | elapsed={time.time()-t0:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
