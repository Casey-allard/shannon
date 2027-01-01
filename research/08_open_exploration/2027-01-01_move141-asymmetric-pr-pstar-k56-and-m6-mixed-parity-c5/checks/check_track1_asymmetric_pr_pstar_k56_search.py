#!/usr/bin/env python3
r"""Move 141 Track 1 — Asymmetric P_R, P*, P_pair k = 4, 5, 6 Search:
Exact P_R k=4 sp<=3/full, Weighted Breakout Local Search (WBLS),
Warm-Started Maximal-Clique HiGHS MILP, and Exact Clique-LNS.

Strictly single-threaded (`threads = 1`, `random_seed = 14101`).
Every reported independent set is independently verified for pairwise
circular-L_inf >= 2 independence and exact arbitrary-precision Python `int` weight.
"""
from __future__ import annotations

import itertools
import json
import math
import random
import time
import warnings
from collections import Counter
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track1_results.json"

OCEAN_5 = 3.258858884021 ** 5  # ~ 367.55966

PENTAGONS: dict[str, dict[str, object]] = {
    "P_star": {"w": [359, 19, 8, 8, 348], "spacers": (1, 2, 3), "offset": 0, "I1": [(0,), (2,)]},
    "P_R": {"w": [327, 316, 8, 8, 19], "spacers": (2, 3, 4), "offset": 32, "I1": [(0,), (3,)]},
    "P_pair": {"w": [10, 1, 1, 1, 10], "spacers": (1, 2, 3), "offset": 0, "I1": [(0,), (2,)]},
}


def compute_theta_w(w: list[int]) -> tuple[float, list[float]]:
    wn = np.array(w, dtype=np.float64)
    s = np.sqrt(np.outer(wn, wn))
    X = cp.Variable((5, 5), PSD=True)
    cons = [cp.trace(X) == 1.0]
    for i in range(5):
        for j in range(i + 1, 5):
            if min(abs(i - j), 5 - abs(i - j)) == 1:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(s, X))), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status == cp.OPTIMAL
    p_opt = [float(X.value[i, i]) for i in range(5)]
    return float(prob.value), p_opt


def exact_weight_int(pt: tuple[int, ...], w: list[int]) -> int:
    res = 1
    for c in pt:
        res *= w[c]
    return res


def verify_c5_pts(pts: list[tuple[int, ...]], k: int, w: list[int]) -> int:
    assert len(set(pts)) == len(pts), "duplicate points!"
    if not pts:
        return 0
    arr = np.array(pts, dtype=np.int16)
    assert arr.shape[1] == k
    for i in range(len(pts) - 1):
        d = np.abs(arr[i] - arr[i + 1:])
        cd = np.minimum(d, 5 - d)
        assert bool(np.all(np.max(cd, axis=1) >= 2)), f"conflict at row {i}"
    return sum(exact_weight_int(p, w) for p in pts)


def summarize_pts(
    name: str,
    cfg: dict[str, object],
    k: int,
    pts: list[tuple[int, ...]],
    theta_w: float,
    mode: str,
    extra: dict[str, object] | None = None,
) -> dict[str, object]:
    w = cfg["w"]
    spacers = cfg["spacers"]
    off = int(cfg["offset"])
    aw = verify_c5_pts(pts, k, w)
    rate = aw ** (1.0 / k)
    eff = off + rate
    a1 = max(w[i] + w[(i + 2) % 5] for i in range(5))
    ws = [exact_weight_int(p, w) for p in pts]
    tot = sum(ws)
    p_emp = [float(sum(wi * sum(1 for x in p if x == c) for wi, p in zip(ws, pts))) / float(k * tot) for c in range(5)]
    sp_set = set(spacers)
    sp_hist = Counter(sum(1 for x in p if x in sp_set) for p in pts)
    top = sorted([(wi, p) for wi, p in zip(ws, pts)], reverse=True)[:12]
    rec: dict[str, object] = {
        "pentagon": name,
        "mode": mode,
        "k": k,
        "alpha_w": aw,
        "rate": rate,
        "eff_rate": eff,
        "c7_root": eff ** 0.2,
        "share_of_theta": rate / theta_w,
        "gap_closure": (rate - a1) / (theta_w - a1),
        "n_pts": len(pts),
        "spacer_hist": {str(r): int(sp_hist[r]) for r in sorted(sp_hist)},
        "p_emp": p_emp,
        "top_words": [{"w": int(tw), "pt": list(tp)} for tw, tp in top],
    }
    if extra:
        rec.update(extra)
    return rec


def enumerate_sparse_pts(k: int, spacers: tuple[int, ...], max_sp: int) -> list[tuple[int, ...]]:
    sp_set = set(spacers)
    bg = tuple(c for c in range(5) if c not in sp_set)
    pts: list[tuple[int, ...]] = []
    for r in range(min(max_sp, k) + 1):
        for pos in itertools.combinations(range(k), r):
            pos_set = set(pos)
            rem = [i for i in range(k) if i not in pos_set]
            for sp_vals in itertools.product(spacers, repeat=r):
                for bg_vals in itertools.product(bg, repeat=k - r):
                    arr = [0] * k
                    for p, v in zip(pos, sp_vals):
                        arr[p] = v
                    for p, v in zip(rem, bg_vals):
                        arr[p] = v
                    pts.append(tuple(arr))
    return pts


def build_cliques_for_subset(k: int, pts: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    """Exact deduplicated maximal 2^k-cliques intersecting >= 2 vertices in pts."""
    p5 = [5 ** (k - 1 - i) for i in range(k)]
    offs = list(itertools.product((0, 1), repeat=k))
    pt_to_idx: dict[int, int] = {}
    for idx, pt in enumerate(pts):
        code = 0
        for c, p in zip(pt, p5):
            code += c * p
        pt_to_idx[code] = idx
    clq_set: set[tuple[int, ...]] = set()
    if len(pts) * (2 ** k) > (5 ** k):
        for anc in itertools.product(range(5), repeat=k):
            vs = []
            for o in offs:
                code = 0
                for a, b, p in zip(anc, o, p5):
                    code += ((a + b) % 5) * p
                vi = pt_to_idx.get(code)
                if vi is not None:
                    vs.append(vi)
            if len(vs) >= 2:
                clq_set.add(tuple(sorted(vs)))
    else:
        seen_anc: set[int] = set()
        for pt in pts:
            for o in offs:
                acode = 0
                anc = [0] * k
                for j, (a, b, p) in enumerate(zip(pt, o, p5)):
                    v = (a - b) % 5
                    anc[j] = v
                    acode += v * p
                if acode in seen_anc:
                    continue
                seen_anc.add(acode)
                vs = []
                for o2 in offs:
                    code = 0
                    for a, b, p in zip(anc, o2, p5):
                        code += ((a + b) % 5) * p
                    vi = pt_to_idx.get(code)
                    if vi is not None:
                        vs.append(vi)
                if len(vs) >= 2:
                    clq_set.add(tuple(sorted(vs)))
    return sorted(clq_set)


def solve_highs_clique_milp(
    wt_ints: list[int],
    cliques: list[tuple[int, ...]],
    time_limit: float,
    hint: list[int] | None = None,
    seed: int = 14101,
) -> tuple[list[int], str, float]:
    nv = len(wt_ints)
    max_w = float(max(wt_ints))
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("random_seed", seed)
    h.setOptionValue("time_limit", float(time_limit))
    h.setOptionValue("mip_rel_gap", 1e-12)
    h.setOptionValue("mip_abs_gap", 1e-12)

    inf = highspy.kHighsInf
    costs = np.array([-float(wi) / max_w for wi in wt_ints], dtype=np.float64)
    h.addCols(
        nv,
        costs,
        np.zeros(nv, dtype=np.float64),
        np.ones(nv, dtype=np.float64),
        0,
        np.zeros(1, dtype=np.int32),
        np.zeros(0, dtype=np.int32),
        np.zeros(0, dtype=np.float64),
    )
    h.changeColsIntegrality(
        nv,
        np.arange(nv, dtype=np.int32),
        np.full(nv, highspy.HighsVarType.kInteger, dtype=highspy.HighsVarType),
    )
    if cliques:
        nc = len(cliques)
        starts = np.zeros(nc, dtype=np.int32)
        inds_list: list[int] = []
        pos = 0
        for ri, clq in enumerate(cliques):
            starts[ri] = pos
            inds_list.extend(clq)
            pos += len(clq)
        inds = np.array(inds_list, dtype=np.int32)
        vals = np.ones(pos, dtype=np.float64)
        h.addRows(nc, np.full(nc, -inf, dtype=np.float64), np.ones(nc, dtype=np.float64), pos, starts, inds, vals)

    if hint is not None:
        sol = highspy.HighsSolution()
        sol.col_value = [float(x) for x in hint]
        h.setSolution(sol)

    t0 = time.perf_counter()
    h.run()
    dt = time.perf_counter() - t0
    st = str(h.getModelStatus()).split(".")[-1]
    sol_out = h.getSolution()
    if sol_out.value_valid:
        return [i for i, v in enumerate(sol_out.col_value) if v > 0.5], st, dt
    if hint is not None:
        return [i for i, v in enumerate(hint) if v == 1], st + "_HINT", dt
    return [], st, dt


def build_neighbors(pts: list[tuple[int, ...]], k: int) -> list[list[int]]:
    """Build exact adjacency lists on an induced subgraph of C_5^k."""
    nv = len(pts)
    if nv == 3125 and k == 5:
        p5 = np.array([625, 125, 25, 5, 1], dtype=np.int32)
        coords = np.array(pts, dtype=np.int16)
        offs = np.array(list(itertools.product((-1, 0, 1), repeat=k)), dtype=np.int16)
        offs = offs[np.any(offs != 0, axis=1)]
        nb_arr = (((coords[:, None, :] + offs[None, :, :]) % 5) @ p5).astype(np.int32)
        return [row.tolist() for row in nb_arr]
    arr = np.array(pts, dtype=np.int16)
    nb: list[list[int]] = [[] for _ in range(nv)]
    for i in range(nv - 1):
        d = np.abs(arr[i] - arr[i + 1:])
        cd = np.minimum(d, 5 - d)
        hits = np.where(np.max(cd, axis=1) <= 1)[0] + (i + 1)
        for j in hits.tolist():
            nb[i].append(j)
            nb[j].append(i)
    return nb


def weighted_bls(
    pts: list[tuple[int, ...]],
    nb: list[list[int]],
    wt_ints: list[int],
    seeds_list: list[list[int]],
    time_limit_total: float,
    rng_seed: int = 14102,
) -> tuple[list[int], int, int]:
    """Multi-restart Weighted Breakout Local Search using 1-for-k & 2-for-k swaps + greedy weight refill."""
    nv = len(pts)
    rng = random.Random(rng_seed)
    t_start = time.perf_counter()
    per_restart = time_limit_total / max(1, len(seeds_list))
    order_by_w = sorted(range(nv), key=lambda i: -wt_ints[i])

    global_best_set: list[int] = []
    global_best_w = -1
    total_steps = 0

    for ri, init_idx in enumerate(seeds_list):
        t0 = time.perf_counter()
        in_set = [False] * nv
        blocked = [0] * nv
        cur_w = 0

        def add_v(v: int) -> None:
            nonlocal cur_w
            in_set[v] = True
            cur_w += wt_ints[v]
            for u in nb[v]:
                blocked[u] += 1

        def rem_v(v: int) -> None:
            nonlocal cur_w
            in_set[v] = False
            cur_w -= wt_ints[v]
            for u in nb[v]:
                blocked[u] -= 1

        # Load initial valid subset and greedily complete
        for v in init_idx:
            if not in_set[v] and blocked[v] == 0:
                add_v(v)
        for v in order_by_w:
            if not in_set[v] and blocked[v] == 0:
                add_v(v)

        if cur_w > global_best_w:
            global_best_w = cur_w
            global_best_set = [i for i in range(nv) if in_set[i]]

        tabu = [0] * nv
        step = 0
        last_imp = 0
        heavy_v = order_by_w[0]

        while (time.perf_counter() - t0 < per_restart) and (time.perf_counter() - t_start < time_limit_total):
            step += 1
            total_steps += 1
            # Build candidate list: vertices blocked by 1 or 2 members of S (prioritize top weights!)
            cands = []
            # Sample mix of high-weight vertices and random 1/2-blocked vertices
            n_top = min(60, nv)
            for idx in range(n_top):
                v = order_by_w[idx]
                if not in_set[v] and 1 <= blocked[v] <= 2 and tabu[v] <= step:
                    cands.append(v)
            for _ in range(28):
                v = rng.randrange(nv)
                if not in_set[v] and 1 <= blocked[v] <= 2 and tabu[v] <= step:
                    cands.append(v)

            best_move = None
            best_delta = -10 ** 30
            if cands:
                # Test up to 16 candidates
                rng.shuffle(cands)
                for v in cands[:16]:
                    blockers = [u for u in nb[v] if in_set[u]]
                    # Never drop heavy_v unless it is rare (allow 10% chance if not improving)
                    if heavy_v in blockers and rng.random() > 0.08:
                        continue
                    # Remove blockers tentatively, add v, greedily refill from freed neighbors!
                    for u in blockers:
                        rem_v(u)
                    add_v(v)
                    freed = []
                    seen_f = set()
                    for u in blockers:
                        for w in nb[u]:
                            if not in_set[w] and blocked[w] == 0 and w not in seen_f:
                                seen_f.add(w)
                                freed.append(w)
                    freed.sort(key=lambda x: -wt_ints[x])
                    added = [v]
                    for w in freed:
                        if not in_set[w] and blocked[w] == 0:
                            add_v(w)
                            added.append(w)
                    delta = cur_w - (cur_w - (sum(wt_ints[x] for x in added) - sum(wt_ints[x] for x in blockers)))
                    # Direct delta:
                    delta = sum(wt_ints[x] for x in added) - sum(wt_ints[x] for x in blockers)
                    # Revert
                    for x in added:
                        rem_v(x)
                    for u in blockers:
                        add_v(u)
                    if delta > best_delta:
                        best_delta = delta
                        best_move = (blockers, added)
                        if delta > 0:
                            break

            if best_move is not None and (best_delta >= 0 or step - last_imp > 15):
                blockers, added = best_move
                for u in blockers:
                    rem_v(u)
                    tabu[u] = step + rng.randint(6, 14)
                for x in added:
                    add_v(x)
                if cur_w > global_best_w:
                    global_best_w = cur_w
                    global_best_set = [i for i in range(nv) if in_set[i]]
                    last_imp = step
            else:
                # Perturb: drop 2..4 non-heavy vertices
                cur_members = [i for i in range(nv) if in_set[i] and i != heavy_v]
                if cur_members:
                    k_drop = min(len(cur_members), rng.randint(2, 4))
                    for u in rng.sample(cur_members, k_drop):
                        rem_v(u)
                        tabu[u] = step + rng.randint(8, 16)
                    free_pool = [w for w in order_by_w[:400] if not in_set[w] and blocked[w] == 0]
                    rng.shuffle(free_pool)
                    for w in free_pool:
                        if not in_set[w] and blocked[w] == 0:
                            add_v(w)
                    for w in order_by_w:
                        if not in_set[w] and blocked[w] == 0:
                            add_v(w)
                    if cur_w > global_best_w:
                        global_best_w = cur_w
                        global_best_set = [i for i in range(nv) if in_set[i]]
                        last_imp = step

            if step - last_imp >= 600:
                last_imp = step
                cur_members = [i for i in range(nv) if in_set[i] and i != heavy_v]
                if cur_members:
                    k_drop = min(len(cur_members), rng.randint(3, 6))
                    for u in rng.sample(cur_members, k_drop):
                        rem_v(u)
                        tabu[u] = step + rng.randint(10, 20)
                    for w in order_by_w:
                        if not in_set[w] and blocked[w] == 0:
                            add_v(w)
                    if cur_w > global_best_w:
                        global_best_w = cur_w
                        global_best_set = [i for i in range(nv) if in_set[i]]

    return global_best_set, global_best_w, total_steps


def clique_lns(
    pts_all: list[tuple[int, ...]],
    k: int,
    w: list[int],
    spacers: tuple[int, ...],
    init_pts: list[tuple[int, ...]],
    n_rounds: int,
    tl_per_round: float,
    max_free: int = 500,
    seed: int = 14103,
) -> tuple[list[tuple[int, ...]], int, list[dict[str, object]]]:
    """Exact Maximal-Clique Large Neighborhood Search over pts_all."""
    rng = random.Random(seed)
    sp_set = set(spacers)
    pt_to_all = {p: i for i, p in enumerate(pts_all)}
    wt_all = [exact_weight_int(p, w) for p in pts_all]
    sp_cnt = [sum(1 for x in p if x in sp_set) for p in pts_all]
    order_w = sorted(range(len(pts_all)), key=lambda i: -wt_all[i])
    sp01 = [i for i in order_w if sp_cnt[i] <= 1]

    best_pts = list(init_pts)
    best_w = verify_c5_pts(best_pts, k, w)
    history = []

    for rd in range(n_rounds):
        inc_idx = [pt_to_all[p] for p in best_pts]
        # Freeze 35..60% of incumbent vertices (always alternate random vs coordinate-slice freezing!)
        if rd % 2 == 0 and len(inc_idx) >= 4:
            frac = rng.uniform(0.35, 0.60)
            n_frz = int(len(inc_idx) * frac)
            frozen = set(rng.sample(inc_idx, n_frz))
        else:
            coord = rd % k
            keep_c = 0 if rd % 4 == 1 else rng.choice([0, 4])
            frozen = {i for i in inc_idx if pts_all[i][coord] == keep_c}
            if len(frozen) > int(0.75 * len(inc_idx)):
                frozen = set(rng.sample(list(frozen), int(0.6 * len(inc_idx))))

        # Collect free pool: un-frozen incumbent + unblocked sp<=1 + high-weight unblocked vertices
        frz_arr = np.array([pts_all[i] for i in frozen], dtype=np.int16) if frozen else None

        def is_ok_vs_frozen(vi: int) -> bool:
            if frz_arr is None:
                return True
            d = np.abs(frz_arr - np.array(pts_all[vi], dtype=np.int16))
            return bool(np.all(np.max(np.minimum(d, 5 - d), axis=1) >= 2))

        free_set = [i for i in inc_idx if i not in frozen]
        free_seen = set(free_set)
        for i in sp01:
            if len(free_set) >= max_free:
                break
            if i not in free_seen and i not in frozen and is_ok_vs_frozen(i):
                free_set.append(i)
                free_seen.add(i)
        # Add random mix of high-weight sp=2,3 and random unblocked vertices
        for i in order_w[:1200]:
            if len(free_set) >= max_free:
                break
            if i not in free_seen and i not in frozen and is_ok_vs_frozen(i):
                free_set.append(i)
                free_seen.add(i)
        # Small random tail for exploration (esp sp=3,4)
        if len(free_set) < max_free:
            rem = [i for i in range(len(pts_all)) if i not in free_seen and i not in frozen]
            rng.shuffle(rem)
            for i in rem:
                if len(free_set) >= max_free:
                    break
                if is_ok_vs_frozen(i):
                    free_set.append(i)
                    free_seen.add(i)

        free_pts = [pts_all[i] for i in free_set]
        free_w = [wt_all[i] for i in free_set]
        inc_free_set = set(i for i in inc_idx if i not in frozen)
        hint = [1 if i in inc_free_set else 0 for i in free_set]
        clqs = build_cliques_for_subset(k, free_pts)
        chosen, st, dt = solve_highs_clique_milp(free_w, clqs, time_limit=tl_per_round, hint=hint, seed=seed + rd)
        cand_pts = [pts_all[i] for i in frozen] + [free_pts[ci] for ci in chosen]
        cand_w = verify_c5_pts(cand_pts, k, w)
        improved = cand_w > best_w
        if improved:
            best_pts = cand_pts
            best_w = cand_w
        history.append({
            "round": rd,
            "n_frozen": len(frozen),
            "n_free": len(free_set),
            "n_cliques": len(clqs),
            "status": st,
            "solve_s": round(dt, 2),
            "alpha_w": cand_w,
            "rate": cand_w ** (1.0 / k),
            "improved": improved,
        })
    return best_pts, best_w, history


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 141 Track 1: Asymmetric P_R, P*, P_pair k = 4, 5, 6 Search ===")

    theta_info = {}
    for name, cfg in PENTAGONS.items():
        tw, p_opt = compute_theta_w(cfg["w"])
        theta_info[name] = {"theta_w": tw, "eff_theta_w": cfg["offset"] + tw, "p_opt": p_opt}

    # Part 1A: Exact k = 2, 3, 4 seeds (and exact P_R k=4 sp<=3 + full warm-start!)
    print("\nPart 1A: Exact k = 2, 3, 4 Seeds & P_R k = 4 sp <= 3 / full:")
    exact_pts: dict[tuple[str, int], list[tuple[int, ...]]] = {}
    part_1a = []
    for name in ("P_R", "P_star", "P_pair"):
        cfg = PENTAGONS[name]
        w = cfg["w"]
        tw = theta_info[name]["theta_w"]
        for k in (2, 3):
            pts = list(itertools.product(range(5), repeat=k))
            clqs = build_cliques_for_subset(k, pts)
            ch, st, dt = solve_highs_clique_milp([exact_weight_int(p, w) for p in pts], clqs, 5.0)
            pk = [pts[i] for i in ch]
            exact_pts[(name, k)] = pk
            rec = summarize_pts(name, cfg, k, pk, tw, "full", {"status": st, "solve_s": round(dt, 3)})
            part_1a.append(rec)
            print(f"  {name:6s} k={k} full  : st={st:10s} aw={rec['alpha_w']:12d} eff={rec['eff_rate']:.6f} ({dt:.2f}s)", flush=True)

    # P_R k=4 sp<=2 -> sp<=3 -> full
    pr_cfg = PENTAGONS["P_R"]
    pr_tw = theta_info["P_R"]["theta_w"]
    pts_pr_sp2 = enumerate_sparse_pts(4, pr_cfg["spacers"], 2)
    ch, st, dt = solve_highs_clique_milp([exact_weight_int(p, pr_cfg["w"]) for p in pts_pr_sp2], build_cliques_for_subset(4, pts_pr_sp2), 10.0)
    pk_pr_sp2 = [pts_pr_sp2[i] for i in ch]
    r_pr_sp2 = summarize_pts("P_R", pr_cfg, 4, pk_pr_sp2, pr_tw, "sp<=2", {"status": st, "solve_s": round(dt, 3)})
    part_1a.append(r_pr_sp2)
    assert r_pr_sp2["alpha_w"] == 12619324481
    print(f"  P_R    k=4 sp<=2 : st={st:10s} aw={r_pr_sp2['alpha_w']:14d} eff={r_pr_sp2['eff_rate']:.6f} |IS|={r_pr_sp2['n_pts']} ({dt:.2f}s)", flush=True)

    pts_pr_sp3 = enumerate_sparse_pts(4, pr_cfg["spacers"], 3)
    ws = set(pk_pr_sp2)
    ch, st, dt = solve_highs_clique_milp([exact_weight_int(p, pr_cfg["w"]) for p in pts_pr_sp3], build_cliques_for_subset(4, pts_pr_sp3), 25.0, hint=[1 if p in ws else 0 for p in pts_pr_sp3])
    pk_pr_sp3 = [pts_pr_sp3[i] for i in ch]
    r_pr_sp3 = summarize_pts("P_R", pr_cfg, 4, pk_pr_sp3, pr_tw, "sp<=3", {"status": st, "solve_s": round(dt, 3)})
    part_1a.append(r_pr_sp3)
    print(f"  P_R    k=4 sp<=3 : st={st:10s} aw={r_pr_sp3['alpha_w']:14d} eff={r_pr_sp3['eff_rate']:.6f} |IS|={r_pr_sp3['n_pts']} ({dt:.2f}s)", flush=True)

    pts_pr_full = list(itertools.product(range(5), repeat=4))
    ws = set(pk_pr_sp3)
    ch, st, dt = solve_highs_clique_milp([exact_weight_int(p, pr_cfg["w"]) for p in pts_pr_full], build_cliques_for_subset(4, pts_pr_full), 30.0, hint=[1 if p in ws else 0 for p in pts_pr_full])
    pk_pr_full = [pts_pr_full[i] for i in ch]
    exact_pts[("P_R", 4)] = pk_pr_full
    r_pr_full = summarize_pts("P_R", pr_cfg, 4, pk_pr_full, pr_tw, "full", {"status": st, "solve_s": round(dt, 3)})
    part_1a.append(r_pr_full)
    print(f"  P_R    k=4 full  : st={st:10s} aw={r_pr_full['alpha_w']:14d} eff={r_pr_full['eff_rate']:.6f} |IS|={r_pr_full['n_pts']} ({dt:.2f}s)", flush=True)

    # P_star k=4 sp<=3 (reproduce exact 18,172,109,761 as seed)
    ps_cfg = PENTAGONS["P_star"]
    ps_tw = theta_info["P_star"]["theta_w"]
    pts_ps_sp3 = enumerate_sparse_pts(4, ps_cfg["spacers"], 3)
    ch, st, dt = solve_highs_clique_milp([exact_weight_int(p, ps_cfg["w"]) for p in pts_ps_sp3], build_cliques_for_subset(4, pts_ps_sp3), 22.0)
    pk_ps_sp3 = [pts_ps_sp3[i] for i in ch]
    exact_pts[("P_star", 4)] = pk_ps_sp3
    r_ps_sp3 = summarize_pts("P_star", ps_cfg, 4, pk_ps_sp3, ps_tw, "sp<=3", {"status": st, "solve_s": round(dt, 3)})
    part_1a.append(r_ps_sp3)
    print(f"  P_star k=4 sp<=3 : st={st:10s} aw={r_ps_sp3['alpha_w']:14d} eff={r_ps_sp3['eff_rate']:.6f} |IS|={r_ps_sp3['n_pts']} ({dt:.2f}s)", flush=True)

    # P_pair k=4 full
    pp_cfg = PENTAGONS["P_pair"]
    pp_tw = theta_info["P_pair"]["theta_w"]
    pts_pp_full = list(itertools.product(range(5), repeat=4))
    ch, st, dt = solve_highs_clique_milp([exact_weight_int(p, pp_cfg["w"]) for p in pts_pp_full], build_cliques_for_subset(4, pts_pp_full), 15.0)
    exact_pts[("P_pair", 4)] = [pts_pp_full[i] for i in ch]

    # Part 1B: Asymmetric k = 5 (N = 3,125) WBLS + sp<=2 MILP + Clique-LNS
    print("\nPart 1B: Asymmetric k = 5 (N = 3,125) WBLS + sp<=2 MILP + Exact Clique-LNS:")
    pts5_all = list(itertools.product(range(5), repeat=5))
    pt5_to_i = {p: i for i, p in enumerate(pts5_all)}
    nb5 = build_neighbors(pts5_all, 5)
    best_k5: dict[str, list[tuple[int, ...]]] = {}
    part_1b = []

    for name in ("P_R", "P_star", "P_pair"):
        cfg = PENTAGONS[name]
        w = cfg["w"]
        tw = theta_info[name]["theta_w"]
        wt5 = [exact_weight_int(p, w) for p in pts5_all]
        i1 = cfg["I1"]
        seed_41 = [pt5_to_i[a + b] for a in exact_pts[(name, 4)] for b in i1]
        seed_23 = [pt5_to_i[a + b] for a in exact_pts[(name, 2)] for b in exact_pts[(name, 3)]]
        seed_cold = [0]

        best_idx, best_w_bls, n_steps = weighted_bls(pts5_all, nb5, wt5, [seed_41, seed_23, seed_cold], time_limit_total=12.0, rng_seed=14110)
        bls_pts = [pts5_all[i] for i in best_idx]
        r_bls = summarize_pts(name, cfg, 5, bls_pts, tw, "k5_wbls", {"steps": n_steps})
        part_1b.append(r_bls)
        print(f"  {name:6s} k=5 WBLS    : aw={r_bls['alpha_w']:16d} eff={r_bls['eff_rate']:.6f} c7={r_bls['c7_root']:.8f} |IS|={r_bls['n_pts']} ({n_steps} steps)", flush=True)

        inc_pts = bls_pts
        inc_w = int(r_bls["alpha_w"])

        # Warm-started exact k=5 sp<=2 MILP (for P_R and P_star)
        if name in ("P_R", "P_star"):
            pts5_sp2 = enumerate_sparse_pts(5, cfg["spacers"], 2)
            sp_set = set(cfg["spacers"])
            inc_sp2 = {p for p in inc_pts if sum(1 for x in p if x in sp_set) <= 2}
            ch, st, dt = solve_highs_clique_milp(
                [exact_weight_int(p, w) for p in pts5_sp2],
                build_cliques_for_subset(5, pts5_sp2),
                time_limit=25.0,
                hint=[1 if p in inc_sp2 else 0 for p in pts5_sp2],
            )
            sp2_pts = [pts5_sp2[i] for i in ch]
            # Greedy refill from full k=5
            in_m = np.zeros(3125, dtype=bool)
            for p in sp2_pts:
                in_m[pt5_to_i[p]] = True
            sp2_arr = np.array(sp2_pts, dtype=np.int16)
            for vi in sorted(range(3125), key=lambda i: -wt5[i]):
                if in_m[vi]:
                    continue
                d = np.abs(sp2_arr - np.array(pts5_all[vi], dtype=np.int16))
                if bool(np.all(np.max(np.minimum(d, 5 - d), axis=1) >= 2)):
                    sp2_pts.append(pts5_all[vi])
                    sp2_arr = np.vstack([sp2_arr, np.array(pts5_all[vi], dtype=np.int16)])
                    in_m[vi] = True
            r_sp2 = summarize_pts(name, cfg, 5, sp2_pts, tw, "k5_sp<=2_milp+refill", {"status": st, "solve_s": round(dt, 2)})
            part_1b.append(r_sp2)
            print(f"  {name:6s} k=5 sp<=2+rf: aw={r_sp2['alpha_w']:16d} eff={r_sp2['eff_rate']:.6f} c7={r_sp2['c7_root']:.8f} |IS|={r_sp2['n_pts']} st={st} ({dt:.2f}s)", flush=True)
            if int(r_sp2["alpha_w"]) > inc_w:
                inc_pts = sp2_pts
                inc_w = int(r_sp2["alpha_w"])

        # Exact Clique-LNS on full k = 5
        n_rds = 8 if name in ("P_R", "P_star") else 4
        lns_pts, lns_w, lns_hist = clique_lns(pts5_all, 5, w, cfg["spacers"], inc_pts, n_rounds=n_rds, tl_per_round=4.0, max_free=520, seed=14120)
        best_k5[name] = lns_pts
        r_lns = summarize_pts(name, cfg, 5, lns_pts, tw, "k5_clique_lns", {"lns_rounds": lns_hist})
        part_1b.append(r_lns)
        print(f"  {name:6s} k=5 LNS     : aw={r_lns['alpha_w']:16d} eff={r_lns['eff_rate']:.6f} c7={r_lns['c7_root']:.8f} |IS|={r_lns['n_pts']} hist={r_lns['spacer_hist']}", flush=True)

    # Part 1C: Asymmetric k = 6 (sp <= 2: 2,592v) WBLS + Clique-LNS + sp=3 greedy refill
    print("\nPart 1C: Asymmetric k = 6 (sp <= 2: 2,592v) WBLS + Clique-LNS + sp=3 refill:")
    part_1c = []
    for name in ("P_R", "P_star"):
        cfg = PENTAGONS[name]
        w = cfg["w"]
        tw = theta_info[name]["theta_w"]
        spacers = cfg["spacers"]
        sp_set = set(spacers)
        pts6_sp2 = enumerate_sparse_pts(6, spacers, 2)
        p6_to_i = {p: i for i, p in enumerate(pts6_sp2)}
        wt6 = [exact_weight_int(p, w) for p in pts6_sp2]
        nb6 = build_neighbors(pts6_sp2, 6)

        i1 = cfg["I1"]
        seeds6 = []
        for raw_seed in (
            [a + b for a in best_k5[name] for b in i1],
            [a + b for a in exact_pts[(name, 2)] for b in exact_pts[(name, 4)]],
            [a + b for a in exact_pts[(name, 3)] for b in exact_pts[(name, 3)]],
        ):
            seeds6.append([p6_to_i[p] for p in raw_seed if p in p6_to_i])
        seeds6.append([0])

        best_idx, _, n_steps = weighted_bls(pts6_sp2, nb6, wt6, seeds6, time_limit_total=10.0, rng_seed=14130)
        bls6_pts = [pts6_sp2[i] for i in best_idx]
        r_bls6 = summarize_pts(name, cfg, 6, bls6_pts, tw, "k6_sp<=2_wbls", {"steps": n_steps})
        part_1c.append(r_bls6)
        print(f"  {name:6s} k=6 sp<=2 WBLS: aw={r_bls6['alpha_w']:18d} eff={r_bls6['eff_rate']:.6f} c7={r_bls6['c7_root']:.8f} |IS|={r_bls6['n_pts']} ({n_steps} steps)", flush=True)

        lns6_pts, _, lns6_hist = clique_lns(pts6_sp2, 6, w, spacers, bls6_pts, n_rounds=6, tl_per_round=4.0, max_free=450, seed=14140)
        # Check greedy sp=3 refill into remaining holes
        pts6_sp3_only = [p for p in enumerate_sparse_pts(6, spacers, 3) if sum(1 for x in p if x in sp_set) == 3]
        pts6_sp3_only.sort(key=lambda p: -exact_weight_int(p, w))
        arr_cur = np.array(lns6_pts, dtype=np.int16)
        added_sp3 = 0
        for p in pts6_sp3_only:
            d = np.abs(arr_cur - np.array(p, dtype=np.int16))
            if bool(np.all(np.max(np.minimum(d, 5 - d), axis=1) >= 2)):
                lns6_pts.append(p)
                arr_cur = np.vstack([arr_cur, np.array(p, dtype=np.int16)])
                added_sp3 += 1

        r_lns6 = summarize_pts(name, cfg, 6, lns6_pts, tw, "k6_clique_lns+sp3refill", {"lns_rounds": lns6_hist, "added_sp3": added_sp3})
        part_1c.append(r_lns6)
        print(f"  {name:6s} k=6 LNS+sp3rf : aw={r_lns6['alpha_w']:18d} eff={r_lns6['eff_rate']:.6f} c7={r_lns6['c7_root']:.8f} |IS|={r_lns6['n_pts']} (+{added_sp3} sp3) hist={r_lns6['spacer_hist']}", flush=True)

    out = {
        "total_s": time.perf_counter() - t0,
        "ocean_5": OCEAN_5,
        "theta_info": theta_info,
        "part_1a_seeds_and_k4": part_1a,
        "part_1b_k5": part_1b,
        "part_1c_k6": part_1c,
    }
    with OUT_JSON.open("w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"\nTrack 1 DONE in {out['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
