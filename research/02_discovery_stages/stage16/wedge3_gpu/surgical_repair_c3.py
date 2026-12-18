#!/usr/bin/env python3
"""
Exact CP-SAT Pocket Surgery on final phase_c3_seeds.json near-IS witnesses:
  - d6: E=6 @ M=1115, E=8 @ M=1115, E=13 @ M=1115
  - d7: E=30 @ M=3700
  - d8: E=24 @ M=12135 (sym_spectral & tw367x33)
For each edge-cluster (and joint union of edge pockets), unlocks conflicting vertices C,
their radius-2 neighbors in I (cnt<=2 blockers B), and all free/near-free candidates U
whose remaining frozen-I block count == 0, solving exact MIS via OR-Tools CP-SAT!
"""
import itertools
import json
import time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

HANDOFF = Path("/home/callard/shannon/research/02_discovery_stages/stage16/shared_handoffs")
WDIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu")


def solve_pocket_mis(d, raw_ids, tag, max_unlock=260, time_s=8.0):
    t0 = time.time()
    nv = 7 ** d
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)

    def dec_batch(ids):
        arr = np.asarray(ids, dtype=np.int32)
        pts = np.empty((len(arr), d), dtype=np.int32)
        t = arr.copy()
        for k in range(d - 1, -1, -1):
            pts[:, k] = t % 7
            t //= 7
        return pts

    in_s = np.zeros(nv, dtype=bool)
    in_s[raw_ids] = True
    raw_arr = np.array(sorted(set(raw_ids)), dtype=np.int32)

    # Compute exact closed-neighborhood cnt[v] across ALL nv vertices!
    cnt = np.zeros(nv, dtype=np.uint8)
    raw_pts = dec_batch(raw_arr)
    for i0 in range(0, len(raw_pts), 256):
        blk = raw_pts[i0:i0 + 256]
        nbrs = ((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7
        # np.add.at handles duplicate hits inside a single block!
        np.add.at(cnt, nbrs.ravel(), 1)

    conf_verts = [int(v) for v in raw_arr if cnt[v] > 1]
    clean_raw_n = len(raw_arr) - len(conf_verts)
    print(f"\n[{tag}] d={d} M_raw={len(raw_arr)} conf_verts={len(conf_verts)} (clean_core={clean_raw_n})", flush=True)

    # Find low-cnt candidates U in 1- or 2-neighborhood of conf_verts (prioritize cnt<=2 so all edges fit budget!)
    c_pts = dec_batch(conf_verts)
    nbrs_c = np.unique((((c_pts[:, None, :] + offs[None, :, :]) % 7) @ pow7).ravel())
    cand_u = [int(u) for u in nbrs_c if (not in_s[u]) and cnt[u] <= (2 if len(conf_verts) > 20 else 3)]

    # For each cand_u, find its blockers in raw_arr!
    blockers = set(conf_verts)
    if cand_u:
        u_pts = dec_batch(cand_u)
        for i0 in range(0, len(u_pts), 256):
            blk = u_pts[i0:i0 + 256]
            nb = ((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7
            mask = in_s[nb]
            for v in np.unique(nb[mask]):
                blockers.add(int(v))

    # Also include 2-hop I-neighbors of conf_verts up to budget
    unlock_I = sorted(blockers)[:max_unlock]
    unlock_I_set = set(unlock_I)
    frozen_I = [int(v) for v in raw_arr if v not in unlock_I_set]

    # Recompute cnt_frozen on ALL nv from frozen_I
    frozen_blk = np.zeros(nv, dtype=bool)
    if frozen_I:
        f_pts = dec_batch(frozen_I)
        for i0 in range(0, len(f_pts), 256):
            blk = f_pts[i0:i0 + 256]
            frozen_blk[((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7] = True

    # Collect ALL vertices NOT blocked by frozen_I (includes ALL unlock_I + newly freed spots!)
    pool = [int(v) for v in np.flatnonzero(~frozen_blk)]
    # Verify frozen_I has 0 edges
    f_pts_all = dec_batch(frozen_I)
    in_f = np.zeros(nv, dtype=bool); in_f[frozen_I] = True
    f_hits = 0
    for i0 in range(0, len(f_pts_all), 256):
        blk = f_pts_all[i0:i0 + 256]
        f_hits += int(in_f[((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7].sum())
    assert f_hits == len(frozen_I), "Frozen core has edges!"

    # Cap pool if giant (prioritize unlock_I + lowest cnt vertices)
    if len(pool) > 1200:
        pool.sort(key=lambda v: (0 if v in unlock_I_set else 1, int(cnt[v])))
        pool = pool[:1200]
    pool_idx = {v: i for i, v in enumerate(pool)}
    p_pts = dec_batch(pool)

    # Build exact conflict edges inside pool
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(len(pool))]
    edges = 0
    for i0 in range(0, len(p_pts), 128):
        blk = p_pts[i0:i0 + 128]
        nb = ((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7
        for loc in range(len(blk)):
            u = pool[i0 + loc]
            ui = i0 + loc
            # Find unique neighbors in pool with index > ui
            for w in np.unique(nb[loc]):
                wi = pool_idx.get(int(w), -1)
                if wi > ui:
                    m.Add(x[ui] + x[wi] <= 1)
                    edges += 1
    m.Maximize(sum(x))
    sv = cp_model.CpSolver()
    sv.parameters.num_search_workers = 8
    sv.parameters.max_time_in_seconds = time_s
    st = sv.Solve(m)
    chosen = [pool[i] for i in range(len(pool)) if sv.Value(x[i]) == 1]
    full_sol = sorted(frozen_I + chosen)
    # Exact 0-edge check
    sol_pts = dec_batch(full_sol)
    in_sol = np.zeros(nv, dtype=bool); in_sol[full_sol] = True
    shits = 0
    for i0 in range(0, len(sol_pts), 256):
        blk = sol_pts[i0:i0 + 256]
        shits += int(in_sol[((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7].sum())
    assert shits == len(full_sol), "Edge in CP-SAT solution!"
    print(f"  frozen={len(frozen_I)} unlock_I={len(unlock_I)} pool={len(pool)} edges={edges} -> OPT={len(full_sol)} (status={sv.StatusName(st)}, {time.time()-t0:.2f}s)", flush=True)
    return full_sol


def main():
    with open(HANDOFF / "phase_c3_seeds.json") as f:
        dat = json.load(f)
    for k in ["d6", "d7", "d8"]:
        for it in dat[k]:
            d = int(it["d"])
            tag = it.get("tag", k)
            pts = np.asarray(it["raw_pts"], dtype=np.int32)
            pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
            raw_ids = sorted(int(v) for v in (pts @ pow7))
            # Only target low-edge near-IS (< 100 edges)
            if len(raw_ids) - len(it.get("purified_pts", [])) <= 100 and len(it.get("purified_pts", [])) < len(raw_ids):
                sol = solve_pocket_mis(d, raw_ids, tag, max_unlock=250, time_s=12.0)
                if (d == 6 and len(sol) > 1109) or (d == 7 and len(sol) > 3686) or (d == 8 and len(sol) > 12127):
                    print(f"  [BREAKTHROUGH!!] d={d} verified 0-edge M={len(sol)} ({tag})!")


if __name__ == "__main__":
    main()
