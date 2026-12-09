#!/usr/bin/env python3
"""
d6_global_hyperplane_lns.py
Global Codimension-1 (Complete 5D Torus Hyperplane x_a = r_a) CP-SAT LNS on C_7^6!
Every move drops an ENTIRE 5D torus slice x_a = r_a (~95..205 vertices of S, |U| ~ 700..1,600)
wrapping completely around all 5 remaining torus dimensions, and solves with exact 2^6-hypercube cliques!
Tests all 42 global 5D hyperplanes in parallel across 12 workers, iterating whenever any +1 hits!
"""
import itertools
import json
import multiprocessing as mp
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

POW7 = np.array([7 ** (5 - c) for c in range(6)], dtype=np.int64)
BITS6 = np.array(list(itertools.product((0, 1), repeat=6)), dtype=np.int8)
OFFS6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int8)
N6 = 7 ** 6


def verify_indep(arr):
    ids = (arr.astype(np.int64) * POW7[None, :]).sum(axis=1)
    if len(np.unique(ids)) != len(arr):
        return False
    for i in range(0, len(arr), 256):
        ch = arr[i:i + 256]
        df = np.abs(ch[:, None, :].astype(np.int16) - arr[None, :, :].astype(np.int16))
        cl = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
        for r in range(len(ch)):
            cl[r, i + r] = False
        if np.any(cl):
            return False
    return True


def build_cliques_fast(u_coords):
    m = len(u_coords)
    c_coords = (u_coords[:, None, :] - BITS6[None, :, :]) % 7
    cube_ids = (c_coords.astype(np.int64) * POW7[None, None, :]).sum(axis=2)
    flat_c = cube_ids.ravel()
    flat_i = np.repeat(np.arange(m, dtype=np.int32), 64)
    order = np.argsort(flat_c, kind="quicksort")
    sc = flat_c[order]
    si = flat_i[order]
    breaks = np.flatnonzero(sc[1:] != sc[:-1]) + 1
    starts = np.r_[0, breaks]
    ends = np.r_[breaks, len(sc)]
    multi = np.flatnonzero((ends - starts) >= 2)
    uniq = set()
    for idx in multi:
        uniq.add(tuple(int(x) for x in si[int(starts[idx]):int(ends[idx])]))
    return uniq


def solve_slice_job(args):
    ax, val, S_coords, t_solve, seed, shear_mode = args
    rng = np.random.default_rng(seed)
    t0 = time.time()
    arr = np.array(S_coords, dtype=np.int8)
    blk = np.zeros(N6, dtype=np.int16)
    for row in arr:
        nb = (((row[None, :] + OFFS6) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
        blk[nb] += 1

    drop_mask = (arr[:, ax] == val)
    dropped = arr[drop_mask]
    kept = arr[~drop_mask]
    k_drop = len(dropped)

    freed = []
    for row in dropped:
        nb = (((row[None, :] + OFFS6) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
        blk[nb] -= 1
        z = nb[blk[nb] == 0]
        if len(z) > 0:
            freed.append(z)
    U = np.concatenate(freed) if freed else np.zeros(0, dtype=np.int64)
    m = len(U)

    u_coords = np.zeros((m, 6), dtype=np.int8)
    x_tmp = U.copy()
    for c in range(6):
        u_coords[:, c] = x_tmp // POW7[c]
        x_tmp %= POW7[c]

    uniq_clq = build_cliques_fast(u_coords)
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(m)]
    for clq in uniq_clq:
        if len(clq) == 2:
            model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
        else:
            model.AddAtMostOne([x[i] for i in clq])

    drop_ids = set(int(z) for z in (dropped.astype(np.int64) * POW7[None, :]).sum(axis=1))
    for i, u in enumerate(U):
        model.AddHint(x[i], 1 if int(u) in drop_ids else 0)

    if shear_mode:
        coeffs = [10000 + (0 if int(u) in drop_ids else 15) + int(rng.integers(0, 6)) for u in U]
        model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))
    else:
        model.Maximize(sum(x))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = t_solve
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = int(rng.integers(1, 1000000))
    st = solver.Solve(model)

    best_k = k_drop
    new_arr = None
    n_diff = 0
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        chosen = [i for i in range(m) if solver.Value(x[i]) == 1]
        best_k = len(chosen)
        if best_k >= k_drop:
            chosen_ids = set(int(U[i]) for i in chosen)
            n_diff = len(chosen_ids - drop_ids)
            if best_k > k_drop or (shear_mode and n_diff > 0):
                new_arr = np.vstack([kept, u_coords[chosen]])
    return {
        "ax": ax, "val": val, "k_drop": k_drop, "m": m, "best_k": best_k,
        "delta": best_k - k_drop, "n_diff": n_diff, "status": solver.StatusName(st),
        "elapsed": time.time() - t0, "new_arr": new_arr.tolist() if new_arr is not None else None,
    }


def main():
    seed_path = sys.argv[1]
    out_path = sys.argv[2]
    t_solve = float(sys.argv[3]) if len(sys.argv) > 3 else 6.0
    n_rounds = int(sys.argv[4]) if len(sys.argv) > 4 else 3

    cur_coords = json.load(open(seed_path))["vertices"]
    cur_sz = len(cur_coords)
    best_coords = cur_coords
    best_sz = cur_sz
    t_all = time.time()
    print(f"[d6_global_hyperplane_lns] Start |S|={cur_sz} from {seed_path}, {n_rounds} rounds x 42 hyperplanes (t={t_solve}s, 12T)", flush=True)

    rng_main = np.random.default_rng(20261119)
    last_slice = None
    for rnd in range(1, n_rounds + 1):
        arr = np.array(cur_coords, dtype=np.int8)
        slices = [(ax, val, int(np.sum(arr[:, ax] == val))) for ax in range(6) for val in range(7)]
        slices.sort(key=lambda t: t[2])  # sparsest slices first (smallest |U|, fastest OPT!)
        shear = True
        jobs = [(ax, val, cur_coords, t_solve, 20266100 + rnd * 1000 + i * 37, shear)
                for i, (ax, val, _) in enumerate(slices)]

        with mp.Pool(processes=12) as pool:
            res = pool.map(solve_slice_job, jobs)

        gains = [r for r in res if r["delta"] > 0]
        opts = sum(1 for r in res if r["status"] == "OPTIMAL")
        movers = [r for r in res if r["new_arr"] is not None and r["n_diff"] > 0 and (r["ax"], r["val"]) != last_slice]
        print(f"  [R{rnd:02d} {time.time()-t_all:5.1f}s] OPT={opts}/42 | gains={len(gains)} | movers={len(movers)} | "
              f"k_drop in [{min(r['k_drop'] for r in res)}, {max(r['k_drop'] for r in res)}] | "
              f"|U| in [{min(r['m'] for r in res)}, {max(r['m'] for r in res)}]", flush=True)

        if gains:
            gains.sort(key=lambda r: (-r["delta"], -r["n_diff"]))
            top = gains[0]
            cand_arr = np.array(top["new_arr"], dtype=np.int8)
            assert verify_indep(cand_arr), "Verification failed!"
            cur_coords = top["new_arr"]
            cur_sz = len(cur_coords)
            last_slice = (top["ax"], top["val"])
            if cur_sz > best_sz:
                best_sz = cur_sz
                best_coords = cur_coords
                min1d = min(int(np.sum(cand_arr[:, c] == r)) for c in range(6) for r in range(7))
                s_set = set(tuple(int(x) for x in row) for row in cand_arr)
                raw_inv = sum(1 for row in cand_arr if tuple((7 - int(x)) % 7 for x in row) in s_set)
                print(f"  *** GLOBAL HYPERPLANE RECORD BREAK! |S|={best_sz} (+{top['delta']}) on x_{top['ax']}={top['val']} "
                      f"(min1d={min1d}, raw_inv={raw_inv}) ***", flush=True)
                with open(out_path, "w") as f:
                    json.dump({
                        "d": 6, "size": best_sz, "rate": best_sz ** (1.0 / 6.0),
                        "min_1d_slice": min1d, "raw_inv": raw_inv, "vertices": best_coords,
                    }, f)
        elif movers:
            # Pick a random high-displacement non-repeating global hyperplane move to melt across all 6 axes!
            movers.sort(key=lambda r: -r["n_diff"])
            pick_pool = movers[:min(12, len(movers))]
            chosen_m = pick_pool[int(rng_main.integers(0, len(pick_pool)))]
            cur_coords = chosen_m["new_arr"]
            last_slice = (chosen_m["ax"], chosen_m["val"])
            print(f"    -> Global plateau shear on x_{chosen_m['ax']}={chosen_m['val']} (diff={chosen_m['n_diff']} verts)", flush=True)

    print(f"[d6_global_hyperplane_lns] DONE in {time.time()-t_all:.1f}s | BEST |S|={best_sz}", flush=True)


if __name__ == "__main__":
    main()
