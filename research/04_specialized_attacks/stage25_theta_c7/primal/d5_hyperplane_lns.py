#!/usr/bin/env python3
"""
d5_hyperplane_lns.py
Orthogonal 2-Slice & 3-Slice Hyperplane Large-Neighborhood Search (LNS) with exact
2^5-hypercube clique CP-SAT on full-torus C_7^5 (16,807 vertices).
Zero baseR5 seeds, zero symmetry constraints, zero 5^5 waveguide walls!

Each LNS move frees 2 adjacent 4D hyperplanes (~105 vertices = 29% of the 5D torus!),
encodes EVERY induced conflict exactly via 2^5-hypercube cliques, and solves with
tie-breaking penalty weights w_u = 100000 - pen[u] for massive 105-particle tunneling!

Runs 12 independent single-threaded CP-SAT workers in parallel (<= 12 CPU threads total):
  - Workers 0..7: unconstrained full-torus C_7^5
  - Workers 8..11: strictly chiral (|S cap (-S)| = 0) full-torus C_7^5
"""
import json
import multiprocessing as mp
import os
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

D = 5
N = 7 ** D
POW7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)

# Precompute coordinates, negation, and 32 hypercube bit offsets
COORDS = np.zeros((N, D), dtype=np.int8)
for v in range(N):
    x = v
    for c in range(D):
        COORDS[v, c] = x // POW7[c]
        x %= POW7[c]

NEG_V = np.zeros(N, dtype=np.int32)
for v in range(N):
    nv = 0
    for c in range(D):
        nv += ((7 - int(COORDS[v, c])) % 7) * int(POW7[c])
    NEG_V[v] = nv

BITS5 = np.array([[((m >> c) & 1) for c in range(D)] for m in range(32)], dtype=np.int8)

# Precompute 3^5 closed-neighborhood offsets as coordinate deltas
OFFS_243 = np.array(
    [[d0, d1, d2, d3, d4]
     for d0 in (-1, 0, 1)
     for d1 in (-1, 0, 1)
     for d2 in (-1, 0, 1)
     for d3 in (-1, 0, 1)
     for d4 in (-1, 0, 1)],
    dtype=np.int8,
)

# Precompute slice vertex lists: SLICE_VERTS[c][r] = array of 2401 vertex ids with coord c == r
SLICE_VERTS = [[None] * 7 for _ in range(D)]
for c in range(D):
    for r in range(7):
        SLICE_VERTS[c][r] = np.where(COORDS[:, c] == r)[0].astype(np.int32)

def closed_nbrs(v):
    cc = (COORDS[v] + OFFS_243) % 7
    return (cc * POW7).sum(axis=1)

def verify_set(verts, chiral=False):
    s = sorted(set(int(v) for v in verts))
    if len(s) != len(verts):
        return False, "duplicates"
    arr = COORDS[s]
    # Pairwise check via broadcasting (|s| <= 400 -> tiny)
    diff = np.abs(arr[:, None, :] - arr[None, :, :])
    dist = np.minimum(diff, 7 - diff)
    close = np.all(dist <= 1, axis=2)
    np.fill_diagonal(close, False)
    if np.any(close):
        return False, "conflict"
    if chiral:
        sset = set(s)
        for v in s:
            if int(NEG_V[v]) in sset:
                return False, "not chiral"
    return True, "ok"

def solve_window_cpsat(U, old_in_U, pen, chiral_fixed_forbid, chiral, time_limit, rng):
    """Exact 2^5-hypercube clique CP-SAT on candidate set U."""
    if len(U) == 0:
        return [], "EMPTY"
    if chiral:
        U = [u for u in U if not chiral_fixed_forbid[u] and int(NEG_V[u]) != u]
        if len(U) == 0:
            return [], "EMPTY"

    u_arr = np.asarray(U, dtype=np.int32)
    m = len(u_arr)
    u_to_idx = {int(u): i for i, u in enumerate(u_arr)}

    # Build all 2^5-hypercubes containing >= 2 vertices of U
    # Vectorized cube id computation: (m, 32, 5)
    c_coords = (COORDS[u_arr][:, None, :] - BITS5[None, :, :]) % 7
    cube_ids = (c_coords * POW7[None, None, :]).sum(axis=2)  # shape (m, 32)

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

    # Deduplicate cliques of size >= 2
    uniq_cliques = set()
    for lst in cubes.values():
        if len(lst) >= 2:
            uniq_cliques.add(tuple(lst))

    # Drop strict subsets among cliques? Quick filter by size descending is fast if small,
    # or just feed unique cliques directly (usually 200-1200 cliques, very fast for CP-SAT!).
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(m)]

    for clq in uniq_cliques:
        if len(clq) == 2:
            model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
        else:
            model.AddAtMostOne([x[i] for i in clq])

    if chiral:
        seen_pair = set()
        for i, u in enumerate(u_arr):
            nu = int(NEG_V[u])
            j = u_to_idx.get(nu)
            if j is not None and i < j and (i, j) not in seen_pair:
                seen_pair.add((i, j))
                model.AddBoolOr([x[i].Not(), x[j].Not()])

    # Hint previous solution so CP-SAT starts feasible immediately!
    old_set = set(old_in_U)
    for i, u in enumerate(u_arr):
        model.AddHint(x[i], 1 if int(u) in old_set else 0)

    # Objective: 100000 per vertex minus small tie-breaking penalty + slight noise (never loses 1 vertex!)
    coeffs = []
    for u in u_arr:
        p = int(pen[u])
        if p > 80:
            p = 80
        noise = int(rng.integers(0, 12))
        coeffs.append(100000 - p * 4 - noise)
    model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(time_limit)
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = int(rng.integers(1, 1000000))
    status = solver.Solve(model)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        chosen = [int(u_arr[i]) for i in range(m) if solver.Value(x[i]) == 1]
        st = "OPT" if status == cp_model.OPTIMAL else "FEAS"
        return chosen, st
    return list(old_in_U), "FAIL"

def worker_main(args):
    wid, duration_sec, chiral, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    # Initialize via completely random greedy fill (ZERO baseR5, ZERO lattice seeds!)
    blocked = np.zeros(N, dtype=np.int16)
    in_S = np.zeros(N, dtype=np.bool_)
    pen = np.zeros(N, dtype=np.int32)
    S = []

    order = rng.permutation(N)
    for v in order:
        v = int(v)
        if blocked[v] == 0:
            if chiral and (NEG_V[v] == v or in_S[NEG_V[v]]):
                continue
            in_S[v] = True
            S.append(v)
            blocked[closed_nbrs(v)] += 1

    best_S = list(S)
    best_sz = len(S)
    history = [(best_sz, list(S))]
    iters = 0
    stag = 0

    def add_verts(vs):
        for v in vs:
            in_S[v] = True
            S.append(v)
            blocked[closed_nbrs(v)] += 1

    def rem_verts(vs):
        vset = set(vs)
        for v in vs:
            in_S[v] = False
            blocked[closed_nbrs(v)] -= 1
        S[:] = [u for u in S if u not in vset]

    while time.time() - t0 < duration_sec:
        iters += 1
        c = int(rng.integers(0, D))
        r0 = int(rng.integers(0, 7))
        # Use 2-slice windows 80% of the time, 3-slice windows 20% of the time once dense!
        if len(S) >= 345 and rng.random() < 0.22:
            width = 3
            tlim = 0.45
        elif len(S) >= 330:
            width = 2
            tlim = 0.25
        else:
            width = 2
            tlim = 0.15

        slices = [(r0 + k) % 7 for k in range(width)]
        win_verts = np.concatenate([SLICE_VERTS[c][r] for r in slices])
        old_in_win = [int(v) for v in win_verts if in_S[v]]

        # Remove old_in_win
        rem_verts(old_in_win)
        # Candidate free vertices inside the window
        U = win_verts[blocked[win_verts] == 0]

        chiral_forbid = None
        if chiral:
            chiral_forbid = np.zeros(N, dtype=np.bool_)
            for u in S:
                chiral_forbid[NEG_V[u]] = True

        chosen, st = solve_window_cpsat(U, old_in_win, pen, chiral_forbid, chiral, tlim, rng)
        if len(chosen) >= len(old_in_win):
            add_verts(chosen)
            if len(chosen) > len(old_in_win):
                stag = 0
            else:
                stag += 1
        else:
            # Never degrade size unless explicitly perturbing
            add_verts(old_in_win)
            stag += 1

        # Update penalties on current S to drive constant tunneling across equal-size hyperplanes
        for u in S:
            pen[u] += 1
        if pen.max() > 60:
            pen >>= 1

        if len(S) > best_sz:
            best_sz = len(S)
            best_S = list(S)
            el = time.time() - t0
            print(f"  [{el:5.1f}s] W{wid:02d} ({'chiral' if chiral else 'full  '}) NEW BEST |S|={best_sz} (it={iters}, w={width}, |U|={len(U)}, st={st})", flush=True)
            if best_sz >= 355:
                history.append((best_sz, list(S)))

        # If stuck for 28 windows, do a 3-slice soft kick (allow -2 loss to escape local basin!)
        if stag >= 28:
            stag = 0
            # Remove 1 random slice completely and refill with high-noise 2-slice window
            pen[:] = (pen // 3)
            c2 = int(rng.integers(0, D))
            r2 = int(rng.integers(0, 7))
            drop = [v for v in S if COORDS[v, c2] == r2]
            # Randomly drop 40% of that slice so neighboring slices shift
            rng.shuffle(drop)
            rem_verts(drop[: max(4, len(drop) // 2)])
            # Refill greedily with random order
            free_now = np.where(blocked == 0)[0]
            rng.shuffle(free_now)
            for v in free_now:
                v = int(v)
                if blocked[v] == 0:
                    if chiral and (NEG_V[v] == v or in_S[NEG_V[v]]):
                        continue
                    in_S[v] = True
                    S.append(v)
                    blocked[closed_nbrs(v)] += 1

    ok, msg = verify_set(best_S, chiral=chiral)
    assert ok, f"Worker {wid} verification failed: {msg}"
    return wid, chiral, best_sz, best_S, iters, history

def main():
    duration = float(sys.argv[1]) if len(sys.argv) > 1 else 60.0
    out_path = sys.argv[2] if len(sys.argv) > 2 else "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_hyperplane_pool.json"
    n_workers = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    assert n_workers <= 12

    print(f"[d5_hyperplane_lns] Launching {n_workers} single-thread CP-SAT LNS workers for {duration:.1f}s -> {out_path}", flush=True)
    jobs = [(w, duration, (w >= 8), 20260501 + w * 9973) for w in range(n_workers)]

    t0 = time.time()
    with mp.Pool(processes=n_workers) as pool:
        results = pool.map(worker_main, jobs)

    el = time.time() - t0
    witnesses = []
    seen_hashes = set()
    best_full = 0
    best_chiral = 0

    for wid, chiral, bsz, bS, iters, hist in results:
        print(f"  Summary W{wid:02d} ({'chiral' if chiral else 'full  '}): best={bsz}, iters={iters}", flush=True)
        if chiral:
            best_chiral = max(best_chiral, bsz)
        else:
            best_full = max(best_full, bsz)
        cands = [(bsz, bS)] + hist
        for sz, vs in cands:
            arr = COORDS[vs]
            sl = sorted([sorted([int(np.sum(arr[:, j] == v)) for v in range(7)]) for j in range(D)])
            key = (sz, chiral, str(sl))
            if key in seen_hashes:
                continue
            seen_hashes.add(key)
            # Compute FFT chirality
            ind = np.zeros((7,) * D, dtype=np.float64)
            for v in vs:
                ind[tuple(COORDS[v])] = 1.0
            F = np.fft.fftn(ind)
            inv_cnt = np.rint(np.fft.ifftn(F * F).real).astype(np.int64)
            P = np.abs(F) ** 2
            shells = [0.0] * (D + 1)
            for idx in np.ndindex((7,) * D):
                shells[sum(1 for x in idx if x != 0)] += float(P[idx])
            shells = [round(x / N, 3) for x in shells]
            witnesses.append({
                "size": int(sz),
                "mode": "chiral" if chiral else "full",
                "worker": int(wid),
                "min_inv": int(inv_cnt.min()),
                "max_inv": int(inv_cnt.max()),
                "min_1d_slice": int(min(min(row) for row in sl)),
                "slices": sl,
                "shells": shells,
                "vertices": [int(v) for v in sorted(vs)],
            })

    witnesses.sort(key=lambda w: (-w["size"], w["max_inv"]))
    out = {
        "d": 5,
        "elapsed_sec": round(el, 2),
        "best_full": int(best_full),
        "best_chiral": int(best_chiral),
        "witnesses": witnesses[:40],
    }
    with open(out_path, "w") as f:
        json.dump(out, f)
    print(f"[d5_hyperplane_lns] Done in {el:.1f}s | best_full={best_full} | best_chiral={best_chiral} | saved={len(out['witnesses'])}", flush=True)

if __name__ == "__main__":
    main()
