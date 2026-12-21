#!/usr/bin/env python3
"""Step 7: Tabu search over fixed-size-368 subsets minimizing conflict edges.

State: S subset of Z7^5, |S|=368.  Energy E = number of conflicting unordered
pairs in S.  Move: swap one selected w with one unselected u.
  delta(w->u) = deg(u) - A[u,w] - deg(w)
where deg(v) = number of selected conflict-neighbours of v (adjacency excludes
the vertex itself).  All moves (w,u) are evaluated exactly each iteration with
NumPy; tabu tenure on the swapped vertices prevents immediate reversal.
If E=0 is reached, S is an exact independent set of size 368.

Also runs a feasible 367 plateau walk mode (E=0 size-367 swaps) that checks
whether any plateau step creates an addable vertex (deg 0 outside S).

CLI: 07_tabu_search.py [--iters N] [--restarts R] [--mode tabu|plateau|both]
Outputs: results_tabu.json, log_tabu.txt
"""
import argparse
import hashlib
import itertools
import json
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = HERE.parents[4] / "seeds" / "d5_M367.txt"
D = 5
N = 7 ** D
W7 = np.array([7 ** (D - 1 - i) for i in range(D)], dtype=np.int64)
OFFSETS_NONZERO = [o for o in itertools.product((-1, 0, 1), repeat=D) if any(o)]


def load_seed():
    pts = []
    for line in SEED.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in line.split()))
    return pts


def encode_pts(pts):
    return np.sum(np.asarray(pts, dtype=np.int64) * W7, axis=1)


def decode_idx(idx):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = idx % 7
        idx //= 7
    return tuple(out)


def build_neighbors():
    # coordinates of all vertices
    idx = np.arange(N, dtype=np.int64)
    coords = np.empty((N, D), dtype=np.int64)
    tmp = idx.copy()
    for i in range(D - 1, -1, -1):
        coords[:, i] = tmp % 7
        tmp //= 7
    nbrs = np.empty((N, len(OFFSETS_NONZERO)), dtype=np.int32)
    for k, off in enumerate(OFFSETS_NONZERO):
        q = (coords + np.array(off, dtype=np.int64)) % 7
        nbrs[:, k] = (q * W7).sum(axis=1).astype(np.int32)
    return coords, nbrs


def verify_two_methods(points, d=5):
    pts = [tuple(int(x) for x in p) for p in points]
    assert len(pts) == len(set(pts))
    def enc(pt):
        v = 0
        for x in pt:
            v = v * 7 + x
        return v
    S = 0
    for p in pts:
        S |= 1 << enc(p)
    box_ok = True
    for p in pts:
        box = 0
        for off in itertools.product((-1, 0, 1), repeat=d):
            q = tuple((p[k] + off[k]) % 7 for k in range(d))
            box |= 1 << enc(q)
        if (S & box) != (1 << enc(p)):
            box_ok = False
            break
    pair_ok = True
    mincheb = 99
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            cheb = 0
            for a, b in zip(pts[i], pts[j]):
                dl = abs(a - b) % 7
                cd = dl if dl <= 3 else 7 - dl
                if cd > cheb:
                    cheb = cd
            if cheb < mincheb:
                mincheb = cheb
            if cheb < 2:
                pair_ok = False
                break
        if not pair_ok:
            break
    return box_ok, pair_ok, int(mincheb)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--iters", type=int, default=1500)
    ap.add_argument("--restarts", type=int, default=8)
    ap.add_argument("--mode", default="both")
    ap.add_argument("--tenure-min", type=int, default=5)
    ap.add_argument("--tenure-max", type=int, default=15)
    args = ap.parse_args()

    t0 = time.time()
    seed_pts = load_seed()
    M = len(seed_pts)
    seed_idx = encode_pts(seed_pts)
    seed_set = set(int(x) for x in seed_idx)
    coords, nbrs = build_neighbors()

    # initial deg for seed
    inS = np.zeros(N, dtype=bool)
    inS[seed_idx] = True
    deg = np.zeros(N, dtype=np.int16)
    for y in seed_idx:
        deg[nbrs[int(y)]] += 1
    assert all(deg[int(y)] == 0 for y in seed_idx)
    # boundary vertices outside with deg 1 (private)
    outside = np.nonzero(~inS)[0]
    priv = outside[deg[outside] == 1]
    print(f"seed deg profile ready, private vertices={len(priv)} t={time.time()-t0:.2f}s", flush=True)

    results = {"d": D, "mode": args.mode, "iters": args.iters, "restarts": args.restarts,
               "tenure": [args.tenure_min, args.tenure_max],
               "algorithm": "exact-delta best-improvement swap tabu on fixed |S|=368 minimizing conflict edges",
               "private_boundary_vertices": [decode_idx(int(v)) for v in priv],
               "runs": []}
    best_E_overall = 10 ** 9
    best_final_sets = []
    witness_found = None
    rng_master = np.random.default_rng(20261221)

    # ---------------- tabu mode: size 368 ----------------
    if args.mode in ("tabu", "both"):
        starts = []
        for v in priv:
            starts.append(("private+" + str(decode_idx(int(v))), int(v)))
        # also add a few random outside vertices of conflict count 2,3
        for c_target in (2, 2, 3):
            cand = outside[deg[outside] == c_target]
            v = int(cand[int(rng_master.integers(0, len(cand)))])
            starts.append((f"deg{c_target}+" + str(decode_idx(v)), v))
        for r in range(args.restarts):
            if r < len(starts):
                label, extra = starts[r]
                start_seed = 12345 + r
            else:
                cand = outside[deg[outside] <= 3]
                v = int(cand[int(rng_master.integers(0, len(cand)))])
                label = f"random_deg{int(deg[v])}+" + str(decode_idx(v))
                extra = v
                start_seed = 12345 + r
            rng = np.random.default_rng(start_seed)
            # initialize S = seed + extra
            inS_cur = inS.copy()
            inS_cur[extra] = True
            deg_cur = deg.astype(np.int32).copy()
            deg_cur[nbrs[extra]] += 1
            S = np.append(seed_idx, extra).astype(np.int64)
            S_list = [int(x) for x in S]
            pos = np.full(N, -1, dtype=np.int32)
            for i, v in enumerate(S_list):
                pos[v] = i
            # E = 1/2 sum_{v in S} deg(v)
            E = int(sum(int(deg_cur[v]) for v in S_list) // 2)
            tabu_in = np.zeros(N, dtype=np.int32)   # forbid adding (was removed)
            tabu_out = np.zeros(N, dtype=np.int32)  # forbid removing (was added)
            bestE = E
            t_run = time.time()
            hit = False
            best_state_snapshot = None
            for it in range(1, args.iters + 1):
                if E == 0:
                    hit = True
                    break
                # evaluate all w in S
                best_delta = 10 ** 9
                best_moves = []
                # precompute outside mask etc.
                for wi in range(len(S_list)):
                    w = S_list[wi]
                    if tabu_out[w] > it:
                        continue
                    dw = int(deg_cur[w])
                    arr = deg_cur - dw
                    arr[nbrs[w]] -= 1
                    arr[inS_cur] = 100000
                    # forbid adding tabu vertices (unless aspiration handled later)
                    # arr also INF for w because inS
                    for _ in range(1):
                        pass
                    # mask tabu-in vertices
                    tabmask = tabu_in > it
                    if tabmask.any():
                        arr[tabmask] = 100000
                    dmin = int(arr.min())
                    if dmin >= 100000:
                        # all moves tabu; allow any outside
                        arr2 = deg_cur - dw
                        arr2[nbrs[w]] -= 1
                        arr2[inS_cur] = 100000
                        dmin = int(arr2.min())
                        arr = arr2
                    if dmin < best_delta:
                        best_delta = dmin
                        best_moves = [(wi, w, arr)]
                    elif dmin == best_delta:
                        best_moves.append((wi, w, arr))
                    # aspiration: if E+dmin < bestE, remember separately
                if not best_moves:
                    # all w tabu: choose random w
                    wi = int(rng.integers(0, len(S_list)))
                    w = S_list[wi]
                    arr = deg_cur - int(deg_cur[w])
                    arr[nbrs[w]] -= 1
                    arr[inS_cur] = 100000
                    best_moves = [(wi, w, arr)]
                    best_delta = int(arr.min())
                # check aspiration for strictly improving moves that may be tabu
                # (recompute unpinned candidates only if best_delta >= 0)
                if best_delta >= 0 and E + best_delta >= bestE:
                    # search for aspiration move: E+delta < bestE
                    found_asp = None
                    for w in S_list:
                        dw = int(deg_cur[w])
                        arr = deg_cur - dw
                        arr[nbrs[w]] -= 1
                        arr[inS_cur] = 100000
                        # allow tabu_in if improves over bestE
                        dmin = int(arr.min())
                        if E + dmin < bestE:
                            found_asp = (dmin, w, arr)
                            break
                    if found_asp is not None:
                        best_delta, w_asp, arr_asp = found_asp
                        u_asp = int(arr_asp.argmin())
                        best_moves = [(S_list.index(w_asp), w_asp, arr_asp)]
                # choose a move: random among those with best_delta
                wi, w, arr = best_moves[int(rng.integers(0, len(best_moves)))]
                # among all u attaining best_delta for this w, choose random
                u_candidates = np.nonzero(arr == best_delta)[0]
                u = int(u_candidates[int(rng.integers(0, len(u_candidates)))])
                # apply swap w -> u
                inS_cur[w] = False
                inS_cur[u] = True
                deg_cur[nbrs[w]] -= 1
                deg_cur[nbrs[u]] += 1
                E = E + best_delta
                S_list[wi] = u
                pos[w] = -1
                pos[u] = wi
                # tabu updates
                ten = int(rng.integers(args.tenure_min, args.tenure_max + 1))
                tabu_in[w] = it + ten
                tabu_out[u] = it + ten
                if E < bestE:
                    bestE = E
                    best_state_snapshot = (list(S_list), int(it))
                if it % 100 == 0:
                    print(f"  [tabu {label}] it={it} E={E} bestE={bestE} t={time.time()-t_run:.1f}s", flush=True)
            # end iterations
            final_E = E
            if E == 0 or hit:
                pts = [decode_idx(v) for v in S_list]
                box_ok, pair_ok, mincheb = verify_two_methods(pts)
                if box_ok and pair_ok and len(pts) == 368 and len(set(pts)) == 368:
                    witness_found = sorted(pts)
                    print("*** WITNESS FOUND by tabu ***", label, "it", it, flush=True)
            runinfo = {"mode": "tabu", "label": label, "start_seed": start_seed,
                       "initial_extra": decode_idx(extra), "initial_E": int(deg[extra]),
                       "final_E": int(final_E), "best_E": int(bestE),
                       "iterations_done": int(it), "hit": bool(hit),
                       "elapsed_s": round(time.time() - t_run, 3),
                       "final_set_sha256": hashlib.sha256(
                           json.dumps(sorted(decode_idx(v) for v in S_list)).encode()).hexdigest()}
            results["runs"].append(runinfo)
            print("RUN", json.dumps(runinfo), flush=True)
            if best_state_snapshot is not None and len(best_final_sets) < 16:
                best_final_sets.append({"label": label, "best_E": int(bestE),
                                        "set": sorted([list(decode_idx(v)) for v in best_state_snapshot[0]])})
            if witness_found is not None:
                break
            if bestE < best_E_overall:
                best_E_overall = bestE

    # ---------------- plateau mode: feasible 367 random walk ----------------
    if args.mode in ("plateau", "both") and witness_found is None:
        rng = np.random.default_rng(20261222)
        inS_cur = inS.copy()
        deg_cur = deg.astype(np.int32).copy()
        S_list = [int(x) for x in seed_idx]
        E = 0
        best_E = 0
        t_run = time.time()
        found = False
        for it in range(1, args.iters * 3 + 1):
            # pick random w, compute all feasible u with delta=0 (arr==0)
            w = S_list[int(rng.integers(0, len(S_list)))]
            dw = int(deg_cur[w])
            if dw != 0:
                # should not happen in feasible state
                raise RuntimeError("infeasible plateau state")
            arr = deg_cur.copy()
            arr[nbrs[w]] -= 1
            arr[inS_cur] = 100000
            cand = np.nonzero(arr == 0)[0]
            if len(cand) == 0:
                continue
            u = int(cand[int(rng.integers(0, len(cand)))])
            # apply
            wi = S_list.index(w)
            inS_cur[w] = False
            inS_cur[u] = True
            deg_cur[nbrs[w]] -= 1
            deg_cur[nbrs[u]] += 1
            S_list[wi] = u
            # check any outside vertex with deg 0 (would give +1 witness)
            z = np.nonzero((~inS_cur) & (deg_cur == 0))[0]
            if len(z) > 0:
                v = int(z[0])
                pts = sorted([decode_idx(x) for x in S_list] + [decode_idx(v)])
                box_ok, pair_ok, mincheb = verify_two_methods(pts)
                if box_ok and pair_ok and len(set(pts)) == 368:
                    witness_found = pts
                    found = True
                    print("*** WITNESS FOUND during plateau walk at it", it, "***", flush=True)
                    break
            if it % 500 == 0:
                print(f"  [plateau] it={it} t={time.time()-t_run:.1f}s", flush=True)
        runinfo = {"mode": "plateau", "iterations_done": int(it), "found_addable": bool(found),
                   "elapsed_s": round(time.time() - t_run, 3),
                   "final_set_sha256": hashlib.sha256(
                       json.dumps(sorted(decode_idx(v) for v in S_list)).encode()).hexdigest()}
        results["runs"].append(runinfo)
        print("RUN", json.dumps(runinfo), flush=True)

    results["witness_found"] = witness_found is not None
    results["best_E_overall"] = int(best_E_overall)
    results["elapsed_s"] = round(time.time() - t0, 3)
    if witness_found is not None:
        wpath = HERE / "lq-p3-w19-discrete_z7-d5-M368-v1.json"
        wdoc = {"witness_id": "lq-p3-w19-discrete_z7-d5-M368-v1", "kind": "discrete_z7",
                "d": D, "claimed_M": 368, "points": [list(p) for p in witness_found],
                "source": {"pod": "pod3_blowup", "agent": "lq-p3-w19",
                           "method": "tabu search exact-delta swaps from d5 M367 seed"},
                "notes": "Exact 368-set found by local search; double verified."}
        wpath.write_text(json.dumps(wdoc, indent=2) + "\n")
        results["witness_path"] = str(wpath)
        results["witness_sha256"] = hashlib.sha256(wpath.read_bytes()).hexdigest()
    (HERE / "results_tabu.json").write_text(json.dumps(results, indent=2) + "\n")
    print("DONE", {k: results[k] for k in ["witness_found", "best_E_overall", "elapsed_s"]}, flush=True)


if __name__ == "__main__":
    main()
