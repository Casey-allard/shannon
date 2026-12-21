"""Plateau-diffusing LNS over 2x2 slice blocks (destroy block, greedy refill).

Random coordinate pair (i,j), random 2-value subsets A,B of Z7 (not only
consecutive); freeze points outside block {x_i in A, x_j in B}; candidates =
block vertices unblocked by frozen; greedy independent refill; accept
improvements and equal-size sideways moves.  Exact-verify improvements.

Usage: CUDA_VISIBLE_DEVICES="" python3 -B -W error block_lns.py [time_limit] [seed]
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
import d6_core as core

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
OUT.mkdir(exist_ok=True)
DIG = np.empty((core.N, 6), dtype=np.int8)
_x = np.arange(core.N)
for _k in range(6):
    DIG[:, _k] = (_x // (7 ** _k)) % 7
OFFS = core.OFFS
W7 = core.W7


def nbr_of_idx(v):
    arr = (DIG[v].astype(np.int64) + OFFS) % 7
    return (arr * W7[None, :]).sum(axis=1)


def greedy(C, rng):
    avail = np.zeros(core.N, dtype=bool)
    avail[C] = True
    order = rng.permutation(C)
    sel = []
    for v in order:
        if avail[v]:
            sel.append(int(v))
            avail[nbr_of_idx(int(v))] = False
    return np.array(sel, dtype=np.int64)


def main():
    tlim = float(sys.argv[1]) if len(sys.argv) > 1 else 60.0
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20261221
    rng = np.random.default_rng(seed)
    pts, _ = core.load_points()
    M0 = len(pts)
    cur_pts = pts.copy()
    best_M = M0
    best_pts = pts.copy()
    cnt = np.zeros(core.N, dtype=np.int16)
    core.nbr_count_add(cnt, cur_pts, 1)
    t0 = time.time()
    attempts = 0
    improves = 0
    sideways = 0
    while time.time() - t0 < tlim:
        i, j = sorted(rng.choice(6, size=2, replace=False).tolist())
        # random 2-subset; half consecutive for coverage, half arbitrary
        if rng.random() < 0.5:
            a = int(rng.integers(0, 7)); vs = [a, (a + 1) % 7]
        else:
            vs = rng.choice(7, size=2, replace=False).tolist()
        if rng.random() < 0.5:
            b = int(rng.integers(0, 7)); ws = [b, (b + 1) % 7]
        else:
            ws = rng.choice(7, size=2, replace=False).tolist()
        inblock = np.isin(cur_pts[:, i], vs) & np.isin(cur_pts[:, j], ws)
        cur_idx = core.encode(cur_pts)[inblock]
        cur = int(len(cur_idx))
        frozen = cur_pts[~inblock]
        fcnt = cnt.copy()
        core.nbr_count_add(fcnt, cur_pts[inblock], -1)
        mask = np.isin(DIG[:, i], vs) & np.isin(DIG[:, j], ws)
        C = np.flatnonzero(mask & (fcnt == 0)).astype(np.int64)
        if len(C) == 0:
            continue
        sel = greedy(C, rng)
        newn = len(sel)
        attempts += 1
        accept = (newn > cur) or (newn == cur and rng.random() < 0.5)
        if accept and not np.array_equal(np.sort(sel), np.sort(cur_idx)):
            newblock_pts = core.decode(sel)
            new_pts = np.vstack([frozen, newblock_pts])
            core.nbr_count_add(cnt, cur_pts[inblock], -1)
            core.nbr_count_add(cnt, newblock_pts, 1)
            cur_pts = new_pts
            if newn > cur:
                improves += 1
            else:
                sideways += 1
            if len(cur_pts) > best_M:
                ver = core.verify_two_methods(cur_pts)
                assert ver["both_ok"], ver
                best_M = len(cur_pts)
                best_pts = cur_pts.copy()
                wid = f"lq-p3-w06-d6-M{best_M}-block-lns-v1"
                wp = HERE / "witnesses" / f"lq-p3-w06-discrete_z7-d6-M{best_M}-v1.json"
                core.write_witness(best_pts, wp, wid,
                    f"2x2 slice-block plateau LNS from d6 M1120: pair {i,j} values {vs}x{ws}, total {best_M}")
                with open(OUT / "block_lns_progress.jsonl", "a") as f:
                    f.write(json.dumps({"t": round(time.time() - t0, 2), "M": best_M,
                                        "pair": [i, j], "vs": vs, "ws": ws,
                                        "verification": ver}) + "\n")
                print(f"[{time.time()-t0:6.1f}s] NEW BEST M={best_M} pair={i,j}", flush=True)
    summary = {"start_M": M0, "best_M": best_M, "elapsed_s": time.time() - t0,
               "seed": seed, "attempts": attempts, "improves": improves,
               "sideways": sideways}
    if best_M > M0:
        summary["best_verification"] = core.verify_two_methods(best_pts)
        np.savetxt(OUT / "best_block_lns_points.txt", best_pts, fmt="%d")
        with open(OUT / "best_block_lns_points.json", "w") as f:
            json.dump({"points": best_pts.tolist()}, f)
    with open(OUT / "block_lns_results.json", "w") as f:
        json.dump(summary, f, indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
