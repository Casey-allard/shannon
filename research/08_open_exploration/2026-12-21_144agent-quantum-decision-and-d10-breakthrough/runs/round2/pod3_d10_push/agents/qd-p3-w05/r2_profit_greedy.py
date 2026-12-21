#!/usr/bin/env python3
"""Round 2: randomized investment-greedy search for the profit objective
  max |A| - |R|,  A independent in the 75,333-cell BxB giant component,
  R = union of blockers of A.
'Free' cells (all blockers already in R) give +1 each; 'investment' adds a
non-free cell and its missing blockers.  Multiple randomized restarts; records
the best profit and the selected cells/blockers.
"""
import argparse
import json
import time
from pathlib import Path
import numpy as np

R2 = Path(__file__).resolve().parent
CAMP = R2.parents[4]
R1 = CAMP / "runs" / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w05"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seconds", type=float, default=60.0)
    ap.add_argument("--rng", type=int, default=1)
    ap.add_argument("--out", default="r2_profit_greedy_out.json")
    args = ap.parse_args()
    t0 = time.time()
    comp = np.load(R2 / "r2_bb_giant.npz")["cells"]
    g = np.load(R1 / "cavity_graph_c2.npz")
    p = np.load(R1 / "cavity_pool_c2.npz")
    ei = g["edge_i"]; ej = g["edge_j"]
    blockers = p["blockers"]
    nc = len(comp)
    loc = -np.ones(len(blockers), dtype=np.int64)
    loc[comp] = np.arange(nc)
    em = (loc[ei] >= 0) & (loc[ej] >= 0)
    ai = loc[ei[em]].astype(np.int32); aj = loc[ej[em]].astype(np.int32)
    deg = np.bincount(np.r_[ai, aj], minlength=nc).astype(np.int64)
    offs = np.zeros(nc + 1, dtype=np.int64)
    offs[1:] = np.cumsum(deg)
    flat = np.empty(int(offs[-1]), dtype=np.int32)
    fill = offs[:-1].copy()
    for a, b in zip(ai.tolist(), aj.tolist()):
        flat[fill[a]] = b; fill[a] += 1
        flat[fill[b]] = a; fill[b] += 1
    bl = []
    for gid in comp.tolist():
        bs = tuple(int(x) for x in blockers[gid] if x >= 0)
        bl.append(bs)
    bset = sorted({s for bs in bl for s in bs})
    bmap = {s: i for i, s in enumerate(bset)}
    b1 = np.array([bmap[bs[0]] for bs in bl], dtype=np.int32)
    b2 = np.array([bmap[bs[1]] if len(bs) == 2 else -1 for bs in bl], dtype=np.int32)
    nb = len(bset)
    print("nc", nc, "nb", nb, "conflict adj entries", len(flat), "seconds", round(time.time() - t0, 1))
    rng = np.random.default_rng(args.rng)

    def blocked_mask(inA, conf, use):
        base = (~inA) & (conf == 0) & (use[b1] > 0)
        two = b2 >= 0
        base[two] &= use[b2[two]] > 0
        return base

    def add_cell(u, inA, conf, use):
        inA[u] = True
        conf[flat[offs[u]:offs[u + 1]]] += 1
        use[b1[u]] += 1
        if b2[u] >= 0:
            use[b2[u]] += 1

    best = {"score": 0, "A": np.array([], dtype=np.int64), "R": np.array([], dtype=np.int64)}
    restarts = 0
    while time.time() - t0 < args.seconds:
        restarts += 1
        inA = np.zeros(nc, dtype=bool)
        conf = np.zeros(nc, dtype=np.int16)
        use = np.zeros(nb, dtype=np.int16)
        score = 0
        while True:
            # free additions
            cand = np.flatnonzero(blocked_mask(inA, conf, use))
            added_free = 0
            while len(cand):
                u = int(cand[rng.integers(len(cand))])
                add_cell(u, inA, conf, use)
                score += 1
                added_free += 1
                cand = np.flatnonzero(blocked_mask(inA, conf, use))
            if score > best["score"]:
                best = {"score": score, "A": np.flatnonzero(inA).copy(), "R": np.flatnonzero(use > 0).copy()}
                print("restart", restarts, "NEW BEST profit", score, "|A|", len(best["A"]),
                      "|R|", len(best["R"]), "t", round(time.time() - t0, 1), flush=True)
            # investment candidates
            feasible = np.flatnonzero((~inA) & (conf == 0))
            if len(feasible) == 0:
                break
            miss1 = use[b1[feasible]] == 0
            miss2 = np.zeros(len(feasible), dtype=bool)
            two = b2[feasible] >= 0
            miss2[two] = use[b2[feasible[two]]] == 0
            cost = miss1.astype(np.int8) + miss2.astype(np.int8)
            c1 = feasible[cost == 1]
            c2 = feasible[cost == 2]
            r = rng.random()
            if len(c1) and (len(c2) == 0 or r < 0.85):
                u = int(c1[rng.integers(len(c1))])
            elif len(c2):
                u = int(c2[rng.integers(len(c2))])
            else:
                break
            # pay for missing blockers
            for bb in (int(b1[u]), int(b2[u])):
                if bb >= 0 and use[bb] == 0:
                    score -= 1
            add_cell(u, inA, conf, use)
            score += 1
        if restarts % 20 == 0:
            print("restarts", restarts, "elapsed", round(time.time() - t0, 1), flush=True)

    print("done restarts", restarts, "best profit", best["score"],
          "|A|", len(best["A"]), "|R|", len(best["R"]))
    # decode selected cells to global ids and blocker coords for witness
    sel_global = [int(comp[i]) for i in best["A"].tolist()]
    R_global = [int(bset[i]) for i in best["R"].tolist()]
    out = {"restarts": restarts, "best_profit": int(best["score"]),
           "n_selected_cells": len(sel_global), "n_removed_blockers": len(R_global),
           "selected_cells_global": sel_global,
           "removed_blocker_global": R_global,
           "seconds": time.time() - t0}
    (R2 / args.out).write_text(json.dumps(out, separators=(",", ":")))
    print("wrote", args.out)


if __name__ == "__main__":
    main()
