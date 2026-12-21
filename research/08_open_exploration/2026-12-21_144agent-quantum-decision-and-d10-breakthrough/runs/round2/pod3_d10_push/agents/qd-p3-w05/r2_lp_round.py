#!/usr/bin/env python3
"""Round 2: LP-guided randomized rounding + local search on the 75,333-cell BxB
giant component profit MILP.

Uses the exact LP relaxation solution (r2_bb_giant_lp.npz, LP max profit
20928.5).  Produces feasible independent sets A; objective |A| - |R|.
Any positive objective gives an explicit improved d10 witness.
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
    ap.add_argument("--seconds", type=float, default=120.0)
    ap.add_argument("--rng", type=int, default=1)
    ap.add_argument("--out", default="r2_lp_round_out.json")
    args = ap.parse_args()
    rng = np.random.default_rng(args.rng)
    t0 = time.time()
    d = np.load(R2 / "r2_bb_giant_lp.npz")
    x = d["x"]; comp = d["comp"]; b1 = d["b1"].astype(np.int64); b2 = d["b2"].astype(np.int64)
    nc = len(comp)
    nb = int(max(b1.max(), b2.max()) + 1)
    g = np.load(R1 / "cavity_graph_c2.npz")
    ei = g["edge_i"]; ej = g["edge_j"]
    blockers = np.load(R1 / "cavity_pool_c2.npz")["blockers"]
    loc = -np.ones(len(blockers), dtype=np.int64)
    loc[comp] = np.arange(nc)
    m = (loc[ei] >= 0) & (loc[ej] >= 0)
    ai = loc[ei[m]].astype(np.int32); aj = loc[ej[m]].astype(np.int32)
    deg = np.bincount(np.r_[ai, aj], minlength=nc).astype(np.int64)
    offs = np.zeros(nc + 1, dtype=np.int64); offs[1:] = np.cumsum(deg)
    flat = np.empty(int(offs[-1]), dtype=np.int32)
    fill = offs[:-1].copy()
    for a, b in zip(ai.tolist(), aj.tolist()):
        flat[fill[a]] = b; fill[a] += 1
        flat[fill[b]] = a; fill[b] += 1
    has2 = b2 >= 0
    print("nc", nc, "nb", nb, "adj entries", len(flat), "seconds", round(time.time() - t0, 1))
    print("x stats: min", float(x.min()), "max", float(x.max()), "mean", float(x.mean()))
    hist, edges = np.histogram(x, bins=10, range=(0, 1))
    print("x hist:", hist.tolist())

    def evaluate(S):
        sel = np.flatnonzero(S)
        use = np.zeros(nb, dtype=bool)
        use[b1[sel]] = True
        use[b2[sel[has2[sel]]]] = True
        return int(S.sum()) - int(use.sum()), use

    def greedy_order(order, add_positive_only=False):
        S = np.zeros(nc, dtype=bool)
        blocked = np.zeros(nc, dtype=bool)
        use = np.zeros(nb, dtype=np.int32)
        score = 0
        for u in order:
            if blocked[u]:
                continue
            u = int(u)
            if add_positive_only:
                nnew = (use[b1[u]] == 0)
                if has2[u]:
                    nnew += (use[b2[u]] == 0)
                if 1 - int(nnew) <= 0:
                    continue
            S[u] = True
            blocked[flat[offs[u]:offs[u + 1]]] = True
            if use[b1[u]] == 0:
                score -= 1
            use[b1[u]] += 1
            if has2[u]:
                if use[b2[u]] == 0:
                    score -= 1
                use[b2[u]] += 1
            score += 1
        return S, score

    best_score = 0
    best_S = np.zeros(nc, dtype=bool)
    trials = 0
    tstart = time.time()
    order0 = np.argsort(-x)
    # deterministic greedy orders with x and with noise
    orders = [order0]
    while time.time() - tstart < args.seconds:
        trials += 1
        mode = trials % 4
        if mode == 0:
            # randomized rounding: sample subset with prob x then greedy by x
            keep = rng.random(nc) < np.clip(x * 1.2, 0, 1)
            cand = np.flatnonzero(keep)
            order = cand[np.argsort(-x[cand] + rng.normal(0, 0.05, len(cand)))]
        elif mode == 1:
            sigma = [0.01, 0.03, 0.08, 0.15, 0.3][trials % 5]
            order = np.argsort(-(x + rng.normal(0, sigma, nc)))
        elif mode == 2:
            # only cells with x above a random threshold
            thr = rng.uniform(0.3, 0.7)
            cand = np.flatnonzero(x > thr)
            order = cand[rng.permutation(len(cand))]
        else:
            # band around 0.5
            lo = rng.uniform(0.2, 0.5); hi = rng.uniform(0.5, 0.8)
            cand = np.flatnonzero((x > lo) & (x < hi))
            order = cand[rng.permutation(len(cand))]
        S, sc = greedy_order(order)
        if sc > best_score:
            best_score = sc
            best_S = S.copy()
            print("trial", trials, "NEW BEST score", best_score, "|A|", int(S.sum()),
                  "t", round(time.time() - t0, 1), flush=True)
        if time.time() - tstart > args.seconds:
            break
    print("rounding done trials", trials, "best score", best_score, "|A|", int(best_S.sum()))
    # ---- local search from best ----
    S = best_S.copy()
    blocked = np.zeros(nc, dtype=bool)
    for u in np.flatnonzero(S):
        blocked[flat[offs[u]:offs[u + 1]]] = True
    use = np.zeros(nb, dtype=np.int32)
    for u in np.flatnonzero(S):
        use[b1[u]] += 1
        if has2[u]:
            use[b2[u]] += 1
    score, _ = evaluate(S)
    tls = time.time()
    improved = True
    while improved and time.time() - tls < max(30.0, args.seconds * 0.5):
        improved = False
        # positive additions
        cand = np.flatnonzero((~S) & (~blocked))
        for u in cand.tolist():
            if S[u] or blocked[u]:
                continue
            nnew = int(use[b1[u]] == 0) + (int(use[b2[u]] == 0) if has2[u] else 0)
            if 1 - nnew > 0:
                S[u] = True
                blocked[flat[offs[u]:offs[u + 1]]] = True
                use[b1[u]] += 1
                if has2[u]:
                    use[b2[u]] += 1
                score += 1 - nnew
                improved = True
        # removals that increase score
        sel = np.flatnonzero(S)
        for u in sel.tolist():
            if not S[u]:
                continue
            freed = int(use[b1[u]] == 1) + (int(use[b2[u]] == 1) if has2[u] else 0)
            if -1 + freed > 0:
                S[u] = False
                use[b1[u]] -= 1
                if has2[u]:
                    use[b2[u]] -= 1
                for h in flat[offs[u]:offs[u + 1]].tolist():
                    blocked[h] = bool(S[flat[offs[h]:offs[h + 1]]].any())
                score += -1 + freed
                improved = True
        if trials % 3 == 0:
            pass
    print("local search score", score, "|A|", int(S.sum()), "seconds", round(time.time() - tls, 1))
    sel = np.flatnonzero(S)
    Rset = sorted(set(b1[sel].tolist()) | set(b2[sel[has2[sel]]].tolist()))
    out = {"best_score": int(score), "n_selected": int(len(sel)),
           "n_blockers": len(Rset), "trials": trials,
           "selected_cells_global": [int(comp[i]) for i in sel.tolist()],
           "selected_blocker_local": Rset,
           "seconds": time.time() - t0}
    (R2 / args.out).write_text(json.dumps(out, separators=(",", ":")))
    print("wrote", args.out)


if __name__ == "__main__":
    main()
