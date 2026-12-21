#!/usr/bin/env python3
"""Plateau/tabu local search for independent sets in G_allowed subset of Q_H^2.

Maintain an independent set S in G_allowed (1672 vertices).  cnt[v]=|S cap C[v]|
(conflict count incl diagonal for selected v).  Moves:
  * add any v with cnt[v]==0;
  * (1,1) swap: pick v not in S with cnt[v]==1, remove its unique neighbour u,
    add v; then greedily add all available vertices (cnt==0).
Plateau random walk can escape local optima.  Best total alpha(Q^2)=1+|S|.
"""
from __future__ import annotations
import argparse, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from q2_search_phase3 import get_S0, build_allowed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--restarts", type=int, default=20)
    ap.add_argument("--steps", type=int, default=200000)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--start", default=None, help="Pod L q2_ils_cpp.json with set_Gprime indices")
    args = ap.parse_args()
    S0 = get_S0()
    allowed, C = build_allowed(S0)
    n = C.shape[0]
    rng = np.random.default_rng(args.seed)
    t0 = time.time()
    best = np.zeros(n, dtype=bool); best_size = 0
    for restart in range(args.restarts):
        S = np.zeros(n, dtype=bool)
        cnt = np.zeros(n, dtype=np.int32)
        if args.start and restart == 0:
            d = json.load(open(args.start))
            sel = [int(i) for i in d["set_Gprime"]]
            S[sel] = True
            cnt = C[:, S].sum(axis=1).astype(np.int32)
            print(f"warm start from {args.start}: |S|={int(S.sum())}", flush=True)
        else:
            # random greedy add until maximal
            while True:
                avail = np.flatnonzero((~S) & (cnt == 0))
                if len(avail) == 0:
                    break
                v = int(avail[rng.integers(len(avail))])
                S[v] = True; cnt += C[:, v]
        cur_size = int(S.sum())
        for step in range(args.steps):
            # candidate vertices not in S with cnt==1
            c1 = np.flatnonzero((~S) & (cnt == 1))
            if len(c1) > 0 and rng.random() < 0.95:
                v = int(c1[rng.integers(len(c1))])
                # unique conflicting u in S
                us = np.flatnonzero(S & C[v])
                u = int(us[0])
                # remove u, add v
                S[u] = False; cnt -= C[:, u].astype(np.int32)
                S[v] = True; cnt += C[:, v].astype(np.int32)
                # greedy fill all available (randomized among those with smallest degree? random)
                while True:
                    avail = np.flatnonzero((~S) & (cnt == 0))
                    if len(avail) == 0:
                        break
                    w = int(avail[rng.integers(len(avail))])
                    S[w] = True; cnt += C[:, w].astype(np.int32)
            else:
                # perturb: remove random selected vertex then refill
                sel = np.flatnonzero(S)
                if len(sel) > 1:
                    u = int(sel[rng.integers(len(sel))])
                    S[u] = False; cnt -= C[:, u].astype(np.int32)
                    avail = np.flatnonzero((~S) & (cnt == 0))
                    if len(avail):
                        w = int(avail[rng.integers(len(avail))])
                        S[w] = True; cnt += C[:, w].astype(np.int32)
            cur_size = int(S.sum())
            if cur_size > best_size:
                best_size = cur_size; best = S.copy()
                print(f"restart {restart} step {step}: best G={best_size} total={1+best_size} time={time.time()-t0:.2f}", flush=True)
                if best_size >= 26:
                    break
        if best_size >= 26:
            break
    print(f"plateau done best G={best_size} total={1+best_size} time={time.time()-t0:.2f}", flush=True)
    idx = [int(i) for i in np.flatnonzero(best)]
    pts = [((0, 0), (0, 0))] + [allowed[i] for i in idx]
    bad = 0
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            dx = tuple((pts[i][0][k] - pts[j][0][k]) % 7 for k in range(2))
            dy = tuple((pts[i][1][k] - pts[j][1][k]) % 7 for k in range(2))
            if dx in S0 and dy in S0:
                bad += 1
    print(f"direct verify: distinct={len({(p[0],p[1]) for p in pts})==len(pts)} bad={bad}", flush=True)
    out = {"seed": args.seed, "restarts": args.restarts, "steps": args.steps,
           "best_G_size": int(best_size), "best_Q2_total": int(1 + best_size),
           "witness_Q2_points": [[list(p[0]), list(p[1])] for p in pts], "bad_pairs": bad,
           "seconds": time.time() - t0}
    with open(os.path.join(W5, "outputs", f"q2_plateau_phase3_seed{args.seed}.json"), "w") as f:
        json.dump(out, f)


if __name__ == "__main__":
    main()
