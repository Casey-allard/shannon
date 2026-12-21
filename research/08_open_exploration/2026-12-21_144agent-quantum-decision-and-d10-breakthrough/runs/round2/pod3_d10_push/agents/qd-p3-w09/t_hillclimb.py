#!/usr/bin/env python3
"""Round 2: search alternate d=5 M=367 codes maximizing the private-pair count
t (= number of outside vertices q with |N(q) cap I|=1) using 1-swaps through
current private pairs.  This is a NEW objective, not M=367 local polishing.

State representation: S_bool over 16807 vertices; cnt[v]=|N[v] cap S|.
A valid 1-swap replaces a centre r in S by an outside private neighbour q
with cnt[q]==1 (only conflicting codeword r).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error t_hillclimb.py [seconds] [seed]
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN_ROOT = AGENT_DIR.parents[4]
R1_CENSUS = CAMPAIGN_ROOT / "runs/round1/pod3_lower_bound/agents/qd-p3-w09/prior_codes_census.json"
D = 5
N = 7 ** D
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)
WEIGHTS = np.array([7 ** (D - 1 - k) for k in range(D)], dtype=np.int64)
COORDS = np.array([[(i // 7 ** (D - 1 - k)) % 7 for k in range(D)] for i in range(N)], dtype=np.int64)
NIDX = (((COORDS[:, None, :] + OFFS5[None, :, :]) % 7) @ WEIGHTS).astype(np.int32)


def enc(p):
    i = 0
    for x in p:
        i = i * 7 + int(x)
    return i


def make_state(points):
    Sb = np.zeros(N, dtype=bool)
    cnt = np.zeros(N, dtype=np.int16)
    for p in points:
        v = enc(p) if not isinstance(p, (int, np.integer)) else int(p)
        assert not Sb[v]
        Sb[v] = True
        cnt[NIDX[v]] += 1
    return Sb, cnt


def private_pairs(Sb, cnt):
    cand = np.flatnonzero((cnt == 1) & (~Sb))
    out = []
    for y in cand.tolist():
        nbr = NIDX[y]
        conflicts = nbr[Sb[nbr]]
        if len(conflicts) != 1:
            raise AssertionError((y, len(conflicts)))
        out.append((int(conflicts[0]), int(y)))
    return out


def swap(Sb, cnt, s, y):
    assert Sb[s] and (not Sb[y])
    Sb[s] = False
    cnt[NIDX[s]] -= 1
    Sb[y] = True
    cnt[NIDX[y]] += 1


def tcount(Sb, cnt):
    return int(np.sum((cnt == 1) & (~Sb)))


def main():
    seconds = float(sys.argv[1]) if len(sys.argv) > 1 else 30.0
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = np.random.default_rng(seed)
    census = json.loads(R1_CENSUS.read_text())
    codes = census["codes"]
    print("loaded", len(codes), "codes; max prior t =",
          max(c["t_private_pairs"] for c in codes), flush=True)
    t0 = time.time()
    global_best = None
    starts = list(range(len(codes)))
    # sort starts by descending t
    starts.sort(key=lambda i: -codes[i]["t_private_pairs"])
    if len(sys.argv) > 3:
        only = int(sys.argv[3])
        starts = [only]
    it = 0
    for start_i in starts:
        if time.time() - t0 > seconds:
            break
        c = codes[start_i]
        Sb, cnt = make_state(c["points"])
        pairs = private_pairs(Sb, cnt)
        t = len(pairs)
        assert t == tcount(Sb, cnt) == c["t_private_pairs"]
        best_t = t
        best_S = [int(x) for x in np.flatnonzero(Sb)]
        steps = 0
        cur_t = t
        no_improve = 0
        temp = 0.8
        while time.time() - t0 < seconds:
            pairs = private_pairs(Sb, cnt)
            cur_t = len(pairs)
            if not pairs:
                break
            # evaluate all 1-swap private moves
            vals = []
            for s, y in pairs:
                swap(Sb, cnt, s, y)
                tn = tcount(Sb, cnt)
                swap(Sb, cnt, y, s)
                vals.append(tn)
            vals_arr = np.array(vals)
            mx = int(vals_arr.max())
            if mx > cur_t:
                cand = np.flatnonzero(vals_arr == mx)
                pick = int(rng.choice(cand))
                s, y = pairs[pick]
                swap(Sb, cnt, s, y)
                steps += 1
                no_improve = 0
                if mx > best_t:
                    best_t = mx
                    best_S = [int(x) for x in np.flatnonzero(Sb)]
                    print(f"seed{seed} start{start_i} step{steps} NEW best t={best_t} "
                          f"elapsed={time.time()-t0:.1f}", flush=True)
            else:
                # plateau/sideways/SA move
                if rng.random() < 0.35:
                    eq = np.flatnonzero(vals_arr == cur_t)
                    if len(eq):
                        s, y = pairs[int(rng.choice(eq))]
                        swap(Sb, cnt, s, y)
                        steps += 1
                        no_improve += 1
                    else:
                        no_improve += 1
                else:
                    # SA accept a mild decrease occasionally
                    d = cur_t - vals_arr
                    probs = np.exp(-d / max(temp, 0.2))
                    probs = probs / probs.sum()
                    if rng.random() < 0.15:
                        pick = int(rng.choice(len(pairs), p=probs))
                        s, y = pairs[pick]
                        swap(Sb, cnt, s, y)
                        steps += 1
                    no_improve += 1
                if no_improve > 500:
                    # restart from random original code or current best
                    if rng.random() < 0.5:
                        Sb, cnt = make_state(best_S)
                    else:
                        cc = codes[int(rng.integers(len(codes)))]
                        Sb, cnt = make_state(cc["points"])
                    no_improve = 0
            it += 1
            if best_t >= 25:
                break
        if global_best is None or best_t > global_best["t"]:
            pts = sorted(tuple(int(x) for x in COORDS[p]) for p in best_S)
            # exact independent verification and exact t census via direct counts
            Sb2, cnt2 = make_state(pts)
            pp2 = private_pairs(Sb2, cnt2)
            assert len(pp2) == best_t == tcount(Sb2, cnt2)
            global_best = {
                "t": best_t, "seed": seed, "start_code": c["hash"],
                "start_t": c["t_private_pairs"], "steps": steps,
                "points": [list(p) for p in pts],
                "private_pairs": [[[int(x) for x in COORDS[s]], [int(x) for x in COORDS[y]]] for s, y in pp2],
            }
            print(f"NEW GLOBAL best t={best_t} from start {start_i} steps={steps} "
                  f"elapsed={time.time()-t0:.1f}", flush=True)
            (AGENT_DIR / f"t_best_seed{seed}.json").write_text(json.dumps(global_best, indent=1) + "\n")
        if global_best is not None and global_best["t"] >= 25:
            break
    print("DONE best t", global_best["t"] if global_best else None,
          "iters", it, "seconds", round(time.time() - t0, 2), flush=True)
    if global_best:
        (AGENT_DIR / f"t_best_seed{seed}.json").write_text(json.dumps(global_best, indent=1) + "\n")


if __name__ == "__main__":
    main()
