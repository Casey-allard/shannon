#!/usr/bin/env python3
"""Round 2: escape 1-swap local optima of the private-pair objective t by
2-codeword exchanges (remove two codewords, add two vertices whose conflict
sets are contained in the removed pair and which are mutually nonconflicting),
combined with 1-swap anneal.  New objective t; not size polishing.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error t_2swap.py [seconds] [seed] [start.json]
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
        v = int(p) if isinstance(p, (int, np.integer)) else enc(p)
        assert not Sb[v]
        Sb[v] = True
        cnt[NIDX[v]] += 1
    return Sb, cnt


def private_pairs(Sb, cnt):
    cand = np.flatnonzero((cnt == 1) & (~Sb))
    out = []
    for y in cand.tolist():
        nbr = NIDX[y]
        conf = nbr[Sb[nbr]]
        if len(conf) != 1:
            raise AssertionError((y, len(conf)))
        out.append((int(conf[0]), int(y)))
    return out


def swap(Sb, cnt, s, y):
    Sb[s] = False
    cnt[NIDX[s]] -= 1
    Sb[y] = True
    cnt[NIDX[y]] += 1


def tcount(Sb, cnt):
    return int(np.sum((cnt == 1) & (~Sb)))


def nonconflict(y1, y2):
    # y1,y2 are vertices with no conflicts with remaining S; they may conflict each other
    return y2 not in set(NIDX[y1].tolist())


def two_swaps(Sb, cnt):
    """Return list of (s1,s2,y1,y2) valid 2-swaps (as vertex indices)."""
    Sverts = np.flatnonzero(Sb).tolist()
    c1 = private_pairs(Sb, cnt)
    c1_by_s = {}
    for s, y in c1:
        c1_by_s.setdefault(s, []).append(y)
    # collect cnt==2 vertices and their two conflicting codewords
    c2_by_pair = {}
    cand2 = np.flatnonzero((cnt == 2) & (~Sb)).tolist()
    for y in cand2:
        nbr = NIDX[y]
        conf = nbr[Sb[nbr]].tolist()
        if len(conf) != 2:
            continue
        key = tuple(sorted((int(conf[0]), int(conf[1]))))
        c2_by_pair.setdefault(key, []).append(int(y))
    # candidate pairs: pairs among c1 centers or with c2 entries
    pairs = set(c2_by_pair.keys())
    centers = sorted(c1_by_s.keys())
    for i in range(len(centers)):
        for j in range(i + 1, len(centers)):
            pairs.add((centers[i], centers[j]))
    moves = []
    for s1, s2 in pairs:
        pool = list(c1_by_s.get(s1, []))
        pool += [y for y in c1_by_s.get(s2, []) if y not in pool]
        pool += [y for y in c2_by_pair.get((s1, s2), []) if y not in pool]
        if len(pool) < 2:
            continue
        # nbr sets for fast conflict check
        nbr_cache = {y: set(NIDX[y].tolist()) for y in pool}
        for i in range(len(pool)):
            y1 = pool[i]
            for j in range(i + 1, len(pool)):
                y2 = pool[j]
                if y2 in nbr_cache[y1]:
                    continue
                moves.append((s1, s2, y1, y2))
    return moves


def save_best(best_S, best_t, seed, meta):
    Sb2, cnt2 = make_state(best_S)
    pp2 = private_pairs(Sb2, cnt2)
    assert len(pp2) == best_t == tcount(Sb2, cnt2)
    pts = sorted(int(p) for p in best_S)
    Sset = set(pts)
    for p in pts:
        for v in NIDX[p].tolist():
            if v != p and v in Sset:
                raise AssertionError("conflict")
    out = {
        "t": best_t, "seed": seed, **meta,
        "points": [list(int(x) for x in COORDS[p]) for p in pts],
        "private_pairs": [[[int(x) for x in COORDS[s]], [int(x) for x in COORDS[y]]] for s, y in pp2],
    }
    import hashlib
    st = ";".join(",".join(str(x) for x in p) for p in out["points"])
    out["hash"] = hashlib.sha256(st.encode()).hexdigest()
    (AGENT_DIR / f"t_2swap_best_seed{seed}.json").write_text(json.dumps(out, indent=1) + "\n")
    return out


def main():
    seconds = float(sys.argv[1]) if len(sys.argv) > 1 else 60.0
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = np.random.default_rng(seed)
    t0 = time.time()
    start_p = sys.argv[3] if len(sys.argv) > 3 else None
    if start_p and Path(start_p).exists():
        sd = json.loads(Path(start_p).read_text())
        Sb, cnt = make_state(sd["points"])
        src = start_p
    else:
        census = json.loads(R1_CENSUS.read_text())
        c = max(census["codes"], key=lambda x: x["t_private_pairs"])
        Sb, cnt = make_state(c["points"])
        src = c["hash"]
    cur_t = tcount(Sb, cnt)
    best_t = cur_t
    best_S = [int(x) for x in np.flatnonzero(Sb)]
    print("start t", cur_t, "src", src, flush=True)
    it = 0
    kicks = 0
    last_improve = it
    while time.time() - t0 < seconds:
        # 1-swap greedy/anneal steps for up to 200 accepted moves between kick checks
        for inner in range(150):
            if time.time() - t0 > seconds:
                break
            pairs = private_pairs(Sb, cnt)
            if not pairs:
                break
            vals = []
            for s, y in pairs:
                swap(Sb, cnt, s, y)
                tn = tcount(Sb, cnt)
                swap(Sb, cnt, y, s)
                vals.append(tn)
            vals = np.array(vals)
            mx = int(vals.max())
            if mx > cur_t:
                pick = int(rng.choice(np.flatnonzero(vals == mx)))
                s, y = pairs[pick]
                swap(Sb, cnt, s, y)
                cur_t = mx
            else:
                # plateau 50% else mild down with low probability
                if rng.random() < 0.5:
                    eq = np.flatnonzero(vals == cur_t)
                    if len(eq):
                        s, y = pairs[int(rng.choice(eq))]
                        swap(Sb, cnt, s, y)
                        cur_t = cur_t
                elif rng.random() < 0.05:
                    pick = int(rng.integers(len(pairs)))
                    s, y = pairs[pick]
                    swap(Sb, cnt, s, y)
                    cur_t = int(vals[pick])
            it += 1
            if cur_t > best_t:
                best_t = cur_t
                best_S = [int(x) for x in np.flatnonzero(Sb)]
                last_improve = it
                print(f"seed{seed} it{it} NEW best t={best_t} elapsed={time.time()-t0:.1f}", flush=True)
                save_best(best_S, best_t, seed, {"stage": "2swap", "start": str(src), "it": it})
                if best_t >= 24:
                    break
        if best_t >= 24:
            break
        if cur_t >= best_t - 1:
            # at/near local max: try a 2-swap
            moves = two_swaps(Sb, cnt)
            if moves:
                # evaluate a random sample of up to 300 moves for improvements; else random kick
                idxs = list(range(len(moves)))
                if len(idxs) > 300:
                    idxs = rng.choice(len(moves), size=300, replace=False).tolist()
                best_move = None
                best_tn = -1
                for mi in idxs:
                    s1, s2, y1, y2 = moves[mi]
                    # apply
                    swap(Sb, cnt, s1, y1)
                    swap(Sb, cnt, s2, y2)
                    tn = tcount(Sb, cnt)
                    # revert (reverse order works: remove y2 add s2, remove y1 add s1)
                    swap(Sb, cnt, y2, s2)
                    swap(Sb, cnt, y1, s1)
                    if tn > best_tn:
                        best_tn = tn
                        best_move = moves[mi]
                    if tn > best_t:
                        best_t = tn
                        best_S = None
                        # apply and record immediately
                        s1, s2, y1, y2 = moves[mi]
                        swap(Sb, cnt, s1, y1)
                        swap(Sb, cnt, s2, y2)
                        cur_t = tn
                        best_S = [int(x) for x in np.flatnonzero(Sb)]
                        last_improve = it
                        print(f"seed{seed} it{it} 2SWAP NEW best t={best_t} elapsed={time.time()-t0:.1f}", flush=True)
                        save_best(best_S, best_t, seed, {"stage": "2swap", "start": str(src), "it": it})
                        break
                if best_S is not None and cur_t == best_t and best_tn == best_t:
                    # best_move was an improving-to-best move applied in loop if tn>old best;
                    # if no tn>best_t, perform a random 2-swap kick (accept if tn>=cur_t-1)
                    pass
                if best_tn <= best_t:
                    # choose random kick among moves with tn >= cur_t-2
                    # recompute a few
                    kick_candidates = []
                    for mi in rng.choice(len(moves), size=min(120, len(moves)), replace=False).tolist():
                        s1, s2, y1, y2 = moves[mi]
                        swap(Sb, cnt, s1, y1)
                        swap(Sb, cnt, s2, y2)
                        tn = tcount(Sb, cnt)
                        swap(Sb, cnt, y2, s2)
                        swap(Sb, cnt, y1, s1)
                        if tn >= cur_t - 2:
                            kick_candidates.append((tn, moves[mi]))
                    if kick_candidates:
                        kick_candidates.sort(key=lambda x: -x[0])
                        tn, (s1, s2, y1, y2) = kick_candidates[int(rng.integers(min(5, len(kick_candidates))))]
                        swap(Sb, cnt, s1, y1)
                        swap(Sb, cnt, s2, y2)
                        cur_t = tn
                        kicks += 1
            else:
                # no 2-swap available; random restart from best
                Sb, cnt = make_state(best_S)
                cur_t = best_t
        # restart from best if wandered far
        if cur_t < best_t - 3:
            Sb, cnt = make_state(best_S)
            cur_t = best_t
    print(f"DONE seed{seed} best t={best_t} iters={it} kicks={kicks} seconds={time.time()-t0:.1f}", flush=True)
    save_best(best_S, best_t, seed, {"stage": "final", "start": str(src), "iters": it, "kicks": kicks})


if __name__ == "__main__":
    main()
