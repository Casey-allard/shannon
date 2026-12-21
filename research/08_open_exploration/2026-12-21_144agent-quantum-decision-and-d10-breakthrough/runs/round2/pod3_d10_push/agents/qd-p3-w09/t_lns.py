#!/usr/bin/env python3
"""Round 2: large-neighbourhood / ruin-and-recreate search on exact d=5
M=367 codes maximizing private-pair count t.  Moves:
  A) remove k random codewords, greedily refill to maximal independent set;
  B) pick an outside vertex y (small conflict count), remove its conflicting
     codewords, insert y, greedily refill.
Accepts size-367 states by SA on t (new objective); any size>367 would be a
new d5 record and is reported immediately.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error t_lns.py [seconds] [seed] [start.json]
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


def tcount(Sb, cnt):
    return int(np.sum((cnt == 1) & (~Sb)))


def greedy_fill(Sb, cnt, rng, max_steps=1000):
    added = []
    for _ in range(max_steps):
        add = np.flatnonzero((cnt == 0) & (~Sb))
        if len(add) == 0:
            break
        y = int(add[rng.integers(len(add))])
        Sb[y] = True
        cnt[NIDX[y]] += 1
        added.append(y)
    return added


def save_code(points, seed, meta, fname=None):
    Sb2, cnt2 = make_state(points)
    pts = sorted(int(p) for p in np.flatnonzero(Sb2))
    Sset = set(pts)
    for p in pts:
        for v in NIDX[p].tolist():
            if v != p and v in Sset:
                raise AssertionError("conflict")
    t = tcount(Sb2, cnt2)
    # private pairs exact
    cand = np.flatnonzero((cnt2 == 1) & (~Sb2))
    pp = []
    for y in cand.tolist():
        nbr = NIDX[y]
        conf = nbr[Sb2[nbr]]
        assert len(conf) == 1
        pp.append((int(conf[0]), int(y)))
    import hashlib
    out = {
        "size": len(pts), "t": t, "seed": seed, **meta,
        "points": [list(int(x) for x in COORDS[p]) for p in pts],
        "private_pairs": [[[int(x) for x in COORDS[s]], [int(x) for x in COORDS[y]]] for s, y in pp],
    }
    st = ";".join(",".join(str(x) for x in p) for p in out["points"])
    out["hash"] = hashlib.sha256(st.encode()).hexdigest()
    fn = fname or f"t_lns_best_seed{seed}.json"
    (AGENT_DIR / fn).write_text(json.dumps(out, indent=1) + "\n")
    return out


def main():
    seconds = float(sys.argv[1]) if len(sys.argv) > 1 else 60.0
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = np.random.default_rng(seed)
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
    cur_size = int(Sb.sum())
    cur_t = tcount(Sb, cnt)
    best_t = cur_t
    best_pts = [int(x) for x in np.flatnonzero(Sb)]
    best_size = cur_size
    print("start size", cur_size, "t", cur_t, "src", src, flush=True)
    t0 = time.time()
    it = 0
    accepted = 0
    successes = 0
    while time.time() - t0 < seconds:
        Sb_old = Sb.copy()
        cnt_old = cnt.copy()
        cur_size = int(Sb.sum())
        cur_t = tcount(Sb, cnt)
        mode = rng.random()
        if mode < 0.55:
            # remove k random codewords
            k = int(rng.choice([2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 25],
                               p=[.08, .12, .14, .15, .13, .11, .09, .07, .05, .04, .02]))
            Sverts = np.flatnonzero(Sb)
            k = min(k, len(Sverts))
            rem = rng.choice(Sverts, size=k, replace=False).tolist()
            for s in rem:
                Sb[s] = False
                cnt[NIDX[s]] -= 1
        else:
            # outside vertex kick: choose vertex with small conflict count
            outside = np.flatnonzero(~Sb)
            small = outside[cnt[outside] <= 3]
            if len(small) == 0:
                continue
            y = int(small[rng.integers(len(small))])
            nbr = NIDX[y]
            conf = nbr[Sb[nbr]].tolist()
            for s in conf:
                Sb[s] = False
                cnt[NIDX[s]] -= 1
            Sb[y] = True
            cnt[NIDX[y]] += 1
        greedy_fill(Sb, cnt, rng)
        new_size = int(Sb.sum())
        new_t = tcount(Sb, cnt)
        it += 1
        accept = False
        if new_size == 367:
            successes += 1
            if new_t >= cur_t or rng.random() < math.exp((new_t - cur_t) / 0.6):
                accept = True
        elif new_size > 367:
            print("FOUND SIZE >367!!", new_size, "t", new_t, flush=True)
            save_code(np.flatnonzero(Sb), seed, {"stage": "GT367", "it": it}, "t_lns_GT367.json")
            best_size = new_size
            best_t = new_t
            break
        if accept:
            accepted += 1
            cur_size = new_size
            cur_t = new_t
            if new_t > best_t:
                best_t = new_t
                best_pts = [int(x) for x in np.flatnonzero(Sb)]
                best_size = new_size
                print(f"seed{seed} it{it} NEW best t={best_t} size={new_size} elapsed={time.time()-t0:.1f}",
                      flush=True)
                save_code(best_pts, seed, {"stage": "lns", "start": str(src), "it": it})
                if best_t >= 24:
                    break
        else:
            Sb = Sb_old
            cnt = cnt_old
    print(f"DONE seed{seed} best t={best_t} size={best_size} it={it} accepted={accepted} "
          f"size367_success={successes} seconds={time.time()-t0:.1f}", flush=True)
    save_code(best_pts, seed, {"stage": "final", "start": str(src), "iters": it})


if __name__ == "__main__":
    main()
