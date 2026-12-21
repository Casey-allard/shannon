#!/usr/bin/env python3
"""Round 2: simulated-annealing search over the 1-swap graph of exact d=5
M=367 codes, maximizing private-pair count t (new objective).  Starts from the
best code available (round-1 21-code census or a saved t_best/t_anneal file).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error t_anneal.py [seconds] [seed] [start.json]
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


def save_best(best_S, best_t, seed, meta):
    Sb2, cnt2 = make_state(best_S)
    pp2 = private_pairs(Sb2, cnt2)
    assert len(pp2) == best_t == tcount(Sb2, cnt2)
    # exact independence check via direct conflict count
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
        "hash": None,
    }
    import hashlib
    st = ";".join(",".join(str(x) for x in p) for p in out["points"])
    out["hash"] = hashlib.sha256(st.encode()).hexdigest()
    (AGENT_DIR / f"t_anneal_best_seed{seed}.json").write_text(json.dumps(out, indent=1) + "\n")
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
        print("start from", start_p, "t=", tcount(Sb, cnt), flush=True)
    else:
        census = json.loads(R1_CENSUS.read_text())
        c = max(census["codes"], key=lambda x: x["t_private_pairs"])
        Sb, cnt = make_state(c["points"])
        src = c["hash"]
        print("start from best prior code", src[:12], "t=", tcount(Sb, cnt), flush=True)
    cur_t = tcount(Sb, cnt)
    best_t = cur_t
    best_S = [int(x) for x in np.flatnonzero(Sb)]
    it = 0
    accepted = 0
    last_improve = 0
    period = 6000
    while time.time() - t0 < seconds:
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
        # temperature cycles down/up
        phase = (it % period) / period
        temp = 0.35 + 1.65 * (0.5 + 0.5 * math.cos(2 * math.pi * phase))
        # Metropolis selection among neighbours
        d = cur_t - vals
        logp = -d / max(temp, 0.05)
        # cap acceptance probabilities for very bad moves
        probs = np.exp(np.clip(logp, -20, 0))
        probs = probs / probs.sum()
        pick = int(rng.choice(len(pairs), p=probs))
        s, y = pairs[pick]
        new_t = int(vals[pick])
        swap(Sb, cnt, s, y)
        cur_t = new_t
        accepted += 1
        it += 1
        if new_t > best_t:
            best_t = new_t
            best_S = [int(x) for x in np.flatnonzero(Sb)]
            last_improve = it
            print(f"seed{seed} iter{it} NEW best t={best_t} elapsed={time.time()-t0:.1f}", flush=True)
            save_best(best_S, best_t, seed, {"stage": "anneal", "start": str(src), "iter": it})
            if best_t >= 24:
                break
        if it - last_improve > 70000:
            # restart from best to intensify
            Sb, cnt = make_state(best_S)
            cur_t = best_t
            last_improve = it
    print(f"DONE seed{seed} best t={best_t} iters={it} accepted={accepted} seconds={time.time()-t0:.1f}", flush=True)
    save_best(best_S, best_t, seed, {"stage": "anneal_final", "start": str(src), "iters": it})


if __name__ == "__main__":
    main()
