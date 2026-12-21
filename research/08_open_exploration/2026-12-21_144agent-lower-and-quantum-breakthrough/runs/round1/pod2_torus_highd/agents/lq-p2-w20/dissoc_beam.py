#!/usr/bin/env python3
"""Beam search for a dissociated 13-set in F_7^5 (valid H_8 = ker P, P 5x13)."""
import numpy as np
import json, sys, time
import dissoc_greedy as dg

G = dg.G; DIG = dg.DIG; enc = dg.enc


def shift_idx(D, c_dig):
    idx = np.flatnonzero(D)
    out = np.zeros(G, dtype=bool)
    out[enc((DIG[idx] + c_dig) % 7)] = True
    return out


def expand(D, c):
    cd = DIG[c].astype(np.int16)
    Dp = shift_idx(D, cd)
    Dm = shift_idx(D, (-cd) % 7)
    return D | Dp | Dm


def beam(seed=1, beam_width=150, caps=(24, 24, 300, 300, 300), max_steps=40):
    rng = np.random.default_rng(seed)
    t0 = time.time()
    # initial states at m=8 from greedy prefixes
    states = []
    seen = set()
    for s in range(400):
        cols, S, D = dg.greedy(seed * 1000 + s, max_m=8)
        if len(cols) < 8:
            continue
        key = D.tobytes()
        if key in seen:
            continue
        seen.add(key)
        states.append((D, tuple(cols)))
    print("initial states", len(states), "elapsed", round(time.time()-t0, 1), flush=True)
    states = states[:beam_width]
    for m in range(8, 13):
        cap = caps[m - 8] if m - 8 < len(caps) else 50
        new = {}
        t1 = time.time()
        for D, cols in states:
            missing = np.flatnonzero(~D)
            if missing.size == 0:
                continue
            if missing.size > cap:
                cand = missing[rng.choice(missing.size, size=cap, replace=False)]
            else:
                cand = missing
            for c in cand:
                Dn = expand(D, c)
                key = Dn.tobytes()
                if key in new:
                    continue
                new[key] = (Dn, cols + (int(c),))
        if not new:
            print("no states at m", m + 1)
            break
        # score by number of missing (prefer larger), keep beam_width
        items = sorted(new.values(), key=lambda x: -int((~x[0]).sum()))[:beam_width]
        missing_counts = [int((~x[0]).sum()) for x in items]
        print("m", m + 1, "states", len(new), "kept", len(items),
              "missing max", missing_counts[0] if missing_counts else None,
              "min", missing_counts[-1] if missing_counts else None,
              "elapsed_step", round(time.time()-t1, 1), "total", round(time.time()-t0, 1), flush=True)
        states = items
        # success: if m+1 == 12 and any missing >= 1 -> can add 13th
        if m + 1 == 12:
            for D, cols in states:
                miss = np.flatnonzero(~D)
                if miss.size:
                    c13 = int(miss[0])
                    return {"cols": list(cols) + [c13], "size": 13, "missing12": int(miss.size)}
    return {"cols": None, "size": 0}


if __name__ == "__main__":
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    bw = int(sys.argv[2]) if len(sys.argv) > 2 else 150
    res = beam(seed=seed, beam_width=bw)
    print(json.dumps(res))
    with open(f"dissoc_beam_output_{seed}.json", "w") as f:
        json.dump(res, f, indent=1)
