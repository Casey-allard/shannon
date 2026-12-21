#!/usr/bin/env python3
"""Round-2 step 8: randomized destroy-and-refill (LNS) inside single layers
of the 134753 canonical-PS witness.

For a layer x, allowed_A(x) = points nonconfusable with all other layers.
Current fibre F_x is an independent subset of allowed_A(x).  We try to find
an independent subset of allowed_A(x) larger than |F_x| by removing k random
points from F_x and greedily refilling from allowed_A(x) with random order.
Any improvement gives a valid witness of size > 134753.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 08_layer_lns.py
"""
import json
import random
import time
from pathlib import Path

import r2data
import gtlib as G

HERE = Path(__file__).resolve().parent


def main():
    t0 = time.time()
    w, pts = r2data.load_witness()
    fib = r2data.fibres_over(pts, outer=0)
    NB = G.build_nb()
    Fbits = {}
    for x, ys in fib.items():
        F = 0
        for y in ys:
            F |= NB[G.enc(y)]
        Fbits[x] = F
    allowed_A = {}
    groups = {}
    for x, ys in fib.items():
        Fother = 0
        for o in G.OFFS5:
            xp = tuple((x[i] + o[i]) % 7 for i in range(5))
            if xp in fib and xp != x:
                Fother |= Fbits[xp]
        allowed = G.FULL & ~Fother
        allowed_A[x] = allowed
        key = (len(ys), allowed.bit_count())
        groups.setdefault(key, []).append(x)
    print("groups:", {k: len(v) for k, v in sorted(groups.items())})

    rng = random.Random(2026122104)
    reps = [(key, x) for key, xs in sorted(groups.items()) for x in xs[:2]]
    # For isolated fully-free layers (367,16807), an improvement would be a d5 368-code;
    # still include a short pass.
    kschedule = [1, 2, 3, 5, 8, 12, 20, 30]
    out_groups = {}
    improvement = None
    total_trials = 0
    for (key, x) in reps:
        cur, asz = key
        allowed = allowed_A[x]
        F = [tuple(y) for y in sorted(fib[x])]
        m = len(F)
        best = m
        t1 = time.time()
        trials_here = 0
        # number of trials per representative: more for small m groups
        ntrial = 250 if m <= 30 else 100
        for trial in range(ntrial):
            k = rng.choice(kschedule)
            k = min(k, m)
            rem = set(rng.sample(F, k))
            remaining = [y for y in F if y not in rem]
            forbid = 0
            for y in remaining:
                forbid |= NB[G.enc(y)]
            candidates_bits = allowed & ~forbid
            cand = []
            b = candidates_bits
            while b:
                low = b & -b
                cand.append(low.bit_length() - 1)
                b ^= low
            rng.shuffle(cand)
            count = m - k
            for e in cand:
                if (forbid >> e) & 1:
                    continue
                count += 1
                forbid |= NB[e]
            trials_here += 1
            total_trials += 1
            if count > best:
                best = count
                if count > m and improvement is None:
                    improvement = {"layer_x": list(x), "cur": m, "new_size": count,
                                   "allowed_size": asz, "trial": trial}
                    print("IMPROVEMENT FOUND layer", x, "cur", m, "new", count,
                          "allowed", asz, flush=True)
        out_groups[f"{cur}_{asz}_{list(x)}"] = {
            "layer_x": list(x), "cur_fibre": m, "allowed_size": asz,
            "trials": trials_here, "best_found": best,
        }
        print(f"layer {x} cur={m} allowed={asz}: trials={trials_here} best={best} "
              f"sec={round(time.time() - t1, 1)}", flush=True)

    out = {
        "M_base": 134753,
        "groups": {str(k): len(v) for k, v in sorted(groups.items())},
        "representatives_tested": len(reps),
        "total_trials": total_trials,
        "results": out_groups,
        "improvement": improvement,
        "found_improvement": improvement is not None,
        "seconds": round(time.time() - t0, 1),
    }
    with open(HERE / "08_layer_lns.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("wrote 08_layer_lns.json improvement:", improvement, "seconds", out["seconds"])


if __name__ == "__main__":
    main()
