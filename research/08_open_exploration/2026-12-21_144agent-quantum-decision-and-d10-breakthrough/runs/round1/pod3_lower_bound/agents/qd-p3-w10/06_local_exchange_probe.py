#!/usr/bin/env python3
"""Step 6: exact 1-for-k local exchange probe around the w07 Gao d=10 set.

The Gao set S (M=134705) is maximal: 0 addable points.  For a point p=(x0,y0)
in S, remove p; we compute exactly (bitset arithmetic) every point that then
becomes addable.  The removed point p itself always becomes addable (size
neutral).  If another point q becomes addable and is nonconfusable with p,
then (S - {p}) union {p, q} would be an independent set of size 134706
(impossible unless some other new point exists, which we also check for):
more precisely we report the new-addable set A_p and whether A_p contains
an independent subset of size >=2 (then |S| -1 +2 = |S|+1).

We sample uniformly (fixed seed) 400 points plus all points of a few small
fibres, and count.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 06_local_exchange_probe.py
"""
import json
import random
import time
from pathlib import Path

import gao_data
import gtlib as G

HERE = Path(__file__).resolve().parent


def main():
    t0 = time.time()
    pts = gao_data.materialize()
    tex = sorted(pts)
    fib_x = gao_data.fibres_over(pts, outer=0)
    NB = G.build_nb()
    fbits, Fbits = {}, {}
    for x, ys in fib_x.items():
        fb = 0
        F = 0
        for y in ys:
            fb |= 1 << G.enc(y)
            F |= NB[G.enc(y)]
        fbits[x] = fb
        Fbits[x] = F
    forb0 = G.forbidden_by_x(fib_x, NB, Fbits)
    print("built baseline bitsets", round(time.time() - t0, 1), "s")

    # support-neighbour list for every qx in Z7^5
    nsup = [None] * G.P5
    for qx in range(G.P5):
        qxd = G.dec(qx)
        lst = []
        for o in G.OFFS5:
            xp = tuple((qxd[i] + o[i]) % 7 for i in range(5))
            if xp in fib_x:
                lst.append(xp)
        nsup[qx] = lst
    print("built nsup", round(time.time() - t0, 1), "s")

    rng = random.Random(20261221)
    sample = rng.sample(tex, 400)
    # add all points of the 4-point fibres to cover tiny-fibre cases exhaustively
    tiny = sorted(p for p in tex if len(fib_x[tuple(p[:5])]) <= 4)
    sample = list(dict.fromkeys(sample + tiny))
    print("sample size", len(sample), "tiny points", len(tiny))

    dist = {}
    n_multi = 0
    examples_multi = []
    found_gain = None
    for idx, p in enumerate(sample):
        x0 = tuple(p[:5])
        y0 = tuple(p[5:])
        # Fbits_without: neighbourhood union of the remaining points of fibre x0
        Fw = 0
        for y in fib_x[x0]:
            if y != y0:
                Fw |= NB[G.enc(y)]
        new_add = []
        cnt = 0
        # qx for which x0 in N[qx] are qx = x0 + o
        for o in G.OFFS5:
            qx = tuple((x0[i] + o[i]) % 7 for i in range(5))
            qxe = G.enc(qx)
            ORo = 0
            for xp in nsup[qxe]:
                if xp != x0:
                    ORo |= Fbits[xp]
            remaining = ORo | Fw
            newbits = forb0[qxe] & ~remaining
            c = newbits.bit_count()
            cnt += c
            if c:
                b = newbits
                while b:
                    low = b & -b
                    yy = G.dec(low.bit_length() - 1)
                    b ^= low
                    new_add.append((qx, yy))
        dist[cnt] = dist.get(cnt, 0) + 1
        if cnt > 1:
            n_multi += 1
            # check whether new_add contains two nonconfusable points
            # (all points in new_add are addable to S-{p}, so any pair of
            # nonconfusable ones can both be added -> |S|+1)
            good_pair = None
            L = len(new_add)
            for i in range(L):
                for j in range(i + 1, L):
                    a = new_add[i][0] + new_add[i][1]
                    b = new_add[j][0] + new_add[j][1]
                    if not G.confusable_pair_10(a, b):
                        good_pair = [new_add[i], new_add[j]]
                        break
                if good_pair:
                    break
            if len(examples_multi) < 20:
                examples_multi.append({"removed": list(p), "new_addable_count": cnt,
                                       "independent_pair": good_pair})
            if good_pair and found_gain is None:
                found_gain = {"removed": list(p), "new_addable_count": cnt,
                              "independent_pair": good_pair, "size": 134706}
        if idx % 100 == 0:
            print("  processed", idx, "of", len(sample), round(time.time() - t0, 1), "s")
    out = {
        "M_base": 134705,
        "sampled_points": len(sample),
        "uniform_random_sample": 400,
        "tiny_fibre_points": len(tiny),
        "new_addable_count_distribution": {str(k): v for k, v in sorted(dist.items())},
        "removals_with_more_than_one_new_addable": n_multi,
        "examples": examples_multi,
        "found_1_for_2_gain": found_gain,
        "seconds": round(time.time() - t0, 1),
    }
    with open(HERE / "06_local_exchange_probe.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("dist", out["new_addable_count_distribution"], "multi:", n_multi,
          "gain:", found_gain is not None, "seconds:", out["seconds"])


if __name__ == "__main__":
    main()
