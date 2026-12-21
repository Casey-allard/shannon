#!/usr/bin/env python3
"""Improved bitset ILS / plateau search for large independent sets in Q^2.

Starts from the verified phase-2 20-set if present, then runs:
  * free-vertex greedy fill;
  * (1->2)-swap improvement;
  * plateau 1-swaps (remove u, add random v in allowed region);
  * ruin-and-recreate with random removals.
Every improvement is verified pairwise against the definition of Q^2
(differences in T x T forbidden).  Saves outputs/q2_ils.json and best witness.
"""
import itertools
import json
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

TH = 5.216754752740535
B = (1, 2, 3)


def reduce_line(x, B):
    c = x[0] % 7
    return ((x[1] - c * B[1]) % 7, (x[2] - c * B[2]) % 7)


def build():
    S = {reduce_line(x, B) for x in itertools.product((6, 0, 1), repeat=3)
         if any(v != 0 for v in x)}
    T = S | {(0, 0)}
    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    Tidx = sorted(idx[s] for s in T)
    add = [[idx[((verts[i][0] + verts[j][0]) % 7,
                 (verts[i][1] + verts[j][1]) % 7)] for j in range(49)]
           for i in range(49)]
    adj = [0] * 2401
    for u in range(49):
        for v in range(49):
            k = u * 49 + v
            mask = 0
            for s in Tidx:
                uu = add[u][s]
                base = uu * 49
                for t in Tidx:
                    mask |= 1 << (base + add[v][t])
            adj[k] = mask & ~(1 << k)
    return S, T, verts, add, adj


def main():
    outdir = os.path.join(HERE, "..", "outputs")
    os.makedirs(outdir, exist_ok=True)
    S, T, verts, add, adj = build()
    FULL = (1 << 2401) - 1

    def bits(ch):
        m = 0
        for v in ch:
            m |= 1 << v
        return m

    def is_indep(ch):
        for i, a in enumerate(ch):
            for b in ch[i + 1:]:
                if adj[a] >> b & 1:
                    return False
        return True

    def cover_of(ch):
        c = bits(ch)
        for w in ch:
            c |= adj[w]
        return c

    def fill_free(ch, cm, rng, random_order=False):
        cover = cm
        for w in ch:
            cover |= adj[w]
        allowed = FULL & ~cover
        cands = []
        a = allowed
        while a:
            low = a & -a
            cands.append(low.bit_length() - 1)
            a ^= low
        if random_order:
            rng.shuffle(cands)
        for v in cands:
            if adj[v] & cm == 0:
                cm |= 1 << v
                ch.append(v)
        return ch, cm

    def improve(ch):
        cm = bits(ch)
        improved = True
        while improved:
            improved = False
            for u in list(ch):
                other = cm ^ (1 << u)
                cover = 0
                for w in ch:
                    if w != u:
                        cover |= adj[w]
                allowed = FULL & ~(other | cover) & ~(1 << u)
                if not allowed:
                    continue
                a = allowed
                while a:
                    low = a & -a
                    v = low.bit_length() - 1
                    cand = allowed & ~adj[v] & ~low
                    if cand:
                        w = (cand & -cand).bit_length() - 1
                        ch = [x for x in ch if x != u] + [v, w]
                        cm = (cm ^ (1 << u)) | (1 << v) | (1 << w)
                        improved = True
                        break
                    a ^= low
                if improved:
                    break
        return ch

    rng = random.Random(20261222)
    # initial: phase-2 witness if available, else greedy seeds
    init = None
    p2 = os.path.join(HERE, "..", "..", "..", "..", "phase2", "pod_l_lower",
                      "members", "c7-l-w5", "outputs", "q2_witness.txt")
    if os.path.exists(p2):
        with open(p2) as f:
            init = [int(line.strip()) for line in f if line.strip()]
    if init is not None and is_indep(init):
        best = init[:]
    else:
        best = []
    print("initial size", len(best), "indep", is_indep(best) if best else None, flush=True)
    # a few random greedy seeds + improve
    for tr in range(6):
        order = list(range(2401))
        rng.shuffle(order)
        cm = 0
        ch = []
        for v in order:
            if adj[v] & cm == 0:
                cm |= 1 << v
                ch.append(v)
        ch = improve(ch)
        if len(ch) > len(best):
            best = ch
            print("seed", tr, "best", len(best), flush=True)
    budget = float(os.environ.get("Q2_BUDGET", "25"))
    t0 = time.time()
    it = 0
    last_improve = 0
    best = improve(best)
    print("after improve initial", len(best), flush=True)
    while time.time() - t0 < budget:
        it += 1
        ch = best[:]
        cm = bits(ch)
        mode = rng.random()
        if mode < 0.55:
            # plateau 1-swap: remove one chosen u, add a random allowed v != u
            u = rng.choice(ch)
            other = cm ^ (1 << u)
            cover = 0
            for w in ch:
                if w != u:
                    cover |= adj[w]
            allowed = FULL & ~(other | cover) & ~(1 << u)
            cands = []
            a = allowed
            while a:
                low = a & -a
                cands.append(low.bit_length() - 1)
                a ^= low
            if not cands:
                continue
            v = rng.choice(cands)
            ch = [x for x in ch if x != u] + [v]
            cm = other | (1 << v)
            ch, cm = fill_free(ch, cm, rng, random_order=True)
            ch = improve(ch)
        else:
            # ruin-and-recreate
            r = rng.choice([1, 2, 3, 4, 5, 6, 7, 8])
            rem = set(rng.sample(range(len(ch)), min(r, len(ch))))
            ch = [ch[i] for i in range(len(ch)) if i not in rem]
            cm = bits(ch)
            ch, cm = fill_free(ch, cm, rng, random_order=True)
            if len(ch) >= len(best) - 1:
                ch = improve(ch)
        if len(ch) > len(best):
            best = ch[:]
            last_improve = it
            ok = is_indep(best)
            print("iter", it, "best", len(best), "indep", ok,
                  "time", round(time.time() - t0, 1), flush=True)
            with open(os.path.join(outdir, "q2_ils_witness.txt"), "w") as f:
                for v in best:
                    f.write(f"{v}\n")
    ok = is_indep(best)
    report = {
        "theta_Q": TH, "theta_Q_squared": TH * TH,
        "alpha_Q2_lower": len(best), "verified": ok,
        "iterations": it, "budget_s": budget,
        "rate_lower": len(best) ** 0.5,
        "witness": best,
    }
    with open(os.path.join(outdir, "q2_ils.json"), "w") as f:
        json.dump(report, f, indent=2)
    with open(os.path.join(outdir, "q2_ils_witness.txt"), "w") as f:
        for v in best:
            f.write(f"{v}\n")
    print("FINAL", len(best), "verified", ok, "rate", len(best) ** 0.5,
          "iters", it, flush=True)


if __name__ == "__main__":
    main()
