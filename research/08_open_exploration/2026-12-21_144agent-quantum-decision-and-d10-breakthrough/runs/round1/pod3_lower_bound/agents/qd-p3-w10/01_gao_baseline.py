#!/usr/bin/env python3
"""Step 1: rebuild the w07 Gao d=10 set from the d=5 gadget, verify its
independence with exact bitsets, compare with the campaign seed, and compute
the exact set of addable points (cavities).

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_gao_baseline.py
"""
import json
import time
from pathlib import Path

import gtlib as G

HERE = Path(__file__).resolve().parent


def load_blocks():
    with open(HERE / "input_gadget_w07.json", "r", encoding="utf-8") as f:
        g = json.load(f)
    tup = lambda L: [tuple(p) for p in L]
    I = tup(g["I"])
    R = tup(g["R"])
    PH = tup(g["P_H"])
    PV = tup(g["P_V"])
    X0 = tup(g["X0"])
    XH = tup(g["XH"])
    XV = tup(g["XV"])
    Rset = set(R)
    B = [p for p in I if p not in Rset]
    blocks = {
        "B1xB2": (B, B),
        "R1xX20": (R, X0),
        "PH1xX2H": (PH, XH),
        "PV1xX2V": (PV, XV),
        "X10xR2": (X0, R),
        "X1HxP2V": (XH, PV),
        "X1VxP2H": (XV, PH),
    }
    return g, blocks


def independent5(ps):
    ps = list(ps)
    for i in range(len(ps)):
        a = ps[i]
        for j in range(i + 1, len(ps)):
            if G.conf5(a, ps[j]):
                return False
    return True


def cross_independent5(A, B):
    for a in A:
        for b in B:
            if G.conf5(a, b):
                return False
    return True


def main():
    t0 = time.time()
    g, blocks = load_blocks()
    names = list(blocks.keys())
    sizes = {n: [len(blocks[n][0]), len(blocks[n][1])] for n in names}
    print("block sizes:", sizes)

    # factor independence and cross-block separation (exact, exhaustive)
    factor_ok = {}
    for n in names:
        A, C = blocks[n]
        factor_ok[n] = bool(independent5(A) and independent5(C))
    pair_checks = []
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            ni, nj = names[i], names[j]
            Ai, Ci = blocks[ni]
            Aj, Cj = blocks[nj]
            ok1 = cross_independent5(Ai, Aj)
            ok2 = False if ok1 else cross_independent5(Ci, Cj)
            assert ok1 or ok2, (ni, nj)
            pair_checks.append({"block1": ni, "block2": nj,
                                "first": ok1, "second": (not ok1 and ok2)})
    print("factor independence all:", all(factor_ok.values()),
          "pair checks:", len(pair_checks), "elapsed", round(time.time() - t0, 2))

    # materialize
    points = []
    for n in names:
        A, C = blocks[n]
        for a in A:
            for c in C:
                points.append(a + c)
    assert len(points) == 134705, len(points)
    pset = set(points)
    assert len(pset) == 134705
    print("materialized", len(points), "unique")

    # compare against campaign seed witness
    with open(HERE / "input_d10_M134705.json", "r", encoding="utf-8") as f:
        seed = json.load(f)
    seed_pts = set(tuple(p) for p in seed["points"])
    same_as_seed = (pset == seed_pts)
    print("materialized set == campaign seed d10 witness:", same_as_seed,
          "seed len", len(seed_pts))

    # fibre decomposition
    fib = G.fibers_from_points(points)
    print("support_x size:", len(fib), "fibre size hist:", G.fibre_size_hist(fib))
    # profile by x-category
    A_sets = {
        "B": set(blocks["B1xB2"][0]),
        "R": set(blocks["R1xX20"][0]),
        "PH": set(blocks["PH1xX2H"][0]),
        "PV": set(blocks["PV1xX2V"][0]),
        "X0": set(blocks["X10xR2"][0]),
        "XH": set(blocks["X1HxP2V"][0]),
        "XV": set(blocks["X1VxP2H"][0]),
    }
    cats = {}
    for x in fib:
        c = [k for k, s in A_sets.items() if x in s]
        cats.setdefault("+".join(c), []).append(len(fib[x]))
    print("x categories -> fiber sizes:", {k: sorted(set(v)) for k, v in cats.items()})

    t1 = time.time()
    NB = G.build_nb()
    print("built NB in", round(time.time() - t1, 2), "s")
    t1 = time.time()
    fbits, Fbits = {}, {}
    for x, ys in fib.items():
        fb = 0
        F = 0
        for y in ys:
            fb |= 1 << G.enc(y)
            F |= NB[G.enc(y)]
        fbits[x] = fb
        Fbits[x] = F
    print("built fibre bitsets in", round(time.time() - t1, 2), "s")
    t1 = time.time()
    ok, conflicts = G.check_independent(fib, NB, Fbits, fbits, return_conflict=True)
    print("bitset independence check:", ok, "conflicts:", conflicts[:3],
          "elapsed", round(time.time() - t1, 2))
    assert ok

    # addable points (cavities) for the baseline
    t1 = time.time()
    add, forb = G.addable_points(fib, NB, Fbits)
    print("addable points:", len(add), "scan seconds:", round(time.time() - t1, 2))
    per_x = {}
    for (x, y) in add:
        per_x[x] = per_x.get(x, 0) + 1
    print("addable q_x distinct:", len(per_x))
    if add:
        print("first addable points:", add[:20])
        print("addable by q_x:", {k: v for k, v in list(per_x.items())[:20]})

    # greedy augmentation trace
    fib_aug, added, trace = G.greedy_augment_exact(fib, NB)
    print("greedy augmentation trace:", trace)
    print("total added:", len(added), "new size:", sum(len(v) for v in fib_aug.values()))

    out = {
        "input_gadget": "input_gadget_w07.json",
        "blocks": {n: {"A": [list(p) for p in blocks[n][0]] if len(blocks[n][0]) <= 16 else f"<{len(blocks[n][0])} pts>",
                        "C": [list(p) for p in blocks[n][1]] if len(blocks[n][1]) <= 16 else f"<{len(blocks[n][1])} pts>",
                        "size": len(blocks[n][0]) * len(blocks[n][1])}
                   for n in names},
        "block_sizes": sizes,
        "factor_independent": factor_ok,
        "pair_checks": pair_checks,
        "M": len(points),
        "same_as_seed_d10_M134705": same_as_seed,
        "support_x": len(fib),
        "fibre_size_hist": G.fibre_size_hist(fib),
        "x_category_fibre_sizes": {k: sorted(set(v)) for k, v in cats.items()},
        "independent_bitset_check": bool(ok),
        "addable_count": len(add),
        "addable_distinct_qx": len(per_x),
        "addable_examples": [[list(x), list(y)] for (x, y) in add[:50]],
        "greedy_augment_trace": trace,
        "greedy_added": len(added),
        "greedy_new_size": sum(len(v) for v in fib_aug.values()),
        "seconds": round(time.time() - t0, 2),
    }
    with open(HERE / "01_gao_baseline.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("wrote 01_gao_baseline.json", "seconds", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
