#!/usr/bin/env python3
"""06_s27_exhaustive.py -- direct full-D27 exhaustive single-move and related
order audits (independent evaluator, target = full 84931-row kernel).

Families on n=27: adjacent swaps (26), all transpositions (351), all ordered
insertions (702), all reversals (351 pairs, 325 non-adjacent distinct),
3-cycles (5850, optional), random block interleavings, exhaustive 720 n6
internal orders.  Reports Rphi classification and min delta.
"""
from __future__ import annotations
import sys, json, time, itertools, random, argparse
from pathlib import Path
import numpy as np
from multiprocessing import Pool

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import ordereval as OE

N27 = 27
TOL_TIE = 1e-10
TOL_IMP = 1e-9
_global = {}


def _init():
    z = np.load(OUT / "D27_baseline.npz")
    D = z["D"].astype(np.int64)
    wt = z["wt"].astype(np.int64)
    fe = OE.FastEval(D, wt)
    base = fe(list(range(N27)))
    _global["fe"] = fe
    _global["base"] = base


def _eval_orders(orders):
    fe = _global["fe"]
    return [fe(o) for o in orders]


def make_moves():
    fam = {}
    fam["adjacent_swap"] = []
    for i in range(N27 - 1):
        o = list(range(N27)); o[i], o[i + 1] = o[i + 1], o[i]
        fam["adjacent_swap"].append(([int(x) for x in o], ("adj", i, i + 1)))
    fam["transpositions"] = []
    for i in range(N27):
        for j in range(i + 1, N27):
            o = list(range(N27)); o[i], o[j] = o[j], o[i]
            fam["transpositions"].append((o, ("swap", i, j)))
    fam["insertions"] = []
    for i in range(N27):
        for j in range(N27):
            if i == j:
                continue
            o = list(range(N27)); x = o.pop(i); o.insert(j, x)
            fam["insertions"].append((o, ("ins", i, j)))
    fam["reversals_all_pairs"] = []
    fam["reversals_nonadjacent"] = []
    for i in range(N27):
        for j in range(i + 1, N27):
            o = list(range(N27)); o[i:j + 1] = o[i:j + 1][::-1]
            fam["reversals_all_pairs"].append((o, ("rev", i, j)))
            if j - i >= 2:
                fam["reversals_nonadjacent"].append((o, ("rev", i, j)))
    fam["three_cycles"] = []
    for a, b, c in itertools.combinations(range(N27), 3):
        for perm in ((b, c, a), (c, a, b)):
            o = list(range(N27)); o[a], o[b], o[c] = perm[0], perm[1], perm[2]
            fam["three_cycles"].append((o, ("cyc", a, b, c, perm)))
    return fam


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--seconds-metrics", type=float, default=120.0)
    ap.add_argument("--out", default="06_s27_exhaustive.json")
    args = ap.parse_args()
    t0 = time.time()
    _init()
    base = _global["base"]
    fe = _global["fe"]
    print("base fast n27", repr(base), flush=True)
    fam = make_moves()
    res = {"base_fast": float(base), "families": {}, "TOL_TIE": TOL_TIE, "TOL_IMP": TOL_IMP}
    # evaluate families
    for name, lst in fam.items():
        t1 = time.time()
        orders = [x[0] for x in lst]
        if name == "three_cycles":
            # heavier: only run if enough time requested; chunked pool
            pass
        with Pool(args.procs, initializer=_init) as pool:
            vals = []
            CH = 64
            for st in range(0, len(orders), CH):
                vals.extend(pool.map(_eval_orders, [orders[st:st + CH]])[0])
        vals = np.array(vals)
        d = vals - base
        improved = np.flatnonzero(d < -TOL_IMP)
        ties = np.flatnonzero(np.abs(d) <= TOL_TIE)
        info = {"n": len(orders), "min_delta": float(d.min()), "max_delta": float(d.max()),
                "n_improved": int(len(improved)), "n_ties": int(len(ties)),
                "n_worse": int((d > TOL_TIE).sum()),
                "best_value": float(vals[d.argmin()]),
                "best_order": [int(x) for x in orders[int(d.argmin())]],
                "best_move": list(map(str, lst[int(d.argmin())][1])),
                "sec": round(time.time() - t1, 2)}
        if len(improved):
            info["improved"] = [{"delta": float(d[k]), "order": [int(x) for x in orders[k]],
                                 "move": list(map(str, lst[k][1]))}
                                for k in improved[:20]]
        # decompose move types wrt factor blocks for single-move families
        if name in ("transpositions", "insertions", "reversals_all_pairs"):
            counts = {"S21_internal": 0, "S6_internal": 0, "cross": 0}
            for k, (o, mv) in enumerate(lst):
                typ = mv[0]
                if typ == "ins":
                    p = {mv[1], mv[2]}
                    if max(p) < 21:
                        counts["S21_internal"] += 1
                    elif min(p) >= 21:
                        counts["S6_internal"] += 1
                    else:
                        counts["cross"] += 1
                else:
                    a, b = mv[1], mv[2]
                    if b < 21:
                        counts["S21_internal"] += 1
                    elif a >= 21:
                        counts["S6_internal"] += 1
                    else:
                        counts["cross"] += 1
            info["move_class_counts"] = counts
            # ties by class
            tie_by = {"S21_internal": 0, "S6_internal": 0, "cross": 0}
            for k in ties:
                o, mv = lst[k]
                typ = mv[0]
                if typ == "ins":
                    p = {mv[1], mv[2]}
                    cl = "S21_internal" if max(p) < 21 else ("S6_internal" if min(p) >= 21 else "cross")
                else:
                    a, b = mv[1], mv[2]
                    cl = "S21_internal" if b < 21 else ("S6_internal" if a >= 21 else "cross")
                tie_by[cl] += 1
            info["ties_by_class"] = tie_by
        res["families"][name] = info
        print(name, {k: info[k] for k in ("n", "min_delta", "n_improved", "n_ties", "n_worse", "sec")}, flush=True)

    # exhaustive n6 internal permutations with n21 identity (full D27 eval)
    t1 = time.time()
    orders6 = []
    for p in itertools.permutations(range(21, 27)):
        orders6.append([*range(21), *p])
    with Pool(args.procs, initializer=_init) as pool:
        vals = []
        for st in range(0, len(orders6), 64):
            vals.extend(pool.map(_eval_orders, [orders6[st:st + 64]])[0])
    vals = np.array(vals); d = vals - base
    info6 = {"n": len(orders6), "min_delta": float(d.min()), "max_delta": float(d.max()),
             "n_improved": int((d < -TOL_IMP).sum()), "n_ties": int((np.abs(d) <= TOL_TIE).sum()),
             "n_worse": int((d > TOL_TIE).sum()),
             "best_value": float(vals.min()), "sec": round(time.time() - t1, 2)}
    res["n6_internal_720"] = info6
    print("n6_internal_720", info6, flush=True)

    # random block interleavings (preserve internal order of each factor)
    rng = random.Random(424242)
    inter = []
    for _ in range(400):
        # merge sequence: choose which positions of 27 are the 6-block
        pos6 = sorted(rng.sample(range(27), 6))
        p6 = iter(range(21, 27)); p21 = iter(range(21))
        o = []
        pos66 = set(pos6)
        for i in range(27):
            o.append(next(p6) if i in pos66 else next(p21))
        inter.append(o)
    with Pool(args.procs, initializer=_init) as pool:
        vals = []
        for st in range(0, len(inter), 64):
            vals.extend(pool.map(_eval_orders, [inter[st:st + 64]])[0])
    vals = np.array(vals); d = vals - base
    res["random_block_interleavings_400"] = {
        "n": len(inter), "min_delta": float(d.min()), "max_delta": float(d.max()),
        "n_improved": int((d < -TOL_IMP).sum()),
        "n_ties": int((np.abs(d) <= TOL_TIE).sum()),
        "n_distinct_round12": len(set(np.round(vals, 12).tolist())),
        "all_within_1e-11": bool(np.all(np.abs(d) < 1e-11)),
        "note": "all C(27,6)=296010 block interleavings are exactly neutral by additive decomposition; 400 sampled with full evaluator"}
    # exact count of block interleavings
    import math
    res["n_block_interleavings_total"] = math.comb(27, 6)
    print("interleavings", res["random_block_interleavings_400"], flush=True)

    # full metrics for baseline and best single-move (if any): using eval_full + R_J
    def full_metrics(order):
        r = fe.eval_full(order)
        ec = r["EC"]
        # after the partition is discrete, EC at remaining levels equals total_mass=1
        ec = np.where(ec <= 0, 1.0, ec)
        lnsum = 0.0
        for c in ec:
            lnsum += np.log(c)
        RJ = -lnsum - fe.target
        Rfull = -np.log(np.sum(fe.r * fe.r)) - fe.target
        return {"R_phi": float(r["R_phi"]), "R2": float(r["R2"]), "R_J": float(RJ),
                "R_full": float(Rfull), "target": float(fe.target),
                "C_full": float(np.sum(fe.r * fe.r))}
    res["metrics_baseline"] = full_metrics(list(range(27)))
    res["generated"] = time.strftime("%Y-%m-%d %H:%M:%S")
    res["elapsed_sec"] = round(time.time() - t0, 2)
    with open(OUT / args.out, "w") as f:
        json.dump(res, f, indent=1)
    print("wrote", OUT / args.out, "elapsed", res["elapsed_sec"], flush=True)


if __name__ == "__main__":
    main()
