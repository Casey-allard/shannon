#!/usr/bin/env python3
"""p90-w2: exhaustive THREE-column replacement neighbourhood of n9 K_ORDER.

For every one of C(9,3)=84 triples T of coordinates, keep the other 6 columns
fixed and replace the T columns by any triple of sign-quotiented projective
reps in F7^3 (171^3 raw; exact pruning via 171-bit coverage bitsets over the
uncovered words of the 6 fixed columns).  Every hitting rank-3 result is
evaluated exactly (RREF -> D -> float trie) and compared to K_ORDER.
Optionally --count-only skips evaluation.  Parallel over triples by fork pool.
Phase90 adds --counts-file/--min-feas/--max-feas to exhaustively EVALUATE a
chosen feasibility band of triples (e.g. all low-feasibility triples <=2000).
"""
from __future__ import annotations
import argparse, itertools, json, multiprocessing as mp, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib89 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
M = L.MASKS
ALL = L.ALL
reps = L.REPS
ALLC = (1 << len(reps)) - 1
BASECOLS = list(L.canon_state(L.mat_to_cols(L.K9)))
BASEEVAL = L.eval_cols(BASECOLS)
RB = BASEEVAL["R_phi"]
RB_KEY = BASEEVAL["key"]
BASE_STATE = tuple(BASECOLS)

# per-word 171-bit masks of reps covering that word
RW = [0] * 342
for _i, _c in enumerate(reps):
    _x = M[_c]
    while _x:
        _lb = _x & -_x
        _w = _lb.bit_length() - 1
        RW[_w] |= 1 << _i
        _x ^= _lb


def enum_triple(T, collect=True):
    o = 0
    for x in range(9):
        if x not in T:
            o |= M[BASECOLS[x]]
    U = ALL & ~o
    out = []
    feas = 0
    for a in reps:
        ua = U & ~M[a]
        for b in reps:
            Um = ua & ~M[b]
            if not Um:
                cand = ALLC
            else:
                cand = ALLC
                x = Um
                while x and cand:
                    lb = x & -x
                    w = lb.bit_length() - 1
                    cand &= RW[w]
                    x ^= lb
            if not cand:
                continue
            feas += cand.bit_count()
            if collect:
                x = cand
                while x:
                    lb = x & -x
                    i = lb.bit_length() - 1
                    out.append((a, b, reps[i]))
                    x ^= lb
    return feas, out, U.bit_count()


def work(task):
    idx, T, count_only = task
    t0 = time.time()
    feas, triples, usize = enum_triple(tuple(T), collect=not count_only)
    res = {"idx": idx, "triple": list(T), "uncovered_by_other6": usize,
           "raw_ordered_feasible_triples": feas, "seconds_enum": round(time.time() - t0, 2)}
    if count_only:
        return res
    seen_states = set()
    seen_keys = set()
    best = None
    under = []
    ties = 0
    n_eval = 0
    Dmin, Dmax = 10**9, 0
    t1 = time.time()
    j, k, l = T
    for a, b, c in triples:
        st = list(BASECOLS)
        st[j] = a; st[k] = b; st[l] = c
        st = tuple(st)
        if st in seen_states:
            continue
        seen_states.add(st)
        key, piv = L.rref_key_from_cols(st)
        if key is None or len(piv) < 3:
            continue
        if key in seen_keys:
            continue
        seen_keys.add(key)
        if key == RB_KEY:
            continue
        D, wt = L.D_from_rref(key)
        r = L.trie_stats(D, wt)
        n_eval += 1
        Dm = int(r["D_size"])
        Dmin = min(Dmin, Dm); Dmax = max(Dmax, Dm)
        rv = r["R_phi"]
        if rv < RB - 1e-11:
            under.append({"R_phi": rv, "D": Dm, "R2": r["R2"], "R_J": r["R_J"],
                          "R_full": r["R_full"], "key": [list(row) for row in key],
                          "state": [int(x) for x in st], "triple": list(T)})
        if abs(rv - RB) <= 1e-12:
            ties += 1
        if best is None or rv < best["R_phi"]:
            best = {"R_phi": rv, "D": Dm, "R2": r["R2"], "R_J": r["R_J"],
                    "R_full": r["R_full"], "key": [list(row) for row in key],
                    "state": [int(x) for x in st], "triple": list(T)}
    res.update({
        "unique_states": len(seen_states),
        "unique_keys_nontrivial": len(seen_keys),
        "exact_new_evals": n_eval,
        "D_min": Dmin if n_eval else None, "D_max": Dmax if n_eval else None,
        "float_below_baseline_1e-11": len(under),
        "float_ties_within_1e-12": ties,
        "best": best,
        "under": under[:20],
        "seconds_eval": round(time.time() - t1, 2),
        "seconds_total": round(time.time() - t0, 2),
    })
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=7)
    ap.add_argument("--count-only", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--out", default=str(OUT / "07_exhaustive_triples.json"))
    ap.add_argument("--counts-file", default=None)
    ap.add_argument("--min-feas", type=int, default=0)
    ap.add_argument("--max-feas", type=int, default=0)
    args = ap.parse_args()
    t0 = time.time()
    triples = list(itertools.combinations(range(9), 3))
    if args.counts_file:
        cd = json.loads(Path(args.counts_file).read_text())
        fmap = {tuple(r["triple"]): r["raw_ordered_feasible_triples"]
                for r in cd["results"]}
        triples = [T for T in triples
                   if args.min_feas <= fmap.get(T, 0) and
                   (args.max_feas <= 0 or fmap.get(T, 0) <= args.max_feas)]
    if args.limit:
        triples = triples[:args.limit]
    tasks = [(i, T, args.count_only) for i, T in enumerate(triples)]
    results = []
    if args.count_only or args.procs <= 1:
        for t in tasks:
            r = work(t)
            results.append(r)
            print("done", r["idx"], r["triple"], "feas", r["raw_ordered_feasible_triples"],
                  "eval", r.get("exact_new_evals"), "sec", r.get("seconds_total"), flush=True)
    else:
        ctx = mp.get_context("fork")
        with ctx.Pool(args.procs) as pool:
            for r in pool.imap_unordered(work, tasks, chunksize=1):
                results.append(r)
                print("done", r["idx"], r["triple"], "feas", r["raw_ordered_feasible_triples"],
                      "new", r["exact_new_evals"], "below", r["float_below_baseline_1e-11"],
                      "best", r["best"]["R_phi"] if r["best"] else None,
                      "sec", r["seconds_total"], flush=True)
    results.sort(key=lambda r: r["idx"])
    out = {
        "label": "p90-w2 exhaustive 3-column replacement neighbourhood around K_ORDER",
        "triples": len(results),
        "count_only": bool(args.count_only),
        "seconds": round(time.time() - t0, 2),
        "results": results,
    }
    if not args.count_only:
        under = [(r["R_phi"], r["key"], r["state"], r["triple"]) for r in results for r in r["under"]]
        under.sort(key=lambda x: x[0])
        bests = [r["best"] for r in results if r["best"]]
        bests.sort(key=lambda x: x["R_phi"])
        out.update({
            "total_raw_ordered_feasible_triples": sum(r["raw_ordered_feasible_triples"] for r in results),
            "total_exact_new_evals": sum(r["exact_new_evals"] for r in results),
            "total_float_below_baseline_1e-11": sum(r["float_below_baseline_1e-11"] for r in results),
            "total_float_ties_within_1e-12": sum(r["float_ties_within_1e-12"] for r in results),
            "global_best_nontrivial": bests[:10],
            "all_below": [{"R_phi": u[0], "key": u[1], "state": u[2], "triple": u[3]} for u in under[:50]],
            "new_best_found": bool(under),
            "baseline_R_phi": RB,
        })
    Path(args.out).write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in out if k != "results"}, indent=1)[:4000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
