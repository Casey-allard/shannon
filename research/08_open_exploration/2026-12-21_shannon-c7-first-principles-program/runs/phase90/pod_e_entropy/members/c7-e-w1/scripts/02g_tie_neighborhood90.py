#!/usr/bin/env python3
"""Phase 90 w1: exhaustive local neighborhoods around ALL known low-R_phi
RREF seeds from the Phase-89 w5 candidate inventory: the 49 exact-tie RREFs
(R_phi exactly equal to baseline .4189652872167109784) plus the 2
near-higher D41 RREFs (R_phi .41909293...), i.e. 51 seeds.

For every seed (fresh off-baseline plateau coverage; seeds not used in the
Phase-89 w1 local probes):
  * exhaustive single-column replacement (<= 9 x 343 = 3,087 candidates);
  * exhaustive single-entry edit (3 x 9 x 6 = 162 candidates);
  * exhaustive two-entry edit (C(27,2) x 36 = 12,636 candidates).
All candidates screened by exact 342-bit hitting masks, canonicalized RREF
(rank 3 required), and evaluated exactly by fast9.  Any float below
baseline-1e-12 is queued for Decimal160 re-evaluation.  Dedup is global
across seeds within each worker.
"""
from __future__ import annotations
import json
import multiprocessing as mp
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib90 as L

OUT = HERE.parent / "outputs"
N = 9
SEEDS_FILE = OUT / "02g_tie_seeds.json"
POSITIONS = [(i, j) for i in range(3) for j in range(9)]

_G = {}


def init_worker():
    import fast9 as F
    ev = L.Eval88()
    _G["ev"] = ev
    _G["hm"] = ev.hm
    _G["trans"] = L.transpose_masks(ev.hm)
    _G["seen"] = set()
    _G["base_float"] = ev.eval_K(L.K_ORDER)[0]["R_phi"]
    _G["base_dec"] = Decimal(L.BASELINE_RPHI_DECIMAL_STR)


def vec_digits(v):
    return [v % 7, (v // 7) % 7, (v // 49) % 7]


def set_col(K, j, v):
    dg = vec_digits(v)
    Rm = [list(r) for r in K]
    for i in range(3):
        Rm[i][j] = dg[i]
    return Rm


def scan_seed(item):
    ev = _G["ev"]; hm = _G["hm"]; trans = _G["trans"]; seen = _G["seen"]
    base_f = _G["base_float"]
    K = item["K"]
    base = ev.eval_K(K, check_hit=False)[0]
    res = {"sha16": item["sha16"], "relation": item["relation"],
           "D_base": base["D"], "float_Rphi_base": base["R_phi"],
           "K": K}
    cm = L.col_masks(hm, K)
    below = []
    best = {"R_phi": None}

    def consider(Rm, meta):
        nonlocal best
        key, piv = L.rref_key(Rm)
        if key is None:
            return "rank_fail"
        tag = "seen" if key in seen else "new"
        seen.add(key)
        rec, info = ev.eval_K(Rm, check_hit=False)
        if rec is None:
            return "feas_fail"
        if rec["R_phi"] < base_f - 1e-12:
            below.append({"meta": meta, "R_phi": rec["R_phi"], "D": rec["D"],
                          "K": [[int(x) for x in row] for row in rec["K"]]})
        if best["R_phi"] is None or rec["R_phi"] < best["R_phi"]:
            best = {"R_phi": rec["R_phi"], "D": rec["D"],
                    "K": [[int(x) for x in row] for row in rec["K"]],
                    "meta": meta}
        return "evaluated"

    # ---- exhaustive single-column replacement ----
    A = {"tested": 0, "hitting": 0, "rank_fail": 0, "evals": 0, "below": 0}
    for j in range(9):
        u = 0
        for k in range(9):
            if k != j:
                u |= cm[k]
        U = hm.ALL ^ u
        vlist = list(range(343)) if U == 0 else L.bits_to_list(L.allowed_bits(trans, U))
        for v in vlist:
            A["tested"] += 1
            Rm = set_col(K, j, v)
            st = consider(Rm, {"kind": "col", "j": j, "v": v})
            if st == "rank_fail":
                A["rank_fail"] += 1
            else:
                A["evals"] += 1
    res["single_col"] = A

    # ---- exhaustive single-entry edits ----
    B = {"tested": 0, "hitting": 0, "rank_fail": 0, "evals": 0, "below": 0}
    for i in range(3):
        for j in range(9):
            for d in range(1, 7):
                B["tested"] += 1
                K2 = [row[:] for row in K]
                K2[i][j] = (K2[i][j] + d) % 7
                union = 0
                for c in range(9):
                    vv = K2[0][c] + 7 * K2[1][c] + 49 * K2[2][c]
                    union |= hm.masks[vv]
                if union != hm.ALL:
                    continue
                B["hitting"] += 1
                st = consider(K2, {"kind": "entry", "i": i, "j": j, "d": d})
                if st == "rank_fail":
                    B["rank_fail"] += 1
                else:
                    B["evals"] += 1
    res["single_entry"] = B

    # ---- exhaustive two-entry edits ----
    codes = [K[0][j] + 7 * K[1][j] + 49 * K[2][j] for j in range(9)]
    # new packed code for changing entry (i,j) by additive d
    newcode = {}
    for (i, j) in POSITIONS:
        basec = codes[j]
        old = K[i][j]
        for d in range(1, 7):
            newcode[(i, j, d)] = basec + (((old + d) % 7) - old) * (7 ** i)
    # union excluding a column (or pair of columns)
    def union_excl(excl):
        u = 0
        for j in range(9):
            if j not in excl:
                u |= hm.masks[codes[j]]
        return u
    ucache = {}
    C = {"tested": 0, "hitting": 0, "rank_fail": 0, "evals": 0, "below": 0}
    for a in range(len(POSITIONS)):
        i1, j1 = POSITIONS[a]
        for b in range(a + 1, len(POSITIONS)):
            i2, j2 = POSITIONS[b]
            excl = (j1,) if j1 == j2 else (j1, j2) if j1 < j2 else (j2, j1)
            u0 = ucache.get(excl)
            if u0 is None:
                u0 = union_excl(excl)
                ucache[excl] = u0
            m1 = hm.masks
            for d1 in range(1, 7):
                c1 = newcode[(i1, j1, d1)]
                u1 = u0 | m1[c1]
                Rm1 = None
                for d2 in range(1, 7):
                    C["tested"] += 1
                    c2 = newcode[(i2, j2, d2)]
                    if (u1 | m1[c2]) != hm.ALL:
                        continue
                    C["hitting"] += 1
                    K2 = [row[:] for row in K]
                    K2[i1][j1] = (K2[i1][j1] + d1) % 7
                    K2[i2][j2] = (K2[i2][j2] + d2) % 7
                    st = consider(K2, {"kind": "two_entry", "a": [i1, j1, d1],
                                       "b": [i2, j2, d2]})
                    if st == "rank_fail":
                        C["rank_fail"] += 1
                    else:
                        C["evals"] += 1
    res["two_entry"] = C
    res["best"] = best
    res["below"] = below
    res["below_count"] = len(below)
    return res


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds-file", default=str(SEEDS_FILE))
    ap.add_argument("--out", default=str(OUT / "02g_tie_neighborhood.json"))
    ap.add_argument("--procs", type=int, default=4)
    args = ap.parse_args()
    t0 = time.time()
    seeds = json.loads(Path(args.seeds_file).read_text())
    outfile = Path(args.out)
    last = None
    # incremental checkpointing via imap_unordered
    ctx = mp.get_context("spawn")
    with ctx.Pool(processes=args.procs, initializer=init_worker) as pool:
        results = []
        for res in pool.imap_unordered(scan_seed, seeds):
            results.append(res)
            print("SEED", res["sha16"], res["relation"], "D", res["D_base"],
                  "single_col", res["single_col"], "single_entry", res["single_entry"],
                  "two_entry", res["two_entry"], "best", res["best"]["R_phi"],
                  "below", res["below_count"], flush=True)
            last = res
    results.sort(key=lambda r: r["sha16"])
    base_dec = Decimal(L.BASELINE_RPHI_DECIMAL_STR)
    base_f = _G.get("base_float", 0.4189652872167111)
    below_all = []
    for r in results:
        below_all.extend(r["below"])
    # Decimal audit of below candidates + global best few
    audited = []
    seenk = set()
    for rec in below_all:
        tk = tuple(map(tuple, rec["K"]))
        if tk in seenk:
            continue
        seenk.add(tk)
        ds = L.decimal_stats(rec["K"], prec=160)
        delta = ds["R_phi"] - base_dec
        audited.append({"meta": rec["meta"], "R_phi_float": rec["R_phi"],
                        "D": rec["D"], "R_phi_decimal": L.dec_to_str(ds["R_phi"]),
                        "delta_vs_baseline_decimal": L.dec_to_str(delta),
                        "strictly_lower": bool(delta < Decimal("-1e-60")),
                        "K": rec["K"]})
    # top distinct buckets from best-of-seed list
    bests = sorted([r["best"] for r in results if r["best"]["R_phi"] is not None],
                   key=lambda b: b["R_phi"])
    top_checks = []
    seenb = set(); seenBK = set()
    for b in bests:
        tk = tuple(map(tuple, b["K"]))
        if tk in seenBK:
            continue
        seenBK.add(tk)
        bucket = (b["D"], round(b["R_phi"], 13))
        if bucket in seenb:
            continue
        seenb.add(bucket)
        if len(top_checks) >= 12:
            break
        ds = L.decimal_stats(b["K"], prec=160)
        delta = ds["R_phi"] - base_dec
        top_checks.append({"meta": b["meta"], "R_phi_float": b["R_phi"],
                           "D": b["D"], "R_phi_decimal": L.dec_to_str(ds["R_phi"]),
                           "delta_vs_baseline_decimal": L.dec_to_str(delta),
                           "strictly_lower": bool(delta < Decimal("-1e-60")),
                           "K": b["K"]})
    agg = {
        "phase": 90, "worker": "c7-pod-e/p90-w1",
        "kind": "exhaustive_neighborhoods_all_phase89_ties_and_near_higher",
        "n_seeds": len(seeds), "n_exact_ties": sum(1 for s in seeds if s["relation"] == "exact_tie_baseline"),
        "baseline_decimal_R_phi": L.BASELINE_RPHI_DECIMAL_STR,
        "totals": {k: sum(r[k.split(".")[0]][k.split(".")[1]] if False else 0 for r in results)
                   for k in []},
        "per_seed": results,
        "float_below_candidates": len(below_all),
        "decimal_checks_below": audited,
        "top_best_decimal_checks": top_checks,
        "any_strict_decimal_lower": bool(any(c["strictly_lower"] for c in audited + top_checks)),
        "seconds": round(time.time() - t0, 2),
    }
    for sec in ("single_col", "single_entry", "two_entry"):
        agg["totals_" + sec] = {k: sum(r[sec][k] for r in results)
                                for k in ("tested", "hitting", "rank_fail", "evals", "below")}
    outfile.write_text(json.dumps(agg, indent=1))
    print("DONE tie_neighborhood seconds", agg["seconds"],
          "below", len(below_all), "strict_lower", agg["any_strict_decimal_lower"],
          flush=True)
    for sec in ("single_col", "single_entry", "two_entry"):
        print(sec, agg["totals_" + sec], flush=True)


if __name__ == "__main__":
    main()
