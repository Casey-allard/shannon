#!/usr/bin/env python3
"""Phase 85 w1: exhaustive single-column replacement sweep on n15 D563 baseline.

For each of the 15 columns j, every nonzero column vector v in F7^5 is tested
(as a replacement for column j) with the exact 16806-bit hitting masks.  Every
rank-5 hitting replacement subspace is evaluated exactly (MITM signed kernel D
+ trie DP R_phi etc); duplicates are cached.  Fresh `R_phi <= baseline or <=0`
claims are checked with Decimal against the exact baseline decimal.
"""
from __future__ import annotations
import argparse
import json
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n15_lib85 as L
import fast15 as F

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def vec_digits(v):
    out = []
    for _ in range(5):
        out.append(v % 7)
        v //= 7
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="base")
    ap.add_argument("--cols", default="")
    args = ap.parse_args()
    cols = [int(x) for x in args.cols.split(",")] if args.cols else list(range(15))
    t0 = time.time()
    ev = L.Eval85()
    K = L.K15
    key, piv = L.rref_key(K)
    base_rec = ev.eval_K(K)[0]
    base_dec = Decimal(L.BASELINE_RPHI_DECIMAL_STR)
    # column masks
    cm = L.col_masks(ev.hm, K)
    ALL = ev.hm.ALL
    recs = []
    per_col = {}
    best = base_rec
    best_dec = base_dec
    state_path = OUT / f"02_colrepl_{args.tag}_state.json"
    print("BASE", base_rec["R_phi"], "D", base_rec["D"], "cols", cols, flush=True)
    for j in cols:
        tc = time.time()
        u = 0
        for k in range(15):
            if k != j:
                u |= cm[k]
        U = ALL ^ u
        unc = U.bit_count()
        tested = 0
        feasible = 0
        improved = 0
        bestj = None
        for v in range(1, 7 ** 5):
            if (ev.hm.masks[v] & U) != U:
                continue
            tested += 1
            K2 = [row[:] for row in K]
            digs = vec_digits(v)
            for i in range(5):
                K2[i][j] = digs[i]
            rec, info = ev.eval_K(K2)
            if rec is None:
                continue
            feasible += 1
            if rec["R_phi"] < base_rec["R_phi"] - 1e-12:
                improved += 1
                # exact-Decimal gate on promising values
                ds = L.decimal_stats(rec["K"])
                if bestj is None or ds["R_phi"] < bestj["dec_R_phi"]:
                    bestj = {"rec": rec, "dec_R_phi": ds["R_phi"],
                             "decimal": L.dec_to_str(ds["R_phi"]),
                             "col": j, "v": v,
                             "float_diff": rec["R_phi"] - base_rec["R_phi"]}
                if ds["R_phi"] < best_dec:
                    best_dec = ds["R_phi"]
                    best = dict(rec)
                    best["decimal_R_phi"] = L.dec_to_str(ds["R_phi"])
            recs.append((rec["R_phi"], rec["D"], rec["K"], j, v,
                         rec["R2"], rec["R_J"]))
        # keep top candidates globally (sort at end)
        recs.sort(key=lambda x: x[0])
        recs = recs[:300]
        per_col[str(j)] = {
            "uncovered_before_replacement": int(unc),
            "mask_covering_vectors": int(tested),
            "exact_feasible_rank5_hitting": int(feasible),
            "float_below_baseline_by_1e-12": int(improved),
            "best_float_Rphi_this_col": (bestj["rec"]["R_phi"] if bestj else None),
            "best_decimal_this_col": (bestj["decimal"] if bestj else None),
            "seconds": round(time.time() - tc, 2),
        }
        print("COL", j, per_col[str(j)], flush=True)
        state = {
            "tag": args.tag, "phase": "colrepl", "K_baseline": L.K15,
            "baseline": L.sanitize(base_rec),
            "counts": dict(ev.counts), "eval_seconds": ev.eval_seconds,
            "per_col": per_col,
            "best_float_Rphi": best["R_phi"], "best_D": best["D"],
            "best_K": L.sanitize(best)["K"],
            "best_decimal_R_phi": (best.get("decimal_R_phi") or
                                   L.BASELINE_RPHI_DECIMAL_STR),
            "strict_decimal_improvement": bool(best_dec < base_dec),
            "top": [
                {"R_phi": r[0], "D": r[1], "K": [list(row) for row in r[2]],
                 "col": r[3], "v": r[4], "R2": r[5], "R_J": r[6]}
                for r in recs[:60]
            ],
            "seconds": round(time.time() - t0, 2),
        }
        tmp = state_path.with_suffix(".tmp")
        tmp.write_text(json.dumps(state, indent=1))
        tmp.replace(state_path)
    print("DONE tag", args.tag, "seconds", round(time.time() - t0, 2),
          "counts", ev.counts, "best_float", min([base_rec["R_phi"]] + [r[0] for r in recs]),
          "strict_decimal_improvement", bool(best_dec < base_dec), flush=True)


if __name__ == "__main__":
    main()
