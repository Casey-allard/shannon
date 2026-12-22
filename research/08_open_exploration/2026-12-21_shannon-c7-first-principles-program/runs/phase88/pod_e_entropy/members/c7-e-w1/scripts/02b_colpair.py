#!/usr/bin/env python3
"""Phase 88 w1: exhaustive two-column replacements of NEW n9 record K4d73 D41.

For every column pair j<k and every (v,w) in F7^3 x F7^3 whose masks cover
the words uncovered by the other 7 baseline columns, build K' and evaluate
exactly (rank checked inside rref_key; hitting guaranteed by construction).
Total candidate pairs across all 36 column pairs: 107,936 + 343^2 for any
pair with rem==0 (none at baseline).  Shardable across processes.
"""
from __future__ import annotations
import argparse
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib88 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def vec_digits(v):
    return [v % 7, (v // 7) % 7, (v // 49) % 7]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--nshards", type=int, default=1)
    ap.add_argument("--tag", default="all")
    args = ap.parse_args()
    t0 = time.time()
    ev = L.Eval88()
    K = L.K9
    base = ev.eval_K(K)[0]
    base_f = base["R_phi"]
    hm = ev.hm
    ALL = hm.ALL
    trans = L.transpose_masks(hm)
    cm = L.col_masks(hm, K)
    pairs = [(j, k) for j in range(9) for k in range(j + 1, 9)]
    pairs = [p for i, p in enumerate(pairs) if i % args.nshards == args.shard]
    out_path = OUT / f"02b_colpair_{args.tag}.json"
    top = []
    below = []
    per_pair = {}
    cnt = {"proposals": 0, "feasible": 0, "cache_hit": 0, "evals": 0,
           "rank_fail": 0, "below_float": 0}
    D_hist = {}

    def save(complete=False):
        top.sort(key=lambda x: x[0])
        data = {
            "phase": 88, "worker": "c7-pod-e/p88-w1", "kind": "new_best_colpair_exhaustive",
            "shard": args.shard, "nshards": args.nshards, "tag": args.tag,
            "complete": complete,
            "elapsed": round(time.time() - t0, 2),
            "pairs": [[j, k] for j, k in pairs],
            "per_pair": per_pair,
            "counts": cnt,
            "D_histogram": D_hist,
            "top": [{"R_phi": rf, "D": rec["D"],
                     "K": [[int(x) for x in row] for row in rec["K"]],
                     "meta": meta} for rf, key, rec, meta in top[:80]],
            "below": [{"R_phi": rec["R_phi"], "D": rec["D"],
                       "K": [[int(x) for x in row] for row in rec["K"]],
                       "meta": meta} for rec, meta in below[:500]],
            "baseline_float": base_f,
            "baseline_D": base["D"],
            "baseline_decimal_R_phi": L.BASELINE_RPHI_DECIMAL_STR,
        }
        tmp = out_path.with_suffix(".tmp")
        tmp.write_text(json.dumps(data, indent=1))
        tmp.replace(out_path)

    print("START shard", args.shard, "/", args.nshards, "pairs", pairs, flush=True)
    for j, k in pairs:
        tp = time.time()
        u = 0
        for m in range(9):
            if m != j and m != k:
                u |= cm[m]
        U0 = ALL ^ u
        pp = {"uncovered": U0.bit_count(), "candidates": 0, "feasible": 0}
        for v in range(343):
            rem = U0 & ~hm.masks[v]
            if rem:
                allowed = L.allowed_bits(trans, rem)
                if allowed == 0:
                    continue
                wlist = L.bits_to_list(allowed)
            else:
                wlist = range(343)
            digv = vec_digits(v)
            for w in wlist:
                K2 = [row[:] for row in K]
                for i in range(3):
                    K2[i][j] = digv[i]
                    K2[i][k] = (w // (7 ** i)) % 7
                cnt["proposals"] += 1
                pp["candidates"] += 1
                rec, info = ev.eval_K(K2, check_hit=False)
                if rec is None:
                    cnt["rank_fail"] += 1
                    continue
                cnt["feasible"] += 1
                pp["feasible"] += 1
                if info.get("cached"):
                    cnt["cache_hit"] += 1
                else:
                    cnt["evals"] += 1
                D_hist[str(rec["D"])] = D_hist.get(str(rec["D"]), 0) + 1
                meta = {"pair": [j, k], "v": v, "w": w}
                if rec["R_phi"] < base_f - 1e-12:
                    cnt["below_float"] += 1
                    below.append((rec, meta))
                key = rec["K"]
                if len(top) < 120 or rec["R_phi"] < top[-1][0]:
                    top.append((rec["R_phi"], key, rec, meta))
                    top.sort(key=lambda x: x[0])
                    del top[120:]
        per_pair[f"{j},{k}"] = {**pp, "seconds": round(time.time() - tp, 2)}
        print("PAIR", j, k, per_pair[f"{j},{k}"], "tot", cnt, "sec",
              round(time.time() - t0, 1), flush=True)
        save(False)
    save(True)
    print("DONE shard", args.shard, cnt, "best",
          min((x[0] for x in top), default=None), "below", len(below),
          "sec", round(time.time() - t0, 2), flush=True)


if __name__ == '__main__':
    main()
