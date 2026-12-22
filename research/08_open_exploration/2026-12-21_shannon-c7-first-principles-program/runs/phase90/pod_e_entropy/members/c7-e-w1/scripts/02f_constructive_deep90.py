#!/usr/bin/env python3
"""Phase 90 w1: fresh-seed constructive multi-column replacements around
K_ORDER for k = 3,4,5,6,7,8 columns replaced (rank-3 hitting enforced),
with Decimal160 audit of the top distinct buckets and any float-below.

Usage: 02f_constructive_deep90.py [--seconds-per-k 40] [--base-seed 907011]
Each k gets its own fresh seed and its own wall-clock budget so that the
whole probe is bounded; all accepted/hitting rank-3 candidates are evaluated
exactly by fast9 (direct 3^6 signed kernel D + trie DP), cache-shared.
"""
from __future__ import annotations
import argparse
import json
import random
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib90 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
getcontext().prec = 240
N = 9


def vec_digits(v):
    return [v % 7, (v // 7) % 7, (v // 49) % 7]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seconds-per-k", type=float, default=40.0)
    ap.add_argument("--base-seed", type=int, default=907011)
    ap.add_argument("--ks", default="3,4,5,6,7,8")
    args = ap.parse_args()
    ks = [int(x) for x in args.ks.split(",")]
    t0 = time.time()
    ev = L.Eval88()
    K = L.K_ORDER
    base = ev.eval_K(K)[0]
    base_dec = Decimal(L.BASELINE_RPHI_DECIMAL_STR)
    base_f = base["R_phi"]
    hm = ev.hm
    ALL = hm.ALL
    trans = L.transpose_masks(hm)
    cm = L.col_masks(hm, K)
    masks = hm.masks
    print("BASE", base_f, "D", base["D"], flush=True)
    multi = {}
    top = []
    below = []
    for idx, kk in enumerate(ks):
        seed = args.base_seed + idx
        rng = random.Random(seed)
        tm = time.time()
        deadline = tm + args.seconds_per_k
        stat = {"k": kk, "seed": seed, "seconds_budget": args.seconds_per_k,
                "seconds_used": 0.0, "attempts": 0, "constructed_hitting": 0,
                "rank_fail": 0, "evaluated": 0, "cache_hits": 0,
                "distinct_keys": 0, "D_histogram": {}, "below_count": 0,
                "best_float": None, "best_D": None, "best_K": None,
                "best_meta": None}
        dset = set()
        while time.time() < deadline:
            stat["attempts"] += 1
            cols = rng.sample(range(N), kk)
            U = ALL
            for m in range(N):
                if m not in cols:
                    U &= ~cm[m]
            Rm = [row[:] for row in K]
            ok = True
            for jj in range(kk - 1):
                if rng.random() < 0.55:
                    a = L.allowed_bits(trans, U)
                    if a:
                        v = L.pick_set_bit(a, rng)
                    else:
                        v = rng.randrange(343)
                else:
                    v = rng.randrange(343)
                dg = vec_digits(v)
                for i in range(3):
                    Rm[i][cols[jj]] = dg[i]
                U &= ~masks[v]
            if U == 0:
                v = rng.randrange(343)
            else:
                a = L.allowed_bits(trans, U)
                if a == 0:
                    ok = False
                else:
                    v = L.pick_set_bit(a, rng)
            if not ok:
                continue
            dg = vec_digits(v)
            for i in range(3):
                Rm[i][cols[-1]] = dg[i]
            stat["constructed_hitting"] += 1
            key, piv = L.rref_key(Rm)
            if key is None:
                stat["rank_fail"] += 1
                continue
            if key in ev.cache:
                stat["cache_hits"] += 1
            rec, info = ev.eval_K(Rm, check_hit=False)
            if rec is None:
                continue
            stat["evaluated"] += 1
            dset.add(key)
            Dk = str(rec["D"])
            stat["D_histogram"][Dk] = stat["D_histogram"].get(Dk, 0) + 1
            if rec["R_phi"] < base_f - 1e-12:
                stat["below_count"] += 1
                below.append((rec, {"kind": f"colmulti{kk}", "cols": cols,
                                    "seed": seed, "attempt": stat["attempts"]}))
            if stat["best_float"] is None or rec["R_phi"] < stat["best_float"]:
                stat["best_float"] = rec["R_phi"]
                stat["best_D"] = rec["D"]
                stat["best_K"] = [[int(x) for x in row] for row in rec["K"]]
                stat["best_meta"] = {"cols": cols, "attempt": stat["attempts"]}
            top.append((rec["R_phi"], rec["K"], rec, {"kind": f"colmulti{kk}",
                        "cols": cols, "seed": seed, "attempt": stat["attempts"]}))
        stat["seconds_used"] = round(time.time() - tm, 2)
        stat["distinct_keys"] = len(dset)
        multi[str(kk)] = stat
        print("MULTI", kk, {k: stat[k] for k in (
            "attempts", "constructed_hitting", "rank_fail", "evaluated",
            "cache_hits", "distinct_keys", "below_count", "best_float",
            "best_D", "seconds_used")}, flush=True)
    # Decimal audit
    top.sort(key=lambda x: x[0])
    checks = []
    seen = set(); seen_bucket = set()
    for rf, key, rec, meta in top:
        if key in seen:
            continue
        seen.add(key)
        bucket = (int(rec["D"]), round(rf, 12))
        if bucket in seen_bucket:
            continue
        seen_bucket.add(bucket)
        if len(checks) >= 30:
            break
        ds = L.decimal_stats(key, prec=160)
        delta = ds["R_phi"] - base_dec
        checks.append({"meta": meta, "R_phi_float": rf, "D": rec["D"],
                       "R_phi_decimal": L.dec_to_str(ds["R_phi"]),
                       "delta_vs_baseline_decimal": L.dec_to_str(delta),
                       "strictly_lower": bool(delta < Decimal("-1e-60")),
                       "K": [[int(x) for x in row] for row in key]})
    below_out = []
    seen_b = set()
    for rec, meta in below:
        if rec["K"] in seen_b:
            continue
        seen_b.add(rec["K"])
        ds = L.decimal_stats(rec["K"], prec=160)
        delta = ds["R_phi"] - base_dec
        below_out.append({"meta": meta, "R_phi_float": rec["R_phi"],
                          "D": rec["D"],
                          "R_phi_decimal": L.dec_to_str(ds["R_phi"]),
                          "delta_vs_baseline_decimal": L.dec_to_str(delta),
                          "strictly_lower": bool(delta < Decimal("-1e-60")),
                          "K": [[int(x) for x in row] for row in rec["K"]]})
    any_strict = any(c["strictly_lower"] for c in checks + below_out)
    out = {"phase": 90, "worker": "c7-pod-e/p90-w1",
           "kind": "constructive_multi_column_deep_k3_to_k8",
           "K_baseline": K, "baseline_float": base_f,
           "baseline_D": base["D"],
           "baseline_decimal_R_phi": L.BASELINE_RPHI_DECIMAL_STR,
           "sections": multi, "counts_total": dict(ev.counts),
           "eval_seconds_total": round(ev.eval_seconds, 2),
           "float_below_baseline_1e-12": len(below),
           "top_decimal_checks": checks,
           "below_float_decimal_checks": below_out,
           "any_strict_decimal_lower": bool(any_strict),
           "seconds": round(time.time() - t0, 2)}
    (OUT / "02f_constructive_deep.json").write_text(json.dumps(out, indent=1))
    print("DONE constructive_deep", out["seconds"], "s strict_lower", any_strict,
          flush=True)


if __name__ == "__main__":
    main()
