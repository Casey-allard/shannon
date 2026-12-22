#!/usr/bin/env python3
"""Phase 89 w1 fast float order-DP scan over all archived candidates.

Scans (a) archive_top of every Phase-89 worker state file under outputs/
(03_*_state.json), (b) the top_archive of the exhaustive/constructive local
probes (02_local.json), and (c) each worker's best record.  For every distinct
RREF key it computes the exact float order-DP minimum over all 9! coordinate
orders (see order_util89.py).  Any value below BEST - 1e-9 is reported for
full high-precision validation.
"""
from __future__ import annotations
import glob
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib89 as L
import order_util89 as OU

OUT = HERE.parent / "outputs"
BEST = 0.418965287216710978404973951786552


def scan_records(recs, seen, label):
    vals = []
    for rec in recs:
        key, piv = L.rref_key(rec["K"])
        if key is None or key in seen:
            continue
        seen.add(key)
        od = OU.order_dp_float(key)
        if od is None:
            continue
        vals.append({"R_phi": rec.get("R_phi"),
                     "D": rec.get("D") or od["D"],
                     "order_min_float": od["min_float"],
                     "optimal_order": od["optimal_order"],
                     "identity_float": od["identity_float"],
                     "K": [[int(x) for x in r] for r in key]})
    vals.sort(key=lambda r: r["order_min_float"])
    return vals


def main():
    t0 = time.time()
    seen = set()
    per_source = {}
    hits = []
    total = 0
    for sp in sorted(glob.glob(str(OUT / "03_*_state.json"))):
        tag = Path(sp).name[len("03_"):-len("_state.json")]
        d = json.load(open(sp))
        recs = list(d.get("archive_top", []))
        best = d.get("best")
        if best and "K" in best:
            recs.append(best)
        vals = scan_records(recs, seen, tag)
        total += len(vals)
        for v in vals:
            if v["order_min_float"] < BEST - 1e-9:
                hits.append({"source": tag, **v})
        per_source[tag] = {
            "n_scanned_new_keys": len(vals),
            "best_state_order_min_float": (OU.order_dp_float(best["K"])["min_float"]
                                           if best and "K" in best else None),
            "archive_min_order_float": vals[0]["order_min_float"] if vals else None,
            "top5_by_order_min": vals[:5],
            "hits_below_best_minus_1e-9": sum(
                1 for v in vals if v["order_min_float"] < BEST - 1e-9),
        }
        print(tag, "scanned", len(vals), "archive min order",
              per_source[tag]["archive_min_order_float"],
              "best state order min", per_source[tag]["best_state_order_min_float"],
              flush=True)
    # local probes top archive
    lp = OUT / "02_local.json"
    if lp.exists():
        d = json.load(open(lp))
        recs = d.get("top_archive", [])
        vals = scan_records(recs, seen, "local02")
        total += len(vals)
        for v in vals:
            if v["order_min_float"] < BEST - 1e-9:
                hits.append({"source": "local02", **v})
        per_source["local02_top200"] = {
            "n_scanned_new_keys": len(vals),
            "archive_min_order_float": vals[0]["order_min_float"] if vals else None,
            "top5_by_order_min": vals[:5],
            "hits_below_best_minus_1e-9": sum(
                1 for v in vals if v["order_min_float"] < BEST - 1e-9),
        }
        print("local02", "scanned", len(vals), "archive min order",
              per_source["local02_top200"]["archive_min_order_float"], flush=True)
    out = {
        "phase": 89, "worker": "c7-pod-e/p89-w1",
        "kind": "archive_order_dp_float_scan",
        "best_known_R_phi": BEST,
        "total_new_keys_scanned": total,
        "found_lower_than_best_minus_1e-9": hits,
        "any_lower": bool(hits),
        "per_source": per_source,
        "seconds": round(time.time() - t0, 2),
    }
    (OUT / "08_archive_order_scan.json").write_text(json.dumps(out, indent=1))
    print("DONE scanned", total, "lower", len(hits), "sec", out["seconds"], flush=True)


if __name__ == "__main__":
    main()
