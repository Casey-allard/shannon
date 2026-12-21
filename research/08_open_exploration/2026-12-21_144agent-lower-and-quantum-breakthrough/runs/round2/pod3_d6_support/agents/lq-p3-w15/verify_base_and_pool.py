#!/usr/bin/env python3
"""Verify the M=1120 base with both exact methods and box-verify every pool entry."""
import hashlib
import json
import os
import time

import numpy as np

import d6_lib as L

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, "..", "..", "common", "base", "witness_d6_M1120.json")
POOL = os.path.join(HERE, "pool_quick", "pool_seed11.jsonl")


def main():
    t0 = time.time()
    L.load_box_table()
    w, idx = L.load_witness(BASE)
    pts = w["points"]
    with open(BASE, "rb") as f:
        file_sha = hashlib.sha256(f.read()).hexdigest()
    ver = L.verify_two(idx.tolist())
    rec = {
        "base": {
            "path": os.path.relpath(BASE, HERE),
            "M": len(pts), "file_sha256": file_sha,
            "canonical_sha256": L.sha256_points(pts),
            "box_ok": ver["box"]["ok"], "direct_ok": ver["direct"]["ok"],
            "two_method_ok": ver["ok"],
            "direct_pairs_checked": ver["direct"]["pairs_checked"],
            "box_checked_points": ver["box"]["checked_points"],
        },
        "pool": {},
        "elapsed_start": 0.0,
    }
    pool_results = []
    with open(POOL, "r", encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            if r.get("kind") == "meta":
                continue
            M = r["M"]
            ids = [int(x) for x in r["indices"]]
            b = L.verify_box_method(ids)
            pool_results.append({"M": M, "source": r.get("source"),
                                 "box_ok": b["ok"], "k": r.get("k")})
    Ms = [x["M"] for x in pool_results]
    rec["pool"] = {
        "num_entries": len(pool_results),
        "M_values": sorted(Ms),
        "min_M": min(Ms), "max_M": max(Ms),
        "all_box_ok": all(x["box_ok"] for x in pool_results),
        "num_bad": sum(1 for x in pool_results if not x["box_ok"]),
        "entries": pool_results,
    }
    rec["elapsed_seconds"] = round(time.time() - t0, 2)
    with open(os.path.join(HERE, "verification_results.json"), "w", encoding="utf-8") as f:
        json.dump(rec, f, indent=2)
    print(json.dumps({"base": rec["base"],
                      "pool": {k: rec["pool"][k] for k in [
                          "num_entries", "M_values", "min_M", "max_M",
                          "all_box_ok", "num_bad"]},
                      "elapsed_seconds": rec["elapsed_seconds"]}, indent=2))


if __name__ == "__main__":
    main()
