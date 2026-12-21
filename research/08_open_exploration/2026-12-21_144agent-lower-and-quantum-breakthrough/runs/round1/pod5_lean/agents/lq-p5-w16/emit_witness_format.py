#!/usr/bin/env python3
"""Emit per-witness WITNESS_FORMAT.md discrete_z7 JSON files and a SHA256SUMS manifest.
Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error emit_witness_format.py
"""
import hashlib
import json

METHODS = {
    "d1_M3": "explicit hand-written {0,2,4}",
    "d2_M7": "explicit linear code {(t, 2t mod 7) : t = 0..6}",
    "d2_M10": "randomized greedy independent-set search in C7 x C7 (explicit 10-set)",
    "d3_M33": "exact MILP (SciPy/HiGHS) max independent set in C7^3, sum x = 33 feasible (optimal)",
}
IDS = {"d1_M3": "pod5-w16-d1-M3-v1", "d2_M7": "pod5-w16-d2-M7-v1",
       "d2_M10": "pod5-w16-d2-M10-v1", "d3_M33": "pod5-w16-d3-M33-v1"}
with open("witnesses_raw.json") as f:
    data = json.load(f)
for key, rec in data.items():
    wf = {
        "witness_id": IDS[key],
        "kind": "discrete_z7",
        "d": rec["d"],
        "claimed_M": rec["M"],
        "points": rec["points"],
        "source": {"pod": "pod5_lean", "agent": "lq-p5-w16", "method": METHODS[key]},
        "notes": ("Kernel-certified in lq-p5-w16.lean (theorem p5Small_%s); "
                  "exactly verified zero-conflict by verify_witnesses.py (direct cyclic "
                  "coordinate method and big-integer bitmask method)." % key),
    }
    with open("witness_%s.json" % key, "w") as f:
        json.dump(wf, f, indent=1)
        f.write("\n")
names = ["lq-p5-w16.lean", "witnesses_raw.json",
         "witness_d1_M3.json", "witness_d2_M7.json", "witness_d2_M10.json", "witness_d3_M33.json"]
with open("SHA256SUMS", "w") as f:
    for name in names:
        with open(name, "rb") as g:
            h = hashlib.sha256(g.read()).hexdigest()
        f.write("%s  %s\n" % (h, name))
print("emitted 4 WITNESS_FORMAT json files and SHA256SUMS")
