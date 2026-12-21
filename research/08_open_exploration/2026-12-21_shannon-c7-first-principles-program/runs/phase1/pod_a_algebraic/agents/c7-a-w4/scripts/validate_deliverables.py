#!/usr/bin/env python3
"""Validate Phase 1 submission.json and artifacts; exit nonzero on problems."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
with open(os.path.join(ROOT, "submission.json")) as fh:
    sub = json.load(fh)
assert sub["agent"] == "c7-a-w4"
for k in ["agent", "role", "objects", "claims", "blockers", "artifacts", "verdict"]:
    assert k in sub, k
for o in sub["objects"]:
    for k in ["name", "definition", "laws", "calibration"]:
        assert k in o, (o.get("name"), k)
    for k in ["normalization", "monotonicity", "submultiplicativity"]:
        assert k in o["laws"], (o.get("name"), k)
allowed = {"proved", "computer_assisted", "numerical", "conjecture", "refuted"}
for c in sub["claims"]:
    assert c["status"] in allowed, c["status"]
missing = []
for a in sub["artifacts"]:
    tail = a.split("c7-a-w4/")[-1]
    p = os.path.join(ROOT, *tail.split("/"))
    if not os.path.exists(p):
        missing.append(a)
print("objects:", len(sub["objects"]), "claims:", len(sub["claims"]),
      "artifacts:", len(sub["artifacts"]), "missing:", missing)
assert not missing, missing
assert os.path.exists(os.path.join(ROOT, "README.md"))
print("VALIDATION PASS")
