#!/usr/bin/env python3
"""Validate submission.json structure and artifact existence; print summary."""
import json
import os
import sys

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
for c in sub["claims"]:
    assert c["status"] in ["proved", "computer_assisted", "numerical", "conjecture", "refuted", "proved/numerical"], c["status"]
missing = []
for a in sub["artifacts"]:
    # artifact paths are relative to repo root; this agent dir is .../agents/c7-a-w4
    base = os.path.basename(a)
    p1 = os.path.join(ROOT, *a.split("c7-a-w4/")[-1].split("/"))
    if not os.path.exists(p1):
        missing.append(a)
print("objects:", len(sub["objects"]), "claims:", len(sub["claims"]),
      "artifacts:", len(sub["artifacts"]), "missing:", missing)
assert not missing, missing
assert os.path.exists(os.path.join(ROOT, "README.md"))
print("VALIDATION PASS")
