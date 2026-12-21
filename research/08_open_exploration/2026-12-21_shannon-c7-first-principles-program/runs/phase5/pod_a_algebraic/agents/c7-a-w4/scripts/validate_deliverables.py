#!/usr/bin/env python3
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
with open(os.path.join(ROOT, "submission.json")) as fh:
    sub = json.load(fh)
assert sub["agent"] == "c7-a-w4"
for k in ["agent", "role", "objects", "claims", "blockers", "artifacts", "verdict"]:
    assert k in sub, k
allowed = {"proved", "computer_assisted", "numerical", "conjecture", "refuted"}
for c in sub["claims"]:
    assert c["status"] in allowed, c["status"]
missing = []
for a in sub["artifacts"]:
    tail = a.split("c7-a-w4/")[-1]
    if not os.path.exists(os.path.join(ROOT, *tail.split("/"))):
        missing.append(a)
print("objects", len(sub["objects"]), "claims", len(sub["claims"]), "missing", missing)
assert not missing
assert os.path.exists(os.path.join(ROOT, "README.md"))
print("VALIDATION PASS")
