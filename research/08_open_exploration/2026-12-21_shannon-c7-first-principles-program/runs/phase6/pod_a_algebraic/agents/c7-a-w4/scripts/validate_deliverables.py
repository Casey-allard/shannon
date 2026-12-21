#!/usr/bin/env python3
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
with open(os.path.join(ROOT, "submission.json")) as fh:
    sub = json.load(fh)
assert sub["agent"] == "c7-a-w4"
allowed = {"proved", "computer_assisted", "numerical", "conjecture", "refuted"}
for c in sub["claims"]:
    assert c["status"] in allowed, c["status"]
missing = [a for a in sub["artifacts"]
           if not os.path.exists(os.path.join(ROOT, *a.split("c7-a-w4/")[-1].split("/")))]
print("claims", len(sub["claims"]), "missing", missing)
assert not missing
assert os.path.exists(os.path.join(ROOT, "README.md"))
print("VALIDATION PASS")
