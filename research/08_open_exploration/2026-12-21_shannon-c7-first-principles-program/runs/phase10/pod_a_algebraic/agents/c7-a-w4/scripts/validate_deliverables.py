#!/usr/bin/env python3
import json, os
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
with open(ROOT / "submission.json") as fh:
    sub = json.load(fh)
assert sub["agent"] == "c7-a-w4"
allowed = {"proved", "computer_assisted", "numerical", "conjecture", "refuted"}
for c in sub["claims"]:
    assert c["status"] in allowed, c["status"]
missing = []
for a in sub["artifacts"]:
    tail = a.split("c7-a-w4/")[-1]
    if not (ROOT / tail).exists():
        missing.append(a)
print("claims", len(sub["claims"]), "artifacts", len(sub["artifacts"]), "missing", missing)
assert not missing
assert (ROOT / "README.md").exists()
d = json.load(open(ROOT / "outputs/phase10_search.json"))
print("search configs", len(d["configs"]), "any_violation", d["any_violation"])
assert d["any_violation"] is False
print("VALIDATION PASS")
