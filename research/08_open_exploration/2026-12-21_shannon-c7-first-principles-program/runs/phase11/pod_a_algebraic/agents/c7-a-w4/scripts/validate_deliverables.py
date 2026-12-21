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
missing = [a for a in sub["artifacts"] if not (ROOT / a.split("c7-a-w4/")[-1]).exists()]
print("claims", len(sub["claims"]), "artifacts", len(sub["artifacts"]), "missing", missing)
assert not missing and (ROOT / "README.md").exists()
with open(ROOT / "outputs/phase11_summary.json") as fh:
    d = json.load(fh)
print("rows", len(d["rows"]), "s=.56 gap K1", d["rows"][0]["gap_candidate_minus_K1"])
print("VALIDATION PASS")
