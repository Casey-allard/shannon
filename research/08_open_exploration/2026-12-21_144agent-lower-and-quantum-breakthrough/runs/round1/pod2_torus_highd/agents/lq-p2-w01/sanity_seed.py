#!/usr/bin/env python3
"""Sanity: map d5 M=367 discrete seed via x -> x/2 into (R/(7/2)Z)^5 and
verify exact cyclic L_inf min separation >= 1 with the shared Pod-2 tool."""
import json, sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]  # .../2026-12-21_144agent-lower-and-quantum-breakthrough
sys.path.insert(0, str(CAMP / "runs/round1/pod2_torus_highd/tools"))
from pod2_exact import verify_torus, check_bound, sha256_file  # noqa: E402

seeds = CAMP / "seeds"
pts = []
with open(seeds / "d5_M367.txt") as f:
    for line in f:
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        vals = [int(t) for t in s.replace(",", " ").split()]
        assert len(vals) == 5, s
        pts.append(vals)
assert len(pts) == 367, len(pts)
mapped = [[str(Fraction(x, 2)) for x in row] for row in pts]
res = verify_torus(mapped, 5)
out = {"n": len(mapped), "verify_torus": res, "bound": check_bound(len(mapped), 5),
       "seed_sha256": sha256_file(seeds / "d5_M367.txt")}
(HERE / "sanity_seed_result.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out, indent=1))
