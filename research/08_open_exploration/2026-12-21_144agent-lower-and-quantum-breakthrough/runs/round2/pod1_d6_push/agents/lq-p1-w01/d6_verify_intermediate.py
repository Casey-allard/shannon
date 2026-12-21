#!/usr/bin/env python3
"""Re-verify the two intermediate M=1120 descent sets with both exact methods."""
import json
from pathlib import Path
from d6_stats import verify_two_methods

HERE = Path(__file__).resolve().parent
out = {}
for name in ("intermediate_r2_descent_L_M1120.txt", "intermediate_r2_descent_B_M1120.txt"):
    pts = []
    for raw in (HERE / name).read_text().splitlines():
        line = raw.strip()
        if line and not line.startswith("#"):
            pts.append(tuple(int(v) for v in line.split()))
    out[name] = verify_two_methods(pts)
print(json.dumps(out, indent=1))
(HERE / "output_d6_verify_intermediate.json").write_text(json.dumps(out, indent=1) + "\n")
