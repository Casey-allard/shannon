#!/usr/bin/env python3
"""Union all timestamped p83-w5 peer poll snapshots into one cumulative pool."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"


def main():
    merged = {}
    files = sorted(OUT.glob("ptc_phase83_peer_poll_*.json"))
    files += [OUT / "ptc_phase83_peer_candidates.json"]
    used = []
    for p in files:
        if not p.exists():
            continue
        try:
            d = json.loads(p.read_text())
        except Exception:
            continue
        used.append(p.name)
        for e in d.get("matrices_sorted", []):
            sha = e["matrix_sha16_rref"]
            if sha not in merged:
                merged[sha] = json.loads(json.dumps(e))
            else:
                cur = merged[sha]
                for pv in e.get("provenance", []):
                    key = (pv["file"], pv["locator"])
                    if not any((q["file"], q["locator"]) == key for q in cur["provenance"]):
                        cur["provenance"].append(pv)
                for dd in e.get("reported_D_values", []):
                    if dd not in cur["reported_D_values"]:
                        cur["reported_D_values"].append(dd)
                rp = e.get("min_reported_R_phi")
                if rp is not None and (cur["min_reported_R_phi"] is None or rp < cur["min_reported_R_phi"]):
                    cur["min_reported_R_phi"] = rp
    items = sorted(merged.values(),
                   key=lambda e: (e["baseline_equivalent"],
                                  e["min_reported_R_phi"] if e["min_reported_R_phi"] is not None else 1e9,
                                  e["matrix_sha16_rref"]))
    out = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "auditor": "c7-pod-e/p83-w5",
        "phase": 83,
        "sources": used,
        "n_distinct_rref_matrices": len(items),
        "n_distinct_nonbaseline": sum(1 for e in items if not e["baseline_equivalent"]),
        "matrices_sorted": items,
    }
    (OUT / "ptc_phase83_peer_candidates_union.json").write_text(json.dumps(out, indent=1))
    print("union sources", used)
    print("distinct", len(items), "nonbaseline", out["n_distinct_nonbaseline"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
