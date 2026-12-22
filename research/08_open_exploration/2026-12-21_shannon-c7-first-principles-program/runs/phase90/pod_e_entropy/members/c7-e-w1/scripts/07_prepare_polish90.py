#!/usr/bin/env python3
"""Phase 90 w1: collect distinct top archive RREFs from all 8 deep workers
(final 03_w*.json, falling back to state files) and the local/constructive
top archives; write 07_polish_seeds.json for exhaustive neighborhood polish
(single-col + single-entry + two-entry per seed, dedup global per worker)."""
from __future__ import annotations
import glob
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib90 as L

OUT = HERE.parent / "outputs"


def main():
    cands = {}
    sources = {}
    for pat in ("03_w*.json",):
        for fp in sorted(glob.glob(str(OUT / pat))):
            if fp.endswith("_state.json") or fp.endswith("_final_snapshot.json"):
                continue
            d = json.load(open(fp))
            tag = d.get("tag", Path(fp).stem)
            recs = list(d.get("archive_top", []))
            if d.get("best"):
                recs.append(d["best"])
            n = 0
            for rec in recs:
                key, piv = L.rref_key(rec["K"])
                if key is None:
                    continue
                n += 1
                tup = tuple(tuple(int(x) for x in r) for r in key)
                if tup not in cands:
                    cands[tup] = {"K": [list(r) for r in key],
                                  "float_Rphi": rec.get("R_phi"),
                                  "D": rec.get("D"),
                                  "source": tag, "relation": "phase90_archive_top"}
            sources[tag] = n
    # phase89 full inventory lowest (for completeness) is handled in 02h
    items = []
    for tup, c in cands.items():
        import hashlib
        h = hashlib.sha256(str(tup).encode()).hexdigest()[:16]
        c2 = dict(c); c2["sha16"] = h
        items.append(c2)
    items.sort(key=lambda x: x["float_Rphi"] if x["float_Rphi"] is not None else 9e9)
    # take top 70 distinct by float R_phi
    sel = items[:70]
    (OUT / "07_polish_seeds.json").write_text(json.dumps(sel, indent=1))
    print("distinct_archive_keys", len(items), "selected", len(sel),
          "sources", sources, flush=True)
    print("selected_min", [(s["sha16"], s["float_Rphi"], s["D"]) for s in sel[:10]],
          flush=True)


if __name__ == "__main__":
    main()
