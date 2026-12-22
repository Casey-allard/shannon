#!/usr/bin/env python3
r"""02e_summarize_presweep.py -- build outputs/02b_presweep.json from the
presweep log + queue even when the sweep was stopped early (e.g. after the
exhaustive single-entry phase).  If the full JSON already exists it is kept.
"""
from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))


def main():
    full = OUT / "02b_presweep.json"
    if full.exists():
        d = json.load(open(full))
        if d.get("counts", {}).get("shear_tested", 0) > 0:
            print("full presweep JSON already present; keeping")
            return 0
    log = (OUT / "logs" / "presweep.log").read_text() if (OUT / "logs" / "presweep.log").exists() else ""
    counts = {"single_tested": 0, "single_hit": 0,
              "shear_tested": 0, "shear_hit": 0,
              "scale_tested": 0, "scale_hit": 0}
    last = {}
    for m in re.finditer(r"\[presweep\] (single|shear) row (\d+) done tested=(\d+) hit=(\d+)", log):
        kind, row, tested, hit = m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4))
        counts[kind + "_tested"] = tested
        counts[kind + "_hit"] = hit
        last[kind] = row
    for m in re.finditer(r"\[presweep\] shear col (\d+) done tested=(\d+) hit=(\d+)", log):
        counts["shear_tested"] = int(m.group(2))
        counts["shear_hit"] = int(m.group(3))
        last["shear"] = int(m.group(1))
    rows = []
    q = OUT / "queue" / "presweep.jsonl"
    if q.exists():
        for line in open(q):
            try:
                r = json.loads(line)
                if "K" in r:
                    rows.append(r)
            except Exception:
                pass
    rows.sort(key=lambda r: r["R_phi"])
    best = rows[0] if rows else None
    # dedupe top records by K
    seen = set()
    top = []
    for r in rows:
        k = tuple(map(tuple, r["K"]))
        if k in seen:
            continue
        seen.add(k)
        top.append(r)
        if len(top) >= 30:
            break
    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"),
           "partial": True,
           "note": "single-entry sweep rows completed as logged; shear/scale sweeps "
                   "were not completed (stopped to deliver promptly; shears are also "
                   "covered as proposals by colsa/anneal workers).",
           "single_rows_completed": last.get("single", -1),
           "shear_cols_completed": last.get("shear", -1),
           "counts": counts,
           "feasible_evals_from_queue": len(rows),
           "best": best,
           "archive_top": top,
           "all_pass_no_improvement": bool(best is None or
                                           best["R_phi"] >= 0.9677050396321487 - 1e-15)}
    (OUT / "02b_presweep.json").write_text(json.dumps(out, indent=1))
    print("summarized presweep", counts, "queue rows", len(rows),
          "best", None if best is None else best["R_phi"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
