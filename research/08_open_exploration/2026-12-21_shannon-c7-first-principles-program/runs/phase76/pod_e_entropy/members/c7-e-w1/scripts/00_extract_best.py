#!/usr/bin/env python3
"""00_extract_best.py -- fast collection of the best stored candidate from
outputs/queue/*.jsonl and outputs/states/state_*.json (no exact re-eval;
finalize re-evaluates exactly).  Writes --out JSON with best record + top 10."""
from __future__ import annotations
import argparse
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import n21_lib as L  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(OUT / "wave_best_candidate.json"))
    ap.add_argument("--exclude-baseline", action="store_true")
    args = ap.parse_args()
    recs = {}
    for p in sorted((OUT / "queue").glob("*.jsonl")):
        try:
            for line in open(p):
                try:
                    r = json.loads(line)
                except Exception:
                    continue
                if not isinstance(r, dict) or "K" not in r:
                    continue
                k = tuple(tuple(int(x) for x in row) for row in r["K"])
                v = float(r.get("R_phi", 1e9))
                if k not in recs or v < recs[k]["R_phi"]:
                    recs[k] = r
        except Exception:
            pass
    for p in sorted((OUT / "states").glob("state_*.json")):
        try:
            st = json.load(open(p))
        except Exception:
            continue
        cands = []
        if st.get("best"):
            cands.append(st["best"])
        cands += st.get("archive") or []
        for r in cands:
            if not isinstance(r, dict) or "K" not in r:
                continue
            k = tuple(tuple(int(x) for x in row) for row in r["K"])
            v = float(r.get("R_phi", 1e9))
            if k not in recs or v < recs[k]["R_phi"]:
                recs[k] = r
    items = sorted(recs.values(), key=lambda r: float(r["R_phi"]))
    best = items[0]
    payload = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"),
               "n_distinct": len(items), "best": best,
               "top10": items[:10]}
    L.save_json(Path(args.out), payload)
    print(f"best R_phi={best['R_phi']!r} R2={best.get('R2')!r} "
          f"D={best.get('D')} pivots={best.get('pivots')} "
          f"n_distinct={len(items)} -> {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
