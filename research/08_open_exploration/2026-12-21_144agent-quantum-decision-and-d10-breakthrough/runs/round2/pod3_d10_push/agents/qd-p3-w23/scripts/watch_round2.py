#!/usr/bin/env python3
"""watch_round2.py -- incremental background watcher for new Round-2 Pod-3
discrete_z7 candidates.  For every newly appearing candidate point set:
  * exact boxsum zero-conflict check (my checker)
  * record result in outputs/watch_new_candidates.jsonl
  * if M > round-1 best 134753 (or baseline-beating) write outputs/ALERT_*.json
Runs until outputs/watch.stop exists or --max-seconds elapses.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import z7_exact as zx  # noqa: E402

MY = HERE.parent
R2_AGENTS = MY.parent
OUT = MY / "outputs"
OUT.mkdir(exist_ok=True)
ROUND1_BEST = 134753
TARGET = 135093


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-seconds", type=float, default=7200.0)
    ap.add_argument("--interval", type=float, default=20.0)
    args = ap.parse_args()
    seen = {}
    verified = {}
    t0 = time.time()
    logp = OUT / "watch_new_candidates.jsonl"
    alertp = OUT / "ALERT_candidates_above_134753.json"
    alerts = []
    if alertp.exists():
        try:
            alerts = json.loads(alertp.read_text())
        except Exception:
            alerts = []
    while time.time() - t0 < args.max_seconds:
        if (OUT / "watch.stop").exists():
            break
        targets = sorted(R2_AGENTS.glob("qd-p3-w*")) + sorted(R2_AGENTS.glob("qd-pod3"))
        for ag in targets:
            if ag.name == "qd-p3-w23":
                continue
            for p in sorted(ag.rglob("*.json")):
                try:
                    st = p.stat()
                except OSError:
                    continue
                key = (str(p), st.st_mtime_ns, st.st_size)
                if key in seen:
                    continue
                seen[key] = True
                try:
                    obj = json.loads(p.read_bytes().decode("utf-8"))
                except Exception:
                    continue
                if not (isinstance(obj, dict) and obj.get("kind") == "discrete_z7"):
                    continue
                d = obj.get("d"); pts = obj.get("points")
                if not isinstance(d, int) or not isinstance(pts, list) or not pts:
                    continue
                try:
                    canon = zx.canonical_sha256(pts, d)
                except Exception:
                    continue
                if canon in verified:
                    continue
                t1 = time.time()
                conf, pair = zx.conflict_boxsum(pts, d)
                M = len(pts)
                rec = {"ts": time.strftime("%Y-%m-%dT%H:%M:%S"), "agent": ag.name,
                       "path": str(p.relative_to(R2_AGENTS)), "d": d, "M": M,
                       "raw_sha256": zx.sha256_file(p), "canonical_points_sha256": canon,
                       "boxsum_conflict": bool(conf), "pair": list(pair) if pair else None,
                       "valid_boxsum": not conf, "seconds": round(time.time() - t1, 2),
                       "exceeds_134753": M > ROUND1_BEST,
                       "beats_baseline": zx.compare_baseline(M, d)["beats_certified_baseline"]}
                verified[canon] = rec
                with logp.open("a") as fh:
                    fh.write(json.dumps(rec) + "\n")
                print(json.dumps(rec), flush=True)
                if M > ROUND1_BEST:
                    alerts.append(rec)
                    alertp.write_text(json.dumps(alerts, indent=1))
        time.sleep(args.interval)
    print("watcher exiting", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
