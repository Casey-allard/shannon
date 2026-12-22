#!/usr/bin/env python3
r"""c7-e-w5 Phase-69 light peer poller.

Reads (does not modify) w1/w2 output JSONs and appends one compact snapshot
line per poll to outputs/peer_watch.log. No matrix evaluation here; this is
only for tracking the latest claimed best / progress metadata between full
`02_scan_peers.py` audits.

Usage: python3 -B -W error 05_watch_peers.py [--interval 15] [--duration 60]
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
W1 = MEMBER.parent / "c7-e-w1" / "outputs"
W2 = MEMBER.parent / "c7-e-w2" / "outputs"
LOG = OUT / "peer_watch.log"


def load(path):
    try:
        return json.loads(path.read_text())
    except Exception:
        return None


def snapshot():
    ts = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    parts = [ts]
    # w1 n15 checkpoints/results
    w1_best = None
    w1_files = sorted(list(W1.glob("*checkpoint*.json")) + list(W1.glob("*results*.json")))
    for p in w1_files:
        d = load(p)
        if isinstance(d, dict) and isinstance(d.get("best"), dict):
            b = d["best"]
            rp, D = b.get("R_phi"), b.get("D")
            counts = d.get("counts") or {}
            item = (rp, D, os_mtime(p), p.name, counts.get("proposals"), counts.get("evals"))
            if w1_best is None or (rp is not None and rp < w1_best[0]):
                w1_best = item
    if w1_best:
        parts.append("w1:best_Rphi=%r D=%s file=%s proposals=%s evals=%s mtime=%s" %
                     (w1_best[0], w1_best[1], w1_best[3], w1_best[4], w1_best[5],
                      time.strftime("%H:%M:%S", time.localtime(w1_best[2]))))
    else:
        parts.append("w1:no_best_yet files=%d" % len(w1_files))
    # w2 state files
    w2_best = None
    max_wall = 0.0
    nstates = 0
    for p in sorted(W2.glob("w*_state.json")):
        d = load(p)
        if not isinstance(d, dict):
            continue
        nstates += 1
        b = d.get("best") or d.get("best_n18") or {}
        rp, D = b.get("R_phi"), b.get("D")
        try:
            max_wall = max(max_wall, float(d.get("wall") or 0.0))
        except Exception:
            pass
        if rp is not None and (w2_best is None or rp < w2_best[0]):
            w2_best = (rp, D, p.name, d.get("wall"))
    bk = load(W2 / "best_known.json")
    bk_rp = bk.get("R_phi") if isinstance(bk, dict) else None
    bk_D = bk.get("D") if isinstance(bk, dict) else None
    parts.append("w2:state_best_Rphi=%r D=%s file=%s states=%d max_wall=%s best_known=(%r,%s)" %
                 (w2_best[0] if w2_best else None, w2_best[1] if w2_best else None,
                  w2_best[2] if w2_best else None, nstates, max_wall, bk_rp, bk_D))
    # newest files anywhere in pod_e / pod_s (top 3 names/mtimes)
    newest = []
    for root in [MEMBER.parent, MEMBER.parents[2] / "pod_s_spectral"]:
        if not root.exists():
            continue
        for p in root.rglob("*.json"):
            if MEMBER in p.parents:
                continue
            try:
                newest.append((p.stat().st_mtime, str(p.relative_to(MEMBER.parents[3]))))
            except Exception:
                pass
    newest.sort(reverse=True)
    parts.append("newest_json=" + ",".join("%s@%s" % (n.split("/")[-1], time.strftime("%H:%M:%S", time.localtime(m)))
                                           for m, n in newest[:5]))
    return " | ".join(parts)


def os_mtime(p):
    try:
        return p.stat().st_mtime
    except Exception:
        return 0.0


def main():
    interval = 15.0
    duration = 0.0
    for i, a in enumerate(sys.argv):
        if a == "--interval" and i + 1 < len(sys.argv):
            interval = float(sys.argv[i + 1])
        if a == "--duration" and i + 1 < len(sys.argv):
            duration = float(sys.argv[i + 1])
    t0 = time.time()
    n = 0
    while True:
        line = snapshot()
        with open(LOG, "a") as f:
            f.write(line + "\n")
        print(line, flush=True)
        n += 1
        if duration and time.time() - t0 + interval > duration:
            break
        if duration == 0.0:
            break
        time.sleep(interval)


if __name__ == "__main__":
    main()
