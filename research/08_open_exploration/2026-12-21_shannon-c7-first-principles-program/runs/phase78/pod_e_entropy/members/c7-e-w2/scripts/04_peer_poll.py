#!/usr/bin/env python3
"""04_peer_poll.py -- poll peer worker outputs (especially c7-e-w1, as asked)
for new n21 candidate matrices; independently exact-evaluate any promising
peer record and track their best.

Walks the other Phase77 member directories (read-only) for .json/.jsonl files,
extracts 7x21 F7 matrices with a reported R_phi below a filter threshold,
dedupes by canonical RREF, and calls p77_lib.eval_K (exact RREF rank 7, staged
hitting bad0, 10+11 MITM D, stats).  Writes:
  outputs/peer_poll/candidates.jsonl
  outputs/peer_poll/top_candidates.json  (exact records, sorted by R_phi)
  outputs/peer_poll/best_peer_candidate.json
  outputs/peer_poll/poll_status.json
Usage: python -B -W error scripts/04_peer_poll.py [--seconds 420] [--interval 12]
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
POLL = OUT / "peer_poll"
POLL.mkdir(parents=True, exist_ok=True)
RUNS = MEMBER.parent.parent.parent  # .../runs/phase77
sys.path.insert(0, str(HERE))
import p77_lib as M  # noqa: E402
import p73_lib as P  # noqa: E402
import n21_lib as L  # noqa: E402

BASE = M.BASE_RPHI
FILTER = 0.9615  # only exact-evaluate peer candidates reported below this

SCAN_DIRS = [
    MEMBER.parent / "c7-e-w1" / "outputs",
    MEMBER.parent / "c7-e-w3" / "outputs",
    MEMBER.parent / "c7-e-w5" / "outputs",
    MEMBER.parent / "c7-pod-e" / "outputs",
    RUNS / "pod_s_spectral",
    RUNS / "pod_v_verify",
]


def collect_records(obj, out, depth=0, maxdepth=9):
    """Collect (reported_Rphi_or_None, K) pairs from arbitrary JSON."""
    if depth > maxdepth:
        return
    if isinstance(obj, dict):
        # state-record style dict
        if "K" in obj and isinstance(obj["K"], list):
            try:
                K = np.array(obj["K"], dtype=np.int64)
                if K.shape == (7, 21) and K.min() >= 0 and K.max() <= 6:
                    r = obj.get("R_phi", obj.get("Rphi", None))
                    out.append((float(r) if isinstance(r, (int, float)) else None,
                                [[int(x) for x in row] for row in K.tolist()]))
            except Exception:
                pass
        for v in obj.values():
            if isinstance(v, (dict, list)):
                collect_records(v, out, depth + 1, maxdepth)
    elif isinstance(obj, list):
        if len(obj) == 7 and all(isinstance(r, list) and len(r) == 21 for r in obj):
            try:
                K = np.array(obj, dtype=np.int64)
                if K.min() >= 0 and K.max() <= 6:
                    out.append((None, [[int(x) for x in row] for row in K.tolist()]))
                    return
            except Exception:
                pass
        for v in obj:
            if isinstance(v, (dict, list)):
                collect_records(v, out, depth + 1, maxdepth)


def scan_once(seen):
    cands = []
    for root in SCAN_DIRS:
        if not root.exists():
            continue
        for dirpath, dirnames, filenames in os.walk(root):
            # skip our own member output
            if str(MEMBER) in dirpath:
                continue
            for fn in filenames:
                if not (fn.endswith(".json") or fn.endswith(".jsonl")):
                    continue
                p = Path(dirpath) / fn
                try:
                    if p.stat().st_size > 8_000_000:
                        continue
                    txt = p.read_text(errors="ignore")
                except Exception:
                    continue
                objs = []
                if fn.endswith(".jsonl"):
                    for line in txt.splitlines():
                        try:
                            objs.append(json.loads(line))
                        except Exception:
                            pass
                else:
                    try:
                        objs.append(json.loads(txt))
                    except Exception:
                        continue
                recs = []
                for o in objs:
                    collect_records(o, recs)
                for rphi, K in recs:
                    if rphi is not None and rphi >= FILTER:
                        continue
                    if rphi is None and not any(k in fn.lower() for k in ("best", "candidate", "state")):
                        continue
                    rr = L.rref_mod7(np.array(K, dtype=np.int64))
                    if rr is None:
                        continue
                    key = rr[0].astype(np.uint8).tobytes()
                    if key in seen:
                        continue
                    seen.add(key)
                    cands.append({"source": str(p.relative_to(RUNS)),
                                  "reported_R_phi": rphi, "K": K})
    return cands


def main():
    global FILTER
    ap = argparse.ArgumentParser()
    ap.add_argument("--seconds", type=float, default=420.0)
    ap.add_argument("--interval", type=float, default=12.0)
    ap.add_argument("--filter", type=float, default=FILTER)
    args = ap.parse_args()
    FILTER = args.filter
    t0 = time.time()
    deadline = t0 + args.seconds
    seen = set()
    evaled = []
    best_peer = None
    # preload keys already evaluated in an earlier poller run
    old = POLL / "candidates.jsonl"
    if old.exists():
        for ln in old.read_text(errors="ignore").splitlines():
            try:
                r = json.loads(ln)
                rr = L.rref_mod7(np.array(r["K"], dtype=np.int64))
                if rr is not None:
                    seen.add(rr[0].astype(np.uint8).tobytes())
            except Exception:
                pass
    bestf = POLL / "best_peer_candidate.json"
    if bestf.exists():
        try:
            with open(bestf) as f:
                d = json.load(f)
            if d.get("best"):
                best_peer = d["best"]
        except Exception:
            pass
    evals = 0
    polls = 0
    status = {}
    while time.time() < deadline:
        polls += 1
        new = scan_once(seen)
        new_eval = 0
        for c in new:
            rec = M.eval_K(np.array(c["K"], dtype=np.int64), check_hitting=True)
            evals += 1
            if rec is None:
                continue
            rec = dict(rec)
            rec["source"] = c["source"]
            rec["reported_R_phi"] = c["reported_R_phi"]
            evaled.append(rec)
            new_eval += 1
            with open(POLL / "candidates.jsonl", "a") as f:
                f.write(json.dumps(L.compact(rec)) + "\n")
            if best_peer is None or rec["R_phi"] < best_peer["R_phi"]:
                best_peer = rec
                with open(POLL / "best_peer_candidate.json", "w") as f:
                    json.dump({"best": L.compact(rec),
                               "baseline_R_phi": BASE,
                               "improved_vs_baseline": bool(rec["R_phi"] < BASE - 1e-12),
                               "generated": time.strftime("%Y-%m-%d %H:%M:%S")}, f)
                print(f"[poll] NEW PEER BEST Rphi={rec['R_phi']!r} D={rec['D']} "
                      f"piv={rec['pivots']} src={rec['source']}", flush=True)
        top = sorted(evaled, key=lambda r: r["R_phi"])[:60]
        with open(POLL / "top_candidates.json", "w") as f:
            json.dump({"baseline_R_phi": BASE, "n_exact_evaluated": len(evaled),
                       "best_peer": L.compact(best_peer) if best_peer else None,
                       "top": [L.compact(r) for r in top],
                       "generated": time.strftime("%Y-%m-%d %H:%M:%S")}, f)
        status = {"polls": polls, "elapsed": round(time.time() - t0, 2),
                  "seen_matrices": len(seen), "evals": evals,
                  "new_eval_last": new_eval, "n_exact_evaluated": len(evaled),
                  "best_peer_R_phi": best_peer["R_phi"] if best_peer else None,
                  "best_peer_D": best_peer["D"] if best_peer else None,
                  "improved_vs_baseline": bool(best_peer and best_peer["R_phi"] < BASE - 1e-12)}
        with open(POLL / "poll_status.json", "w") as f:
            json.dump(status, f)
        print(f"[poll] {time.strftime('%H:%M:%S')} {status}", flush=True)
        time.sleep(min(args.interval, max(0.5, deadline - time.time())))
    print("POLL DONE", status, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
