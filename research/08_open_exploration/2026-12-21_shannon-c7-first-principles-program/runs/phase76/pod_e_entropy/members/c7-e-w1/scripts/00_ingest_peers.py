#!/usr/bin/env python3
"""00_ingest_peers.py -- read-only collection of n21 candidate records from
Phase76 peer outputs (Pod E w2 journal, Pod S w1/w2/w4 summaries) plus this
member's own queue/states; writes outputs/states/state_peer_pool.json inside
this member's write scope so the Phase76 w1 workers' poll_peers can import
them as order/structural seeds."""
from __future__ import annotations
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
PHASE = HERE.parents[3]  # .../runs/phase76
sys.path.insert(0, str(HERE))
import n21_lib as L  # noqa: E402


def is_rec(o):
    return (isinstance(o, dict) and "K" in o and
            isinstance(o["K"], list) and len(o["K"]) == 7 and
            all(isinstance(r, list) and len(r) == 21 for r in o["K"]) and
            "R_phi" in o)


def find_recs(o, out, depth=0):
    if depth > 6:
        return
    if is_rec(o):
        out.append(o)
        return
    if isinstance(o, dict):
        for v in o.values():
            find_recs(v, out, depth + 1)
    elif isinstance(o, list):
        for v in o[:400]:
            find_recs(v, out, depth + 1)


def main():
    recs = []
    sources = []
    peer_files = [
        PHASE / "pod_e_entropy/members/c7-e-w2/outputs/peer_poll/top_candidates.json",
        PHASE / "pod_s_spectral/w1_n21_deep/outputs/summary.json",
        PHASE / "pod_s_spectral/w1_n21_deep/outputs/01_order_hillclimb.json",
        PHASE / "pod_s_spectral/w2_order_edits/outputs/01_deep.json",
        PHASE / "pod_s_spectral/w2_order_edits/outputs/02_summary.json",
        PHASE / "pod_s_spectral/w4_independent_deep/outputs/01_n21_D7633_search.json",
    ]
    for p in peer_files:
        if not p.exists():
            continue
        try:
            obj = json.load(open(p))
        except Exception:
            continue
        before = len(recs)
        find_recs(obj, recs)
        sources.append({"path": str(p), "records": len(recs) - before})
    # our own queue/states
    for p in sorted((OUT / "queue").glob("*.jsonl")):
        try:
            for line in open(p):
                try:
                    r = json.loads(line)
                except Exception:
                    continue
                if is_rec(r):
                    recs.append(r)
        except Exception:
            pass
    # also generic record-bearing JSONs in other pod_e members (bounded)
    for p in sorted((PHASE / "pod_e_entropy/members").glob("c7-e-w*/outputs/**/*.json")):
        if str(MEMBER) in str(p):
            continue
        try:
            if p.stat().st_size > 3_000_000:
                continue
            obj = json.load(open(p))
        except Exception:
            continue
        before = len(recs)
        find_recs(obj, recs)
        if len(recs) > before:
            sources.append({"path": str(p), "records": len(recs) - before})

    uniq = {}
    for r in recs:
        try:
            k = tuple(tuple(int(x) for x in row) for row in r["K"])
            v = float(r["R_phi"])
            D = int(r.get("D", -1))
        except Exception:
            continue
        if not (0 < v < 4):
            continue
        if k not in uniq or v < float(uniq[k]["R_phi"]):
            # keep full records; fill any missing compact() fields with 0.0
            # placeholders (these records are only used as search seeds and
            # are always re-evaluated exactly from K before being trusted).
            rr = dict(r)
            rr["K"] = [[int(x) for x in row] for row in r["K"]]
            rr["R_phi"] = v
            rr["R2"] = float(r.get("R2", 0.0))
            rr["R_J"] = float(r.get("R_J", 0.0))
            rr["R_full"] = float(r.get("R_full", 0.0))
            rr["E_a"] = float(r.get("E_a", r.get("Ea", 0.0)))
            rr["target"] = float(r.get("target", 0.0))
            rr["C_full"] = float(r.get("C_full", 0.0))
            rr["Z"] = float(r.get("Z", 0.0))
            rr["D"] = D
            rr["rank"] = int(r.get("rank", 7))
            rr["hit_bad"] = int(r.get("hit_bad", 0))
            rr["pivots"] = r.get("pivots", [])
            uniq[k] = rr
    items = sorted(uniq.values(), key=lambda r: r["R_phi"])
    st = {"role": "peer_pool", "generated_ts": __import__("time").time(),
          "sources": sources, "n_distinct": len(items),
          "best": items[0] if items else None,
          "archive": items[:60]}
    L.save_json(OUT / "states" / "state_peer_pool.json", st)
    print("peer_pool distinct", len(items), "best",
          None if not items else (items[0]["R_phi"], items[0]["R2"],
                                  items[0]["D"], items[0].get("pivots")))
    for s in sources:
        print(" ", s["records"], s["path"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
