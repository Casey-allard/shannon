#!/usr/bin/env python3
"""Exact augmenting-set probe (r<=3) on the Round-2 d6 M1120 witness (and M1119).

For every site x with bare occupancy N_I(x)=r<=3 we know its exact conflict set
C(x) subset I (points y with x-y in {-1,0,1}^6).  Removing R superset C(x)
unlocks x.  A minimal augmenting set is R (|R|=r) with r+1 pairwise compatible
sites all whose conflict sets are subsets of R.  r=1 and r=2 are searched
completely; r=3 pools are grouped by exact c=3 conflict keys (plus contained
c=1/c=2 keys).  If an augmenting set is found it is exact-verified and, if it
sets a new M>1120 integer record, written as witness_d6_M*.json.
"""
import hashlib
import json
import time
from pathlib import Path

import numpy as np

import lovasz_field as lf
from search_engine import Engine, find_augmenting

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
R2 = CAMP / "runs" / "round2" / "pod1_d6_push"
W09 = CAMP / "runs" / "round1" / "pod1_lower_records" / "agents" / "lq-p1-w09"


def load_sets():
    with open(R2 / "START_d6_M1120.json") as f:
        s = json.load(f)
    p1120 = s["points"]
    with open(W09 / "witness_d6_M1119.json") as f:
        p1119 = json.load(f)["points"]
    return {"M1120": p1120, "M1119": p1119}


def save_witness(points, new_M, source_note):
    rec = {
        "witness_id": f"lq-p1-w23-d6-M{new_M}-r2-aug",
        "kind": "discrete_z7",
        "d": 6,
        "claimed_M": int(new_M),
        "points": [[int(x) for x in p] for p in points],
        "source": {
            "pod": "pod1_d6_push",
            "agent": "lq-p1-w23",
            "method": source_note,
        },
        "notes": ("Round-2 d6 intermediate integer record from M1120 via exact "
                  "augmenting-set search; beats M1120, still below certified baseline "
                  "threshold M>=1198." if new_M < 1198 else
                  "Round-2 d6 witness beating certified baseline threshold M>=1198."),
    }
    text = json.dumps(rec, indent=1) + "\n"
    out = HERE / f"witness_d6_M{new_M}.json"
    out.write_text(text)
    sha = hashlib.sha256(text.encode()).hexdigest()
    (HERE / f"witness_d6_M{new_M}.json.sha256").write_text(f"{sha}  {out.name}\n")
    return out, sha


def main():
    sets_pts = load_sets()
    out = {}
    for name, pts in sets_pts.items():
        t0 = time.time()
        pts = np.asarray(pts, dtype=np.int64)
        M = len(pts)
        eng = Engine(pts, 6)
        found, stats = find_augmenting(eng, max_r=3, verbose=False)
        rec = {"M": M, "stats": stats, "found": found, "seconds": round(time.time() - t0, 2)}
        print(name, json.dumps(rec)[:600], flush=True)
        if found:
            f = sorted(found, key=lambda d: d["r"])[0]
            R = set(f["R"])
            S_coords = [tuple(map(int, c)) for c in f["S_coords"]]
            keep = [tuple(int(x) for x in p) for i, p in enumerate(pts) if i not in R]
            new_pts = keep + S_coords
            assert len(set(new_pts)) == len(new_pts)
            indep = lf.is_independent_exact([list(p) for p in new_pts], 6)
            new_M = len(new_pts)
            rec["candidate_new_M"] = new_M
            rec["candidate_independent_exact"] = bool(indep)
            if indep and new_M > 1120:
                path, sha = save_witness([list(p) for p in new_pts], new_M,
                                         f"exact r={f['r']} augmenting set from {name}")
                rec["witness_path"] = str(path)
                rec["witness_sha256"] = sha
                print("SAVED NEW RECORD", path, sha, "M=", new_M, flush=True)
        out[name] = rec
    with open(HERE / "d6_augment_probe_output.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
