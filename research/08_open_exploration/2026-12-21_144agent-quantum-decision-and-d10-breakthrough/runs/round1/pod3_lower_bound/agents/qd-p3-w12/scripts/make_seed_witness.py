#!/usr/bin/env python3
"""Parse the campaign d8 M=12143 seed (txt, comments + 8 ints/line) into a
discrete_z7 witness JSON accepted by the pinned shared verifier."""
import argparse, hashlib, json, os, sys

def parse_seed(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith('#'):
                continue
            vals = [int(t) for t in s.split()]
            assert len(vals) == 8 and all(0 <= x <= 6 for x in vals), line
            pts.append(vals)
    return pts

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    pts = parse_seed(a.seed)
    # exact duplicate check
    assert len(set(map(tuple, pts))) == len(pts), 'duplicate points'
    w = {
        "witness_id": "qd-p3-w12-seed-discrete-d8-M12143-v1",
        "kind": "discrete_z7",
        "d": 8,
        "claimed_M": len(pts),
        "points": pts,
        "source": {
            "pod": "pod3_lower_bound",
            "agent": "qd-p3-w12",
            "method": "parsed seeds/d8_M12143.txt (Stage21C1 baseR5 lift; prior lq-p3-w10 exact set equality)"
        },
        "notes": "Seed copy for BP/WP decimation starting point; not a new record."
    }
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, 'w') as f:
        json.dump(w, f, separators=(',', ':'))
    h = hashlib.sha256(open(a.out, 'rb').read()).hexdigest()
    print(json.dumps({"seed": a.seed, "M": len(pts), "out": a.out, "sha256": h,
                      "sorted_coord_sha256": hashlib.sha256(json.dumps(sorted(pts), separators=(',',':')).encode()).hexdigest()}))

if __name__ == '__main__':
    main()
