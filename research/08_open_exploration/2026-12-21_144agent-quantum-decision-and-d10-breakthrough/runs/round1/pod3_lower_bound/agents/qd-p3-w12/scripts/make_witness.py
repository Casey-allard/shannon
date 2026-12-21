#!/usr/bin/env python3
"""Materialise a discrete_z7 witness JSON from <tag>_points.npy + <tag>.json."""
import argparse, hashlib, json, os
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run-json', required=True)
    ap.add_argument('--points-npy', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--witness-id', required=True)
    ap.add_argument('--method', default='twisted-phase global BP/WP decimation on Z_7^8')
    a = ap.parse_args()
    with open(a.run_json) as _fh:
        meta = json.load(_fh)
    pts = np.load(a.points_npy).astype(int).tolist()
    cfg = meta.get('config', {})
    assert len(pts) == meta['M']
    w = {
        "witness_id": a.witness_id,
        "kind": "discrete_z7",
        "d": 8,
        "claimed_M": len(pts),
        "points": pts,
        "source": {"pod": "pod3_lower_bound", "agent": "qd-p3-w12", "method": a.method},
        "notes": ("tag=%s scheme=%s k0=%s seed_mode=%s seed_overlap=%s; "
                  "candidate from BP/WP decimation; not a baseline beat unless claimed_M>=12721"
                  % (cfg.get('tag'), cfg.get('scheme'), cfg.get('k0'), cfg.get('seed_mode'),
                     meta.get('seed_overlap'))),
    }
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, 'w') as f:
        json.dump(w, f, separators=(',', ':'))
    with open(a.out, 'rb') as _fh:
        blob = _fh.read()
    h = hashlib.sha256(blob).hexdigest()
    print(json.dumps({"out": a.out, "M": len(pts), "sha256": h}))


if __name__ == '__main__':
    main()
