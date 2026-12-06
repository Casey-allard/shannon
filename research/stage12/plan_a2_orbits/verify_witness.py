#!/usr/bin/env python3
"""Standalone zero-float verifier and exporter for Z_7^d independent sets."""
import json
import os
import sys


def verify_points(pts, d=None):
    if not pts:
        raise ValueError("Empty point set")
    if d is None:
        d = len(pts[0])
    seen = set()
    for idx, p in enumerate(pts):
        if len(p) != d:
            raise ValueError(f"Point {idx} has dim {len(p)} != {d}")
        tp = tuple(int(x) for x in p)
        for x in tp:
            if x < 0 or x >= 7:
                raise ValueError(f"Point {idx} has out-of-range coordinate {x}")
        if tp in seen:
            raise ValueError(f"Duplicate point {tp}")
        seen.add(tp)

    n = len(pts)
    adj_edges = 0
    for i in range(n):
        pi = pts[i]
        for j in range(i + 1, n):
            pj = pts[j]
            indep = False
            for k in range(d):
                diff = pi[k] - pj[k]
                if diff < 0:
                    diff = -diff
                if diff > 3:
                    diff = 7 - diff
                if diff >= 2:
                    indep = True
                    break
            if not indep:
                adj_edges += 1
    return d, n, adj_edges


def save_witness(pts, d, out_prefix, meta=None):
    d_chk, n, edges = verify_points(pts, d)
    assert edges == 0, f"FAILED verification: {edges} edges found!"
    os.makedirs(os.path.dirname(out_prefix), exist_ok=True)
    txt_path = out_prefix + ".txt"
    json_path = out_prefix + ".json"
    with open(txt_path, "w") as f:
        for p in pts:
            f.write(" ".join(str(int(x)) for x in p) + "\n")
    payload = {
        "d": d_chk,
        "M": n,
        "rate": n ** (1.0 / d_chk),
        "edges_verified": edges,
        "meta": meta or {},
        "words": [[int(x) for x in p] for p in pts],
    }
    with open(json_path, "w") as f:
        json.dump(payload, f)
    return txt_path, json_path


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: verify_witness.py <file.txt|file.json> [d]")
        sys.exit(1)
    path = sys.argv[1]
    d_arg = int(sys.argv[2]) if len(sys.argv) > 2 else None
    if path.endswith(".json"):
        data = json.load(open(path))
        pts = data["words"]
    else:
        pts = [[int(x) for x in line.split()] for line in open(path) if line.strip()]
    d, n, edges = verify_points(pts, d_arg)
    print(f"[ZERO-FLOAT CHECK] {path}: d={d}, M={n}, rate={n**(1.0/d):.10f}, edges={edges}")
    assert edges == 0
