#!/usr/bin/env python3
"""ids(.i32 or .txt, 10D base-7, coord0 most significant) -> JSON points, then run the standalone
stage5 verifier (--direct 10) AND an independent 5D-bucket exact check. Usage: verify10.py <file>"""
import json, os, subprocess, sys, time
import numpy as np
f = sys.argv[1]
ids = np.fromfile(f, dtype=np.int32).astype(np.int64) if f.endswith(".i32") else np.array([int(s) for s in open(f).read().split()], dtype=np.int64)
assert len(np.unique(ids)) == len(ids)
pts = np.zeros((len(ids), 10), dtype=np.int64); r = ids.copy()
for j in range(9, -1, -1):
    pts[:, j] = r % 7; r //= 7
# independent check: bucket by head (first 5 coords); adjacency = all 10 coords cyclic dist <= 1
t0 = time.time()
head = pts[:, :5] @ np.array([2401, 343, 49, 7, 1]); order = np.argsort(head, kind="stable")
hs, starts = np.unique(head[order], return_index=True); ends = np.append(starts[1:], len(order))
bucket = {int(h): order[s:e] for h, s, e in zip(hs, starts, ends)}
import itertools
offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)))
edges = 0
for h, members in bucket.items():
    hp = np.array([(h // 7 ** (4 - j)) % 7 for j in range(5)])
    for o in offs:
        nh = int(((hp + o) % 7) @ np.array([2401, 343, 49, 7, 1]))
        if nh not in bucket or nh < h:
            continue
        A = pts[members, 5:]; B = pts[bucket[nh], 5:]
        d = np.abs(A[:, None, :] - B[None, :, :]); d = np.minimum(d, 7 - d)
        adj = np.all(d <= 1, axis=2)
        if nh == h:
            adj = np.triu(adj, 1)
        edges += int(adj.sum())
print(json.dumps({"independent_check_edges": edges, "card": len(ids), "secs": round(time.time() - t0, 1)}), flush=True)
jp = os.path.splitext(f)[0] + "_points.json"
json.dump({"points": pts.tolist()}, open(jp, "w"))
V = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/audit/verify_stage5_witness.py"
out = subprocess.run(["/home/callard/shannon/.venv/bin/python", V, "--direct", "10", jp], capture_output=True, text=True)
print(out.stdout.strip(), out.stderr.strip()[-500:], flush=True)
