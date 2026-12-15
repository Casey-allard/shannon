#!/usr/bin/env python3
"""Track M2d — for each graph, count the Aut(C_7^5)-images of I_tandon / X_tandon lying entirely inside it
('frames inside') and the 'ports' = vertices covered by no such frame."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from m2_build_frames import score_all, apply, load
I = load(os.path.join(HERE, "data/I_tandon.txt")); X = load(os.path.join(HERE, "data/X_tandon.txt"))
out = {}
for path in sys.argv[1:]:
    G = load(path); gs = {tuple(r) for r in G.tolist()}
    cov, frs = set(), set()
    for b, perm, sg, ov, ne in score_all({"I": I, "X": X}, G):
        for t in np.argwhere(ov >= 367):
            F = frozenset(tuple(r) for r in apply({"I": I, "X": X}[b], perm, sg, t).tolist())
            frs.add(F)
            cov |= F
    out[path] = {"n": len(G), "distinct_frames_inside": len(frs), "ports_not_in_any_frame": len(gs - cov)}
    print(path, out[path], flush=True)
with open(os.path.join(HERE, "frames/ports_in_frames.json"), "w") as f:
    json.dump(out, f, indent=1)
