#!/usr/bin/env python3
"""First-order ascent test at the equality projection points for d=4..8."""
import json, sys, time, warnings
warnings.simplefilter("ignore")
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from tangent_check import tangent_sdp

OUT = Path(__file__).resolve().parent.parent / "outputs"
z = np.load(OUT / "equality_projections.npz")
res = []
for key in z.files:
    P = z[key]
    d = P.shape[1]
    X = np.zeros((11, 7, d, d))
    for b in range(7):
        X[b, b] = 0.5 * (P[b] + P[b].T)
    # exactify to projections (eigenvalues snap to 0/1)
    for b in range(7):
        w, Q = np.linalg.eigh(X[b, b])
        w = np.where(w > 0.5, 1.0, 0.0)
        X[b, b] = (Q * w) @ Q.T
    # verify orthogonality
    adj = max(np.linalg.norm(X[b, b] @ X[(b + 1) % 7, (b + 1) % 7]) for b in range(7))
    t = time.time()
    r = tangent_sdp(X)
    r.update({"key": key, "d": int(d), "adj_orth": float(adj),
              "trace_total": float(np.trace(X.sum(axis=(0, 1)))),
              "seconds": time.time() - t})
    res.append(r)
    print(r, flush=True)
    with open(OUT / "tangent_equality.json", "w") as f:
        json.dump(res, f, indent=2)
