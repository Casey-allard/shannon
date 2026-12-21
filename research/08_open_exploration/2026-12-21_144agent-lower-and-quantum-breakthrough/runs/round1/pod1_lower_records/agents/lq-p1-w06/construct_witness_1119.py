#!/usr/bin/env python3
"""Construct the d=6 M=1119 witness from seed M=1118 via an exact 1-for-2 tight-void
exchange: remove a seed point p that uniquely covers two non-seed tight points
(Phi=1), and add both.  Deterministic: choose the lexicographically first such p.

Writes witness_d6_M1119.json (WITNESS_FORMAT.md discrete_z7 schema).
"""
import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = 6
SEED = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d6_M1118.txt"))
OUT = os.path.join(HERE, "witness_d6_M1119.json")


def load_seed(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    return pts


def main():
    pts = load_seed(SEED)
    M = len(pts)
    pts_arr = np.array(pts, dtype=np.int64)
    vals = np.array([6, 0, 1], dtype=np.int64)
    meshes = np.meshgrid(*([vals] * D), indexing="ij")
    offs = np.stack([m.ravel() for m in meshes], axis=1)
    x_all = (((pts_arr[:, None, :] + offs[None, :, :]) % 7) @ np.array([7 ** (5 - i) for i in range(D)])).reshape(-1)
    y_all = np.repeat(np.arange(M), offs.shape[0])
    order = np.argsort(x_all, kind="stable")
    xs = x_all[order]
    ys = y_all[order]
    phi = np.bincount(xs, minlength=7 ** D)
    seed_flat = pts_arr @ np.array([7 ** (5 - i) for i in range(D)])
    seed_set = set(int(v) for v in seed_flat)
    # coverer of each Phi=1 non-seed point
    from collections import defaultdict
    coverers = defaultdict(list)
    seen = set()
    for xi, yi in zip(xs.tolist(), ys.tolist()):
        if xi in seen:
            continue
        seen.add(xi)
        if phi[xi] == 1 and xi not in seed_set:
            coverers[yi].append(xi)
    # conflict test exact
    def conflict(a, b):
        da = np.abs(np.array(a) - np.array(b))
        da = np.minimum(da, 7 - da)
        return bool(da.max() <= 1)

    chosen = None
    for p in sorted(coverers):
        ts = coverers[p]
        if len(ts) >= 2:
            tc = []
            for t in ts:
                v = t
                cs = []
                for _ in range(D):
                    cs.append(v % 7)
                    v //= 7
                cs = cs[::-1]
                tc.append(cs)
            for i in range(len(tc)):
                for j in range(i + 1, len(tc)):
                    if not conflict(tc[i], tc[j]):
                        chosen = (p, tc[i], tc[j])
                        break
                if chosen:
                    break
        if chosen:
            break
    assert chosen is not None, "no improving 1-for-2 move found"
    p, t1, t2 = chosen
    removed = pts[p]
    new_pts = [list(q) for i, q in enumerate(pts) if i != p]
    new_pts.append(t1)
    new_pts.append(t2)
    # sort lexicographically for canonical storage
    new_pts = sorted(new_pts)
    assert len(new_pts) == 1119
    witness = {
        "witness_id": "pod1-d6-M1119-lqp1w06-v1",
        "kind": "discrete_z7",
        "d": 6,
        "claimed_M": 1119,
        "points": [[int(c) for c in q] for q in new_pts],
        "source": {
            "pod": "pod1_lower_records",
            "agent": "lq-p1-w06",
            "method": "exact 1-for-2 tight-void exchange on Phi_I=1 points of seed d6_M1118",
        },
        "notes": (
            "Intermediate integer record only: M=1119 > seed 1118, but 1119^(1/6)=3.22214... "
            "is BELOW the certified baseline Theta(C7)>=3.2588407547461085; M>=1198 is needed to beat it. "
            "Removed seed point %s; added tight points %s and %s."
            % (removed, t1, t2)
        ),
    }
    with open(OUT, "w") as f:
        json.dump(witness, f, indent=1)
    print("removed", removed, "added", t1, t2)
    print("wrote", OUT, "M=", len(new_pts))


if __name__ == "__main__":
    main()
