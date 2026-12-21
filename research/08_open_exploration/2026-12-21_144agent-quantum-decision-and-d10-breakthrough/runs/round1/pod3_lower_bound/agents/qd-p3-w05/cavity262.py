#!/usr/bin/env python3
"""Independently recompute the addable cavity of the d10 M=134753 canonical-PS
witness (qd-p3-w02 witness) and analyze its conflict graph in Z7^5.

Outputs cavity262_out.json:
  source M/sha256, used cosets, addable count per unused coset, cavity coset(s),
  explicit cavity vertices (5D), conflict edge count, degree stats, components.
Also saves cavity262.npz with cavity vertices (int indices, reversed-base-7
encoding used by lead: index = sum p[k]*7^k) and edges.
"""
import hashlib
import json
import time
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN = AGENT_DIR.parents[4]
SRC = AGENT_DIR.parent / "qd-p3-w02" / "witness_d10_M134753_canonicalPS.json"
N = 16807
W = (N + 63) // 64
POW = np.array([7 ** k for k in range(5)], dtype=np.int64)


def dec(idx):
    idx = np.asarray(idx, dtype=np.int64)
    return np.stack([(idx // (7 ** k)) % 7 for k in range(5)], axis=-1)


def main():
    t0 = time.time()
    raw = SRC.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    doc = json.loads(raw)
    pts = np.array(doc["points"], dtype=np.int64)
    assert len(pts) == 134753 and doc["d"] == 10
    print("source M", len(pts), "sha256", sha)
    c_idx = (pts[:, :5] * POW).sum(axis=1)
    used, scount = np.unique(c_idx, return_counts=True)
    print("used cosets", len(used), "fiber size histogram",
          sorted(Counter(scount.tolist()).items()), "seconds", round(time.time() - t0, 1))

    offs = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T.astype(np.int64)
    B = np.zeros((N, W), dtype=np.uint64)
    for s in range(0, len(pts), 20000):
        cc = c_idx[s:s + 20000]
        yy = pts[s:s + 20000, 5:]
        for o in offs:
            yo = (yy + o) % 7
            yi = (yo * POW).sum(axis=1)
            np.bitwise_or.at(B, (cc, yi >> 6), (np.uint64(1) << (yi & 63).astype(np.uint64)))
    print("B built", round(time.time() - t0, 1))
    digits = dec(np.arange(N)).astype(np.int64)
    SIDX = []
    for o in offs:
        sd = (digits + o) % 7
        SIDX.append((sd * POW).sum(axis=1))
    mask_last = np.uint64((1 << (N - 64 * (W - 1))) - 1)
    forbidden = np.zeros((N, W), dtype=np.uint64)
    for si in SIDX:
        forbidden |= B[si]
    forbidden[:, W - 1] &= mask_last  # NOTE: column W-1 (last word of every row)
    Fcnt = N - np.bitwise_count(forbidden).sum(axis=1).astype(np.int64)
    cav_cosets = np.nonzero(Fcnt > 0)[0]
    print("addable cosets:", len(cav_cosets), "Fcnt:", Fcnt[cav_cosets].tolist(),
          "seconds", round(time.time() - t0, 1))
    out = {"source_M": len(pts), "source_sha256": sha,
           "used_cosets": int(len(used)),
           "fiber_size_histogram": {str(k): int(v) for k, v in sorted(Counter(scount.tolist()).items())},
           "addable_cosets": [int(x) for x in cav_cosets.tolist()],
           "addable_counts": [int(Fcnt[x]) for x in cav_cosets.tolist()]}

    # materialize all addable points across cosets (should be one coset of 6550)
    cav_list = []
    for c in cav_cosets.tolist():
        inv = ~forbidden[c]
        inv[W - 1] &= mask_last
        add = np.nonzero(np.unpackbits(inv.view(np.uint8), bitorder="little")[:N].astype(bool))[0]
        print("coset", c, "addable", len(add), "existing fiber", int((c_idx == c).sum()))
        for y in add.tolist():
            cav_list.append((c, y))
    if cav_cosets.tolist():
        c0 = int(cav_cosets[0])
        add0 = np.array([y for (c, y) in cav_list if c == c0], dtype=np.int32)
        assert len(add0) == int(Fcnt[c0])
        out["cavity_coset"] = c0
        out["cavity_size"] = int(len(add0))

        # ---- conflict graph among cavity vertices in Z7^5 ----
        pos_in_cav = -np.ones(N, dtype=np.int32)
        pos_in_cav[add0] = np.arange(len(add0), dtype=np.int32)
        nbr_idx = SIDX  # list of 243 arrays of neighbor indices for each v
        edges = set()
        deg = np.zeros(len(add0), dtype=np.int32)
        for k, si in enumerate(SIDX):
            # part[k, i] = index in cavity of neighbor_k of add0[i] or -1
            part = pos_in_cav[si[add0]]
            deg += (part >= 0).astype(np.int32)
        print("degree stats: min", deg.min(), "max", deg.max(), "mean", round(float(deg.mean()), 2),
              "seconds", round(time.time() - t0, 1))
        # build edge list (each vertex's neighbors > itself)
        edge_set = set()
        for k, si in enumerate(SIDX):
            part = pos_in_cav[si[add0]]
            ii = np.nonzero(part >= 0)[0]
            jj = part[ii]
            mask = ii < jj
            ii = ii[mask]; jj = jj[mask]
            for a, b in zip(ii.tolist(), jj.tolist()):
                edge_set.add((a, b))
        edges = np.array(sorted(edge_set), dtype=np.int32).reshape(-1, 2)
        print("cavity edges", len(edges), "avg degree", round(2 * len(edges) / len(add0), 2),
              "seconds", round(time.time() - t0, 1))
        out["cavity_edges"] = int(len(edges))
        out["degree_min"] = int(deg.min()); out["degree_max"] = int(deg.max())
        out["degree_mean"] = float(deg.mean())
        out["degree_histogram"] = {str(k): int(v) for k, v in sorted(Counter(deg.tolist()).items())}

        # connected components via union-find
        parent = list(range(len(add0)))
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for a, b in edges.tolist():
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[rb] = ra
        comp = Counter(find(i) for i in range(len(add0)))
        out["component_size_histogram"] = {str(k): int(v) for k, v in sorted(Counter(comp.values()).items())}
        out["n_components"] = len(comp)
        print("components:", len(comp), "hist:", sorted(Counter(comp.values()).items())[:20])
        # coordinate marginals of cavity
        cav_digits = dec(add0)
        out["coord_marginals"] = [Counter(cav_digits[:, k].tolist()) and
                                  {str(kk): int(vv) for kk, vv in sorted(Counter(cav_digits[:, k].tolist()).items())}
                                  for k in range(5)]
        out["cavity_vertices_5d"] = [[int(x) for x in row] for row in cav_digits.tolist()]
        np.savez(AGENT_DIR / "cavity262.npz", add0=add0, edges=edges,
                 digits=cav_digits, deg=deg)
    (AGENT_DIR / "cavity262_out.json").write_text(json.dumps(out, separators=(",", ":")))
    print("wrote cavity262_out.json, cavity262.npz; seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
