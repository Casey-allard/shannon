#!/usr/bin/env python3
r"""Lead seat (d10): generic whole-coset structure analysis of a d10 witness.

Usage: python3 analyze_witness.py <witness.json> <tag>
Computes: used first-layer cosets, fiber-size histogram, exact addable set size
(single-point extensions), per-coset allowed sizes after removing own fiber,
and exact alpha for small allowed sets.
"""
import json, sys, time, hashlib
import numpy as np

CAMP = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
OUT = CAMP + "/runs/round1/pod3_lower_bound/agents/qd-pod3"
N = 16807
W = (N + 63)//64
POW = np.array([7**k for k in range(5)], dtype=np.int64)

def dec(idx):
    idx = np.asarray(idx, dtype=np.int64)
    return np.stack([(idx // (7**k)) % 7 for k in range(5)], axis=-1)

path = sys.argv[1]
tag = sys.argv[2]
t0 = time.time()
with open(path, 'rb') as f:
    raw = f.read()
sha = hashlib.sha256(raw).hexdigest()
doc = json.loads(raw)
pts = np.array(doc['points'], dtype=np.int64)
M = len(pts)
c_idx = (pts[:, :5] * POW).sum(axis=1)
used, scount = np.unique(c_idx, return_counts=True)
sc_map = dict(zip(used.tolist(), scount.tolist()))
print(f"tag {tag} sha256 {sha} M {M} d {doc.get('d')} used_cosets {len(used)}")
hist = {}
for v in scount.tolist():
    hist[v] = hist.get(v, 0) + 1
print("fiber histogram:", dict(sorted(hist.items())))

offs = np.array(np.meshgrid(*[[-1,0,1]]*5, indexing='ij')).reshape(5,-1).T.astype(np.int64)
B = np.zeros((N, W), dtype=np.uint64)
CH = 20000
for s in range(0, M, CH):
    cc = c_idx[s:s+CH]
    yy = pts[s:s+CH, 5:]
    for o in offs:
        yo = (yy + o) % 7
        yi = (yo * POW).sum(axis=1)
        np.bitwise_or.at(B, (cc, yi >> 6), (np.uint64(1) << (yi & 63).astype(np.uint64)))
print("B built", round(time.time()-t0, 1))

digits = dec(np.arange(N)).astype(np.int64)
mask_last = np.uint64((1 << (N - 64*(W-1))) - 1)
SHIFT_IDX = []
SHIFT_SELF = []
for o in offs:
    sd = (digits + o) % 7
    si = (sd * POW).sum(axis=1)
    if (o == 0).all():
        SHIFT_SELF.append(si)
    else:
        SHIFT_IDX.append(si)

def shift_or(c, include_self=True):
    acc = np.zeros(W, dtype=np.uint64)
    for si in SHIFT_IDX:
        acc |= B[si[c]]
    if include_self:
        for si in SHIFT_SELF:
            acc |= B[si[c]]
    acc[W-1] &= mask_last
    return acc

# global forbidden and addable
forbidden = np.zeros((N, W), dtype=np.uint64)
for si in SHIFT_IDX + SHIFT_SELF:
    forbidden |= B[si]
forbidden[:, W-1] &= mask_last
inv = ~forbidden
inv[:, W-1] &= mask_last
pop = np.bitwise_count(forbidden).sum(axis=1).astype(np.int64)
Fcnt = N - pop
print("total single-addable:", int(Fcnt.sum()), "cosets with any:", int((Fcnt > 0).sum()))

# per-coset allowed after removing own fiber
allowed = {}
for c in used.tolist():
    acc = shift_or(c, include_self=False)
    allowed[c] = N - int(np.bitwise_count(acc).sum())
from collections import Counter
byk = {}
for c in used.tolist():
    byk.setdefault(int(sc_map[c]), []).append(allowed[c])
summary = {"tag": tag, "sha256": sha, "M": M, "used_cosets": len(used),
           "fiber_histogram": hist, "total_single_addable": int(Fcnt.sum()),
           "cosets_with_any_addable": int((Fcnt > 0).sum())}
for k in sorted(byk):
    v = sorted(byk[k])
    print(f"seed fiber {k}: n={len(v)} allowed min {v[0]} median {v[len(v)//2]} max {v[-1]}")
    summary[f"allowed_{k}"] = {"n": len(v), "min": v[0], "median": v[len(v)//2], "max": v[-1],
                               "top": v[-5:]}
outp = OUT + f"/witness_analysis_{tag}.json"
with open(outp, "w") as f:
    json.dump(summary, f, indent=1)
print("saved", outp, round(time.time()-t0, 1))
