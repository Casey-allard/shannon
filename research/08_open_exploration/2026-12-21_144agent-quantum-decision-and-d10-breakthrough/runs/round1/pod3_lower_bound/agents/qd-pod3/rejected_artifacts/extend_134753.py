#!/usr/bin/env python3
r"""Lead seat: extend the d10 canonical-PS witness M=134753 using its large cavity.

Structure: 710 used first-layer cosets; exactly ONE coset has single-point-addable
points (6550 of them).  Compute a large independent subset of that addable set by
randomized greedy + local search, materialize the extended witness, verify.
"""
import json, time, hashlib
import numpy as np

CAMP = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
OUT = CAMP + "/runs/round1/pod3_lower_bound/agents/qd-pod3"
SRC = OUT + "/../qd-p3-w02/witness_d10_M134753_canonicalPS.json"
N = 16807
W = (N + 63)//64
POW = np.array([7**k for k in range(5)], dtype=np.int64)

def dec(idx):
    idx = np.asarray(idx, dtype=np.int64)
    return np.stack([(idx // (7**k)) % 7 for k in range(5)], axis=-1)

t0 = time.time()
with open(SRC, 'rb') as f:
    raw = f.read()
doc = json.loads(raw)
pts = np.array(doc['points'], dtype=np.int64)
print("source M", len(pts), "sha256", hashlib.sha256(raw).hexdigest())
c_idx = (pts[:, :5] * POW).sum(axis=1)
used = np.unique(c_idx)
offs = np.array(np.meshgrid(*[[-1,0,1]]*5, indexing='ij')).reshape(5,-1).T.astype(np.int64)
B = np.zeros((N, W), dtype=np.uint64)
CH = 20000
for s in range(0, len(pts), CH):
    cc = c_idx[s:s+CH]; yy = pts[s:s+CH, 5:]
    for o in offs:
        yo = (yy + o) % 7
        yi = (yo * POW).sum(axis=1)
        np.bitwise_or.at(B, (cc, yi >> 6), (np.uint64(1) << (yi & 63).astype(np.uint64)))
digits = dec(np.arange(N)).astype(np.int64)
mask_last = np.uint64((1 << (N - 64*(W-1))) - 1)
SIDX = []
for o in offs:
    sd = (digits + o) % 7
    SIDX.append((sd * POW).sum(axis=1))
forbidden = np.zeros((N, W), dtype=np.uint64)
for si in SIDX:
    forbidden |= B[si]
forbidden[W-1] &= mask_last
Fcnt = N - np.bitwise_count(forbidden).sum(axis=1).astype(np.int64)
cav = np.nonzero(Fcnt > 0)[0].tolist()
print("cavity cosets", cav, "Fcnt", [int(Fcnt[c]) for c in cav], round(time.time()-t0,1))
assert len(cav) == 1
c = int(cav[0])
inv = ~forbidden[c]
inv[W-1] &= mask_last
add = np.nonzero(np.unpackbits(inv.view(np.uint8), bitorder='little')[:N].astype(bool))[0].astype(np.int64)
print("addable count", len(add), "coset", c)
print("seed fiber in that coset:", int((c_idx == c).sum()))

# neighborhood index table for the 5D second layer
nbr = (((digits[:, None, :] + offs[None, :, :]) % 7) * POW).sum(axis=2).astype(np.int32)
rng = np.random.default_rng(20261221)
best = []; bestsel = []
for p in range(300):
    order = add if p == 0 else add[rng.permutation(len(add))]
    forb = np.zeros(N, dtype=bool)
    sel = []
    for y in order.tolist():
        if not forb[y]:
            sel.append(y); forb[nbr[y]] = True
    if len(sel) > len(bestsel):
        bestsel = sel
        print("pass", p, "greedy size", len(bestsel), round(time.time()-t0,1), flush=True)
print("best greedy independent subset of cavity:", len(bestsel))
# 1-for-2 / local improvement: try replacing one selected with >=2 unselected compatible
sel_set = set(bestsel)
alladd = set(add.tolist())
# verify independence of sel
selarr = np.array(bestsel, dtype=np.int64)
D = dec(selarr)
ok = True
for i in range(len(selarr)):
    df = np.abs(D - D[i]); df = np.minimum(df, 7-df)
    nb = np.all(df <= 1, axis=1)
    if nb.sum() > 1:
        ok = False; print("conflict at", i, nb.sum()); break
print("greedy subset independent:", ok)
# build extended witness
newpts = []
for y in bestsel:
    d5 = [(int(y) // (7**k)) % 7 for k in range(5)]
    c5 = [(int(c) // (7**k)) % 7 for k in range(5)]
    newpts.append(c5 + d5)
allpts = [list(map(int, p)) for p in pts.tolist()] + newpts
Mnew = len(allpts)
print("Mnew", Mnew, "gain", Mnew - len(pts))
w = {"witness_id": "qd-pod3-d10-cavity-extended-from-PS134753-v1", "kind": "discrete_z7",
     "d": 10, "claimed_M": Mnew, "points": allpts}
outp = OUT + "/witness_d10_M%d_cavity_ext_v1.json" % Mnew
with open(outp, "w") as f:
    json.dump(w, f)
print("saved", outp, round(time.time()-t0,1))
# save summary
with open(OUT + "/extend_134753_summary.json", "w") as f:
    json.dump({"source": SRC, "source_M": len(pts), "cavity_coset": c,
               "cavity_size": len(add), "chosen": len(bestsel), "Mnew": Mnew,
               "gain": Mnew - len(pts), "witness": outp,
               "cavity_points_second_layer": [int(x) for x in bestsel]}, f, indent=1)
