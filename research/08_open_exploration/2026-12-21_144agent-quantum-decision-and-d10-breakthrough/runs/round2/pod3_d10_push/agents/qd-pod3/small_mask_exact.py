#!/usr/bin/env python3
r"""Lead R2: exact single-coset refill alpha for the small allowed masks of the
134753 canonical-PS witness (fibres 8, 19, 26 -> allowed 16, 28, 43) with
corrected 1-D bit masks.  If any alpha > fibre size, a single-coset refill
improves M=134753.
"""
import json, time, hashlib
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csr_matrix

CAMP = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
OUT = CAMP + "/runs/round2/pod3_d10_push/agents/qd-pod3"
SRC = CAMP + "/runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"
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
c_idx = (pts[:, :5] * POW).sum(axis=1)
used, scount = np.unique(c_idx, return_counts=True)
sc_map = dict(zip(used.tolist(), scount.tolist()))
print("M", len(pts), "sha", hashlib.sha256(raw).hexdigest(), "used", len(used))

offs = np.array(np.meshgrid(*[[-1,0,1]]*5, indexing='ij')).reshape(5, -1).T.astype(np.int64)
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
SH = []
for o in offs:
    if (o == 0).all():
        continue
    sd = (digits + o) % 7
    SH.append((sd * POW).sum(axis=1))
print("B built", round(time.time()-t0, 1), flush=True)

def allowed_words(c):
    acc = np.zeros(W, dtype=np.uint64)
    for si in SH:
        acc |= B[si[c]]
    acc[W-1] &= mask_last
    inv = ~acc
    inv[W-1] &= mask_last
    return inv

def words_to_idx(inv):
    b = np.unpackbits(inv.view(np.uint8), bitorder='little')[:N].astype(bool)
    return np.nonzero(b)[0].astype(np.int64)

def exact_alpha(ys):
    """exact MIS on induced subgraph of C7^5 on vertices ys (small m)."""
    m = len(ys)
    if m == 0:
        return 0, []
    D = dec(ys)
    rows = []; cols = []
    # conflict edges: add 0-1 constraint x_i + x_j <= 1 for every edge
    for i in range(m):
        df = np.abs(D - D[i]); df = np.minimum(df, 7 - df)
        nb = np.all(df <= 1, axis=1)
        nb[i] = False
        for j in np.nonzero(nb)[0].tolist():
            if j > i:
                rows.append(i); cols.append(j)
    nv = m
    nrows = len(rows)
    if nrows == 0:
        return m, list(range(m))
    A = lil_matrix((nrows, nv), dtype=float)
    for k, (i, j) in enumerate(zip(rows, cols)):
        A[k, i] = 1.0; A[k, j] = 1.0
    res = milp(c=-np.ones(nv), integrality=np.ones(nv), bounds=Bounds(0, 1),
               constraints=LinearConstraint(csr_matrix(A), -np.inf, 1.0),
               options={"time_limit": 120.0, "mip_rel_gap": 0.0})
    val = int(round(-res.fun)) if res.fun is not None else None
    sel = [int(ys[i]) for i in range(nv) if res.x is not None and res.x[i] > 0.5]
    return val, sel

# group cosets by (fibre size, allowed bitset)
from collections import defaultdict
groups = defaultdict(list)
for c in used.tolist():
    if sc_map[c] <= 60:
        inv = allowed_words(c)
        key = (int(sc_map[c]), inv.tobytes())
        groups[key].append(int(c))
print("small cosets", sum(len(v) for v in groups.values()), "unique groups", len(groups), "time", round(time.time()-t0, 1), flush=True)

out = []
total_upper_gain = 0
gaining_cosets = []
for (fsz, key), cs in sorted(groups.items(), key=lambda kv: (kv[0][0], -len(kv[1]))):
    inv = np.frombuffer(key, dtype=np.uint64)
    ys = words_to_idx(inv)
    a, sel = exact_alpha(ys)
    gain = a - fsz
    total_upper_gain += gain * len(cs)
    if gain != 0:
        gaining_cosets.extend([int(c) for c in cs])
    print(f"fibre {fsz}: ncosets {len(cs)} allowed {len(ys)} exact_alpha {a} gain {gain} sample_c {cs[:5]}", flush=True)
    out.append({"fibre": fsz, "ncosets": len(cs), "allowed": int(len(ys)),
                "alpha": a, "gain": int(gain), "cosets": [int(c) for c in cs[:50]]})

summary = {"source_sha256": hashlib.sha256(raw).hexdigest(), "M": len(pts),
           "groups": out, "total_upper_gain_if_independent": int(total_upper_gain),
           "n_gaining_cosets": len(gaining_cosets),
           "gaining_cosets": gaining_cosets[:100]}
with open(OUT + "/small_mask_exact_summary.json", "w") as f:
    json.dump(summary, f, indent=1)
print("TOTAL upper gain if all cosets independently refillable:", total_upper_gain,
      "n gaining cosets:", len(gaining_cosets))
print("done", round(time.time()-t0, 1))
