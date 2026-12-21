#!/usr/bin/env python3
r"""Lead seat (d10): per-coset refill analysis.

For every used first-layer coset c of the maximal d10 seed M=134705, remove the
fiber S_c and compute the exact allowed second-layer set
   allowed(c) = Z7^5 \ OR_{c' in N(c), c' != c} exp(S_{c'})
where exp(S) = S + {-1,0,1}^5.  Then |allowed(c)| and (for tractable sizes) exact
maximum independent set alpha(allowed(c)) of the induced C7^5-subgraph.
Gain >= 0 over |S_c| means a single-coset refill improves the seed.
All exact integer bitsets.
"""
import json, time, hashlib
import numpy as np

CAMP = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
OUT = CAMP + "/runs/round1/pod3_lower_bound/agents/qd-pod3"
SEED = CAMP + "/seeds/d10_M134705.json"
N = 16807
W = (N + 63)//64
POW = np.array([7**k for k in range(5)], dtype=np.int64)

t0 = time.time()
with open(SEED, 'rb') as f:
    raw = f.read()
sha = hashlib.sha256(raw).hexdigest()
doc = json.loads(raw)
pts = np.array(doc['points'], dtype=np.int64)
c_idx = (pts[:, :5] * POW).sum(axis=1)
y_idx = (pts[:, 5:] * POW).sum(axis=1)
used, scount = np.unique(c_idx, return_counts=True)
sc_map = dict(zip(used.tolist(), scount.tolist()))
print("seed sha256", sha, "M", len(pts), "used cosets", len(used))

offs = np.array(np.meshgrid(*[[-1,0,1]]*5, indexing='ij')).reshape(5,-1).T.astype(np.int64)
B = np.zeros((N, W), dtype=np.uint64)
CH = 20000
for s in range(0, len(pts), CH):
    cc = c_idx[s:s+CH]
    yy = pts[s:s+CH, 5:]
    for o in offs:
        yo = (yy + o) % 7
        yi = (yo * POW).sum(axis=1)
        np.bitwise_or.at(B, (cc, yi >> 6), (np.uint64(1) << (yi & 63).astype(np.uint64)))
print("B built", round(time.time()-t0, 1), "s")

digits = np.stack([(np.arange(N) // (7**k)) % 7 for k in range(5)], axis=1).astype(np.int64)
shifts = []
for o in offs:
    if (o == 0).all():
        continue
    sd = (digits + o) % 7
    shifts.append((sd * POW).sum(axis=1))

# decode helper: index -> 5 digits
def dec(idx):
    return np.stack([(idx // (7**k)) % 7 for k in range(5)], axis=-1)

allowed_count = {}
mask_last = np.uint64((1 << (N - 64*(W-1))) - 1)
for c in used.tolist():
    acc = np.zeros(W, dtype=np.uint64)
    for si in shifts:
        acc |= B[si[c]]
    # allowed bits = ~acc, masked to N bits
    acc[W-1] &= mask_last
    s = int(np.bitwise_count(acc).sum())
    allowed_count[c] = N - s
print("allowed computed", round(time.time()-t0, 1), "s")

from collections import Counter
# group by seed size
grp = {}
for c, a in allowed_count.items():
    k = sc_map[c]
    grp.setdefault(k, []).append((c, a))
for k in sorted(grp):
    vals = sorted([a for _, a in grp[k]])
    print(f"seed size {k}: #cosets {len(vals)}, allowed min {vals[0]}, median {vals[len(vals)//2]}, max {vals[-1]}")
    # biggest candidates
    top = sorted(grp[k], key=lambda z: -z[1])[:8]
    print("   top (c, allowed, seed_size):", [(int(c), int(a), int(k)) for c, a in top])

# exact alpha for candidates where allowed > seed size (greedy + MILP attempt)
def exact_alpha(cands):
    """cands: list of y indices (int). Returns (alpha, chosen indices) or None if too large."""
    m = len(cands)
    if m == 0:
        return 0, []
    D = dec(np.array(cands, dtype=np.int64))
    # conflict if cyclic distance <=1 in every coordinate
    # build adjacency bitsets (python ints)
    adj = [0]*m
    # precompute coordinate difference matrices in chunks to bound memory
    for i in range(m):
        di = D - D[i]
        di = np.abs(di)
        di = np.minimum(di, 7-di)
        nb = np.all(di <= 1, axis=1)
        nb[i] = False
        bits = 0
        for j in np.nonzero(nb)[0].tolist():
            bits |= 1 << j
        adj[i] = bits
    # greedy coloring upper bound + branch and bound maximum independent set
    best = [0, []]
    # order vertices by degree ascending
    order = sorted(range(m), key=lambda i: bin(adj[i]).count('1'))
    def greedy_clique_cover(vertices):
        # color complement? simple greedy upper bound: max independent <= # colors in greedy coloring of graph, etc.
        return None
    # simple recursive max independent set with bitset (m small expected)
    sys.setrecursionlimit(100000)
    def mis(P, cur):
        if P == 0:
            if len(cur) > best[0]:
                best[0] = len(cur); best[1] = list(cur)
            return
        cnt = bin(P).count('1')
        if len(cur) + cnt <= best[0]:
            return
        # pick vertex in P with min degree in P (branch on include/exclude)
        pv = P
        v = None; mind = 10**9
        while pv:
            lb = pv & -pv
            i = lb.bit_length()-1
            d = bin(adj[i] & P).count('1')
            if d < mind:
                mind = d; v = i
            pv ^= lb
        # branch include v
        P2 = P & ~(adj[v] | (1 << v))
        cur.append(v)
        mis(P2, cur)
        cur.pop()
        # branch exclude v
        mis(P & ~(1 << v), cur)
    mis((1 << m) - 1, [])
    return best[0], [cands[i] for i in best[1]]

import sys
res = []
for c, a in sorted(allowed_count.items(), key=lambda z: -z[1]):
    pass
# full bitsets for every used coset again, collect candidate y lists for allowed>seed_size
improved = []
for c in used.tolist():
    acc = np.zeros(W, dtype=np.uint64)
    for si in shifts:
        acc |= B[si[c]]
    acc[W-1] &= mask_last
    inv = ~acc
    inv[W-1] &= mask_last
    w = np.nonzero(inv)[0]
    # decode set bits
    ys = []
    for wi in w.tolist():
        v = int(inv[wi])
        while v:
            b = (v & -v).bit_length()-1
            ys.append(wi*64 + b)
            v &= v-1
    k = sc_map[c]
    if len(ys) > k:
        improved.append((int(c), int(k), len(ys), ys))
print("cosets with allowed > seed size:", len(improved), "total potential raw gain", sum(a-k for _,k,a,_ in improved))
print("largest raw gains:", sorted([(a-k, c, k, a) for c,k,a,_ in improved], reverse=True)[:10])
with open(OUT + "/coset_refill_raw.json", "w") as f:
    json.dump({"allowed_count": {str(k): int(v) for k, v in allowed_count.items()},
               "improved_raw": [[c, k, a] for c,k,a,_ in improved]}, f, indent=0)
print("done", round(time.time()-t0, 1), "s")
