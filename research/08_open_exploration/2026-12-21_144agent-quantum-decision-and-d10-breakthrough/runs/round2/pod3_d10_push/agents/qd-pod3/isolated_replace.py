#!/usr/bin/env python3
r"""Lead R2: replace an isolated full 367-coset of the canonical-PS d10 witness.

For each used first-layer coset c of the 134753 canonical-PS witness with
allowed(c)=16807 (no other used coset confusable with c), look for unused cosets
d in N(c)\{c} whose ONLY used neighbour is c (count of used cosets in N(d) == 1).
If two such d1,d2 exist that are pairwise non-confusable (and each only adjacent
to c), removing c's fibre and inserting full 367-codes in d1 and d2 yields a
valid Z7^10 code of size 134753 - 367 + 367 + 367 = 135120 >= 135093.

Also report single-child replacements (net 0) and counts.
All exact integer bitsets / separable box sums.
"""
import json, time, hashlib
import numpy as np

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
sha = hashlib.sha256(raw).hexdigest()
print("source M", len(pts), "sha256", sha)
c_idx = (pts[:, :5] * POW).sum(axis=1)
y_idx = (pts[:, 5:] * POW).sum(axis=1)
used = np.unique(c_idx).astype(np.int64)
print("used cosets", len(used))

# separable cyclic box count of used cosets: count(d)= sum_{o in {-1,0,1}^5} 1_used[d+o]
ind = np.zeros(N, dtype=np.int64)
ind[used] = 1
arr = ind.reshape(7, 7, 7, 7, 7)
for ax in range(5):
    arr = np.roll(arr, 1, axis=ax) + arr + np.roll(arr, -1, axis=ax)
cnt = arr.reshape(-1)

# which used cosets are "isolated" (only self in N): cnt[c]==1
iso = used[cnt[used] == 1]
print("isolated used cosets (count==1):", len(iso))

# For each isolated c: unused d with cnt[d]==1 and c in N(d) (i.e. d in N(c), d!=c)
# N(c) indices:
offs = np.array(np.meshgrid(*[[-1,0,1]]*5, indexing='ij')).reshape(5, -1).T.astype(np.int64)
digits = dec(np.arange(N)).astype(np.int64)
shift = [((digits + o) % 7 * POW).sum(axis=1) for o in offs]
used_set = set(used.tolist())
best_children = {}
pair_candidates = []
for c in iso.tolist():
    kids = []
    for si in shift:
        d = int(si[c])
        if d == c or d in used_set:
            continue
        if cnt[d] == 1:
            kids.append(d)
    best_children[c] = kids
    if len(kids) >= 2:
        # find non-confusable pair among kids
        K = np.array(kids, dtype=np.int64)
        D = dec(K)
        for i in range(len(K)):
            df = np.abs(D - D[i]); df = np.minimum(df, 7 - df)
            nc = ~np.all(df <= 1, axis=1)
            for j in np.where(nc)[0].tolist():
                if j > i:
                    pair_candidates.append((c, int(K[i]), int(K[j])))
    if len(kids) > 0:
        print("iso c=", c, "n kids=", len(kids), "kids", kids[:20], "time", round(time.time()-t0, 1), flush=True)

print("total isolated", len(iso), "with >=1 kid", sum(1 for v in best_children.values() if v),
      "with >=2 kids", sum(1 for v in best_children.values() if len(v) >= 2),
      "nonconfusable pairs", len(pair_candidates))
with open(OUT + "/isolated_children.json", "w") as f:
    json.dump({"source_sha256": sha, "M": len(pts),
               "n_isolated": int(len(iso)),
               "children": {str(int(c)): [int(x) for x in v] for c, v in best_children.items() if v},
               "nonconfusable_pairs": [[int(a), int(b), int(c)] for a, b, c in pair_candidates]}, f, indent=1)
print("saved isolated_children.json", round(time.time()-t0, 1))
