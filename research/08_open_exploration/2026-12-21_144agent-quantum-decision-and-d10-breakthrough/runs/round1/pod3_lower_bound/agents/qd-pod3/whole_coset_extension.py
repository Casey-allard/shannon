#!/usr/bin/env python3
r"""Lead seat (d10): whole-coset extension analysis of the d10 seed M=134705.

View Z7^10 = Z7^5 (first-layer coset c) x Z7^5 (second-layer y).
Seed: S_c = { y : (c,y) in seed }.  For every coset c in Z7^5 compute
  F_c = { y in Z7^5 : (c,y) does not conflict with any seed point }
      = Z7^5 \ union_{c' in N(c), c' used} (S_{c'} + {-1,0,1}^5)
where N(c) = c + {-1,0,1}^5 is the closed cyclic neighborhood.
Then |F_c| = number of single-point-addable points in coset c.
Exact max independent set alpha(F_c) gives the max one-coset gain.
All arithmetic exact (integer bitsets).
"""
import json, sys, time, hashlib
import numpy as np

CAMP = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
OUT = CAMP + "/runs/round1/pod3_lower_bound/agents/qd-pod3"
SEED = CAMP + "/seeds/d10_M134705.json"

N = 16807  # 7^5
POW = np.array([7**k for k in range(5)], dtype=np.int64)

def enc(digits):  # digits shape (...,5) -> idx
    return (digits.astype(np.int64) * POW).sum(axis=-1)

t0 = time.time()
raw = open(SEED, 'rb').read()
sha = hashlib.sha256(raw).hexdigest()
doc = json.loads(raw)
pts = np.array(doc['points'], dtype=np.int64)
print("seed sha256", sha)
print("M", len(pts), "claimed", doc['claimed_M'], "shape", pts.shape)
assert len(pts) == 134705

c_idx = enc(pts[:, :5])
y_idx = enc(pts[:, 5:])
used, scount = np.unique(c_idx, return_counts=True)
print("used first-layer cosets", len(used), "|S_c| min/max", scount.min(), scount.max())
hist = {}
for v in scount:
    hist[int(v)] = hist.get(int(v), 0) + 1
print("|S_c| histogram:", dict(sorted(hist.items())))

# offsets in Z7^5 for {-1,0,1}^5
offs = np.array(np.meshgrid(*[[-1,0,1]]*5, indexing='ij')).reshape(5,-1).T.astype(np.int64)  # 243 x 5
assert offs.shape == (243,5)

# packed bitset B[c] over y in Z7^5
W = (N + 63)//64
B = np.zeros((N, W), dtype=np.uint64)
# expand each seed point y -> y + offsets, set in row c
# chunk for memory
CH = 20000
for s in range(0, len(pts), CH):
    cc = c_idx[s:s+CH]
    yy = pts[s:s+CH, 5:]
    for o in offs:
        yo = (yy + o) % 7
        yi = (yo * POW).sum(axis=1)
        np.bitwise_or.at(B, (cc, yi >> 6), (np.uint64(1) << (yi & 63).astype(np.uint64)))
print("B built", round(time.time()-t0, 1), "s, nonzero words", int(np.count_nonzero(B)))

# forbidden[c] = OR_{delta} B[c+delta]
digits = np.stack([(np.arange(N) // (7**k)) % 7 for k in range(5)], axis=1).astype(np.int64)
forbidden = np.zeros((N, W), dtype=np.uint64)
for o in offs:
    sd = (digits + o) % 7
    si = (sd * POW).sum(axis=1)
    forbidden |= B[si]
print("forbidden built", round(time.time()-t0, 1), "s")

pop = np.bitwise_count(forbidden).sum(axis=1).astype(np.int64)
Fcnt = N - pop
print("total single-point-addable points:", int(Fcnt.sum()))
print("cosets with Fcnt>0:", int((Fcnt>0).sum()), "max Fcnt", int(Fcnt.max()))
for thr in [1,10,50,100,200,300,350,367,388,400]:
    print(f"  cosets with |F_c| >= {thr}: {int((Fcnt>=thr).sum())}")
order = np.argsort(-Fcnt)
print("top 30 cosets (idx, |F_c|, seed_size or 0):")
sc_map = dict(zip(used.tolist(), scount.tolist()))
for idx in order[:30]:
    print("  ", int(idx), int(Fcnt[idx]), sc_map.get(int(idx), 0))

# save per-coset F counts and the packed bitsets for follow-up
np.save(OUT + "/Fcnt.npy", Fcnt)
np.save(OUT + "/forbidden.npy", forbidden)
h = {"seed_sha256": sha, "M": len(pts), "used_cosets": len(used),
     "total_single_addable": int(Fcnt.sum()),
     "cosets_with_addable": int((Fcnt>0).sum()),
     "max_Fcnt": int(Fcnt.max()),
     "thresholds": {str(t): int((Fcnt>=t).sum()) for t in [1,10,50,100,200,300,350,367,388,400]},
     "top30": [[int(int2), int(Fcnt[int2]), sc_map.get(int(int2), 0)] for int2 in order[:30]]}
with open(OUT + "/whole_coset_summary.json", "w") as f:
    json.dump(h, f, indent=1)
print("saved", round(time.time()-t0, 1), "s")
