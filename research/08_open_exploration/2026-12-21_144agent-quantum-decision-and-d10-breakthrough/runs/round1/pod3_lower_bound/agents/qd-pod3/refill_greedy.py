#!/usr/bin/env python3
r"""Lead seat (d10): randomized greedy independent-set refill on large allowed cosets.

For the used first-layer cosets of the d10 seed with large allowed(c)
(size-358 and size-363 fibers), search for an independent set in allowed(c)
larger than the old fiber.  Exact feasibility checking of each found set.
"""
import json, sys, time, hashlib
import numpy as np

CAMP = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
OUT = CAMP + "/runs/round1/pod3_lower_bound/agents/qd-pod3"
SEED = CAMP + "/seeds/d10_M134705.json"
N = 16807
W = (N + 63)//64
POW = np.array([7**k for k in range(5)], dtype=np.int64)

def dec(idx):
    idx = np.asarray(idx, dtype=np.int64)
    return np.stack([(idx // (7**k)) % 7 for k in range(5)], axis=-1)

seed_path = sys.argv[1] if len(sys.argv) > 1 else SEED
tag = sys.argv[2] if len(sys.argv) > 2 else "M134705"
maxcos = int(sys.argv[3]) if len(sys.argv) > 3 else 100
npass = int(sys.argv[4]) if len(sys.argv) > 4 else 60

t0 = time.time()
with open(seed_path, 'rb') as f:
    doc = json.loads(f.read())
pts = np.array(doc['points'], dtype=np.int64)
Mseed = len(pts)
c_idx = (pts[:, :5] * POW).sum(axis=1)
y_idx = (pts[:, 5:] * POW).sum(axis=1)
used, scount = np.unique(c_idx, return_counts=True)
sc_map = dict(zip(used.tolist(), scount.tolist()))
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

def allowed_bool(c):
    acc = np.zeros(W, dtype=np.uint64)
    for o in offs:
        if (o == 0).all():
            continue
        sd = (digits + o) % 7
        si = (sd * POW).sum(axis=1)
        acc |= B[si[c]]
    acc[W-1] &= mask_last
    inv = ~acc
    inv[W-1] &= mask_last
    return np.unpackbits(inv.view(np.uint8), bitorder='little')[:N].astype(bool)

# neighborhood index table
nbr = (((digits[:, None, :] + offs[None, :, :]) % 7) * POW).sum(axis=2).astype(np.int32)
print("setup", round(time.time()-t0,1), "seed M", Mseed, "used", len(used))

big = [c for c in used.tolist() if sc_map[c] > 100]
# process largest-fiber first
big = sorted(big, key=lambda c: -sc_map[c])[:maxcos]
rng = np.random.default_rng(12345)
results = []
for c in big:
    A = allowed_bool(c)
    aidx = np.nonzero(A)[0]
    best = 0; bestsel = None
    for p in range(npass):
        order = aidx if p == 0 else aidx[rng.permutation(len(aidx))]
        forb = np.zeros(N, dtype=bool)
        sel = []
        for y in order.tolist():
            if not forb[y]:
                sel.append(y)
                forb[nbr[y]] = True
        if len(sel) > best:
            best = len(sel); bestsel = sel
    k = int(sc_map[c])
    results.append({"c": int(c), "seed_size": k, "allowed": int(A.sum()),
                    "greedy_max": int(best), "gain": int(best-k)})
    if best > k:
        print("GAIN c=", c, "seed", k, "allowed", int(A.sum()), "greedy", best,
              "gain", best-k, round(time.time()-t0,1), flush=True)
with open(OUT + f"/refill_greedy_{tag}.json", "w") as f:
    json.dump(results, f, indent=1)
print("done", tag, "cosets", len(results), "max gain", max([r["gain"] for r in results], default=None),
      "positive gains", sum(1 for r in results if r["gain"] > 0), round(time.time()-t0,1))
