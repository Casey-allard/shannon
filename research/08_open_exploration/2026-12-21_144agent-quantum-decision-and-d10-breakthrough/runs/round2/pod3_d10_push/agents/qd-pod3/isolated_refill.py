#!/usr/bin/env python3
r"""Lead R2: drop one used coset c of the 134753 witness and refill its neighbours.

For each used first-layer coset c (first the 32 isolated full 367-cosets):
for every unused d in N(c)\{c}, compute
   allowed_d = Z7^5 \ union_{c' in used_neighbors(d), c' != c} exp(S_{c'})
Then greedily/approximately find independent sets in allowed_d, and look for
pairs/triples of pairwise non-confusable d's whose total size exceeds |S_c|.
Any witness is materialized explicitly and pinned-verified separately.
All exact integer bitsets; corrected 1-D masks.
"""
import json, time, hashlib, itertools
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
shift = [((digits + o) % 7 * POW).sum(axis=1) for o in offs]

# box count of used cosets -> cnt; isolated used: cnt==1
ind = np.zeros(N, dtype=np.int64); ind[used] = 1
arr = ind.reshape(7,7,7,7,7).copy()
for ax in range(5):
    arr = np.roll(arr,1,axis=ax) + arr + np.roll(arr,-1,axis=ax)
cnt = arr.reshape(-1)
iso = used[cnt[used] == 1].tolist()
used_set = set(used.tolist())
print("isolated", len(iso), round(time.time()-t0,1), flush=True)

# used neighbors for all d in N(c) needed: build map for all d appearing
def neighbors_of(d):
    return [int(s[d]) for s in shift if int(s[d]) in used_set]

def words_of(idx_list, mask=True):
    a = np.zeros(W, dtype=np.uint64)
    for c in idx_list:
        a |= B[c]
    a[W-1] &= mask_last
    return a

def mis_greedy(inv_bits, nbr_table, npass, rng):
    aidx = np.nonzero(np.unpackbits(inv_bits.view(np.uint8), bitorder='little')[:N].astype(bool))[0]
    if len(aidx) == 0:
        return []
    best = []
    for p in range(npass):
        order = aidx if p == 0 else aidx[rng.permutation(len(aidx))]
        forb = np.zeros(N, dtype=bool)
        sel = []
        for y in order.tolist():
            if not forb[y]:
                sel.append(y); forb[nbr_table[y]] = True
        if len(sel) > len(best):
            best = sel
    return best

# neighbourhood index table for greedy (only needed for big masks)
nbr_tab = None
def build_nbr():
    global nbr_tab
    nbr_tab = (((digits[:, None, :] + offs[None, :, :]) % 7) * POW).sum(axis=2).astype(np.int32)

rng = np.random.default_rng(777)
report = {}
for c in iso:
    used_nb = neighbors_of(c)
    others_map = {}
    cand = []
    for d in shift:
        di = int(d[c])
        if di == c or di in used_set:
            continue
        nb = neighbors_of(di)
        assert c in nb
        others = [x for x in nb if x != c]
        acc = words_of(others)
        allowed = N - int(np.bitwise_count(acc).sum())
        others_map[di] = (allowed, others)
        cand.append((allowed, di, others))
    cand.sort(reverse=True)
    top = [(int(a), int(di), len(o)) for a, di, o in cand[:10]]
    report[int(c)] = {"n_used_neighbors": len(used_nb), "top": top}
    print(f"c={c} |S|={sc_map[c]} n_cand={len(cand)} top(allowed,d,#others)={top[:6]}", flush=True)
print("scan done", round(time.time()-t0,1))

# Greedy on the largest allowed masks for the best isolated c's
build_nbr()
all_best = []
for c in iso:
    cand = []
    for d in shift:
        di = int(d[c])
        if di == c or di in used_set:
            continue
        nb = neighbors_of(di)
        others = [x for x in nb if x != c]
        acc = words_of(others)
        allowed = N - int(np.bitwise_count(acc).sum())
        cand.append((allowed, di, others, acc))
    cand.sort(reverse=True)
    for allowed, di, others, acc in cand[:6]:
        if allowed < 5000:
            continue
        inv = ~acc
        inv[W-1] &= mask_last
        sel = mis_greedy(inv, nbr_tab, 40, rng)
        all_best.append({"c": int(c), "d": int(di), "allowed": int(allowed), "others": [int(x) for x in others],
                         "greedy_size": len(sel)})
        print(f"  c={c} d={di} allowed={allowed} n_others={len(others)} greedy={len(sel)}", flush=True)
with open(OUT + "/isolated_refill_greedy.json", "w") as f:
    json.dump({"scan": report, "greedy": all_best}, f, indent=1)
print("done", round(time.time()-t0,1))
