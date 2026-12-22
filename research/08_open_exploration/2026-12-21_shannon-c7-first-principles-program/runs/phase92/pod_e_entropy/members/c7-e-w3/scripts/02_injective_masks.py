#!/usr/bin/env python3
"""02: exact structure of injections of D7721 projections.

A prefix mask S (set of coordinates) is INJECTIVE if the projection
D -> {-1,0,1}^S is injective.  If S is injective, every block is a singleton,
so cost_phi(S,j)=cost_R2(S,j)=cost_RJ(S,j)=0 for all j not in S (C=1).
Hence the exact order DP only needs states S that are NON-injective (plus
transitions to an injective superset, which terminate with zero remaining
cost).

Non-injective masks = union over pairs {d,d'} of all subsets of their
agreement mask A(d,d') = {j : d_j = d'_j}.  We compute all agreement masks
from the 7721 rows, build a boolean array of size 2^21, and apply a downward
SOS closure.  This is exact.
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib92 as L
OUT = os.path.join(os.path.dirname(HERE), "outputs")
N = 21
NMASK = 1 << N

t0 = time.time()
K = np.array(L.K21, dtype=np.int64)
D, wt = L.mitm_D(K, split=10)
m = len(D)
Dg = (D.astype(np.int64) + 1).astype(np.uint8)
eq_counts = np.zeros(N + 1, dtype=np.int64)
uniq_agr = {}
Agrs = []
t1 = time.time()
for i in range(m):
    eq = (Dg[i + 1:] == Dg[i][None, :])
    bits = (eq.astype(np.uint32) << np.arange(N, dtype=np.uint32)[None, :])
    mask = bits.sum(axis=1, dtype=np.uint32)
    Agrs.append(mask)
    u, c = np.unique(mask, return_counts=True)
    for uu, cc in zip(u.tolist(), c.tolist()):
        uniq_agr[uu] = uniq_agr.get(uu, 0) + cc
Agrs = np.concatenate(Agrs)
print("pairs", len(Agrs), "distinct agreement masks", len(uniq_agr), "t=%.1f" % (time.time() - t1), flush=True)
keys = np.array(list(uniq_agr.keys()), dtype=np.int64)
cnts = np.array(list(uniq_agr.values()), dtype=np.int64)
pc = np.array([int(k).bit_count() for k in keys])
dist = {}
for k in range(N + 1):
    sel = pc == k
    if sel.any():
        dist[str(k)] = {"distinct_masks": int(sel.sum()), "pairs": int(cnts[sel].sum())}
        print("  pc %2d: distinct %6d pairs %9d" % (k, int(sel.sum()), int(cnts[sel].sum())), flush=True)

# downward closure: bad[S] = 1 iff S is a subset of at least one agreement mask
bad = np.zeros(NMASK, dtype=np.bool_)
bad[keys] = True
bad[NMASK - 1] = False  # full mask never an agreement mask of distinct rows
for b in range(N):
    a = bad.reshape(-1, 2, 1 << b)
    a[:, 0, :] |= a[:, 1, :]
print("SOS closure done t=%.1f; non-injective masks=%d (%.4f%% of 2^21)" %
      (time.time() - t0, int(bad.sum()), 100.0 * bad.sum() / NMASK), flush=True)
print("full mask injective:", not bool(bad[NMASK - 1]), flush=True)

# counts / transitions
masks = np.nonzero(bad)[0].astype(np.int64)
pc_bad = np.array([int(x).bit_count() for x in masks.tolist()], dtype=np.int64)
by_pc = {}
for k in range(N + 1):
    c = int((pc_bad == k).sum())
    if c:
        by_pc[str(k)] = c
# transitions from non-injective S to T=S|bit: count ones that stay non-injective
trans_non_to_non = 0
trans_non_to_inj = 0
trans_all = 0
for k in range(N):
    Ms = masks[pc_bad == k]
    for j in range(N):
        T = Ms | (1 << j)
        ok = (Ms >> j) & 1 == 0
        Ts = T[ok]
        if len(Ts) == 0:
            continue
        n2 = int(bad[Ts].sum())
        trans_non_to_non += n2
        trans_non_to_inj += int(len(Ts) - n2)
        trans_all += int(len(Ts))
print("non-injective masks:", len(masks), "by popcount:", by_pc, flush=True)
print("transitions from non-injective states: total=%d stay_noninj=%d ->inj=%d" %
      (trans_all, trans_non_to_non, trans_non_to_inj), flush=True)
# check: every cost nonzero only via non-singleton blocks; non-injective mask count by popcount

res = {
 "n": N, "m": m, "num_masks": NMASK,
 "agreement_mask_distribution": dist,
 "total_pairs": int(len(Agrs)),
 "noninjective_mask_count": int(bad.sum()),
 "noninjective_by_popcount": by_pc,
 "full_mask_injective": bool(not bad[NMASK - 1]),
 "max_agreement_popcount": int(pc.max()),
 "transitions_from_noninjective": {
    "total": trans_all, "to_noninjective": trans_non_to_non,
    "to_injective_terminal": trans_non_to_inj},
 "reduction": {
    "states_factor": round(NMASK / max(1, int(bad.sum())), 2),
    "transitions_factor": round((N * (1 << (N - 1))) / max(1, trans_all), 2)},
 "seconds": round(time.time() - t0, 2),
}
np.save(os.path.join(OUT, "noninjective_masks_bool.npy"), bad)
np.save(os.path.join(OUT, "agreement_masks_unique.npy"), np.unique(Agrs))
with open(os.path.join(OUT, "02_injective_masks.json"), "w") as f:
    json.dump(res, f, indent=1)
print(json.dumps(res["reduction"], indent=1))
