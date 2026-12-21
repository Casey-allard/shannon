"""Exhaustive small-exchange scan for the d=8 M=12143 seed.

For R subset of S (|R| = r <= T) the candidates that can enter after removing R
are F_R = {p not in S : C(p) := S cap N[p] subseteq R}.  If MIS(F_R) >= r+1 then
S' = (S \\ R) union Q is an independent set of size > M.

We enumerate every R that occurs as an exact conflict set C(p) of a candidate
with forb[p] <= T (any improving move has some p in Q, so its R contains C(p);
here we test R = C(p) itself and also all candidate conflict sets contained in it
through the subset-subset gather).  For every such R we compute F_R exactly
from the stored conflict sets and solve MIS exactly on the compatibility graph.

Run:
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error small_exchange_scan.py 5
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z7lib as Z

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', '..', 'seeds', 'd8_M12143.txt'))
WORK = os.path.join(HERE, 'work')
T = int(sys.argv[1]) if len(sys.argv) > 1 else 5
OUTJSON = os.path.join(WORK, f'small_exchange_scan_T{T}.json')

t0 = time.time()
pts = Z.load_seed(SEED)
M = len(pts)
idx = Z.encode(pts)
forb = Z.build_forb_idx(idx)
coords = pts.astype(np.int64)
occ = np.zeros(Z.TOTAL, dtype=bool)
occ[idx] = True
nbr = Z.Nbr()
print(f"loaded seed M={M}, forb built ({time.time()-t0:.2f}s)")

# --- collect (p, x) incidence for every grid point p with forb[p] <= T ---
t1 = time.time()
P_parts = []
X_parts = []
f_flat = forb.ravel()
for xi in range(M):
    nf = nbr(int(idx[xi]), coords[xi])
    v = f_flat[nf]
    sel = nf[v <= T]
    P_parts.append(sel)
    X_parts.append(np.full(sel.size, xi, dtype=np.int32))
P = np.concatenate(P_parts)
X = np.concatenate(X_parts)
del P_parts, X_parts
order = np.argsort(P, kind='stable')
P = P[order]
X = X[order]
del order
bnd = np.flatnonzero(np.r_[True, P[1:] != P[:-1]])
starts = bnd
ends = np.r_[bnd[1:], P.size]
upoints = P[starts]
ulen = ends - starts
# verify grouped size equals forb
assert np.array_equal(ulen.astype(np.int64), f_flat[upoints].astype(np.int64)), "conflict-set size mismatch"
nonocc = ~occ[upoints]
upoints = upoints[nonocc]
starts = starts[nonocc]
ends = ends[nonocc]
ulen = ulen[nonocc]
print(f"incidence collected in {time.time()-t1:.2f}s; pool size={upoints.size}, "
      f"by forb: {np.bincount(ulen).tolist()}")

# candidate coordinates and conflict sets (tuple of S indices)
upc = Z.decode(upoints)
csets = []
for s, e in zip(starts.tolist(), ends.tolist()):
    csets.append(tuple(np.sort(X[s:e]).tolist()))

# --- helpers ---
def compat_matrix(cand_pos):
    """cand_pos: list of indices into pool arrays; returns bitmask adjacency of
    compatibility (non-conflict) among them."""
    n = len(cand_pos)
    cc = upc[cand_pos]
    if n <= 1:
        return [0] * n
    diff = np.abs(cc[:, None, :] - cc[None, :, :])
    dist = np.minimum(diff, Z.SEVEN - diff)
    conf = (dist <= 1).all(axis=2)
    compat = ~conf
    np.fill_diagonal(compat, False)
    adj = []
    for i in range(n):
        bits = 0
        row = compat[i]
        for j in np.flatnonzero(row).tolist():
            bits |= (1 << j)
        adj.append(bits)
    return adj


def check_R(R, pool_indices):
    """R: tuple of S indices (sorted); pool_indices: list of pool indices that
    are candidates with C(p) subseteq R.  Returns (r, mis, chosen_pool_indices)."""
    r = len(R)
    if not pool_indices:
        return r, 0, []
    adj = compat_matrix(pool_indices)
    m, chosen_bits = Z.mis_exact_with_set(adj)
    chosen = [pool_indices[i] for i in range(len(pool_indices)) if (chosen_bits >> i) & 1]
    return r, m, chosen


# --- group candidates by exact conflict set ---
t2 = time.time()
by_key = {}
for i, cs in enumerate(csets):
    by_key.setdefault(cs, []).append(i)
print(f"grouped into {len(by_key)} distinct conflict sets ({time.time()-t2:.2f}s)")

# --- 1-for-2 dedicated diagnostic ---
excl = {k[0]: v for k, v in by_key.items() if len(k) == 1}
n_x_multi = sum(1 for v in excl.values() if len(v) >= 2)
print(f"occupied x with >=2 exclusive candidates: {n_x_multi}")
improve = None
best_gain = 0
r_stats = {}


def subsets_of(R):
    """all non-empty subsets of tuple R as sorted tuples (r<=T, small)."""
    r = len(R)
    for mask in range(1, 1 << r):
        yield tuple(R[j] for j in range(r) if (mask >> j) & 1)


t3 = time.time()
keys_by_r = {}
for k in by_key:
    keys_by_r.setdefault(len(k), []).append(k)
print("keys by size:", {r: len(v) for r, v in sorted(keys_by_r.items())})

for r in range(1, T + 1):
    nchecked = 0
    nmax = 0
    example = None
    for R in keys_by_r.get(r, []):
        # gather all pool candidates whose exact conflict set is a subset of R
        pool_indices = []
        for sub in subsets_of(R):
            lst = by_key.get(sub)
            if lst:
                pool_indices.extend(lst)
        rr, m, chosen = check_R(R, pool_indices)
        nchecked += 1
        if m > nmax:
            nmax = m
            example = (R, m, chosen)
        if m >= r + 1 and improve is None:
            improve = (R, chosen, m)
    r_stats[r] = {"R_checked": nchecked, "max_MIS_size": int(nmax), "maxR": r}
    print(f"r={r}: checked {nchecked} R-sets, max MIS in F_R = {nmax} "
          f"({time.time()-t3:.1f}s elapsed)")
    if improve is not None:
        break

result = {
    "T": T, "M": M, "pool_size": int(upoints.size),
    "r_stats": {str(k): v for k, v in r_stats.items()},
    "improved": improve is not None,
}
if improve is not None:
    R, chosen, m = improve
    new_points = [pts[i] for i in range(M) if i not in set(R)] + [upc[c] for c in chosen]
    new_pts = np.array(new_points, dtype=np.int64)
    assert new_pts.shape[0] == M - len(R) + len(chosen) > M
    # write candidate witness (to be independently verified)
    wid = f"lq-p1-w17-d8-M{new_pts.shape[0]}-small-exch"
    wobj = {
        "witness_id": wid,
        "kind": "discrete_z7",
        "d": 8,
        "claimed_M": int(new_pts.shape[0]),
        "points": new_pts.tolist(),
        "source": {"pod": "pod1_lower_records", "agent": "lq-p1-w17",
                   "method": f"exhaustive {len(R)}-for-{len(chosen)} exchange from d8 M=12143 seed"},
        "notes": f"R={list(R)}; inserted {len(chosen)} points. NOT yet independently verified by verifier.",
    }
    cand_path = os.path.join(HERE, f"witness_d8_M{new_pts.shape[0]}_candidate.json")
    with open(cand_path, 'w') as f:
        json.dump(wobj, f)
    result["new_M"] = int(new_pts.shape[0])
    result["R"] = list(R)
    result["n_inserted"] = len(chosen)
    result["candidate_witness"] = cand_path
    print("IMPROVEMENT FOUND:", result["new_M"], "R=", R, "inserted", len(chosen))
else:
    print("no improving exchange found up to r =", T)

with open(OUTJSON, 'w') as f:
    json.dump(result, f, indent=1)
print("wrote", OUTJSON, f"total {time.time()-t0:.1f}s")
