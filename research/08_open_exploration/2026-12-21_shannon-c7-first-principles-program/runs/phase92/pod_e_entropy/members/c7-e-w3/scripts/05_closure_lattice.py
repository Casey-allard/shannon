#!/usr/bin/env python3
"""05: independent derivation/verification of the closure-lattice compression.

For a prefix set S, let P_S be the partition of D into atoms of the
projection on S.  Define Cl(S) = { j : P_{S u {j}} = P_S } (coordinates
constant on every S-block).  Adding j in Cl(S) costs zero and refines no
block; moreover Cl is a closure operator (extensive, idempotent, monotone),
so every order can be saturated to a chain of closed sets with identical
R_phi/R2/R_J cost.  DP over the closed-set lattice is therefore exact and
far smaller than 2^21.

Tests: Cl(S) computed via pair agreement masks:
  j notin Cl(S) <=> exists pair agreeing on S and differing at j
             <=> S subset of some agreement mask M with j notin M.
Use downward SOS per coordinate j.  Check S subset Cl(S), idempotence,
count closed states, compare with w2's independently found 108506.
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
N = 21; NMASK = 1 << N
t0 = time.time()
U = np.load(os.path.join(OUT, "agreement_masks_unique.npy")).astype(np.int64)
print("unique agreement masks", len(U), flush=True)
clbits = np.zeros(NMASK, dtype=np.uint32)
allmask = (1 << N) - 1
t1 = time.time()
for j in range(N):
    bad = np.zeros(NMASK, dtype=np.bool_)
    sel = U[((U >> j) & 1) == 0]
    bad[sel] = True
    for b in range(N):
        a = bad.reshape(-1, 2, 1 << b)
        a[:, 0, :] |= a[:, 1, :]
    clbits |= ((~bad).astype(np.uint32) << j)
    print("j=%d done t=%.1f" % (j, time.time() - t1), flush=True)
idx = np.arange(NMASK, dtype=np.uint32)
# extensive: S subset Cl(S)
ext = bool(np.all((clbits & idx) == idx))
closed = (clbits == idx)
closed_mask = np.nonzero(closed)[0].astype(np.int64)
nclosed = int(closed.sum())
# idempotence: Cl(Cl(S)) == Cl(S)
idem = bool(np.array_equal(clbits[clbits.astype(np.int64)], clbits))
# Cl(full)=full
full = NMASK - 1
res = {
 "n": N, "unique_agreement_masks": int(len(U)),
 "closed_states": nclosed,
 "matches_w2_108506": nclosed == 108506,
 "extensive": ext, "idempotent": idem,
 "Cl_full_is_full": int(clbits[full]) == full,
 "Cl_root": int(clbits[0]),
 "closed_by_popcount": {str(k): int((np.array([int(x).bit_count() for x in closed_mask.tolist()]) == k).sum())
                        for k in range(N + 1)},
 "closed_max_popcount": int(max(int(x).bit_count() for x in closed_mask.tolist())),
 "seconds": round(time.time() - t0, 2),
}
# edge count on closed lattice: from each closed S, for each j not S,
# target = Cl(S u {j}); count distinct targets (parallel edges count once?
# cost for j is associated with target; w2 edges=1391517)
# compute cheaply using clbits
edge_count = 0
for S in closed_mask.tolist():
    if S == full:
        continue
    targets = set()
    for j in range(N):
        if not ((S >> j) & 1):
            T = int(clbits[S | (1 << j)])
            targets.add(T)
    edge_count += len(targets)
res["closed_edges_distinct_targets"] = int(edge_count)
res["w2_edges"] = 1391517
res["matches_w2_edges"] = int(edge_count) == 1391517
np.save(os.path.join(OUT, "closure_bits.npy"), clbits)
print(json.dumps({k: v for k, v in res.items() if k != "closed_by_popcount"}, indent=1))
print("closed_by_popcount", res["closed_by_popcount"])
with open(os.path.join(OUT, "05_closure_lattice.json"), "w") as f:
    json.dump(res, f, indent=1)
