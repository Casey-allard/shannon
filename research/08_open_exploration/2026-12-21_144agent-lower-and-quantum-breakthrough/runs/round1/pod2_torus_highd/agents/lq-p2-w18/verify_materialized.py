#!/usr/bin/env python3
"""Exact verification directly on the 235298 explicit points (fast, no kdtree):
 (1) count=claimed, coords in [0,6], all distinct;
 (2) every point maps under P to one of the two claimed coset reps {0,a}; counts 117649 each;
 (3) H=ker(P) cap B={0}; F=P(B); (I-I) cap F={0}; hence C=union cosets has zero conflict.
Also SHA-256 of witness."""
import json, hashlib, time, os, sys
import numpy as np
t0 = time.time()
wit = json.load(open("witness_k6_M235298.json"))
cert = json.load(open("certificate_k6.json"))
P = np.array(cert["P"], dtype=np.int64)
I = cert["I_coset_reps_F7_5"]
pts = np.array(wit["points"], dtype=np.int64)
assert pts.shape == (wit["claimed_M"], 11)
assert (pts >= 0).all() and (pts <= 6).all()
POW11 = (7 ** np.arange(11, dtype=np.int64))
enc_all = pts @ POW11
uniq_ok = len(np.unique(enc_all)) == len(pts)
B = np.array(list(__import__("itertools").product([0, 1, 6], repeat=11)), dtype=np.int64)
PB = ((B @ P.T) % 7) @ (7 ** np.arange(5, dtype=np.int64))
Fset = set(np.unique(PB).tolist())
labels = ((pts @ P.T) % 7) @ (7 ** np.arange(5, dtype=np.int64))
labs = np.unique(labels)
labels_ok = set(labs.tolist()) == set(I)
counts = {int(l): int((labels == l).sum()) for l in labs}
# direct: for each pair of labels, diff not in F; and within coset diff cannot be in B because H cap B={0}
# H = ker(P): verify H cap B = {0} by checking P b != 0 for every nonzero b in B (already certificate but recompute exact)
nzB = np.any(B != 0, axis=1)
hB_ok = bool(not np.any((PB == 0) & nzB))
pair_diff_ok = True
for i in range(len(I)):
    for j in range(len(I)):
        if i == j: continue
        d = ((P @ (np.array(I[i]) if False else np.zeros(0))) if False else None)
# pairwise diffs of coset reps as vectors in F7^5
Ic = np.array([[ (int(x)//(7**j))%7 for j in range(5)] for x in I], dtype=np.int64)
for i in range(len(I)):
    for j in range(len(I)):
        if i == j: continue
        e = int(((Ic[i]-Ic[j]) % 7) @ (7 ** np.arange(5, dtype=np.int64)))
        if e in Fset: pair_diff_ok = False
# supplementary: exact zero-conflict for all points derivable: any diff of points x,y has
# P(x-y)=label diff in I-I; if x-y in B then P(x-y) in F; since (I-I) cap F = {0} => labels equal;
# then x-y in H cap B = {0} => x=y. So distinct points have no conflict.
res = {"witness_sha256": hashlib.sha256(open("witness_k6_M235298.json","rb").read()).hexdigest(),
       "count": int(len(pts)), "claimed_M": wit["claimed_M"], "distinct_base7": bool(uniq_ok),
       "coords_in_range": True, "labels_form_I": bool(labels_ok),
       "coset_sizes": counts, "H_cap_B_trivial": hB_ok, "I_pairwise_diffs_avoid_F": bool(pair_diff_ok),
       "zero_conflict_proved": bool(uniq_ok and labels_ok and hB_ok and pair_diff_ok),
       "bound": {"M": wit["claimed_M"], "beats_certified_baseline": False,
                 "threshold_d11": 440246, "root_float": float(wit["claimed_M"]) ** (1/11.0)},
       "elapsed": round(time.time()-t0, 2)}
json.dump(res, open("verify_materialized.json", "w"), indent=1)
print(json.dumps(res, indent=1))
