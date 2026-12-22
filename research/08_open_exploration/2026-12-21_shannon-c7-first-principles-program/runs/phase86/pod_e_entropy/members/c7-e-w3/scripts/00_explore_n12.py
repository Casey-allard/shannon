#!/usr/bin/env python3
"""Exploration: compute n12 invariants for pinning in baseline_data_12.py."""
import hashlib
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L
import hit_lib as H
import mitm_lib as M

K = np.array([
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
], dtype=np.int64)
n = 12
r = 4
R, piv = L.rref_gf7(K)
print("is_rref", L.is_rref(K))
print("rank", len(piv), "piv", piv)
hit = H.scan_hitting(K, chunk=200000, collect=True)
print("bad", hit["bad"], "nonzero", hit["nonzero"], "crit", len(hit["crit_col"]))
print("hit_hist", {int(k): int(v) for k, v in enumerate(hit["hit_hist"]) if v})
print("hits_by_coord", hit["hits_by_coord"].tolist())
print("hit_min", hit["hit_min"], "hit_max", hit["hit_max"], "hit_sum", hit["hit_exact_sum"])
cby = {int(j): int(np.sum(hit["crit_col"] == j)) for j in range(n)}
print("crit_by_col", cby)
print("crit vals", {int(v): int(c) for v, c in zip(*np.unique(hit["crit_val"], return_counts=True))})
hb = L.hitting_brute(K)
print("brute bad", hb["bad"], "hist", hb["hit_hist"])
hp = L.hitting_projective(K)
print("proj", hp)
D, wt = L.mitm_D(K, split=(6, 6), return_weights=True)
Df, wtf = M.mitm_D_fast(K, split=(6, 6))
print("D", D.shape, "eq fast", L.set_equal_rows(D, Df), np.array_equal(wt, wtf))
wh = L.weight_hist(wt, n)
print("weight_hist", wh)
print("sha D", hashlib.sha256("\n".join(" ".join(str(int(x)) for x in row) for row in D[np.argsort(L.row_keys_int(D), kind="stable")]).encode()).hexdigest())
print("sha K", hashlib.sha256(json.dumps(K.tolist()).encode("ascii")).hexdigest())
hdp = L.dp_D_hist(K)
print("dp hist", [int(x) for x in hdp], "sum", int(sum(hdp)))
Dfull = L.full_scan_D(K)
print("full scan", Dfull.shape, "eq", L.set_equal_rows(D, Dfull))
tf = L.trie_float(D, want_levels=True)
print("nodes", tf["nodes"])
print("float", {k: repr(float(tf[k])) for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]})
print("Ephi_levels", [float(x) for x in tf["Ephi_levels"]])
print("EL_levels", [float(x) for x in tf["EL_levels"]])
print("EC", [float(x) for x in tf["EC"]])
for prec in [80, 120, 160]:
    getcontext().prec = prec
    td = L.trie_decimal(D, prec=prec)
    print("prec", prec, {k: format(td[k], ".120g") for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]})
# order DP exact subset over all orders? first check identity vs some sample orders
for pi in [[0,1,2,3,4,5,6,7,8,9,10,11], [0,1,8,3,4,11,10,9,7,6,5,2], [11,10,9,8,7,6,5,4,3,2,1,0]]:
    t2 = L.trie_float(D, order=np.array(pi))
    print("order", pi, "Rphi", repr(float(t2["R_phi"])), "R2", repr(float(t2["R2"])), "RJ", repr(float(t2["R_J"])))
# critical values
print("crit first 10", list(zip(hit["crit_coeff"][:10].astype(int).tolist(), hit["crit_col"][:10].astype(int).tolist(), hit["crit_val"][:10].astype(int).tolist())))
