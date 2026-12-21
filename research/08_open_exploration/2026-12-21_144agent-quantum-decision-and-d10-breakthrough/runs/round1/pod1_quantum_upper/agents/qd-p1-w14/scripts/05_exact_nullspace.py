#!/usr/bin/env python3
"""Exact rational RREF / nullspace parameterization of the 746-row augmented equality system.
Reads outputs/augmented_rows_all.npz + labels; writes
  outputs/augmented_nullspace_exact.npz  (exact integer numerator/denominator sparse entries)
  outputs/augmented_nullspace_T_float.npz (float64 CSR T, 4957 x 4211)
  outputs/exact_nullspace_report.json
"""
from __future__ import annotations
import json, sys, time
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy import sparse as sp

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
A_all = sp.load_npz(OUT / "augmented_rows_all.npz").tocsr()
with open(OUT / "augmented_rows_labels.json") as f:
    L = json.load(f)
labels = L["labels"]; groups = L["groups"]
with np.load(OUT / "augmented_rows_meta.npz", allow_pickle=True) as z:
    xzero_cols = [int(x) for x in z["xzero_cols"]]
    e_extra_cols = [int(x) for x in z["e_extra_cols"]]
    t_extra_cols = [int(x) for x in z["t_extra_cols"]]
zero_cols = set(xzero_cols) | set(e_extra_cols) | set(t_extra_cols)
n = A_all.shape[1]
assert n == 4957 and A_all.shape[0] == 778
rows_by_group = {}
for i, g in enumerate(groups):
    rows_by_group.setdefault(g, []).append(i)

def rref(rows_in, cols_local, name):
    """Exact Gauss-Jordan over Q; rows_in list of dict local_col -> int."""
    t0 = time.time()
    rows = [{int(c): Fraction(int(v)) for c, v in r.items()} for r in rows_in]
    nr = len(rows); r = 0; pivots = []
    for c in cols_local:
        p = None
        for i in range(r, nr):
            if rows[i].get(c, 0) != 0:
                p = i; break
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        pr = rows[r]; pv = pr[c]
        if pv != 1:
            pr = {cc: vv / pv for cc, vv in pr.items()}
            rows[r] = pr
        for i in range(nr):
            if i == r: continue
            f = rows[i].get(c, 0)
            if not f: continue
            ri = rows[i]
            for cc, vv in pr.items():
                nv = ri.get(cc, 0) - f * vv
                if nv: ri[cc] = nv
                elif cc in ri: del ri[cc]
        pivots.append(c); r += 1
        if r == nr: break
    for i in range(r, nr):
        assert len(rows[i]) == 0, (name, "dependent leftover nonempty", i)
    print(f"  RREF {name}: rows {nr} pivots {len(pivots)} free {len(cols_local)-len(pivots)} time {time.time()-t0:.1f}s", flush=True)
    return rows[:r], pivots

# family definitions: (name, global col list, row groups, expected rank)
fams = [
    ("old", list(range(0, 392)), [0], 27),
    ("X", list(range(392, 412)), [2], 1),
    ("E", list(range(412, 1875)), [3], 54),
    ("T", list(range(1875, 4957)), [4, 5], 112),
]
exact_report = {"families": {}, "zero_fixed_cols": len(zero_cols)}
T_entries = []  # (global row, free_col_global_index, Fraction)
free_global = []
rref_store = {}
for name, gcols, grps, expect in fams:
    gcols = [c for c in gcols if c not in zero_cols]
    loc = {c: i for i, c in enumerate(gcols)}
    rids = []
    for g in grps:
        rids += rows_by_group.get(g, [])
    Acsr = A_all.tocsr()
    rows_in = []
    for i in rids:
        s, e = Acsr.indptr[i], Acsr.indptr[i + 1]
        row = {}
        for c, v in zip(Acsr.indices[s:e].tolist(), Acsr.data[s:e].tolist()):
            if c in loc:
                row[loc[c]] = int(v)
        if row: rows_in.append(row)
    R, piv = rref(rows_in, list(range(len(gcols))), name)
    assert len(piv) == expect, (name, len(piv), expect)
    pivset = set(piv)
    free_local = [i for i in range(len(gcols)) if i not in pivset]
    free_base = len(free_global)
    free_cols_global = [gcols[i] for i in free_local]
    free_global += free_cols_global
    # identity entries
    for k, gf in enumerate(free_cols_global):
        T_entries.append((gf, free_base + k, 1, 1))
    row_map = {piv[r]: r for r in range(len(piv))}
    exact_report["families"][name] = {
        "n_rows_used": len(rows_in), "rank": len(piv), "n_free": len(free_local),
        "n_cols_after_zero_drop": len(gcols),
        "pivot_global_cols": [gcols[i] for i in piv],
        "n_rref_nonzero": int(sum(len(R[r]) for r in range(len(piv)))),
    }
    rng_store = []
    for r in range(len(piv)):
        for cc, vv in R[r].items():
            if cc in row_map:  # pivot entries (should be identity; skip)
                continue
            # column cc is free local -> free index
            # find k of cc
            k = free_local.index(cc)
            T_entries.append((gcols[piv[r]], free_base + k, -int(vv.numerator), int(vv.denominator)))
            rng_store.append((gcols[piv[r]], free_base + k, vv.numerator, vv.denominator))
    rref_store[name] = {"pivot_global_cols": [gcols[i] for i in piv],
                        "free_global_cols": free_cols_global}
    # save partial exact data incrementally
    exact_report["families"][name]["n_free_total_so_far"] = len(free_global)

assert len(free_global) == 4957 - 746 == 4211, len(free_global)
# Build sparse exact arrays
rr = np.array([e[0] for e in T_entries], dtype=np.int32)
cc = np.array([e[1] for e in T_entries], dtype=np.int32)
nnn = np.array([e[2] for e in T_entries], dtype=np.int64)
ddd = np.array([e[3] for e in T_entries], dtype=np.int64)
import math
g = 0
for a, b in zip(nnn.tolist(), ddd.tolist()):
    g = math.gcd(g, math.gcd(abs(a), b))
if g > 1:
    nnn //= g; ddd //= g
np.savez_compressed(OUT / "augmented_nullspace_exact.npz", row=rr, col=cc, num=nnn, den=ddd,
                    free_global_cols=np.array(free_global, dtype=np.int64), n=4957, m_free=4211, rank=746)
Tf = sp.csr_matrix((nnn.astype(np.float64) / ddd.astype(np.float64), (rr, cc)), shape=(4957, 4211))
sp.save_npz(OUT / "augmented_nullspace_T_float.npz", Tf)
# float residual check
res = A_all @ (Tf.toarray() if False else Tf)
maxabs = float(np.max(np.abs(res.data))) if res.nnz else 0.0
exact_report["T_float_nnz"] = int(Tf.nnz)
exact_report["max_abs_A_times_T_float"] = maxabs
exact_report["n_free"] = len(free_global)
with open(OUT / "exact_nullspace_report.json", "w") as f:
    json.dump(exact_report, f, indent=1)
print("DONE", {k: (v["rank"], v["n_free"], v["n_rref_nonzero"]) for k, v in exact_report["families"].items()},
      "nnz", Tf.nnz, "res", maxabs, flush=True)
