#!/usr/bin/env python3
"""Exact modular verification A_aug @ T_aug == 0 mod two primes + rank/basis metadata."""
import json
from pathlib import Path
import numpy as np
from scipy import sparse as sp

OUT = Path(__file__).resolve().parent.parent / "outputs"
A = sp.load_npz(OUT / "augmented_rows_all.npz").tocsr()
z = np.load(OUT / "augmented_nullspace_exact.npz")
rr, cc, num, den = z["row"], z["col"], z["num"], z["den"]
res = {}
for p in (1000003, 998244353, 754974721):
    invden = np.array([pow(int(d) % p, p - 2, p) for d in den], dtype=np.int64)
    vals = (num % p) * invden % p
    # sparse T mod p: rows rr, cols cc
    indptr = np.zeros(4958, dtype=np.int64); np.add.at(indptr, rr + 1, 1); indptr = np.cumsum(indptr)
    # rows rr are not necessarily sorted; ensure sorting by row
    order = np.argsort(rr, kind="stable")
    rr_s = rr[order]; cc_s = cc[order]; vals_s = vals[order]
    indptr = np.zeros(4958, dtype=np.int64); np.add.at(indptr, rr_s + 1, 1); indptr = np.cumsum(indptr)
    T = sp.csr_matrix((vals_s.astype(np.int64), cc_s, indptr), shape=(4957, 4211))
    Ad = A.astype(np.int64)
    # accumulate mod p row by row via dense small? product 778 x 4211
    P = (Ad @ T)
    P = P.tocoo()
    bad = int(np.count_nonzero(P.data % p)) if P.nnz else 0
    res[int(p)] = bad
    print("p", p, "nnz(A@T)", P.nnz, "nonzero mod p", bad)
with open(OUT / "exact_nullspace_report.json") as f:
    rep = json.load(f)
rep["modular_exact_verification_A_times_T"] = res
with open(OUT / "exact_nullspace_report.json", "w") as f:
    json.dump(rep, f, indent=1)
