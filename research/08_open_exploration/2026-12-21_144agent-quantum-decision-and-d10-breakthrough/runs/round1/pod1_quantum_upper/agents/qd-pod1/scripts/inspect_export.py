#!/usr/bin/env python3
"""Lead diagnostic: inspect prior m11 K-lift export, clean zeros, report structure."""
import json, sys, time
import numpy as np
import scipy.sparse as sp
from pathlib import Path

EXP = Path("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11")
A = sp.load_npz(EXP/"A.npz").tocsc()
b = np.load(EXP/"b.npy"); q = np.load(EXP/"q.npy")
meta = json.loads((EXP/"block_metadata.json").read_text())
print("A", A.shape, "nnz", A.nnz)
A2 = A.copy(); A2.eliminate_zeros()
print("A after eliminate_zeros nnz", A2.nnz, "removed", A.nnz-A2.nnz)
print("q nonzero", np.flatnonzero(np.abs(q)>1e-15), q[np.flatnonzero(np.abs(q)>1e-15)])
print("b nonzero idx", np.flatnonzero(np.abs(b)>1e-15), b[np.flatnonzero(np.abs(b)>1e-15)])
print("keys meta", list(meta.keys()))
psd_meta = meta["psd_meta"]
print("n psd", len(psd_meta), "psd rows", sum(p["row_count"] for p in psd_meta))
print("row order:", meta.get("row_order_in_A"))
print("neq,nineq", meta["n_zero_rows"], meta["n_nonneg_rows"])
print("eq labels", meta["eq_labels"][:6], "...")
print("ineq labels", meta["ineq_labels"])
# row blocks
off = 0
for pm in psd_meta:
    print(pm["label"], "nreal", pm["nreal"], "rows", pm["row_count"], "start", pm["row_start"])
