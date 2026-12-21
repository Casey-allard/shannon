#!/usr/bin/env python3
"""Lead: build cleaned/equality-eliminated m=11 K-lift SDP data (diagnostic + integration).
Reads prior w06 m11 export read-only; writes only under pod1 agent dir.
"""
import json, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from fractions import Fraction

EXP = Path("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11")
OUT = Path(__file__).resolve().parents[1] / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

A_raw = sp.load_npz(EXP/"A.npz").tocsc()
b = np.load(EXP/"b.npy"); q = np.load(EXP/"q.npy")
meta = json.loads((EXP/"block_metadata.json").read_text())
n = A_raw.shape[1]
psd_meta = meta["psd_meta"]
psd_end = sum(p["row_count"] for p in psd_meta)
neq, nineq = meta["n_zero_rows"], meta["n_nonneg_rows"]
assert psd_end == 19496 and neq == 53 and nineq == 44
# reorder rows: PSD first -> zero, nonneg, PSD
perm = np.concatenate([np.arange(psd_end, psd_end+neq), np.arange(psd_end+neq, psd_end+neq+nineq), np.arange(0, psd_end)])
Aord = A_raw[perm,:].tocsc()
Aord.eliminate_zeros()
bord = b[perm]
Aeq = Aord[:neq,:].tocsr(); Aineq = Aord[neq:neq+nineq,:].tocsr(); Apsd = Aord[neq+nineq:,:].tocsr()
print("cleaned A nnz", Aord.nnz, "Aeq", Aeq.nnz, "Aineq", Aineq.nnz, "Apsd", Apsd.nnz)

# zero columns
col_nz = np.asarray((Aord!=0).sum(axis=0)).ravel()
zero_cols = np.flatnonzero(col_nz==0)
print("zero cols:", len(zero_cols), "ranges:", (int(zero_cols.min()), int(zero_cols.max())) if len(zero_cols) else None)
# breakdown by family
for name, lo, hi in [("old",0,392),("X",392,412),("E",412,1875),("T",1875,4957)]:
    z = zero_cols[(zero_cols>=lo)&(zero_cols<hi)]
    print("  ", name, len(z), z[:10].tolist())

# exact rank of equality rows over Q: use modular rank first
def rank_mod(M, p=1000000007):
    M = M.tocsr().astype(np.int64).copy()
    M.data %= p
    M = M.tocoo()
    rows, cols, vals = M.row, M.col, M.data
    # build per-row dicts
    from collections import defaultdict
    R = defaultdict(dict)
    for i,j,v in zip(rows,cols,vals):
        if v % p: R[i][j] = (R[i].get(j,0)+int(v))%p
    piv = {}
    r = 0
    for i in sorted(R):
        cur = R[i]
        while cur:
            j = min(cur)
            if j in piv:
                f = cur[j]; pv = piv[j]
                for k,v in pv.items():
                    nv = (cur.get(k,0) - f*v) % p
                    if nv: cur[k]=nv
                    elif k in cur: del cur[k]
            else:
                inv = pow(cur[j], p-2, p)
                piv[j] = {k:(v*inv)%p for k,v in cur.items()}
                r += 1
                break
    return r, sorted(piv)
rk, pivcols = rank_mod(Aeq)
print("Aeq rank mod p:", rk, "pivcols first", pivcols[:10])
rk_i, piv_i = rank_mod(Aineq)
print("Aineq rank mod p:", rk_i)

# Augmented equality including b: consistency
Aug = sp.hstack([Aeq, sp.csc_matrix(bord[:neq][:,None])]).tocsr()
rka, _ = rank_mod(Aug)
print("augmented eq rank", rka, "(consistent if == rank)")

np.savez(OUT/"row_split.npz", perm=perm, psd_end=np.array(psd_end))
sp.save_npz(OUT/"Aord_clean.npz", Aord)
np.save(OUT/"bord.npy", bord); np.save(OUT/"q.npy", q)
print("saved")
