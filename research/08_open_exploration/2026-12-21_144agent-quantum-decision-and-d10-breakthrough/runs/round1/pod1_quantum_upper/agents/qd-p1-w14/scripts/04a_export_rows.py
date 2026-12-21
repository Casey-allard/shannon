#!/usr/bin/env python3
"""Export the augmented exact equality rows (m=11 K lift) to outputs/ for other seats."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
from scipy import sparse
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import clique_localizers as CL
import aug_eq

t0 = time.time()
m = 11
r = aug_eq.build_rows(CL, m)
n = r["n"]
groups = [("old_53_E_sum_and_closed_b", r["old_rows"]),
          ("zero_552_missing_zero_orbits", r["zero_rows"]),
          ("sumrule_X_message_sum", r["SX"]),
          ("sumrule_E_message_sum", r["SE"]),
          ("sumrule_T_second_index_sum", r["ST"]),
          ("sumrule_T_first_index_sum", r["ST2"])]
all_rows, labels, group_id = [], [], []
for gi, (name, rows) in enumerate(groups):
    for k, row in enumerate(rows):
        all_rows.append(row); labels.append(f"{name}:{k}"); group_id.append(gi)
A = aug_eq.sparse_from_rows(all_rows, n)
A_i = A.tocsr().astype(np.int64)
print("all rows", A_i.shape, "nnz", A_i.nnz, "time", round(time.time()-t0,1))

# modular rank + independent row indices (same elimination as script 01)
p = 1000003
basis = {}
piv_rows = []
order = []
for i in range(A_i.shape[0]):
    row = {int(c): int(v) % p for c, v in zip(A_i.indices[A_i.indptr[i]:A_i.indptr[i+1]], A_i.data[A_i.indptr[i]:A_i.indptr[i+1]]) if int(v) % p}
    while row:
        c = min(row); a = row[c]
        if c in basis:
            br = basis[c]
            for cc, vv in br.items():
                nv = (row.get(cc, 0) - a * vv) % p
                if nv: row[cc] = nv
                elif cc in row: del row[cc]
        else:
            inv = pow(a, p - 2, p)
            basis[c] = {cc: (vv * inv) % p for cc, vv in row.items()}
            piv_rows.append(i)
            break
print("modular rank", len(piv_rows))
A_basis = A_i[piv_rows, :].tocsr()
sp.save_npz(OUT / "augmented_rows_all.npz", A_i.tocsr())
sp.save_npz(OUT / "augmented_rows_basis.npz", A_basis)
np.savez(OUT / "augmented_rows_meta.npz",
         labels=np.array(labels, dtype=object), group_id=np.array(group_id, dtype=np.int64),
         basis_row_indices=np.array(piv_rows, dtype=np.int64),
         xzero_cols=np.array(r["xzero_cols"], dtype=np.int64),
         e_extra_cols=np.array(r["e_extra_cols"], dtype=np.int64),
         t_extra_cols=np.array(r["t_extra_cols"], dtype=np.int64))
meta = {"m": m, "n_cols": n, "n_rows_all": int(A_i.shape[0]), "nnz_all": int(A_i.nnz),
        "n_rows_basis": len(piv_rows), "rank_mod_p": len(piv_rows),
        "zero_fixed_columns": len(r["xzero_cols"]) + len(r["e_extra_cols"]) + len(r["t_extra_cols"]),
        "group_sizes": {name: len(rows) for name, rows in groups},
        "labels_file": "augmented_rows_meta.npz",
        "note": "A_aug x = 0 homogeneous; b=0 exactly. rank 746 over Q (mod p here; exact Fraction RREF in 04b)."}
(OUT / "augmented_rows_README.json").write_text(json.dumps(meta, indent=1))
# plain npz dict too (scipy sparse npz is already loadable via scipy.sparse.load_npz)
print(json.dumps(meta, indent=1))
print("A_aug @ 1 check nnz per row sum: nonzero row sums", int(np.count_nonzero(np.asarray(A_i.sum(axis=1)).ravel())))
