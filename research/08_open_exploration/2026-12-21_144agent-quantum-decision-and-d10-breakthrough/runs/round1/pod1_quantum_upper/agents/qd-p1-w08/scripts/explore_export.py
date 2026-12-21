#!/usr/bin/env python3
"""Read-only exploration of the prior K-lift SDP export (m=11) and RREF basis."""
import json
from pathlib import Path
import numpy as np
import scipy.sparse as sp


def find_root(start: Path) -> Path:
    p = start.resolve()
    for cand in [p] + list(p.parents):
        if (cand / "research").is_dir() and (cand / "scripts").is_dir():
            return cand
    raise RuntimeError("root not found")


HERE = Path(__file__).resolve().parent
ROOT = find_root(HERE)
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2"
EXP = PRIOR / "agents/lq-p4u-w06/outputs/sdp_export/m11"
W01 = PRIOR / "agents/lq-p4u-w01/outputs"


def main():
    print("ROOT", ROOT)
    print("EXP exists", EXP.exists())
    with open(EXP / "block_metadata.json") as fh:
        meta = json.load(fh)
    with open(EXP / "variable_ordering.json") as fh:
        vo = json.load(fh)
    print("meta keys", list(meta.keys()))
    print("shape_A", meta["shape_A"], "nnz_A", meta["nnz_A"], "neq", meta["n_zero_rows"], "nineq", meta["n_nonneg_rows"])
    print("block sizes plain", meta["block_sizes_plain"])
    print("block sizes doubled", meta["block_sizes_doubled_complex"])
    print("block copies", meta["block_copies"])
    print("block names", meta["block_names"])
    print("cones", meta["cones"])
    print("psd_end_row", meta["psd_end_row"])
    print("eq_labels", meta["eq_labels"])
    print("ineq_labels", meta["ineq_labels"])
    print("vo offsets", vo["offsets"], "orbit_counts", vo["orbit_counts"])

    A = sp.load_npz(EXP / "A.npz").tocsc()
    Aeq = sp.load_npz(EXP / "A_eq.npz").tocsc()
    Aineq = sp.load_npz(EXP / "A_ineq.npz").tocsc()
    b = np.load(EXP / "b.npy")
    q = np.load(EXP / "q.npy")
    b_eq = np.load(EXP / "b_eq.npy")
    b_ineq = np.load(EXP / "b_ineq.npy")
    print("A", A.shape, A.nnz, "true nnz", np.count_nonzero(A.data))
    print("Aeq", Aeq.shape, Aeq.nnz, "true", np.count_nonzero(Aeq.data))
    print("Aineq", Aineq.shape, Aineq.nnz, "true", np.count_nonzero(Aineq.data))
    print("b nonzero", np.nonzero(b)[0], b[np.nonzero(b)[0]])
    print("b_eq nonzero", np.count_nonzero(b_eq), "b_ineq", b_ineq)
    print("q nonzero", np.nonzero(q)[0], q[np.nonzero(q)[0]])
    # column statistics of true A
    A0 = A.copy()
    A0.eliminate_zeros()
    cn = np.sqrt(np.asarray(A0.multiply(A0).sum(axis=0)).ravel())
    rn = np.sqrt(np.asarray(A0.multiply(A0).sum(axis=1)).ravel())
    print("A_true nnz", A0.nnz)
    print("col norm min/max", cn.min(), cn.max(), "zeros", np.sum(cn == 0))
    print("row norm min/max", rn.min(), rn.max(), "zeros", np.sum(rn == 0))
    print("col>0 by segment: old", cn[:392].min(), cn[:392].max(),
          "X", cn[392:412].min(), cn[392:412].max(),
          "E", cn[412:1875].min(), cn[412:1875].max(),
          "T", cn[1875:].min(), cn[1875:].max())
    # zero columns
    zc = np.nonzero(cn == 0)[0]
    print("zero columns count", len(zc), zc[:50], zc[-20:] if len(zc) else None)
    # col norms summary quantiles
    print("col quantiles", np.quantile(cn, [0, 0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 1.0]))

    z = np.load(W01 / "K_m11_nullspace_basis.npz", allow_pickle=True)
    print("W01 npz keys", z.files)
    for k in z.files:
        arr = z[k]
        print(" ", k, arr.shape, arr.dtype, arr.ravel()[:8] if arr.size else arr)


if __name__ == "__main__":
    main()
