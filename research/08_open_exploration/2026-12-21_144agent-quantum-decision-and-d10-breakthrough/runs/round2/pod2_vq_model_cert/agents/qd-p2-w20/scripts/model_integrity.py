#!/usr/bin/env python3
"""Audit current Pod1 VQ model hashes, sign convention, and trace-bound rows.

Read-only on runs/round2/pod1_quantum_upper_vq/model; writes only under this
agent's outputs/.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
CAMPAIGN = AGENT.parents[4]
P1 = CAMPAIGN / "runs" / "round2" / "pod1_quantum_upper_vq" / "model"
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_sparse(name: str):
    with np.load(P1 / name, allow_pickle=False) as z:
        fmt = z["format"].item()
        if isinstance(fmt, bytes):
            fmt = fmt.decode()
        shape = tuple(int(x) for x in z["shape"])
        cls = sparse.csr_matrix if fmt == "csr" else sparse.csc_matrix
        return cls((z["data"].copy(), z["indices"].copy(), z["indptr"].copy()), shape=shape)


def main() -> int:
    with open(P1 / "VQ_MODEL_SHA256.json", encoding="utf-8") as fh:
        manifest = json.load(fh)
    file_checks = []
    for name, rec in manifest["files"].items():
        path = P1 / name
        actual = sha256_file(path)
        declared = rec["sha256"]
        file_checks.append({
            "file": name,
            "declared_sha256": declared,
            "actual_sha256": actual,
            "sha_match": actual == declared,
            "bytes_declared": rec.get("bytes", rec.get("size")),
            "bytes_actual": path.stat().st_size,
            "bytes_match": rec.get("bytes", rec.get("size")) in (None, path.stat().st_size),
        })
    hashes_all_ok = all(r["sha_match"] and r["bytes_match"] for r in file_checks)

    # Block metadata and dense R blocks.
    with open(P1 / "VQ_blocks_meta.json", encoding="utf-8") as fh:
        meta = json.load(fh)
    R = {}
    with np.load(P1 / "VQ_blocks_rowmajor.npz", allow_pickle=False) as z:
        for k in z.files:
            R[k] = np.asarray(z[k])
    block_rows = []
    total = 0
    for k, blk in enumerate(meta["blocks"]):
        a = R[f"R{k}"]
        expected = (blk["rows"], manifest["n_vars"])
        block_rows.append({
            "k": k, "name": blk["name"], "b": blk["b"], "nreal": blk["nreal"],
            "rows": blk["rows"], "shape": list(a.shape), "dtype": str(a.dtype),
            "shape_ok": a.shape == expected,
        })
        total += a.shape[0]
    meta_rows_ok = (total == meta["total_rows"] == manifest["vq_psd_rows"] == 13552)
    dims_ok = [blk["b"] for blk in meta["blocks"]] == [21, 10, 6, 3, 12, 6, 12, 6, 24, 12]
    nreal_ok = all(blk["nreal"] == 2 * 2 * blk["b"] for blk in meta["blocks"])

    # Corrected full Apsd: last 13,552 rows must equal -R (R x = svec(K_V(x))).
    Arow = load_sparse("VQ_full_Apsd_rowmajor.npz")
    assert Arow.shape == (33048, 4957)
    old_rows = 33048 - 13552
    tail_diffs = []
    offset = old_rows
    for k in range(10):
        rk = R[f"R{k}"]
        rows = rk.shape[0]
        Ablk = Arow[offset:offset + rows, :].toarray()
        diff = Ablk + rk.astype(np.float64)
        tail_diffs.append({
            "k": k, "rows": rows,
            "max_abs_A_plus_R": float(np.max(np.abs(diff))) if diff.size else 0.0,
        })
        offset += rows
    tail_exact_negative_R = all(d["max_abs_A_plus_R"] == 0.0 for d in tail_diffs)

    # Column-major = row-major rows permuted by perm.
    perm = np.load(P1 / "VQ_svec_col_row_perm.npy", allow_pickle=False)
    Acol = load_sparse("VQ_full_Apsd_colmajor.npz")
    perm_ok_shape = perm.shape == (33048,)
    D = (Acol - Arow[perm, :])
    col_row_max_abs = float(np.max(np.abs(D.data))) if D.nnz else 0.0
    col_row_nnz_diff = int(D.nnz)

    # Constants and inequality rows.
    bpsd = np.load(P1 / "VQ_full_bpsd.npy", allow_pickle=False)
    bineq = np.load(P1 / "VQ_full_bineq.npy", allow_pickle=False)
    q = np.load(P1 / "VQ_full_q.npy", allow_pickle=False)
    bpsd_nonzero = [(int(i), float(x)) for i, x in enumerate(bpsd) if x != 0.0]
    bineq_nonzero = [(int(i), float(x)) for i, x in enumerate(bineq) if x != 0.0]
    q_nonzero = [(int(i), float(x)) for i, x in enumerate(q) if x != 0.0]
    Aineq = load_sparse("VQ_full_Aineq44.npz")
    row0 = Aineq.getrow(0)
    row1 = Aineq.getrow(1)
    row0_is_minus_ep = (len(row0.indices) == 1 and int(row0.indices[0]) == 0
                        and float(row0.data[0]) == -1.0)
    row1_is_49ep = (len(row1.indices) == 1 and int(row1.indices[0]) == 0
                    and float(row1.data[0]) == 49.0)
    # Trace bound at m=11 in symmetrized model: tau(H)=49p, tau(V_Q)=44p,
    # so tau(H)-tau(V_Q)=5p>=0 is -5*(row0).
    trace_bound_row = -5.0 * row0
    trace_bound_implied_by_row0 = (trace_bound_row.nnz == 1
                                  and int(trace_bound_row.indices[0]) == 0
                                  and float(trace_bound_row.data[0]) == 5.0)

    # Aineq row labels from pattern (rows 2..43 are nonneg a_d/b_d etc).
    ine = {
        "n_rows": int(Aineq.shape[0]), "n_cols": int(Aineq.shape[1]),
        "nnz": int(Aineq.nnz),
        "b_nonzero": bineq_nonzero,
        "row0": {"cols": row0.indices.tolist(), "vals": row0.data.tolist(),
                 "is_minus_p_ge_0": bool(row0_is_minus_ep)},
        "row1": {"cols": row1.indices.tolist(), "vals": row1.data.tolist(),
                 "is_49p_le_1": bool(row1_is_49ep)},
        "trace_bound_5p_ge_0_is_implied_by_row0": bool(trace_bound_implied_by_row0),
        "note": "With symmetry p=tau(A_i^u), tau(H)=49p, tau(V_Q)=44p; Tr V_Q<=Tr H is 5p>=0, already implied by -p<=0 (row0).",
    }

    report = {
        "pod1_model_dir": str(P1),
        "manifest_sign_convention": manifest.get("sign_convention"),
        "timestamp_utc": manifest.get("exported_utc"),
        "n_manifest_files": len(file_checks),
        "hashes_all_ok": bool(hashes_all_ok),
        "file_checks": file_checks,
        "blocks": {
            "meta_total_rows": meta["total_rows"],
            "total_rows_ok": bool(meta_rows_ok),
            "dims_ok": bool(dims_ok),
            "nreal_ok": bool(nreal_ok),
            "row_checks": block_rows,
        },
        "apsd_tail_equals_minus_R": bool(tail_exact_negative_R),
        "apsd_tail_diffs": tail_diffs,
        "colmajor_equals_rowmajor_permuted": {
            "perm_shape_ok": bool(perm_ok_shape),
            "nonzero_entry_differences": col_row_nnz_diff,
            "max_abs_diff": col_row_max_abs,
        },
        "constants": {
            "b_psd_nonzero": bpsd_nonzero,
            "b_ineq_nonzero": bineq_nonzero,
            "q_nonzero": q_nonzero,
        },
        "inequalities": ine,
    }
    with open(OUT / "model_integrity.json", "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
        fh.write("\n")
    print(json.dumps({
        "hashes_all_ok": hashes_all_ok,
        "n_files": len(file_checks),
        "total_rows_ok": meta_rows_ok,
        "dims_ok": dims_ok,
        "nreal_ok": nreal_ok,
        "tail_exact_negative_R": tail_exact_negative_R,
        "tail_max_diff": max(d["max_abs_A_plus_R"] for d in tail_diffs),
        "colmajor_nnz_diff": col_row_nnz_diff,
        "colmajor_max_diff": col_row_max_abs,
        "ineq_row0_minus_p": row0_is_minus_ep,
        "ineq_row1_49p": row1_is_49ep,
        "trace_bound_5p_from_row0": trace_bound_implied_by_row0,
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
