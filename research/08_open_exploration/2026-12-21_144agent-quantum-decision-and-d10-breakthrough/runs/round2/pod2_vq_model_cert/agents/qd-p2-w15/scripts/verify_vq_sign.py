#!/usr/bin/env python3
"""Sign-convention check for the corrected Pod1 VQ export.

The corrected manifest (VQ_MODEL_SHA256.json, 16:23:35Z) states PSD rows store
A=-R for R x = svec(B(x)), and that the VQ tail of the four VQ-containing
Apsd exports was corrected to -R.  Independently check:
  * hashes match the updated manifest;
  * the 13,552 VQ rows of VQ_full_Apsd_rowmajor.npz are exactly -R_k stacked
    in the 10 block orders of VQ_blocks_rowmajor.npz;
  * VQ b_psd rows are zero (constant part of VQ blocks is zero).
No writes outside this agent directory.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import scipy.sparse as sp

AGENT = Path(__file__).resolve().parent.parent
OUT = AGENT / "outputs"
ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
MODEL = (ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
         / "runs/round2/pod1_quantum_upper_vq/model")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    man = json.loads((MODEL / "VQ_MODEL_SHA256.json").read_text())
    res = {"manifest_sign_convention": man.get("sign_convention"), "checks": {}}
    for fn in ["VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz",
               "VQ_red4208_Apsd_rowmajor.npz", "VQ_red4208_Apsd_colmajor.npz"]:
        got = sha256(MODEL / fn)
        exp = man["files"][fn]["sha256"]
        res["checks"][fn] = {"sha256": got, "manifest_sha256": exp, "match": got == exp}
    z = np.load(MODEL / "VQ_full_Apsd_rowmajor.npz")
    fmt = z["format"].item() if hasattr(z["format"], "item") else z["format"]
    if isinstance(fmt, bytes):
        fmt = fmt.decode()
    assert fmt == "csr"
    A = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
    blocks = np.load(MODEL / "VQ_blocks_rowmajor.npz")
    Rstack = np.vstack([blocks[f"R{k}"] for k in range(10)]).astype(np.float64)
    nold_rows = 19496
    assert A.shape == (nold_rows + Rstack.shape[0], 4957)
    Avq = A[nold_rows:, :]
    # compare sparse VQ rows with -Rstack densely but blockwise to bound memory
    row = nold_rows
    max_abs_negR = 0.0
    max_abs_plusR = 0.0
    for k in range(10):
        rows_k = blocks[f"R{k}"].shape[0]
        D = Avq[row - nold_rows: row - nold_rows + rows_k, :].toarray()
        neg = -Rstack[row - nold_rows: row - nold_rows + rows_k, :]
        max_abs_negR = max(max_abs_negR, float(np.max(np.abs(D - neg))))
        max_abs_plusR = max(max_abs_plusR, float(np.max(np.abs(D + neg))))
        row += rows_k
    assert row == A.shape[0]
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    res["full_Apsd_rowmajor"] = {
        "shape": list(A.shape), "nnz": int(A.nnz),
        "vq_rows": int(Rstack.shape[0]),
        "max_abs_A_vq_minus_minus_Rstack": max_abs_negR,
        "max_abs_A_vq_minus_plus_Rstack": max_abs_plusR,
        "vq_rows_are_minus_R": bool(max_abs_negR == 0.0),
        "vq_rows_are_plus_R": bool(max_abs_plusR == 0.0),
        "max_abs_bpsd_vq_tail": float(np.max(np.abs(bpsd[nold_rows:]))),
        "b_psd_nonzero_indices": [int(i) for i in np.nonzero(np.abs(bpsd) > 1e-15)[0]],
    }
    res["all_manifest_hashes_match"] = all(v["match"] for v in res["checks"].values())
    with open(OUT / "vq_sign_check.json", "w") as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
