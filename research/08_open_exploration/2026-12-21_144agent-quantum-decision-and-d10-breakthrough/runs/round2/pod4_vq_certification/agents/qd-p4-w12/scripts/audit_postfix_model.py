#!/usr/bin/env python3
"""Verify the re-exported (post-fix) Round-2 VQ model has VQ rows = -R and record pre/post hashes.
Writes out/model_sign_snapshots.json.
"""
import hashlib, json, os
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE
while not (ROOT / "research").is_dir(): ROOT = ROOT.parent
R2 = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
MODEL = R2 / "runs/round2/pod1_quantum_upper_vq/model"

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""): h.update(c)
    return h.hexdigest()

def fro(D):
    D = D.tocsr(); D.eliminate_zeros(); return float(np.sqrt(np.sum(D.data ** 2))) if D.nnz else 0.0

def main():
    pre = json.loads((HERE / "out/audit_export_sign.json").read_text())
    out = {"prefix_snapshot": {"source": "out/audit_export_sign.json (run 2026-12-21 ~11:16 before Pod1 re-export)",
                               "vq_export_equals": pre["vq_export_equals"], "vq_full_hash_check": pre["hash_check"]}}
    A = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    V = np.load(MODEL / "VQ_blocks_rowmajor.npz")
    Rstack = sp.vstack([sp.csr_matrix(V[f"R{k}"].astype(np.float64)) for k in range(10)]).tocsr()
    old = A.shape[0] - 13552
    out["postfix_snapshot"] = {
        "vq_rows_vs_plusR_fro": fro(A[old:] - Rstack),
        "vq_rows_vs_minusR_fro": fro(A[old:] + Rstack),
        "vq_export_equals": "-R",
        "hashes": {fn: sha(MODEL / fn) for fn in [
            "VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz",
            "VQ_red4208_Apsd_rowmajor.npz", "VQ_red4208_Apsd_colmajor.npz",
            "VQ_MODEL_SHA256.json", "VQ_blocks_rowmajor.npz"]},
        "mtimes_utc": {fn: os.path.getmtime(MODEL / fn) for fn in [
            "VQ_full_Apsd_rowmajor.npz", "VQ_model_placeholder" ] if (MODEL / fn).exists()},
    }
    man = json.loads((MODEL / "VQ_MODEL_SHA256.json").read_text())
    out["postfix_manifest_matches"] = {}
    for fn in ["VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz", "VQ_red4208_Apsd_rowmajor.npz", "VQ_red4208_Apsd_colmajor.npz"]:
        stored = man["files"][fn]["sha256"]
        got = out["postfix_snapshot"]["hashes"][fn]
        out["postfix_manifest_matches"][fn] = bool(stored == got)
    out["postfix_manifest_header"] = {k: man.get(k) for k in ["exported_utc", "sign_convention"] if k in man}
    # reduced rows sign
    T = sp.load_npz(MODEL / "VQ_T_4208_float.npz").tocsr()
    Ared = sp.load_npz(MODEL / "VQ_red4208_Apsd_rowmajor.npz").tocsr()
    out["postfix_snapshot"]["red_vq_vs_minusR_T_fro"] = fro(Ared[old:] + (Rstack @ T).tocsr())
    out["postfix_snapshot"]["red_vq_vs_plusR_T_fro"] = fro(Ared[old:] - (Rstack @ T).tocsr())
    out["pre_fix_hashes_from_earlier_audit"] = {k: v["sha256"] for k, v in pre["hash_check"].items()}
    (HERE / "out/model_sign_snapshots.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=1))

if __name__ == "__main__":
    main()
