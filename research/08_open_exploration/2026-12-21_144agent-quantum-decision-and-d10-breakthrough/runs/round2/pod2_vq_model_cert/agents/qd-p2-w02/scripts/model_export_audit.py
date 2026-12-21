#!/usr/bin/env python3
"""Audit current Pod1 canonical VQ model export: hashes, svec sign, row consistency.

Confirms:
  * all files in model/VQ_MODEL_SHA256.json match exact on-disk sha256;
  * VQ_full_Apsd_rowmajor tail rows (19496..33047) equal -R_k (A=-R convention),
    i.e. the current export enforces +svec(K_V(x)) = b-Ax >= 0 (valid sign);
  * b_psd is zero on the VQ tail (only row 3444 nonzero);
  * VQ_blocks_rowmajor vs round1 qd-pod1 outputs/vq_blocks.npz differences.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
CAMPAIGN = AGENT.parents[4]
ROOT = CAMPAIGN.parents[2]
P1 = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-pod1"
P1_MODEL = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"


def sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    rec = {"agent": "qd-p2-w02", "audit": "current Pod1 canonical VQ model export hashes/sign"}
    manifest_path = P1_MODEL / "VQ_MODEL_SHA256.json"
    with open(manifest_path) as f:
        man = json.load(f)
    rec["manifest_path"] = str(manifest_path.relative_to(ROOT))
    rec["manifest_sha256"] = sha_file(manifest_path)
    rec["manifest_exported_utc"] = man.get("exported_utc")
    rec["manifest_sign_convention"] = man.get("sign_convention")
    mismatches = []
    file_hashes = {}
    for name, frec in man["files"].items():
        p = P1_MODEL / name
        h = sha_file(p) if p.exists() else None
        file_hashes[name] = h
        if h != frec.get("sha256"):
            mismatches.append({"file": name, "actual": h, "expected": frec.get("sha256")})
    rec["n_manifest_files"] = len(man["files"])
    rec["hash_mismatches"] = mismatches
    rec["selected_hashes"] = {
        "VQ_full_Apsd_rowmajor.npz": file_hashes.get("VQ_full_Apsd_rowmajor.npz"),
        "VQ_blocks_rowmajor.npz": file_hashes.get("VQ_blocks_rowmajor.npz"),
    }

    # reconstruct x_full
    with np.load(P1 / "outputs/reduction_map.npz") as rm:
        T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]),
                          shape=tuple(int(v) for v in rm["T_shape"]))
    with np.load(P1 / "outputs/scs_probe_x.npz") as z:
        xr = np.asarray(z["x"], dtype=np.float64)
    x = np.asarray(T @ xr).ravel()

    # stacked VQ blocks evaluated at x_full
    with np.load(P1_MODEL / "VQ_blocks_rowmajor.npz") as zb:
        keys = sorted(zb.files, key=lambda s: int(s[1:]))
        blocks = {k: np.asarray(zb[k]) for k in keys}
        dtypes = {k: str(zb[k].dtype) for k in keys}
    svec_blocks = np.concatenate([(blocks[k].astype(np.float64) @ x).ravel() for k in keys])
    with np.load(P1 / "outputs/vq_blocks.npz") as zr:
        r1 = {k: np.asarray(zr[k]) for k in zr.files}
    r1_stack = np.concatenate([(r1[k].astype(np.float64) @ x).ravel() for k in keys])
    rec["VQ_blocks_rows"] = int(svec_blocks.size)
    rec["VQ_blocks_dtypes"] = dtypes
    rec["max_abs_diff_new_vs_round1_blocks_times_x"] = float(np.max(np.abs(svec_blocks - r1_stack)))

    # full Apsd tail sign check
    Apsd = sp.load_npz(P1_MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    tail = np.asarray(Apsd[19496:19496 + svec_blocks.size, :] @ x).ravel()
    rec["Apsd_shape"] = list(Apsd.shape)
    rec["Apsd_nnz"] = int(Apsd.nnz)
    rec["tail_len"] = int(tail.size)
    rec["tail_minus_plus_Rx_max_abs"] = float(np.max(np.abs(tail - svec_blocks)))
    rec["tail_minus_minus_Rx_max_abs"] = float(np.max(np.abs(tail + svec_blocks)))
    rec["tail_is_minus_R"] = bool(rec["tail_minus_minus_Rx_max_abs"] < 1e-11)
    rec["tail_is_plus_R"] = bool(rec["tail_minus_plus_Rx_max_abs"] < 1e-11)
    bpsd = np.load(P1_MODEL / "VQ_full_bpsd.npy")
    nz = np.flatnonzero(bpsd)
    rec["bpsd_nonzero_rows"] = [int(i) for i in nz]
    rec["bpsd_nonzero_values"] = [float(bpsd[i]) for i in nz]
    rec["bpsd_tail_all_zero"] = bool(np.all(bpsd[19496:19496 + svec_blocks.size] == 0.0))
    rec["verdict"] = (
        "model hashes match manifest; current VQ_full_Apsd tail equals -R (A=-R), "
        "valid K_V>=0 sign, b=0 on VQ tail"
        if (not mismatches and rec["tail_is_minus_R"] and rec["bpsd_tail_all_zero"])
        else "CHECK NEEDED: see fields")
    with open(OUT / "model_export_audit.json", "w") as f:
        json.dump(rec, f, indent=2)
    print(json.dumps({k: rec[k] for k in
                      ["n_manifest_files", "hash_mismatches", "VQ_blocks_rows",
                       "max_abs_diff_new_vs_round1_blocks_times_x",
                       "tail_minus_plus_Rx_max_abs", "tail_minus_minus_Rx_max_abs",
                       "tail_is_minus_R", "bpsd_tail_all_zero", "verdict"]}, indent=2))


if __name__ == "__main__":
    main()
