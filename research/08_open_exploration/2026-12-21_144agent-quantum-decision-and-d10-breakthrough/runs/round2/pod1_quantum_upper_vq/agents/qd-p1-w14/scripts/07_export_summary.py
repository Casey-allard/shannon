#!/usr/bin/env python3
"""Round-2 qd-p1-w14: exact check of T, hashes of used model files and outputs,
and assembly of REDUCTION_SUMMARY.json."""
from __future__ import annotations
import hashlib, json
from pathlib import Path
import numpy as np
from scipy import sparse as sp

HERE = Path(__file__).resolve().parent
AG = HERE.parent
MODEL = AG.parent.parent / "model"
OUT = AG / "outputs"

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()

T = sp.load_npz(MODEL / "VQ_T_4208_float.npz").tocsr()
Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
Aeq793 = sp.load_npz(MODEL / "VQ_full_Aeq793_all.npz").tocsr()
T8 = np.round(T.toarray() * 8.0).astype(np.int64)
err8 = float(np.max(np.abs(T.toarray() * 8.0 - T8))) if T.nnz else 0.0
T8s = sp.csr_matrix(T8)
prod = (Aeq.astype(np.int64) @ T8s)
prod793 = (Aeq793.astype(np.int64) @ T8s)
exact = {"max_abs_8T_minus_round": err8, "Aeq749_times_8T_int_maxabs": int(np.max(np.abs(prod.data))) if prod.nnz else 0,
         "Aeq793_times_8T_int_maxabs": int(np.max(np.abs(prod793.data))) if prod793.nnz else 0,
         "T_nnz": int(T.nnz), "8T_integer": bool(err8 == 0.0)}

used = {}
for name in ("VQ_MODEL_SHA256.json", "VQ_full_Aeq749.npz", "VQ_full_Aeq793_all.npz", "VQ_full_Aineq44.npz",
             "VQ_full_Apsd_rowmajor.npz", "VQ_red4208_Apsd_rowmajor.npz", "VQ_T_4208_float.npz",
             "VQ_full_q.npy", "VQ_full_bpsd.npy", "VQ_full_bineq.npy", "VQ_psd_dims.npy", "VQ_psd_labels.json"):
    p = MODEL / name
    used[name] = {"sha256": sha(p), "bytes": p.stat().st_size}
with open(MODEL / "VQ_MODEL_SHA256.json") as f:
    manifest = json.load(f)
manifest_hashes = {}
for k, v in manifest.items():
    if isinstance(v, dict):
        for kk, vv in v.items():
            if isinstance(vv, dict) and "sha256" in vv:
                manifest_hashes[kk] = vv["sha256"]
manifest_hashes["VQ_MODEL_SHA256.json"] = used["VQ_MODEL_SHA256.json"]["sha256"]
match = {k: (used[k]["sha256"] == manifest_hashes.get(k)) for k in used if k in manifest_hashes}
with open(OUT / "MODEL_HASHES_USED.json", "w") as f:
    json.dump({"used": used, "matches_manifest": match, "all_match": bool(all(match.values())),
               "exact_T_check": exact}, f, indent=1)

def load(n):
    with open(OUT / n) as f:
        return json.load(f)

summary = {
    "agent": "qd-p1-w14", "round": 2, "task": "task-41", "model": "VQ-strengthened degree-4 K lift, m=11",
    "model_files_sha256": {k: v["sha256"] for k, v in used.items()},
    "exact_T_check": exact,
    "rank_checks": load("rank_checks.json"),
    "common_kernels_vq": load("common_kernel_vq.json"),
    "dual_lp": load("dual_lp.json"),
    "symmetry_split": load("symmetry_split.json"),
    "irreducibility": load("irreducibility.json"),
    "rotated_diag_lp": load("rotated_diag_lp.json"),
    "vq_a1_kernel_diagnostic": load("vq_a1_kernel_diagnostic.json"),
}
with open(OUT / "REDUCTION_SUMMARY.json", "w") as f:
    json.dump(summary, f, indent=1)

hashes = {"outputs": {}}
for p in sorted(OUT.iterdir()):
    if p.is_file() and p.name != "SHA256.json":
        hashes["outputs"][p.name] = sha(p)
hashes["model_used"] = {k: v["sha256"] for k, v in used.items()}
with open(OUT / "SHA256.json", "w") as f:
    json.dump(hashes, f, indent=1)
print("exact T:", exact)
print("model hashes match manifest:", all(match.values()), "n", len(match))
print("hashed", len(hashes["outputs"]), "output files")
for k, v in hashes["model_used"].items():
    print(v[:16], k)
