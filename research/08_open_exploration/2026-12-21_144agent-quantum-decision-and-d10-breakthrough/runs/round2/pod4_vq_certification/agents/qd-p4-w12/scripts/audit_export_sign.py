#!/usr/bin/env python3
"""Audit sign convention of the Round-2 exported VQ model PSD rows.
Read-only inputs: Round-2 pod1 model/ and Round-1 pod1 outputs/.
Writes only under this seat's out/.
"""
import hashlib, json, os, sys
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE
while not (ROOT / "research").is_dir():
    ROOT = ROOT.parent
R2 = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
MODEL = R2 / "runs/round2/pod1_quantum_upper_vq/model"
R1POD1 = R2 / "runs/round1/pod1_quantum_upper/agents/qd-pod1"
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()

res = {"root": str(ROOT)}
# 1. Load exported model and hash list
Aexp = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
dims = np.load(MODEL / "VQ_psd_dims.npy").tolist()
bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
meta = json.loads((MODEL / "VQ_blocks_meta.json").read_text())
V = np.load(MODEL / "VQ_blocks_rowmajor.npz")
Rstack = sp.vstack([sp.csr_matrix(V[f"R{k}"].astype(np.float64)) for k in range(10)]).tocsr()
vrows = sum(m["rows"] for m in meta["blocks"])
oldrows = Aexp.shape[0] - vrows
res["n_psd_rows"] = int(Aexp.shape[0]); res["old_rows"] = int(oldrows); res["vq_rows"] = int(vrows)
res["dims_last10"] = dims[-10:]
res["vq_block_names"] = [m["name"] for m in meta["blocks"]]
res["bpsd_nonzero"] = [int(i) for i in np.flatnonzero(bpsd)]
res["bpsd_nonzero_values"] = [float(x) for x in bpsd[bpsd != 0]]

# 2. Compare VQ rows of export with +R and -R
A_vq = Aexp[oldrows:]
def sp_norm_diff(A, B):
    D = (A - B).tocsr(); D.eliminate_zeros()
    return float(np.sqrt(np.sum(D.data ** 2))) if D.nnz else 0.0, int(D.nnz)
plus = sp_norm_diff(A_vq, Rstack)
minus = sp_norm_diff(A_vq, -Rstack)
res["vq_export_vs_plusR"] = {"fro_norm_diff": plus[0], "nnz_diff": plus[1]}
res["vq_export_vs_minusR"] = {"fro_norm_diff": minus[0], "nnz_diff": minus[1]}
res["vq_export_equals"] = "+R" if plus[0] < minus[0] else "-R"
res["R_data_norm"] = float(np.sqrt(np.sum(Rstack.data ** 2)))

# 3. Check the reduced export has the same sign (right-multiplied by T)
T = sp.load_npz(MODEL / "VQ_T_4208_float.npz").tocsr()
Ared = sp.load_npz(MODEL / "VQ_red4208_Apsd_rowmajor.npz").tocsr()
Rred_plus = (Rstack @ T).tocsr()
Ared_vq = Ared[oldrows:]
res["red_vq_vs_plusR_T"] = sp_norm_diff(Ared_vq, Rred_plus)
res["red_vq_vs_minusR_T"] = sp_norm_diff(Ared_vq, -Rred_plus)
# colmajor: only row permutation, so sign preserved
perm = np.load(MODEL / "VQ_svec_col_row_perm.npy")
Acol = sp.load_npz(MODEL / "VQ_full_Apsd_colmajor.npz").tocsr()
res["full_colmajor_equals_rowmajor_perm"] = sp_norm_diff(Acol, Aexp[perm])
# reduced colmajor
Ared_col = sp.load_npz(MODEL / "VQ_red4208_Apsd_colmajor.npz").tocsr()
rc_plus = sp_norm_diff(Ared_col, Ared[perm])
res["red_colmajor_equals_red_rowmajor_perm"] = rc_plus

# 4. Semantic consequences: slack s = b - A x. For old PSD rows convention A=-R => s=+R x in PSD cone.
#    For VQ rows A=+R, b=0 => s=-R x must be PSD, i.e. svec(K_V(x)) <= 0 (NSD) instead of PSD.
#    Demonstrate with the old SCS candidate x_old (extended via reduction_map).
rm = np.load(R1POD1 / "outputs/reduction_map.npz")
Told = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
x_old = np.asarray(Told @ np.load(R1POD1 / "outputs/scs_probe_x.npz")["x"]).ravel()
res["x_old_p"] = float(x_old[0])
# evaluate each VQ full block R_k x_old: min/max eig of reconstructed Hermitian matrix
def svec_to_mat(v, d):
    M = np.zeros((d, d)); r = 0
    for i in range(d):
        for j in range(i, d):
            val = v[r] / np.sqrt(2.0) if i != j else v[r]
            M[i, j] = val; M[j, i] = val; r += 1
    return M
ev_old = {}
for k, m in enumerate(meta["blocks"]):
    d = m["nreal"]
    v = V[f"R{k}"].astype(np.float64) @ x_old
    e = np.linalg.eigvalsh(svec_to_mat(v, d))
    ev_old[m["name"]] = [float(e[0]), float(e[-1])]
res["K_V_eigs_at_old_SCS_candidate"] = ev_old
res["K_V_min_eig_old"] = min(v[0] for v in ev_old.values())
res["K_V_max_eig_old"] = max(v[1] for v in ev_old.values())
# At x_old, exported model slack on VQ rows = -R x_old, whose min eig = -max eig(K_V)
res["exported_VQ_slack_min_eig_at_old"] = -res["K_V_max_eig_old"]
res["exported_VQ_slack_would_fail_PSD_by"] = res["K_V_max_eig_old"]

# 5. A genuine PSD K_V(x) has nonzero positive trace: top-left entry of L_H2 is tau(H^2)>0.
#    So any genuine protocol's K_V is PSD nonzero => -K_V has a negative eigenvalue => exported rows fail.
#    Record the trace of K_V at x_old as a numerical illustration only.
tr_old = {}
for k, m in enumerate(meta["blocks"]):
    d = m["nreal"]; v = V[f"R{k}"].astype(np.float64) @ x_old
    tr_old[m["name"]] = float(np.sum(v[0::1][:d]))  # placeholder, corrected below
# proper trace: diag entries are at row-major positions i*(2d-i+1)/2 for i=0..d-1
for k, m in enumerate(meta["blocks"]):
    d = m["nreal"]; v = V[f"R{k}"].astype(np.float64) @ x_old
    diag = [v[i * (2 * d - i + 1) // 2] for i in range(d)]
    tr_old[m["name"]] = float(np.sum(diag))
res["K_V_trace_at_old"] = tr_old

# 6. Hash consistency with published manifest for key files
man = json.loads((MODEL / "VQ_MODEL_SHA256.json").read_text())
keyfiles = ["VQ_full_Apsd_rowmajor.npz", "VQ_full_Apsd_colmajor.npz", "VQ_red4208_Apsd_rowmajor.npz",
            "VQ_red4208_Apsd_colmajor.npz"]
res["hash_check"] = {}
for fn in keyfiles:
    stored = man["files"][fn]["sha256"]
    got = sha(MODEL / fn)
    res["hash_check"][fn] = {"matches_manifest": bool(stored == got), "sha256": got}
(OUT / "audit_export_sign.json").write_text(json.dumps(res, indent=2))
print(json.dumps({k: res[k] for k in ["n_psd_rows", "old_rows", "vq_rows", "vq_block_names",
    "bpsd_nonzero", "vq_export_vs_plusR", "vq_export_vs_minusR", "vq_export_equals",
    "R_data_norm", "red_vq_vs_plusR_T", "red_vq_vs_minusR_T", "full_colmajor_equals_rowmajor_perm",
    "red_colmajor_equals_red_rowmajor_perm", "K_V_min_eig_old", "K_V_max_eig_old",
    "exported_VQ_slack_min_eig_at_old", "K_V_trace_at_old", "hash_check"]}, indent=1))
