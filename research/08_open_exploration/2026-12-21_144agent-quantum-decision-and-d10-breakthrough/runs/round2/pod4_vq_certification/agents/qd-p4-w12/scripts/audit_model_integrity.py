#!/usr/bin/env python3
"""Auxiliary integrity audit of the Round-2 exported VQ model vs prior w06 export and T parameterization."""
import hashlib, json
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE
while not (ROOT / "research").is_dir(): ROOT = ROOT.parent
R2 = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
MODEL = R2 / "runs/round2/pod1_quantum_upper_vq/model"
EXP = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"

def diff(A, B):
    D = (A - B).tocsr(); D.eliminate_zeros()
    return {"fro": float(np.sqrt(np.sum(D.data ** 2))) if D.nnz else 0.0, "nnz": int(D.nnz)}

def main():
    out = {}
    A = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    q = np.load(MODEL / "VQ_full_q.npy")
    Araw = sp.load_npz(EXP / "A.npz").tocsc(); braw = np.load(EXP / "b.npy"); qraw = np.load(EXP / "q.npy")
    meta = json.loads((EXP / "block_metadata.json").read_text())
    psd_end = sum(p["row_count"] for p in meta["psd_meta"]); neq, nineq = meta["n_zero_rows"], meta["n_nonneg_rows"]
    oldA = Araw[:psd_end].tocsr(); oldb = braw[:psd_end]
    Aineq_old = Araw[psd_end + neq: psd_end + neq + nineq].tocsr(); bineq_old = braw[psd_end + neq: psd_end + neq + nineq]
    out["old_psd_rows_equal_prior_w06"] = diff(A[:psd_end], oldA)
    out["old_bpsd_equal_prior"] = float(np.max(np.abs(bpsd[:psd_end] - oldb)))
    out["vq_bpsd_zero"] = float(np.max(np.abs(bpsd[psd_end:])))
    out["ineq_rows_equal_prior"] = diff(sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr(), Aineq_old)
    out["bineq_equal_prior"] = float(np.max(np.abs(bineq - bineq_old)))
    out["q_equal_prior"] = float(np.max(np.abs(q - qraw)))
    # equalities / T
    E793 = sp.load_npz(MODEL / "VQ_full_Aeq793_all.npz").tocsr()
    E749 = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
    T = sp.load_npz(MODEL / "VQ_T_4208_float.npz").tocsr()
    ET = E793 @ T
    out["E793_at_T"] = {"fro": float(np.sqrt(np.sum(ET.data ** 2))) if ET.nnz else 0.0, "nnz": int(ET.nnz)}
    # reduced consistency
    Ared = sp.load_npz(MODEL / "VQ_red4208_Apsd_rowmajor.npz").tocsr()
    out["Ared_equal_A_at_T"] = diff(Ared, (A @ T).tocsr())
    Ared_ineq = sp.load_npz(MODEL / "VQ_red4208_Aineq44.npz").tocsr()
    out["Aineq_red_equal_Aineq_at_T"] = diff(Ared_ineq, (Aineq_old @ T).tocsr())
    qred = np.load(MODEL / "VQ_red4208_q.npy")
    out["qred_equal_Tt_q_max"] = float(np.max(np.abs(qred - np.asarray(T.T @ q).ravel())))
    # rank/independent rows of E749: rows subset of E793? check row equality via hash of rows
    E793d = {hashlib.sha256(E793.getrow(i).toarray().tobytes()).hexdigest(): i for i in range(E793.shape[0])}
    inds = [E793d.get(hashlib.sha256(E749.getrow(i).toarray().tobytes()).hexdigest()) for i in range(E749.shape[0])]
    out["E749_rows_found_in_E793"] = sum(i is not None for i in inds)
    out["E749_shape"] = list(E749.shape); out["E793_shape"] = list(E793.shape)
    out["T_shape"] = list(T.shape)
    # T rational denominators? loaded float; check entries are multiples of 1/8 within tolerance
    vals = np.asarray(T.data)
    out["T_data_times8_max_dev_from_int"] = float(np.max(np.abs(vals * 8 - np.round(vals * 8)))) if vals.size else 0.0
    (HERE / "out/model_integrity.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=1))

if __name__ == "__main__":
    main()
