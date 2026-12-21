#!/usr/bin/env python3
"""qd-p1-w17 Round-2: independent loader / svec / cone helpers for the
V_Q-strengthened degree-4 clique-localizer SDP model (32 PSD blocks,
33,048 row-major svec rows, 4,957 full vars, 4,208 reduced vars).

Reads only the campaign-round2 model/ directory (read-only).
Row-major svec: upper triangle, i outer, j>=i, off-diagonal sqrt(2).
Col-major svec: upper triangle, j outer, i<=j, off-diagonal sqrt(2).
Both are for the realified real symmetric representative of each block.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
R2 = AGENT.parent.parent
MODEL = R2 / "model"
CAMPAIGN = R2.parent.parent
WS = CAMPAIGN.parent.parent.parent


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_arr(a) -> str:
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def json_safe(o):
    if isinstance(o, dict):
        return {str(k): json_safe(v) for k, v in o.items() if not str(k).startswith("_")}
    if isinstance(o, (list, tuple)):
        return [json_safe(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return o


def load_meta():
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())
    bmeta = json.loads((MODEL / "VQ_blocks_meta.json").read_text())
    dims = [int(x) for x in np.load(MODEL / "VQ_psd_dims.npy")]
    assert labels["dims"] == dims and len(dims) == 32
    return dims, labels["labels"], bmeta


def load_full():
    """Load the full 4,957-var VQ model arrays (row-major PSD)."""
    dims, labels, bmeta = load_meta()
    Apsd = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
    Aeq749 = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    q = np.load(MODEL / "VQ_full_q.npy")
    return {
        "dims": dims,
        "labels": labels,
        "Apsd": Apsd,
        "Aineq": Aineq,
        "Aeq749": Aeq749,
        "bpsd": bpsd,
        "bineq": bineq,
        "q": q,
    }


def load_reduced():
    dims, labels, bmeta = load_meta()
    Ared_rm = sp.load_npz(MODEL / "VQ_red4208_Apsd_rowmajor.npz").tocsr()
    Ared_cm = sp.load_npz(MODEL / "VQ_red4208_Apsd_colmajor.npz").tocsr()
    Aineq_red = sp.load_npz(MODEL / "VQ_red4208_Aineq44.npz").tocsr()
    qred = np.load(MODEL / "VQ_red4208_q.npy")
    bpsd = np.load(MODEL / "VQ_red4208_bpsd.npy")
    bineq = np.load(MODEL / "VQ_red4208_bineq.npy")
    T = sp.load_npz(MODEL / "VQ_T_4208_float.npz").tocsr()
    return {
        "dims": dims,
        "labels": labels,
        "Ared_rm": Ared_rm,
        "Ared_cm": Ared_cm,
        "Aineq_red": Aineq_red,
        "qred": qred,
        "bpsd": bpsd,
        "bineq": bineq,
        "T": T,
    }


def rm_diag_indices(dims):
    """Positions (in the concatenated row-major svec vector) of diagonal entries."""
    out = []
    off = 0
    for d in dims:
        for i in range(d):
            out.append(off + i * d - i * (i - 1) // 2)
        off += d * (d + 1) // 2
    return np.array(out, dtype=np.int64)


def svec_rm_to_mat(v, d):
    M = np.zeros((d, d), dtype=float)
    r = 0
    for i in range(d):
        for j in range(i, d):
            val = float(v[r]) / np.sqrt(2.0) if i != j else float(v[r])
            M[i, j] = val
            M[j, i] = val
            r += 1
    return M


def mat_to_svec_rm(M):
    d = M.shape[0]
    out = np.empty(d * (d + 1) // 2, dtype=float)
    r = 0
    for i in range(d):
        for j in range(i, d):
            out[r] = M[i, j] * (np.sqrt(2.0) if i != j else 1.0)
            r += 1
    return out


def psd_block_min_eigs(svec, dims):
    """svec: concatenated row-major svec slack vector. Returns list of min eigs."""
    mins = []
    off = 0
    for d in dims:
        cnt = d * (d + 1) // 2
        M = svec_rm_to_mat(svec[off:off + cnt], d)
        ev = np.linalg.eigvalsh(0.5 * (M + M.T))
        mins.append(float(ev[0]))
        off += cnt
    return mins


def reduced_eval_x(zred, red):
    """Evaluate reduced primal candidate zred: p, eq residual (p only), ineq slack, PSD slacks."""
    zred = np.asarray(zred, dtype=float)
    dims = red["dims"]
    s_ineq = red["bineq"] - red["Aineq_red"] @ zred
    s_psd = red["bpsd"] - red["Ared_rm"] @ zred
    mins = psd_block_min_eigs(s_psd, dims)
    return {
        "p": float(zred[0]),
        "ineq_min_slack": float(np.min(s_ineq)) if s_ineq.size else 0.0,
        "ineq_viol_max": float(np.max(np.maximum(-s_ineq, 0.0))) if s_ineq.size else 0.0,
        "min_psd_eig": float(min(mins)),
        "psd_block_min_eigs": mins,
        "z_l2": float(np.linalg.norm(zred)),
        "z_sha256": sha256_arr(zred),
    }


def full_eval_x(xfull, full):
    """Evaluate full candidate xfull against the full VQ model."""
    xfull = np.asarray(xfull, dtype=float)
    dims = full["dims"]
    s_ineq = full["bineq"] - full["Aineq"] @ xfull
    s_psd = full["bpsd"] - full["Apsd"] @ xfull
    mins = psd_block_min_eigs(s_psd, dims)
    eq = full["Aeq749"] @ xfull
    return {
        "p": float(xfull[0]),
        "eq749_max_abs": float(np.max(np.abs(eq))) if eq.size else 0.0,
        "ineq_min_slack": float(np.min(s_ineq)) if s_ineq.size else 0.0,
        "ineq_viol_max": float(np.max(np.maximum(-s_ineq, 0.0))) if s_ineq.size else 0.0,
        "min_psd_eig": float(min(mins)),
        "psd_block_min_eigs": mins,
        "x_l2": float(np.linalg.norm(xfull)),
        "x_sha256": sha256_arr(xfull),
    }
