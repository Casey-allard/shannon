#!/usr/bin/env python3
"""Helpers for the V_Q-strengthened degree-4 clique-localizer SDP model
(canonical round-2 export by qd-pod1).

Conventions (from VQ_MODEL_INTERFACE.md):
  full variables x in R^4957 (p = x[0]),
  reduced z in R^4208 with x = T z (exact equality elimination),
  PSD blocks k=0..31, dims in VQ_psd_dims.npy, blocks are real symmetric
  nreal x nreal in row-major sqrt2 svec (upper triangle, rows i outer j>=i).
  Conic form A x + s = b, s in K: PSD rows store A=-R, so
  svec(B_k(x)) = b_k - (Apsd x)_block = b_k + R_k x.
  b_psd nonzero only at row 3444 (old:M2_triv constant 1); VQ blocks have
  zero constant part.
"""
from __future__ import annotations

import json
import os

import numpy as np
import scipy.sparse as sp

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAMP = (ROOT + "/research/08_open_exploration/"
        "2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
MODEL = CAMP + "/runs/round2/pod1_quantum_upper_vq/model"
R1P1 = CAMP + "/runs/round1/pod1_quantum_upper/agents/qd-pod1"
AGENT = (CAMP + "/runs/round2/pod2_vq_model_cert/agents/qd-p2-w23")
OUT = AGENT + "/outputs"


def load_sparse_npz(path):
    z = np.load(path)
    shape = tuple(int(x) for x in z["shape"])
    data = z["data"]
    indices = z["indices"]
    indptr = z["indptr"]
    fmt = z["format"]
    try:
        fmt = fmt.item()
    except Exception:
        pass
    z.close()
    fmt = fmt.decode() if isinstance(fmt, bytes) else str(fmt)
    cls = sp.csr_matrix if fmt == "csr" else sp.csc_matrix
    return cls((data, indices, indptr), shape=shape)


def load_model():
    dims = np.load(MODEL + "/VQ_psd_dims.npy").astype(int)
    with open(MODEL + "/VQ_psd_labels.json") as fh:
        labels = json.load(fh)
    b_psd = np.load(MODEL + "/VQ_full_bpsd.npy")
    b_ineq = np.load(MODEL + "/VQ_full_bineq.npy")
    q_full = np.load(MODEL + "/VQ_full_q.npy")
    T = load_sparse_npz(MODEL + "/VQ_T_4208_float.npz")
    Apsd_red = load_sparse_npz(MODEL + "/VQ_red4208_Apsd_rowmajor.npz").tocsr()
    Aineq_red = load_sparse_npz(MODEL + "/VQ_red4208_Aineq44.npz").tocsr()
    Aeq749 = load_sparse_npz(MODEL + "/VQ_full_Aeq749.npz").tocsr()
    rows = [int(n) * (int(n) + 1) // 2 for n in dims]
    assert sum(rows) == Apsd_red.shape[0] == len(b_psd)
    return {
        "dims": dims, "labels": labels["labels"], "n_blocks": len(dims),
        "rows": rows, "row_offsets": np.concatenate([[0], np.cumsum(rows)]),
        "b_psd": b_psd, "b_ineq": b_ineq, "q_full": q_full,
        "T": T, "Apsd_red": Apsd_red, "Aineq_red": Aineq_red,
        "Aeq749": Aeq749,
    }


def svec_to_mat(v, n):
    """Inverse row-major sqrt2 realified svec -> real symmetric n x n."""
    M = np.zeros((n, n), dtype=np.float64)
    iu, ju = np.triu_indices(n)
    vals = v.copy()
    # off-diagonal entries have sqrt2 factor
    off = iu != ju
    vals[off] = vals[off] / np.sqrt(2.0)
    M[iu, ju] = vals
    M[ju, iu] = vals
    return M


def mat_to_svec(M):
    n = M.shape[0]
    iu, ju = np.triu_indices(n)
    v = M[iu, ju].copy()
    off = iu != ju
    v[off] = v[off] * np.sqrt(2.0)
    return v


def block_svec_red(z, m):
    """All 32 block svec vectors at reduced z (list of arrays)."""
    s_all = m["b_psd"] - (m["Apsd_red"] @ z)
    return s_all


def block_svec_full(x, m):
    s_all = m["b_psd"] - (sp.load_npz(MODEL + "/VQ_full_Apsd_rowmajor.npz").tocsr() @ x)
    return s_all


def blocks_from_svec(s_all, m):
    out = []
    for k, (lo, hi, n) in enumerate(zip(m["row_offsets"][:-1], m["row_offsets"][1:], m["dims"])):
        out.append(svec_to_mat(np.asarray(s_all[lo:hi]), int(n)))
    return out


def svec_quad_weights(u, n):
    """weights w such that u^T M u = w . svec(M) for row-major sqrt2 svec."""
    iu, ju = np.triu_indices(n)
    w = np.empty(len(iu), dtype=np.float64)
    d = iu == ju
    w[d] = u[iu[d]] ** 2
    w[~d] = np.sqrt(2.0) * u[iu[~d]] * u[ju[~d]]
    return w


def round1_x_full():
    """Round-1 SCS candidate mapped to full 4,957 vars."""
    z = np.load(R1P1 + "/outputs/scs_probe_x.npz")
    xr = z["x"]
    z.close()
    rm = np.load(R1P1 + "/outputs/reduction_map.npz")
    T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]),
                      shape=tuple(int(s) for s in rm["T_shape"]))
    rm.close()
    return np.asarray(T @ xr).ravel()


def round2_x_scs_vq():
    z = np.load(R1P1 + "/outputs/scs_vq_x.npz")
    x = z["x"].copy()
    z.close()
    return x


def cut_from_block(z, m, k, u):
    """Linear functional c_full^T x (+ const) = u^T B_k(x) u.

    Returns c_full (4957,), const (0 for VQ blocks), value at z.
    Uses svec(B_k(x)) = b_k + R_k x with R_k rows = -A_full rows for block k.
    """
    n = int(m["dims"][k])
    w = svec_quad_weights(u, n)
    lo, hi = int(m["row_offsets"][k]), int(m["row_offsets"][k + 1])
    # full rows of Apsd = -R
    Afull = sp.load_npz(MODEL + "/VQ_full_Apsd_rowmajor.npz").tocsr()
    # c_j = w^T R_k[:,j] = - w^T A_k[:,j]
    c_full = -(Afull[lo:hi].T @ w)
    const = float(w @ m["b_psd"][lo:hi])
    c_full = np.asarray(c_full).ravel()
    return c_full, const, w
