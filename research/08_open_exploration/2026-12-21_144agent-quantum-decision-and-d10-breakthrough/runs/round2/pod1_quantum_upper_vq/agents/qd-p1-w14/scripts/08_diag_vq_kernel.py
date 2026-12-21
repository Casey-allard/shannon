#!/usr/bin/env python3
"""Diagnostic for the VQ:A1_triv / VQ:A1_std affine-hull kernels: eigenvalue gap
and normalized residuals of M(x)Q (is the 4-real-dim kernel genuine or roundoff?)."""
from __future__ import annotations
import json, time
from pathlib import Path
import numpy as np
from scipy import sparse as sp

HERE = Path(__file__).resolve().parent
AG = HERE.parent
MODEL = AG.parent.parent / "model"
OUT = AG / "outputs"
with open(MODEL / "VQ_psd_labels.json") as f:
    labels = json.load(f)["labels"]
dims = [int(x) for x in np.load(MODEL / "VQ_psd_dims.npy")]
Apsd = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
n = Apsd.shape[1]; m_eq = Aeq.shape[0]; SQ2 = np.sqrt(2.0)
G = (Aeq @ Aeq.T).toarray(); C = np.linalg.inv(G)
Aeq_csc = Aeq.tocsc()
col_rows = []
for j in range(n):
    s, e = Aeq_csc.indptr[j], Aeq_csc.indptr[j + 1]
    col_rows.append(list(zip(Aeq_csc.indices[s:e].tolist(), Aeq_csc.data[s:e].tolist())))
def proj_null(z):
    return z - Aeq.T @ (C @ (Aeq @ z))
offs = {}; r0 = 0
for lab, d in zip(labels, dims):
    offs[lab] = (r0, d, d * (d + 1) // 2); r0 += d * (d + 1) // 2

diag = {}
for lab in ("VQ:A1_triv", "VQ:A1_std"):
    r0, d, rc = offs[lab]; s = d // 2
    Ablk = Apsd[r0:r0 + rc]
    ii, jj = np.triu_indices(d); mask = ii < s
    ii_u = ii[mask]; jj_u = jj[mask]
    Au = Ablk[mask].tocsc()
    cols = []
    for j in range(n):
        st, en = Au.indptr[j], Au.indptr[j + 1]
        cols.append((Au.indices[st:en], Au.data[st:en].astype(float)))
    Gf = np.zeros((s, s), dtype=np.complex128); U = np.zeros((m_eq, s, s), dtype=np.complex128)
    def buildH(idx, vals):
        H = np.zeros((s, s), dtype=np.complex128)
        if idx.size == 0: return H
        a = ii_u[idx]; b = jj_u[idx]; v = vals
        m1 = b < s
        if np.any(m1):
            a1 = a[m1]; b1 = b[m1]; v1 = v[m1]; dg = a1 == b1
            H[a1[dg], b1[dg]] += v1[dg]; od = ~dg
            if np.any(od):
                vo = v1[od] / SQ2
                H[a1[od], b1[od]] += vo; H[b1[od], a1[od]] += vo
        m2 = ~m1
        if np.any(m2):
            a2 = a[m2]; b2 = b[m2] - s; v2 = v[m2] / SQ2
            H[a2, b2] += -1j * v2; H[b2, a2] += 1j * v2
        return H
    Hcache = []
    for j in range(n):
        idx, vals = cols[j]
        H = buildH(idx, vals)
        Hcache.append(H)
        Gf += H.conj().T @ H
        for (mi, coef) in col_rows[j]:
            U[mi] += coef * H
    Uf = U.reshape(m_eq, s * s); Cf = (C @ Uf).reshape(m_eq, s, s)
    corr = np.zeros((s, s), dtype=np.complex128)
    for mi in range(m_eq):
        corr += Cf[mi].conj().T @ U[mi]
    Gaug = 0.5 * ((Gf - corr) + (Gf - corr).conj().T)
    w, V = np.linalg.eigh(Gaug)
    scale = max(1.0, float(np.max(np.abs(w))))
    entry = {"s": s, "eigmin10": [float(x) for x in w[:10]], "eigmax": float(w[-1]),
             "eigmin_rel10": [float(x / scale) for x in w[:10]],
             "tol_1e8_scale": float(1e-8 * scale)}
    print(lab, "eigmin10", [f"{x:.3e}" for x in w[:10]], "eigmax", f"{w[-1]:.3e}", flush=True)
    # normalized random-nullspace residual for both kernel dim 2 and dim 4
    rng = np.random.default_rng(4242 + s)
    for kdim in (2, 4):
        Q = V[:, :kdim]
        z = rng.standard_normal((n, 2)); X = proj_null(z)
        Y = np.zeros((s, kdim, 2), dtype=np.complex128)
        Ht = np.stack(Hcache, axis=0)  # (n,s,s)
        for u in range(2):
            Y[:, :, u] = np.tensordot(Ht, X[:, u], axes=([0], [0])) @ Q
        Mx = np.tensordot(Ht, X, axes=([0], [0]))  # (s,s,2)
        Mnorm = float(np.max([np.linalg.norm(Mx[:, :, u]) for u in range(2)]))
        Qnorm = float(np.linalg.norm(Q))
        entry[f"resid_kdim{kdim}_abs"] = float(np.max(np.abs(Y)))
        entry[f"resid_kdim{kdim}_rel_to_M"] = float(np.max(np.abs(Y)) / Mnorm)
        print(f"  kdim {kdim}: abs {np.max(np.abs(Y)):.3e} rel {np.max(np.abs(Y))/Mnorm:.3e} Mnorm {Mnorm:.3e}", flush=True)
    diag[lab] = entry
with open(OUT / "vq_a1_kernel_diagnostic.json", "w") as f:
    json.dump(diag, f, indent=1)
