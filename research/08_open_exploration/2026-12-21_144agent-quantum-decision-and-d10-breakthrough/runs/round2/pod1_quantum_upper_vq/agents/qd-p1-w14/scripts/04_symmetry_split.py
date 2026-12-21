#!/usr/bin/env python3
"""Round-2 qd-p1-w14: symmetry analysis of block coefficient matrices.

Tests whether the triv-sector blocks further block-diagonalize under the full
S_m symmetry: in the H0=S_{m-1} x D4(Q0) basis, the triv word-space columns
[identity(opt), message0 piece (c), sum-of-others piece (c)] split orthogonally
into S_m-invariant (delta+c) and standard_{m-1} (c) directions
  q_eq = (e0 + sqrt(m-1) e1)/sqrt(m),  s = (sqrt(m-1) e0 - e1)/sqrt(m).
A block is S_m-split if for every variable-direction coefficient matrix H_j,
U^T H_j U is block diagonal (off-block norm ~ 0).
Checked for old (complex) triv blocks, K triv blocks (control), VQ triv blocks.
Also reports the reduced block-dimension / svec-row count if VQ blocks split.
"""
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
n = Apsd.shape[1]
m = 11; K = m - 1
Cs = {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12}

def split_T(irrep, m=11):
    c = Cs[irrep]; delta = 1 if irrep == "A1" else 0
    b = delta + 2 * c
    T = np.zeros((b, b))
    if delta:
        T[0, 0] = 1.0
    for mu in range(c):
        e0 = delta + mu; e1 = delta + c + mu
        T[e0, delta + mu] = 1.0 / np.sqrt(m)
        T[e1, delta + mu] = np.sqrt(K) / np.sqrt(m)
        T[e0, delta + c + mu] = np.sqrt(K) / np.sqrt(m)
        T[e1, delta + c + mu] = -1.0 / np.sqrt(m)
    I = list(range(delta + c)); J = list(range(delta + c, b))
    return T, I, J, c, delta

def get_cols(Ablk, rc, s, d):
    """Return per-column entries mapped to complex H reconstruction arrays."""
    ii, jj = np.triu_indices(d)
    mask = ii < s
    ii_u = ii[mask]; jj_u = jj[mask]
    Au = Ablk[mask].tocsc()
    cols = []
    for j in range(n):
        st, en = Au.indptr[j], Au.indptr[j + 1]
        cols.append((Au.indices[st:en], Au.data[st:en].astype(float)))
    return ii_u, jj_u, cols, np.sqrt(2.0)

def build_H(ii, jj, idx, vals, s, SQ2):
    H = np.zeros((s, s), dtype=np.complex128)
    if idx.size == 0:
        return H
    a = ii[idx]; b = jj[idx]; v = vals
    m1 = b < s
    if np.any(m1):
        a1 = a[m1]; b1 = b[m1]; v1 = v[m1]
        diag = a1 == b1
        H[a1[diag], b1[diag]] += v1[diag]
        od = ~diag
        if np.any(od):
            vo = v1[od] / SQ2
            H[a1[od], b1[od]] += vo; H[b1[od], a1[od]] += vo
    m2 = ~m1
    if np.any(m2):
        a2 = a[m2]; b2 = b[m2] - s; v2 = v[m2] / SQ2
        H[a2, b2] += -1j * v2; H[b2, a2] += 1j * v2
    return H

res = {"m": m, "blocks": {}, "notes": "relative off-block norm = max_j ||P_off H_j||_F / max(1e-300, ||H_j||_F)"}
r0 = 0
for lab, d in zip(labels, dims):
    rc = d * (d + 1) // 2
    Ablk = Apsd[r0:r0 + rc]; r0 += rc
    kind = lab.split(":")[0]
    name = lab.split(":")[1]
    if kind == "old":
        if name in ("M2_triv", "M2_std"):
            continue
        irrep, sector = name.split("_")
        if sector != "triv":
            continue
        # old block is a single complex Hermitian matrix of size s=d/2
        s = d // 2
        T, I, J, c, delta = split_T(irrep)
        assert len(I) + len(J) == s, (lab, s, len(I), len(J))
        ii, jj, cols, SQ2 = get_cols(Ablk, rc, s, d)
        offmax = 0.0; onmax = 0.0
        t0 = time.time()
        for j in range(n):
            idx, vals = cols[j]
            H = build_H(ii, jj, idx, vals, s, SQ2)
            nrm = np.linalg.norm(H)
            if nrm == 0: continue
            A1 = T[:, I].T @ H @ T[:, J]
            B1 = T[:, I].T @ H @ T[:, I]; B2 = T[:, J].T @ H @ T[:, J]
            offmax = max(offmax, np.linalg.norm(A1) / nrm)
            onmax = max(onmax, (np.linalg.norm(B1) + np.linalg.norm(B2)) / nrm)
        res["blocks"][lab] = {"type": "old_triv_single", "b": s, "c": c, "delta": delta,
                              "invariant_size": len(I), "standard_size": len(J),
                              "max_relative_offblock": float(offmax), "max_relative_onblock": float(onmax),
                              "splits": bool(offmax < 1e-9), "time_s": round(time.time() - t0, 1)}
        print(lab, res["blocks"][lab], flush=True)
    elif kind in ("clique_K", "VQ"):
        irrep, sector = name.split("_")
        if sector != "triv":
            continue
        b = d // 4  # complex block size = 2b, realified dim = 4b
        s = 2 * b
        T, I, J, c, delta = split_T(irrep)
        assert len(I) + len(J) == b, (lab, b, len(I), len(J))
        U = np.zeros((s, s))
        U[:b, :b] = T; U[b:, b:] = T
        Ifull = I + [b + x for x in I]
        Jfull = J + [b + x for x in J]
        ii, jj, cols, SQ2 = get_cols(Ablk, rc, s, d)
        offmax = 0.0; onmax = 0.0
        t0 = time.time()
        for j in range(n):
            idx, vals = cols[j]
            H = build_H(ii, jj, idx, vals, s, SQ2)
            nrm = np.linalg.norm(H)
            if nrm == 0: continue
            C = U.T @ H @ U
            o = C[np.ix_(Ifull, Jfull)]
            on = C[np.ix_(Ifull, Ifull)]; st = C[np.ix_(Jfull, Jfull)]
            offmax = max(offmax, np.linalg.norm(o) / nrm)
            onmax = max(onmax, (np.linalg.norm(on) + np.linalg.norm(st)) / nrm)
        res["blocks"][lab] = {"type": kind + "_triv_doubled", "b_plain": b, "complex_block_size": s, "c": c, "delta": delta,
                              "invariant_complex_size": 2 * len(I), "standard_complex_size": 2 * len(J),
                              "invariant_real_dim": 4 * len(I), "standard_real_dim": 4 * len(J),
                              "max_relative_offblock": float(offmax), "max_relative_onblock": float(onmax),
                              "splits": bool(offmax < 1e-9), "time_s": round(time.time() - t0, 1)}
        print(lab, {k: v for k, v in res["blocks"][lab].items() if k != "type"}, flush=True)
    else:
        continue

# summarize split for VQ / old if they split
for grp in ("VQ", "old_triv_single", "clique_K_triv_doubled"):
    pass
vq = {k: v for k, v in res["blocks"].items() if k.startswith("VQ:")}
res["vq_summary"] = {
    "all_split": bool(all(v["splits"] for v in vq.values())),
    "n_checked": len(vq),
    "vq_svec_rows_before": 13552,
}
if vq and all(v["splits"] for v in vq.values()):
    # rows after split: VQ triv split pieces + std blocks unchanged
    std_rows = {"A1": 820, "A2": 78, "B1": 300, "B2": 300, "E": 1176}
    rows_after = 0; parts = {}
    for ir in ("A1", "A2", "B1", "B2", "E"):
        v = vq["VQ:" + ir + "_triv"]
        r_inv = v["invariant_real_dim"]; r_std = v["standard_real_dim"]
        rows = r_inv * (r_inv + 1) // 2 + r_std * (r_std + 1) // 2 + std_rows[ir]
        rows_after += rows
        parts[ir] = {"invariant_real_dim": r_inv, "standard_real_dim": r_std, "std_block_rows": std_rows[ir], "rows_after": rows}
    res["vq_summary"].update({"parts": parts, "vq_svec_rows_after_split": int(rows_after),
                              "vq_svec_rows_saved": int(13552 - rows_after), "fraction_remaining": round(rows_after / 13552, 4)})
old = {k: v for k, v in res["blocks"].items() if v["type"] == "old_triv_single"}
res["old_summary"] = {"all_split": bool(all(v["splits"] for v in old.values())), "n_checked": len(old)}
if old and all(v["splits"] for v in old.values()):
    rows_saved = 0
    for k, v in old.items():
        r_before = (2 * v["b"]) * (2 * v["b"] + 1) // 2
        d1 = 2 * v["invariant_size"]; d2 = 2 * v["standard_size"]
        r_after = d1 * (d1 + 1) // 2 + d2 * (d2 + 1) // 2
        rows_saved += r_before - r_after
    res["old_summary"]["svec_rows_saved_by_split"] = int(rows_saved)
kblocks = {k: v for k, v in res["blocks"].items() if k.startswith("clique_K:")}
res["k_summary"] = {"any_split": bool(any(v["splits"] for v in kblocks.values())),
                    "max_relative_offblock": max((v["max_relative_offblock"] for v in kblocks.values()), default=None)}
with open(OUT / "symmetry_split.json", "w") as f:
    json.dump(res, f, indent=1)
print("vq_summary", json.dumps(res["vq_summary"], indent=1))
print("old_summary", json.dumps(res["old_summary"], indent=1))
print("k_summary", json.dumps(res["k_summary"], indent=1))
