#!/usr/bin/env python3
"""Facial reduction over the augmented equality affine hull (m=11 K lift).

For each of the 22 PSD blocks computes the common kernel
   K = {v : M(x) v = 0 for all x in null(A_aug)}
via G = sum_u L(Nu)^T L(Nu) with projector formula
   G = G_full - sum_{m,n} C_{mn} U_m^T U_n,  C = (A A^T)^+,
   U_m = sum_j A_{mj} L_j.
Reports kernel dims for: (a) all variables, (b) zero columns removed,
(c) full augmented equalities. Saves basis for (c).
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
AG = HERE.parent
OUT = AG / "outputs"; OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import clique_localizers as CL
import aug_eq

m = 11
orb = CL.build_orbits(m)
layout = CL.build_layout(m, orb)
par = layout["par_old"]
n = layout["npar"]; nold = layout["nold"]
offE, offT = layout["offset_E"], layout["offset_T"]
nE, nT = layout["nE_real"], layout["nT_real"]
EXP = CL.ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"

arows = aug_eq.build_rows(CL, m)
assert len(arows["old_rows"]) == 53 and len(arows["zero_rows"]) == 552

def realify(C):
    A = C.real; B = C.imag
    return np.block([[A, -B], [B, A]])

def projector_data(rows, ncols):
    """Return col_entries: list over j of list(m,val), Cmat (nrows x nrows) pseudoinverse,
    Vh (orthonormal rowspace basis, rank x ncols), dense A maybe."""
    A = aug_eq.sparse_from_rows(rows, ncols).toarray()
    col_entries = [[] for _ in range(ncols)]
    Acsc = sparse.csc_matrix(A)
    for j in range(ncols):
        s, e = Acsc.indptr[j], Acsc.indptr[j + 1]
        col_entries[j] = list(zip(Acsc.indices[s:e].tolist(), Acsc.data[s:e].tolist()))
    U, S, Vt = np.linalg.svd(A, full_matrices=False)
    tol = S[0] * 1e-11
    rank = int(np.sum(S > tol))
    Cmat = (U[:, :rank] * (1.0 / S[:rank] ** 2)) @ U[:, :rank].T
    return col_entries, Cmat, Vt[:rank].copy(), rank, S

def analyze_block(name, dim, coef_iter, col_entries, Cmat, Vh, A_dense, extra_const=None):
    """coef_iter(j) -> L_j (dim x dim real symmetric) for j in range(ncols)."""
    ncols = len(col_entries)
    t0 = time.time()
    G_full = np.zeros((dim, dim))
    G_zero = np.zeros((dim, dim))
    nrows = Cmat.shape[0]
    Uacc = np.zeros((nrows, dim, dim))
    zero_cols = set(arows["xzero_cols"]) | set(arows["e_extra_cols"]) | set(arows["t_extra_cols"])
    for j in range(ncols):
        L = coef_iter(j)
        G_full += L @ L
        if j not in zero_cols:
            G_zero += L @ L
        for (mi, val) in col_entries[j]:
            Uacc[mi] += val * L
    Uf = Uacc.reshape(nrows, dim * dim)
    Z = (Cmat @ Uf).reshape(nrows, dim, dim)
    corr = np.zeros((dim, dim))
    for mi in range(nrows):
        corr += Z[mi].T @ Uacc[mi]
    G_aug = G_full - corr
    G_aug = 0.5 * (G_aug + G_aug.T)
    out = {"dim": int(dim), "time_s": round(time.time() - t0, 1)}
    bases = {}
    for tag, G in (("full", G_full), ("zero", G_zero), ("aug", G_aug)):
        # regularize tiny asymmetry
        G = 0.5 * (G + G.T)
        w, V = np.linalg.eigh(G)
        scale = max(1.0, float(np.max(np.abs(w))))
        ker = [i for i in range(len(w)) if w[i] <= 1e-8 * scale]
        out[f"kernel_{tag}"] = int(len(ker))
        out[f"eigmin_{tag}"] = float(w[0]); out[f"eigmax_{tag}"] = float(w[-1])
        bases[tag] = V[:, ker] if ker else np.zeros((dim, 0))
    # constant term restriction (affine blocks): v in ker(G_aug) with const v = 0
    if extra_const is not None and np.max(np.abs(extra_const)) > 0:
        Q = bases["aug"]
        if Q.shape[1]:
            M = extra_const @ Q
            _, sv, vt = np.linalg.svd(M, full_matrices=True)
            rM = int(np.sum(sv > 1e-9 * max(1.0, sv[0] if sv.size else 1.0)))
            kd = Q.shape[1] - rM
            out["kernel_aug_const"] = int(kd)
            if kd:
                bases["augc"] = Q @ vt[rM:].T
            else:
                bases["augc"] = np.zeros((dim, 0))
        else:
            out["kernel_aug_const"] = 0
            bases["augc"] = np.zeros((dim, 0))
    # residual verification for aug kernel: sample random x in null(A_aug), check M(x) Q = 0
    Q = bases["aug"]
    if Q.shape[1] and Vh is not None and extra_const is None:
        rng = np.random.default_rng(12345 + dim)
        z = rng.standard_normal((ncols, 2))
        x = z - Vh.T @ (Vh @ z)
        Y = np.zeros((dim, Q.shape[1], 2))
        for j in range(ncols):
            if np.any(x[j] != 0.0):
                L = coef_iter(j)
                Y += (L @ Q)[:, :, None] * x[j][None, None, :]
        out["verify_random_null_residual"] = float(np.max(np.abs(Y))) if Y.size else 0.0
    out["_bases"] = bases
    print(f"{name:16s} dim {dim:3d} ker full {out['kernel_full']:2d} zero {out['kernel_zero']:2d} aug {out['kernel_aug']:2d}"
          + (f" augc {out.get('kernel_aug_const')}" if 'kernel_aug_const' in out else '')
          + f"  ({out['time_s']}s)", flush=True)
    return out

results = {}
store = {}
t00 = time.time()

# ---------------- old 12 blocks ----------------
old_blocks = CL.OLD.build_localizing_blocks(m, par)
old_mblocks = CL.OLD.build_m_blocks(m, par)
old_all = list(old_blocks) + list(old_mblocks)
Aold_rows = arows["old_rows"]
ce_old, C_old, Vh_old, rank_old, S_old = projector_data(Aold_rows, nold)
print("old equality rank", rank_old, "cond", S_old[0] / S_old[max(rank_old - 1, 0)], flush=True)
for blk in old_all:
    label = "old:" + blk["name"] + "_" + blk["sector"] if blk["sector"] != "M2" else "old:" + blk["name"]
    C = blk["coef"]  # (s,s,nold) complex
    s = C.shape[0]
    iscomplex = np.max(np.abs(C.imag)) > 1e-14
    dim = 2 * s if iscomplex else s
    def coef_iter(j, C=C, iscomplex=iscomplex):
        return realify(C[:, :, j]) if iscomplex else np.ascontiguousarray(C[:, :, j].real)
    const = blk.get("const", None)
    cextra = None
    if const is not None and np.max(np.abs(const)) > 0:
        cextra = realify(const) if iscomplex else const.real
    r = analyze_block(label, dim, coef_iter, ce_old, C_old, Vh_old, None, extra_const=cextra)
    bases = r.pop("_bases")
    results[label] = r
    for tag, V in bases.items():
        store[f"{label}|{tag}"] = V

# ---------------- K 10 blocks from export ----------------
def load_k():
    z = np.load(EXP / "block_coefficients_sparse.npz")
    blocks = []
    for i in range(10):
        pre = f"b{i:02d}"
        blk = {}
        for fam in ("HH", "HA", "AA"):
            key = [k for k in z.files if k.startswith(pre + "_") and k.endswith(f"_{fam}_data")][0]
            base = key[: -len("_data")]
            row = z[base + "_row"]; col = z[base + "_col"]; dat = z[base + "_data"]
            b, b2, ncol = [int(v) for v in z[base + "_shape"]]
            dense2 = np.zeros((b * b, ncol), dtype=np.complex128)
            dense2[row, col] = dat
            blk[fam] = dense2.reshape((b, b, ncol), order="F")
        meta = z[pre + "_meta"]
        blk["name"] = key.split(pre + "_")[1].rsplit("_", 1)[0]
        blk["b"] = int(meta[0])
        blocks.append(blk)
    return blocks

Aall_rows = arows["old_rows"] + arows["zero_rows"] + arows["SX"] + arows["SE"] + arows["ST"] + arows["ST2"]
ce_all, C_all, Vh_all, rank_all, S_all = projector_data(Aall_rows, n)
print("augmented equality rank", rank_all, "cond", S_all[0] / S_all[max(rank_all - 1, 0)], flush=True)
arows_rank = {"rank": rank_all, "min_sv": float(S_all[rank_all - 1]), "max_sv": float(S_all[0])}

kblocks = load_k()
for blk in kblocks:
    b = blk["b"]; s = 2 * b; dim = 2 * s
    HH, HA, AA = blk["HH"], blk["HA"], blk["AA"]
    nHH = HH.shape[2]; nHA = HA.shape[2]; nAA = AA.shape[2]
    def coef_iter(j, b=b, s=s, HH=HH, HA=HA, AA=AA, nHH=nHH, nHA=nHA, nAA=nAA):
        M = np.zeros((s, s), dtype=np.complex128)
        if j < nHH:
            M[:b, :b] = HH[:, :, j]
        if j < nold:
            ha = HA[:, :, j]
        elif offT <= j < offT + nT:
            ha = HA[:, :, nold + (j - offT)]
        else:
            ha = None
        if ha is not None:
            M[:b, b:] = ha
            M[b:, :b] = ha.conj().T
        if j < nold:
            aa = AA[:, :, j]
        elif offE <= j < offE + nE:
            aa = AA[:, :, nold + (j - offE)]
        else:
            aa = None
        if aa is not None:
            M[b:, b:] = aa
        return realify(M)
    label = "K:" + blk["name"]
    r = analyze_block(label, dim, coef_iter, ce_all, C_all, Vh_all, None)
    bases = r.pop("_bases")
    results[label] = r
    for tag, V in bases.items():
        store[f"{label}|{tag}"] = V

np.savez_compressed(OUT / "common_kernel_aug.npz", **{k: v for k, v in store.items() if v.size})
results["_meta"] = {"m": m, "n": n, "aug_rank": rank_all, "sv": arows_rank,
                    "total_time_s": round(time.time() - t00, 1)}
(OUT / "common_kernel_aug.json").write_text(json.dumps(results, indent=1))
print("done", results["_meta"])
