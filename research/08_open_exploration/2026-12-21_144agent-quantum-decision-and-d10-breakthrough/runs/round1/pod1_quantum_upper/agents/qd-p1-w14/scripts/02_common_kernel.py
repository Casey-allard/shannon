#!/usr/bin/env python3
"""Facial-reduction probe: common kernel of each of the 22 PSD blocks over the
linear hull spanned by all variable directions (as-built model, m=11).
For each block builds real symmetric coefficient matrices L_j (realification
for complex Hermitian blocks), forms G = sum_j L_j^T L_j, reports kernel dims.
Reads the exported m=11 SDP from the prior campaign (read-only).
Writes outputs/common_kernel_full.json and outputs/common_kernel_full.npz.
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

ROOT = CL.ROOT
EXP = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
m = 11
orb = CL.build_orbits(m)
layout = CL.build_layout(m, orb)
par = layout["par_old"]
n = layout["npar"]
nold = layout["nold"]
offE, offT = layout["offset_E"], layout["offset_T"]
nT = layout["nT_real"]

def realify(C):
    """C complex s x s -> real 2s x 2s symmetric."""
    A = C.real; B = C.imag
    return np.block([[A, -B], [B, A]])

def herm_eval_load_k():
    z = np.load(EXP / "block_coefficients_sparse.npz")
    blocks = []
    for i in range(10):
        pre = f"b{i:02d}"
        names = sorted(set(k.split("_")[-2] for k in z.files if k.startswith(pre + "_") and k.endswith("_data")))
        blk = {}
        for fam in ("HH", "HA", "AA"):
            key = [k for k in z.files if k.startswith(pre + "_") and k.endswith(f"_{fam}_data")][0]
            base = key[: -len("_data")]
            row = z[base + "_row"]; col = z[base + "_col"]; dat = z[base + "_data"]
            shape = tuple(int(v) for v in z[base + "_shape"])
            b, b2, ncol = shape
            assert b == b2
            dense2 = np.zeros((b * b, ncol), dtype=np.complex128)
            dense2[row, col] = dat
            arr = dense2.reshape((b, b, ncol), order="F")
            blk[fam] = arr
        meta = z[pre + "_meta"]
        blk["name"] = key.split(pre + "_")[1].rsplit("_", 1)[0]
        blk["b"] = int(meta[0]); blk["size"] = int(meta[1]); blk["copies"] = int(meta[2])
        blocks.append(blk)
    return blocks

def k_coeff_tensor(blk):
    """Return L tensor (n, 2s, 2s) real via lazy matrix builder closure."""
    b = blk["b"]; s = 2 * b
    HH, HA, AA = blk["HH"], blk["HA"], blk["AA"]
    nHH = HH.shape[2]; nHA = HA.shape[2]; nAA = AA.shape[2]
    def build(j):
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
        elif layout["offset_E"] <= j < layout["offset_E"] + layout["nE_real"]:
            aa = AA[:, :, nold + (j - layout["offset_E"])]
        else:
            aa = None
        if aa is not None:
            M[b:, b:] = aa
        return realify(M)
    return build, s

def old_coeff_tensor():
    old_blocks = CL.OLD.build_localizing_blocks(m, par)
    old_mblocks = CL.OLD.build_m_blocks(m, par)
    out = []
    for blk in list(old_blocks) + list(old_mblocks):
        C = blk["coef"]  # (s,s,nold) complex
        const = blk.get("const", None)
        out.append((blk["name"], blk["sector"], C, const))
    return out

res = {}
store = {}
t00 = time.time()
# --- old 12 blocks ---
for name, sector, C, const in old_coeff_tensor():
    t0 = time.time()
    s = C.shape[0]
    iscomplex = np.max(np.abs(C.imag)) > 1e-14 or (const is not None and np.max(np.abs(const.imag)) > 1e-14)
    G = np.zeros((2 * s, 2 * s) if iscomplex else (s, s))
    for j in range(nold):
        L = realify(C[:, :, j]) if iscomplex else np.ascontiguousarray(C[:, :, j].real)
        G += L @ L
    w, V = np.linalg.eigh(G)
    scale = max(1.0, float(w[-1]))
    ker = [i for i in range(len(w)) if w[i] <= 1e-9 * scale]
    # intersect with kernel of constant term if any
    if const is not None and np.max(np.abs(const)) > 0:
        Cm = realify(const) if iscomplex else const.real
        # candidate kernel vectors v: Cm v = 0; project
        WV = V[:, ker] if ker else np.zeros((G.shape[0], 0))
        if WV.shape[1]:
            sv = np.linalg.svd(Cm @ WV, compute_uv=False) if False else None
            Q, _ = np.linalg.qr(WV)
            M = Cm @ Q
            # null space of M within Q-coordinates
            u_, s_, vt_ = np.linalg.svd(M, full_matrices=True)
            # dimension of {c: M c =0} = Q.shape[1] - rank(M)
            rankM = int(np.sum(s_ > 1e-9 * max(1.0, s_[0] if s_.size else 1)))
            kerdim = Q.shape[1] - rankM
            if kerdim > 0:
                # exact candidate basis: last kerdim right singular vectors
                basis = Q @ vt_[rankM:].T
            else:
                basis = np.zeros((G.shape[0], 0))
        else:
            basis = np.zeros((G.shape[0], 0))
    else:
        basis = V[:, ker] if ker else np.zeros((G.shape[0], 0))
    res[name + "_" + sector] = {"sector": sector, "block_real_dim": int(G.shape[0]), "kernel_dim": int(basis.shape[1]),
                 "eig_min": float(w[0]), "eig_max": float(w[-1]), "time_s": round(time.time() - t0, 1),
                 "hermitian_complex": bool(iscomplex)}
    store[f"vec_{name}_{sector}"] = basis
    print(f"old {name + '_' + sector:14s} dim {G.shape[0]:3d} kernel {basis.shape[1]:2d} eigmin {w[0]:.3e} eigmax {w[-1]:.3e} ({time.time()-t0:.1f}s)", flush=True)
    np.save(OUT / f"_tmp_{name}_{sector}.npy", basis)

# --- K 10 blocks ---
for blk in herm_eval_load_k():
    t0 = time.time()
    name = "clique_K:" + blk["name"]
    build, s = k_coeff_tensor(blk)
    dim = 2 * s
    G = np.zeros((dim, dim))
    for j in range(n):
        L = build(j)
        G += L @ L
    w, V = np.linalg.eigh(G)
    scale = max(1.0, float(w[-1]))
    ker = [i for i in range(len(w)) if w[i] <= 1e-9 * scale]
    basis = V[:, ker] if ker else np.zeros((dim, 0))
    res[name] = {"sector": "K", "block_real_dim": int(dim), "kernel_dim": int(basis.shape[1]),
                 "eig_min": float(w[0]), "eig_max": float(w[-1]), "time_s": round(time.time() - t0, 1)}
    store[f"vec_{name}"] = basis
    np.save(OUT / f"_tmp_{name.replace(':', '_')}.npy", basis)
    print(f"K   {blk['name']:10s} dim {dim:3d} kernel {basis.shape[1]:2d} eigmin {w[0]:.3e} eigmax {w[-1]:.3e} ({time.time()-t0:.1f}s)", flush=True)

# remove temp files after saving consolidated npz
for key in list(store):
    p = OUT / f"_tmp_{key.replace('vec_', '').replace(':', '_')}.npy"
    if p.exists():
        p.unlink()
np.savez_compressed(OUT / "common_kernel_full.npz", **{k: v for k, v in store.items() if v.size})
res["total_time_s"] = round(time.time() - t00, 1)
(OUT / "common_kernel_full.json").write_text(json.dumps(res, indent=1))
print("done", res["total_time_s"])
