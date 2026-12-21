#!/usr/bin/env python3
"""Negative eigenvectors of the 10 reduced VQ blocks at the round-1 SCS
candidate, and the corresponding valid linear cuts in the SDP variables.

For a realified symmetric block B_k(x) with svec(B_k(x)) = R_k x and a unit
eigenvector u (realified):
    u^T B_k(x) u = w(u)^T svec(B_k(x)) = (R_k^T w(u))^T x =: c_k^T x.
If u is an eigenvector with negative eigenvalue lambda at x_SCS then
c_k^T x_SCS = lambda < 0, so the valid inequality c_k^T x >= 0 (implied by
B_k(x) >=0, hence by K_V(x) >=0) cuts off x_SCS.

Saves c_full (4957,) and c_z = T^T c_full (4208,) for the most negative
distinct directions.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import vqlib as vl  # noqa: E402

OUT = vl.OUT


def main():
    m = vl.load_model()
    x = vl.round1_x_full()
    V = np.load(vl.MODEL + "/VQ_blocks_rowmajor.npz")
    rows = []
    all_eigs = {}
    candidates = []
    offs = m["row_offsets"]
    # VQ reduced blocks are k=22..31 in the full model; R index = k-22.
    for j in range(10):
        k = 22 + j
        n = int(m["dims"][k])
        R = V[f"R{j}"].astype(np.float64)
        s = R @ x
        M = vl.svec_to_mat(s, n)
        ev, U = np.linalg.eigh(M)
        all_eigs[m["labels"][k]] = [float(v) for v in ev[:8]]
        neg = np.flatnonzero(ev < -1e-6)
        for ii in neg:
            lam = float(ev[ii])
            u = U[:, ii]
            w = vl.svec_quad_weights(u, n)
            c_full = np.asarray(R.T @ w).ravel()
            val = float(c_full @ x)
            candidates.append({
                "block": m["labels"][k], "k": k, "lam": lam,
                "c_full": c_full, "eig_index": int(ii),
                "val_at_scs": val,
                "u": u.astype(np.float64),
            })
    candidates.sort(key=lambda d: d["lam"])
    ncut = 8
    selected = candidates[:ncut]
    T = m["T"]
    c_fulls = np.stack([d["c_full"] for d in selected])
    c_zs = np.stack([np.asarray(T.T @ d["c_full"]).ravel() for d in selected])
    lams = np.array([d["lam"] for d in selected])
    vals = np.array([d["val_at_scs"] for d in selected])
    blocks = [d["block"] for d in selected]
    # verify cut values at x_full against lambda
    cut_check = [float(np.max(np.abs(c_fulls[i] @ x - lams[i]))) for i in range(ncut)]
    # same cut evaluated via T z representation for z_ls
    import scipy.sparse.linalg as spla
    zls = spla.lsqr(T, x, atol=1e-13, btol=1e-13, iter_lim=10000)[0]
    xls = np.asarray(T @ zls).ravel()
    cz_check = [float(c_zs[i] @ zls - c_fulls[i] @ xls) for i in range(ncut)]
    info = []
    for i in range(ncut):
        c = c_fulls[i]
        order = np.argsort(-np.abs(c))[:12]
        info.append({
            "rank": i, "block": blocks[i], "lambda_at_scs": float(lams[i]),
            "c_full_dot_x_scs": float(vals[i]),
            "c_norm": float(np.linalg.norm(c)),
            "c_p_coeff": float(c[0]),
            "c_norm_by_block": {
                "old_0_391": float(np.linalg.norm(c[:392])),
                "X_392_411": float(np.linalg.norm(c[392:412])),
                "E_412_1874": float(np.linalg.norm(c[412:1875])),
                "T_1875_4956": float(np.linalg.norm(c[1875:])),
            },
            "top_abs_indices": [int(j) for j in order],
            "top_abs_values": [float(c[j]) for j in order],
            "cut_value_at_Tzls": float(c_zs[i] @ zls),
            "max_abs_cut_check": cut_check[i],
            "cz_check": cz_check[i],
        })
    maxdim = max(d["u"].size for d in selected)
    U_pad = np.zeros((ncut, maxdim))
    for i, d in enumerate(selected):
        U_pad[i, :d["u"].size] = d["u"]
    np.savez_compressed(
        os.path.join(OUT, "arrays", "kv_cuts.npz"),
        c_full=c_fulls, c_z=c_zs, lambdas=lams,
        block_names=np.array(blocks),
        vec_realified_padded=U_pad,
        vec_lengths=np.array([d["u"].size for d in selected]))
    summary = {
        "n_negative_eigs_full_KV_below_-1e-6": 14,
        "all_VQ_block_smallest_eigs": all_eigs,
        "n_candidate_negative_realified_modes_below_-1e-6": len(candidates),
        "selected_cuts": info,
        "note": "c^T x = u^T B_k(x) u is implied >=0 by K_V(x)>=0; value at round-1 SCS x is negative (cut violated).",
    }
    with open(os.path.join(OUT, "kv_cuts.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    for it in info:
        print(it["rank"], it["block"], "lam", it["lambda_at_scs"],
              "c_norm", it["c_norm"], "c_p", it["c_p_coeff"])
    print("block smallest eigs:", {k: (round(v[0], 8), round(v[1], 8))
                                   for k, v in all_eigs.items()})
    print("saved cuts")


if __name__ == "__main__":
    main()
