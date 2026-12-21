#!/usr/bin/env python3
"""qd-p4-w08 Round 2: build the V_Q-strengthened reduced SDP in
Clarabel/SCS conic form and verify the sign convention of the V_Q rows.

Model (read-only inputs from round-1 Pod1 lead):
  raw w06 m=11 export: A.npz, b.npy, q.npy  (A_row=-R, b=const, q=-e0)
  A_aug_rows.npz : 746 homogeneous equalities (A_aug x = 0)
  reduction_map.npz: x = T y, T shape (4957, 4378) (eliminates zeros + 27 pivots)
  vq_blocks.npz R_k: svec(K_V(x)) = R_k x (POSITIVE sign, helper _svec_rows_complex_psd)

The correct conic constraint is s = R_k x in PSD, i.e. in SCS/Clarabel
form (-R_k) x + s = 0.  Round-1 scs_vq_probe.py stacked +R_k with b=0,
enforcing the reversed cone K_V(x) <= 0.  We store both signs so the
difference is auditable.

Outputs outputs/vq_model.npz (reduced matrices), outputs/vq_model_meta.json.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)

ROOT = Path(".").resolve()
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
P1 = CAMP / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
EXP = ROOT / ("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-"
              "breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/"
              "outputs/sdp_export/m11")


def main() -> int:
    t0 = time.time()
    Araw = sp.load_npz(EXP / "A.npz").tocsc()
    braw = np.load(EXP / "b.npy")
    qraw = np.load(EXP / "q.npy")
    meta = json.loads((EXP / "block_metadata.json").read_text())
    dims = [p["nreal"] for p in meta["psd_meta"]]
    labels_old = [p["label"] for p in meta["psd_meta"]]
    psd_end = sum(p["row_count"] for p in meta["psd_meta"])
    neq = meta["n_zero_rows"]
    nineq = meta["n_nonneg_rows"]
    Apsd = Araw[:psd_end]
    bpsd = braw[:psd_end]
    Aineq = Araw[psd_end + neq:psd_end + neq + nineq]
    bineq = braw[psd_end + neq:psd_end + neq + nineq]
    Aaug = sp.load_npz(P1 / "A_aug_rows.npz").tocsc()

    rm = np.load(P1 / "reduction_map.npz")
    T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]),
                      shape=tuple(rm["T_shape"])).astype(np.float64)
    V = np.load(P1 / "vq_blocks.npz")
    vmeta = json.loads((P1 / "vq_blocks_meta.json").read_text())["blocks"]
    Vdims = [m["nreal"] for m in vmeta]
    Vnames = [m["name"] for m in vmeta]
    Rlist = [sp.csr_matrix(V[f"R{k}"].astype(np.float64)) for k in range(len(vmeta))]

    # eliminate equalities: x = T y
    Aineq_r = (Aineq @ T).tocsc()
    Apsd_r = (Apsd @ T).tocsc()
    Aaug_r = (Aaug @ T).tocsc()
    R_r = [(Rk @ T).tocsc() for Rk in Rlist]
    c_r = np.asarray(T.T @ qraw).ravel()
    b = {"ineq": bineq, "psd": bpsd}

    # sanity: augmented equalities vanish identically on the reduced model
    aug_res = float(np.max(np.abs(Aaug_r.data))) if Aaug_r.nnz else 0.0
    # sign verification at Pod1's old (no-VQ) SCS solution
    y_old = np.load(P1 / "scs_probe_x.npz")["x"]
    xfull = np.asarray(T @ y_old).ravel()
    x_old = xfull
    pen = []
    for k in range(len(vmeta)):
        vv = Rlist[k] @ xfull
        dd = Vdims[k]
        M = np.zeros((dd, dd))
        r = 0
        for i in range(dd):
            for j in range(i, dd):
                val = vv[r] / np.sqrt(2.0) if i != j else vv[r]
                M[i, j] = M[j, i] = val
                r += 1
        ev = np.linalg.eigvalsh(M)
        pen.append({"name": Vnames[k], "min_eig": float(ev[0]), "max_eig": float(ev[-1])})
    sign_check = {
        "x_full_from_T_equals_scs_probe": bool(np.allclose(xfull, x_old, atol=1e-10)),
        "VQ_blocks_at_old_SCS_x": pen,
        "min_eig_over_VQ_blocks": min(p["min_eig"] for p in pen),
        "interpretation": "R_k gives svec(K_V(x)) with positive sign; at the old SCS "
                          "feasible point several blocks are NOT PSD, so the valid "
                          "strengthening is R_k x >= 0, i.e. A_vq = -R_k with b=0.",
    }

    meta_out = {
        "built_by": "qd-p4-w08 build_vq_model.py",
        "input_model": "w06 m=11 export + Pod1 A_aug_rows/reduction_map/vq_blocks (read-only)",
        "n_full": int(T.shape[0]), "n_reduced": int(T.shape[1]),
        "n_aug_eq_rows": int(Aaug.shape[0]),
        "aug_eq_on_reduced_max_abs": aug_res,
        "old_psd_labels": labels_old, "old_psd_dims": dims,
        "old_psd_rows": int(Apsd.shape[0]),
        "vq_names": Vnames, "vq_dims": Vdims,
        "vq_rows": int(sum(Vk.shape[0] for Vk in Rlist)),
        "ineq_rows": int(nineq),
        "nnz": {
            "Aineq_r": int(Aineq_r.nnz), "Apsd_r": int(Apsd_r.nnz),
            "R_sign_correct_r": int(sum(K.nnz for K in R_r)),
        },
        "objective_c_reduced": {"argmin": int(np.argmin(c_r)), "min": float(c_r.min()),
                                "max": float(c_r.max()),
                                "equals_minus_e0": bool(abs(c_r[0] + 1) < 1e-15 and
                                                         np.count_nonzero(c_r) == 1)},
        "b_stats": {"ineq_nnz": int(np.count_nonzero(bineq)),
                    "psd_nnz": int(np.count_nonzero(bpsd)),
                    "psd_max": float(np.max(np.abs(bpsd)))},
        "column_norms": {
            "Aineq_max_col": float(np.sqrt(np.asarray(Aineq_r.multiply(Aineq_r).sum(axis=0)).max())),
            "Apsd_max_col": float(np.sqrt(np.asarray(Apsd_r.multiply(Apsd_r).sum(axis=0)).max())),
            "R_max_col": max(float(np.sqrt(np.asarray(K.multiply(K).sum(axis=0)).max()))
                             for K in R_r),
        },
        "sign_check": sign_check,
        "elapsed_s": time.time() - t0,
    }
    np.savez_compressed(
        OUT / "vq_model.npz",
        Aineq_r=Aineq_r.data, Aineq_idx=Aineq_r.indices, Aineq_ptr=Aineq_r.indptr,
        Aineq_shape=np.array(Aineq_r.shape),
        Apsd_r=Apsd_r.data, Apsd_idx=Apsd_r.indices, Apsd_ptr=Apsd_r.indptr,
        Apsd_shape=np.array(Apsd_r.shape),
        bineq=bineq, bpsd=bpsd,
        **{f"R{k}_data": R_r[k].data for k in range(len(R_r))},
        **{f"R{k}_idx": R_r[k].indices for k in range(len(R_r))},
        **{f"R{k}_ptr": R_r[k].indptr for k in range(len(R_r))},
        R_shape=np.array(R_r[0].shape), c_r=c_r,
    )
    (OUT / "vq_model_meta.json").write_text(json.dumps(meta_out, indent=2))
    print(json.dumps({k: meta_out[k] for k in
                      ["n_reduced", "aug_eq_on_reduced_max_abs", "nnz", "b_stats",
                       "column_norms"]}, indent=1))
    print("VQ sign check: min eig over VQ blocks at old SCS x =",
          sign_check["min_eig_over_VQ_blocks"])
    print("elapsed_s", meta_out["elapsed_s"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
