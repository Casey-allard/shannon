#!/usr/bin/env python3
"""Inspect the Round-1 SCS V_Q dual candidate y against the V_Q-strengthened model.

Read-only inputs:
  * canonical Round-2 Pod1 model export (VQ_full_*),
  * Round-1 Pod1 SCS candidate arrays scs_vq_x.npz (x, y),
  * Round-1 A_aug_rows.npz (746 rows actually used in the SCS run).

Outputs diagnostic JSON with:
  * dual stationarity residual A^T y + q (full-space and per row class);
  * nonnegativity margins of y_l;
  * PSD block eigenvalues / margins of the dual blocks (full realified matrix
    and Hermitian projection for complex-realified blocks);
  * dual objective b^T y and comparison with primal p = x[0];
  * primal feasibility residuals of the same SCS iterate.

This is a diagnostic; no certificate is claimed.
"""
from __future__ import annotations
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

ROOT = Path(__file__).resolve().parents[6]  # campaign root
MODEL = ROOT / "runs/round2/pod1_quantum_upper_vq/model"
R1 = ROOT / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"


def svec_to_sym(v, n):
    M = np.zeros((n, n), dtype=np.float64)
    r = 0
    for i in range(n):
        for j in range(i, n):
            val = v[r] / np.sqrt(2.0) if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    return M


def load_model():
    Apsd = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
    Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
    q = np.load(MODEL / "VQ_full_q.npy")
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    dims = np.load(MODEL / "VQ_psd_dims.npy").astype(int).tolist()
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())["labels"]
    prior_campaign = ROOT.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"
    old_meta = json.loads((prior_campaign /
        "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11/block_metadata.json"
    ).read_text())
    kinds = [p["kind"] + (":real" if p["kind"] == "old_real" else ":complex") for p in old_meta["psd_meta"]]
    for lab in labels[len(kinds):]:
        kinds.append("vq:complex")
    return dict(Apsd=Apsd, Aeq=Aeq, Aineq=Aineq, q=q, bpsd=bpsd, bineq=bineq,
                dims=dims, labels=labels, kinds=kinds)


def block_metrics(y_psd, dims, labels, kinds):
    out = []
    off = 0
    for d, lab, kind in zip(dims, labels, kinds):
        cnt = d * (d + 1) // 2
        Y = svec_to_sym(y_psd[off:off + cnt], d)
        off += cnt
        record = {"label": lab, "kind": kind, "nreal": d}
        if kind.endswith(":complex"):
            nc = d // 2
            P = Y[:nc, :nc]
            Q = Y[:nc, nc:]
            R = Y[nc:, nc:]
            A = 0.5 * (P + R)
            A = 0.5 * (A + A.T)
            Bskew = 0.5 * (Q.T - Q)
            H = A + 1j * Bskew
            evH = np.linalg.eigvalsh(H)
            evY = np.linalg.eigvalsh(0.5 * (Y + Y.T))
            record.update({"min_eig_hermitian_projection": float(evH[0]),
                           "max_eig_hermitian_projection": float(evH[-1]),
                           "n_negative_hermitian": int(np.sum(evH < -1e-9)),
                           "min_eig_full_real_sym": float(evY[0])})
        else:
            evY = np.linalg.eigvalsh(0.5 * (Y + Y.T))
            record.update({"min_eig_hermitian_projection": float(evY[0]),
                           "max_eig_hermitian_projection": float(evY[-1]),
                           "n_negative_hermitian": int(np.sum(evY < -1e-9)),
                           "min_eig_full_real_sym": float(evY[0])})
        out.append(record)
    return out


def main():
    t0 = time.time()
    M = load_model()
    Apsd, Aeq, Aineq, q, bpsd, bineq = (M[k] for k in ("Apsd", "Aeq", "Aineq", "q", "bpsd", "bineq"))
    dims, labels, kinds = M["dims"], M["labels"], M["kinds"]
    nvar = Apsd.shape[1]
    print("model", Apsd.shape, Aeq.shape, Aineq.shape, "dims", dims, flush=True)

    z = np.load(R1 / "scs_vq_x.npz")
    x = np.asarray(z["x"], dtype=np.float64)
    y = np.asarray(z["y"], dtype=np.float64)
    Aaug746 = sp.load_npz(R1 / "A_aug_rows.npz").tocsr()
    naug = Aaug746.shape[0]
    nineq = Aineq.shape[0]
    npsd = Apsd.shape[0]
    assert y.size == naug + nineq + npsd, (y.size, naug, nineq, npsd)
    yz = y[:naug]
    yl = y[naug:naug + nineq]
    yp = y[naug + nineq:]
    print("y sizes", naug, nineq, npsd, "x[0]", x[0], flush=True)

    # stationarity: A_used^T y + q with A_used = [Aaug746; Aineq; Apsd33048]
    A_used = sp.vstack([Aaug746, Aineq, Apsd]).tocsc()
    r = np.asarray(A_used.T @ y).ravel() + q
    # split residual by row classes
    r_all = np.asarray(A_used.T @ y).ravel()
    rec = {
        "source_candidate": str(R1 / "scs_vq_x.npz"),
        "array_shapes": {"x": list(x.shape), "y": list(y.shape)},
        "candidate_p_x0": float(x[0]),
        "candidate_x_l2": float(np.linalg.norm(x)),
        "rows_used": {"naug746": int(naug), "nineq44": int(nineq), "npsd33048": int(npsd)},
        "dual_stationarity": {
            "max_abs_residual_Aty_plus_q": float(np.max(np.abs(r))),
            "l2_residual": float(np.linalg.norm(r)),
            "argmax_var": int(np.argmax(np.abs(r))),
            "n_abs_gt_1e-3": int(np.sum(np.abs(r) > 1e-3)),
            "n_abs_gt_1e-6": int(np.sum(np.abs(r) > 1e-6)),
            "residual_head": r[:10].tolist(),
            "q_support": np.flatnonzero(q).tolist(),
        },
        "dual_cone": {
            "y_ineq_min": float(yl.min()),
            "y_ineq_n_negative": int(np.sum(yl < -1e-12)),
            "y_ineq_max_abs": float(np.max(np.abs(yl))),
        },
        "dual_blocks": block_metrics(yp, dims, labels, kinds),
        "dual_objective": {
            "b_dot_y_bineq_plus_bpsd": float(bineq @ yl + bpsd @ yp),
            "bineq_dot_yl": float(bineq @ yl),
            "bpsd_dot_yp": float(bpsd @ yp),
            "SCS_reported_dobj": -8.491002575205157e-05,
        },
        "primal_residuals_same_iterate": {
            "p": float(x[0]),
            "Aaug746_max_abs": float(np.max(np.abs(Aaug746 @ x))),
            "Aineq_violation": float(np.max(np.maximum(Aineq @ x - bineq, 0.0))),
            "Aineq_max_abs": float(np.max(np.abs(Aineq @ x - bineq))),
        },
    }
    # primal PSD slacks
    sv = bpsd - Apsd @ x
    off = 0
    prim_blocks = []
    for d, lab in zip(dims, labels):
        cnt = d * (d + 1) // 2
        S = svec_to_sym(sv[off:off + cnt], d)
        off += cnt
        ev = np.linalg.eigvalsh(0.5 * (S + S.T))
        prim_blocks.append({"label": lab, "nreal": d, "min_eig": float(ev[0]), "max_eig": float(ev[-1])})
    rec["primal_residuals_same_iterate"]["psd_blocks"] = prim_blocks
    rec["primal_residuals_same_iterate"]["min_psd_eig"] = float(min(b["min_eig"] for b in prim_blocks))

    # summary stats over dual blocks
    mins = [b["min_eig_hermitian_projection"] for b in rec["dual_blocks"]]
    rec["dual_blocks_summary"] = {
        "n_blocks": len(mins),
        "min_eig_over_blocks": float(min(mins)),
        "max_of_block_min_eigs": float(max(mins)),
        "n_blocks_with_negative_min_eig": int(sum(1 for v in mins if v < -1e-12)),
        "blocks_most_negative": sorted(
            [{"label": b["label"], "min_eig": b["min_eig_hermitian_projection"]} for b in rec["dual_blocks"]],
            key=lambda r: r["min_eig"])[:8],
    }
    rec["elapsed_s"] = time.time() - t0
    (OUT / "round1_scs_vq_dual_inspection.json").write_text(json.dumps(rec, indent=1))
    print(json.dumps({k: rec[k] for k in ("dual_stationarity", "dual_cone", "dual_blocks_summary", "dual_objective")}, indent=1))
    print("saved", OUT / "round1_scs_vq_dual_inspection.json")


if __name__ == "__main__":
    main()
