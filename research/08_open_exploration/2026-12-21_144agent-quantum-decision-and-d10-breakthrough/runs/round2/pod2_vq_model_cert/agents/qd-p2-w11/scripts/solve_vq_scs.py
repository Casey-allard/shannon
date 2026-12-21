#!/usr/bin/env python3
"""Independent bounded direct SCS (3.4.0) run on the POD1 CORRECTED V_Q model.

Uses the exported ROW-major realified sqrt2 svec rows (SCS convention) from
runs/round2/pod1_quantum_upper_vq/model after verifying the current model SHA.
Rows are ordered [zero equalities, nonneg inequalities, PSD blocks].
SCS conic form: A x + s = b, s in K; PSD rows of exported A are -R so
s = b - A x = svec_row(B(x)) and is PSD for a feasible point.

Modes:
  maxp    : c = q = -e0 (minimize -p; same as exported q)
  feas_p1 : add equality x[0]=1, c=0 (direct feasibility test)
SCS is an operator-splitting first-order solver: results are diagnostics only,
never certificates.  This script uses a bounded time/iteration limit.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MY = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import solve_vq_clarabel as CV


def svec_row_to_mats(v, dims):
    v = np.asarray(v, dtype=np.float64)
    out = []
    off = 0
    for d in dims:
        n = int(d)
        cnt = n * (n + 1) // 2
        vv = v[off:off + cnt]
        off += cnt
        M = np.zeros((n, n))
        k = 0
        for i in range(n):
            for j in range(i, n):
                val = vv[k] / np.sqrt(2.0) if i != j else vv[k]
                M[i, j] = val
                M[j, i] = val
                k += 1
        out.append(M)
    assert off == len(v)
    return out


def eig_min_row(v, dims):
    return [float(np.min(np.linalg.eigvalsh(M))) for M in svec_row_to_mats(v, dims)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="maxp", choices=["maxp", "feas_p1"])
    ap.add_argument("--time-limit", type=float, default=180.0)
    ap.add_argument("--max-iters", type=int, default=5000)
    ap.add_argument("--eps", type=float, default=1e-7)
    ap.add_argument("--tag", default=None)
    ap.add_argument("--outdir", default=os.path.join(MY, "outputs"))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    import scs
    t0 = time.time()
    d = CV.MODEL
    with open(os.path.join(d, "VQ_MODEL_SHA256.json")) as f:
        hashes = json.load(f)
    mism = []
    for sec in ("files", "extra_files"):
        for name, info in hashes.get(sec, {}).items():
            p = os.path.join(d, name)
            if not os.path.isfile(p) or CV.sha_file(p) != info["sha256"]:
                mism.append(name)
    Arow = sp.load_npz(os.path.join(d, "VQ_full_Apsd_rowmajor.npz")).tocsc()
    Aineq = sp.load_npz(os.path.join(d, "VQ_full_Aineq44.npz")).tocsc()
    Aeq = sp.load_npz(os.path.join(d, "VQ_full_Aeq749.npz")).tocsc()
    bpsd = np.load(os.path.join(d, "VQ_full_bpsd.npy"))
    bineq = np.load(os.path.join(d, "VQ_full_bineq.npy"))
    q = np.load(os.path.join(d, "VQ_full_q.npy"))
    dims = np.load(os.path.join(d, "VQ_psd_dims.npy"))
    perm = np.load(os.path.join(d, "VQ_svec_col_row_perm.npy"))
    n_psd = int(Arow.shape[0])
    assert n_psd == int(sum(int(x) * (int(x) + 1) // 2 for x in dims)) == 33048
    # sign sanity on the CURRENT corrected export: VQ rows must be -R
    with np.load(os.path.join(d, "VQ_blocks_rowmajor.npz"), allow_pickle=False) as z:
        RV = sp.vstack([sp.csr_matrix(z[f"R{k}"].astype(np.float64)) for k in range(10)]).tocsr()
    vq_sign_check = float(abs(Arow[19496:] + RV).max())
    rows = []
    bparts = []
    n_eq = 0
    if args.mode == "maxp":
        c = np.asarray(q, dtype=np.float64).copy()
    else:
        c = np.zeros(Arow.shape[1], dtype=np.float64)
    if args.mode == "feas_p1":
        e0 = sp.csr_matrix((np.array([1.0]), (np.array([0]), np.array([0]))),
                           shape=(1, Arow.shape[1]))
        Aeq_use = sp.vstack([Aeq, e0], format="csr")
        beq = np.zeros(Aeq_use.shape[0])
        beq[-1] = 1.0
    else:
        Aeq_use = Aeq
        beq = np.zeros(Aeq.shape[0])
    n_eq = int(Aeq_use.shape[0])
    n_ineq = int(Aineq.shape[0])
    # SCS expects row blocks in order: zero cone, linear cone, PSD cone
    A = sp.vstack([Aeq_use, Aineq, Arow], format="csc")
    b = np.concatenate([beq, bineq, bpsd])
    cone = {"z": n_eq, "l": n_ineq, "q": [], "s": [int(x) for x in dims],
            "ep": 0, "p": []}
    data = {"A": A, "b": b, "c": c}
    print("model hash mismatches", mism, "SCS VQ sign check |A_vq+R|_max", vq_sign_check, flush=True)
    print("SCS problem", A.shape, "nnz", A.nnz, "psd rows", n_psd, "ineq", n_ineq,
          "eq", n_eq, "mode", args.mode, flush=True)
    settings = dict(max_iters=int(args.max_iters), time_limit_secs=float(args.time_limit),
                    eps_abs=float(args.eps), eps_rel=float(args.eps), verbose=True)
    t1 = time.time()
    sol = scs.solve(data, cone, **settings)
    dt = time.time() - t1
    info = sol["info"]
    x = np.asarray(sol["x"], dtype=np.float64)
    y = np.asarray(sol["y"], dtype=np.float64)
    s = np.asarray(sol["s"], dtype=np.float64)
    # diagnostics: rows are [eq, ineq, psd]
    out = {
        "mode": args.mode, "solver": "SCS " + str(getattr(scs, "__version__", "?")),
        "status": str(info.get("status", "?")),
        "status_val": int(info.get("status_val", 0)),
        "iterations": int(info.get("iter", -1)),
        "solve_time_reported": float(info.get("solve_time", float("nan"))),
        "solver_wall_sec": float(dt), "total_sec": float(time.time() - t0),
        "model_hash_mismatches": mism,
        "model_sha256_json_sha256": CV.sha_file(os.path.join(d, "VQ_MODEL_SHA256.json")),
        "vq_sign_check_absmax": vq_sign_check,
        "nvar": int(A.shape[1]), "n_rows": int(A.shape[0]),
        "n_psd_rows": int(n_psd), "n_ineq": int(n_ineq), "n_eq": int(n_eq),
        "A_nnz": int(A.nnz),
        "max_iters": int(args.max_iters), "time_limit": float(args.time_limit),
        "eps": float(args.eps),
        "pobj_info": float(info.get("pobj", float("nan"))),
        "dobj_info": float(info.get("dobj", float("nan"))),
        "gap_info": float(info.get("gap", float("nan"))),
        "res_pri_info": float(info.get("res_pri", float("nan"))),
        "res_dual_info": float(info.get("res_dual", float("nan"))),
        "comp_slack_info": float(info.get("comp_slack", float("nan"))),
        "res_infeas_info": float(info.get("res_infeas", float("nan"))),
        "res_unbdd_a_info": float(info.get("res_unbdd_a", float("nan"))),
        "res_unbdd_p_info": float(info.get("res_unbdd_p", float("nan"))),
        "x0": float(x[0]) if x.size else None,
        "q_dot_x": float(np.dot(c, x)),
        "p_primal_x0": float(x[0]) if x.size else None,
        "p_dual_bound_from_dobj": float(-info["dobj"]) if args.mode == "maxp" and np.isfinite(info.get("dobj", np.nan)) else None,
        "x_min_max": [float(x.min()), float(x.max())],
        "y_min_max": [float(y.min()), float(y.max())],
        "s_min_max": [float(s.min()), float(s.max())],
    }
    # raw conic residual and slacks from the solution
    s_raw = b - A @ x
    out["raw_residual_max"] = float(np.max(np.abs(s_raw - s)))
    out["raw_residual_norm2"] = float(np.linalg.norm(s_raw - s))
    out["eq_residual_max"] = float(np.max(np.abs(s_raw[:n_eq])))
    out["ineq_slack_min"] = float(np.min(s_raw[n_eq:n_eq + n_ineq]))
    psd_slack = s_raw[n_eq + n_ineq:]
    # SCS s/rows are row-major svec; reconstruct to check min eig directly
    ep = eig_min_row(psd_slack, dims)
    out["min_eig_primal_psd_rowmajor"] = float(min(ep))
    out["min_eig_primal_psd_by_block_rowmajor"] = ep
    out["n_primal_psd_blocks_negative"] = int(sum(e < 0 for e in ep))
    # dual y for PSD part, row-major svec
    ypsd = y[n_eq + n_ineq:]
    ed = eig_min_row(ypsd, dims)
    out["min_eig_dual_psd_rowmajor"] = float(min(ed))
    out["n_dual_psd_blocks_negative"] = int(sum(e < 0 for e in ed))
    out["min_nonneg_dual"] = float(np.min(y[n_eq:n_eq + n_ineq]))
    out["raw_dual_stationarity_max"] = float(np.max(np.abs(A.T @ y + c)))
    out["raw_dual_stationarity_norm2"] = float(np.linalg.norm(A.T @ y + c))
    out["complementarity_abs_dot_ys"] = float(abs(np.dot(y, s)))
    tag = args.tag or f"scs_{args.mode}_full"
    np.savez_compressed(os.path.join(args.outdir, tag + "_solution.npz"),
                        x=x, y=y, s=s, c=c, b=b)
    with open(os.path.join(args.outdir, tag + ".json"), "w") as f:
        json.dump(out, f, indent=2)
    print("RESULT", json.dumps({k: v for k, v in out.items()
                                if k not in ("min_eig_primal_psd_by_block_rowmajor",)}, indent=2), flush=True)


if __name__ == "__main__":
    main()
