#!/usr/bin/env python3
"""Independent CVXPY reimplementation of the V_Q-strengthened SDP (Pod1 Round 2).

Loads Pod1's exported full model files, explicitly converts the COLUMN-major
PSD rows to symmetric matrix expressions (via the verified row/column svec
permutation), and solves with CVXPY's conic canonicalisation + solver.

Usage:
  python3 -B -W error cvxpy_reimpl.py --solver SCS --time-limit 60 --out outputs/cvxpy_scs.json
  python3 -B -W error cvxpy_reimpl.py --solver CLARABEL --time-limit 60 --out outputs/cvxpy_clarabel.json
"""
from __future__ import annotations
import argparse
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
import scipy.sparse as sp
import cvxpy as cp

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[7]
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
MODEL = CAMP / "runs/round2/pod1_quantum_upper_vq/model"
OUT = HERE / "outputs"


def evaluate(x, Aeq, Aineq, bineq, Apsd_c, bpsd, dims, q, labels):
    """Direct residuals and min PSD eigenvalue of a returned x (column-major svec)."""
    rec = {
        "x0": float(x[0]),
        "objective_qx": float(q @ x),
        "x_l2": float(np.linalg.norm(x)),
        "Aeq749_inf": float(np.max(np.abs(Aeq @ x))),
        "Aineq44_violation": float(np.max(Aineq @ x - bineq)),
        "min_psd_eig": None,
        "min_psd_block": None,
    }
    off = 0
    mine = 1e9
    mink = None
    for k, d in enumerate(dims):
        d = int(d)
        cnt = d * (d + 1) // 2
        s = bpsd[off:off + cnt] - Apsd_c[off:off + cnt] @ x
        M = np.zeros((d, d), dtype=np.float64)
        pos = 0
        for j in range(d):
            for i in range(j + 1):
                val = s[pos]
                if i == j:
                    M[i, i] = val
                else:
                    v = val / np.sqrt(2.0)
                    M[i, j] = v
                    M[j, i] = v
                pos += 1
        ev = float(np.linalg.eigvalsh(M)[0])
        if ev < mine:
            mine, mink = ev, labels["labels"][k]
        off += cnt
    rec["min_psd_eig"] = mine
    rec["min_psd_block"] = mink
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--solver", default="SCS")
    ap.add_argument("--time-limit", type=float, default=60.0)
    ap.add_argument("--max-iters", type=int, default=4000)
    ap.add_argument("--out", default=None)
    ap.add_argument("--tol", type=float, default=1e-5)
    args = ap.parse_args()

    t0 = time.time()
    Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
    Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
    Apsd_r = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    Apsd_c = sp.load_npz(MODEL / "VQ_full_Apsd_colmajor.npz").tocsr()
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    q = np.load(MODEL / "VQ_full_q.npy")
    dims = np.load(MODEL / "VQ_psd_dims.npy")
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())
    n = int(q.shape[0])

    # Permutation: colmajor_row[k] = rowmajor_row[perm[k]].  Reorder to row-major:
    # invperm[perm[k]] = k, then rowmajor = colmajor[invperm].
    perm = np.load(MODEL / "VQ_svec_col_row_perm.npy").astype(np.int64)
    inv = np.empty_like(perm)
    inv[perm] = np.arange(perm.shape[0], dtype=np.int64)
    t_load = time.time() - t0

    # ---- CVXPY model with explicit symmetric matrices per PSD block ----
    t1 = time.time()
    x = cp.Variable(n)
    constraints = [Aeq @ x == 0, Aineq @ x <= bineq]
    off = 0
    for k, d in enumerate(dims):
        d = int(d)
        cnt = d * (d + 1) // 2
        # rows of this block in column-major order; reorder to row-major
        Acol = Apsd_c[off:off + cnt]
        block_idx = inv[off:off + cnt] - off
        Arow = Acol[block_idx]
        brow = bpsd[off:off + cnt][block_idx]
        s_row = brow - Arow @ x
        # row-major upper-triangle order: diagonal positions are i*d - i(i-1)/2
        scale = np.full(cnt, 1.0 / np.sqrt(2.0), dtype=np.float64)
        for i in range(d):
            scale[i * d - i * (i - 1) // 2] = 1.0
        U = cp.vec_to_upper_tri(cp.multiply(scale, s_row), strict=False)
        M = U + U.T - cp.diag(cp.diag(U))
        constraints.append(M >> 0)
        off += cnt
    prob = cp.Problem(cp.Minimize(q @ x), constraints)
    t_build = time.time() - t1

    opts = {"verbose": False}
    if args.solver.upper() == "SCS":
        opts.update({"max_iters": args.max_iters, "eps_abs": args.tol,
                     "eps_rel": args.tol, "time_limit_secs": args.time_limit})
    elif args.solver.upper() == "CLARABEL":
        opts.update({"max_iter": args.max_iters, "tol_gap_abs": args.tol,
                     "tol_gap_rel": args.tol, "tol_feas": args.tol,
                     "time_limit": args.time_limit})
    t2 = time.time()
    try:
        import warnings
        with warnings.catch_warnings():
            # SCS/CLARABEL emit a UserWarning when an inaccurate/time-limited
            # solution is returned; keep it as a recorded status, not an abort.
            warnings.simplefilter("ignore")
            prob.solve(solver=args.solver.upper(), **opts)
        solve_error = None
    except Exception as e:  # keep record of solver exception
        solve_error = f"{type(e).__name__}: {e}"
    t_solve = time.time() - t2

    rec = {
        "framework": "CVXPY explicit symmetric-matrix PSD blocks (colmajor rows reordered to rowmajor svec)",
        "solver_requested": args.solver.upper(),
        "cvxpy_version": cp.__version__,
        "n_vars": n,
        "n_eq": int(Aeq.shape[0]),
        "n_ineq": int(Aineq.shape[0]),
        "n_psd_blocks": int(len(dims)),
        "total_psd_svec_rows": int(sum(int(d) * (int(d) + 1) // 2 for d in dims)),
        "time_limit_s": args.time_limit,
        "max_iters": args.max_iters,
        "tol": args.tol,
        "load_s": round(t_load, 3),
        "build_s": round(t_build, 3),
        "solve_s": round(t_solve, 3),
        "total_s": round(time.time() - t0, 3),
        "solver_error": solve_error,
        "cvxpy_status": str(prob.status),
        "cvxpy_value_qx": (None if prob.value is None else float(prob.value)),
    }
    stats = getattr(prob, "solver_stats", None)
    if stats is not None:
        rec["solver_name"] = str(getattr(stats, "solver_name", None))
        rec["num_iters"] = (None if getattr(stats, "num_iters", None) is None else int(stats.num_iters))
        rec["extra_stats"] = None
        try:
            es = getattr(stats, "extra_stats", None)
            if es is not None:
                rec["extra_stats_keys"] = [str(a) for a in es.keys()] if hasattr(es, "keys") else None
        except Exception:
            pass
    if x.value is not None:
        xv = np.asarray(x.value, dtype=np.float64)
        rec["candidate"] = evaluate(xv, Aeq, Aineq, bineq, Apsd_c, bpsd, dims, q, labels)
        rec["p"] = rec["candidate"]["x0"]
        rec["objective"] = rec["candidate"]["objective_qx"]
    else:
        rec["p"] = None

    out = Path(args.out) if args.out else (OUT / f"cvxpy_{args.solver.lower()}.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n")
    print(json.dumps(rec, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
