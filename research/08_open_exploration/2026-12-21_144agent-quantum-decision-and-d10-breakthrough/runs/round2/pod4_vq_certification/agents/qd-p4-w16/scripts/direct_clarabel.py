#!/usr/bin/env python3
"""Independent direct-CLARABEL path for the V_Q-strengthened SDP.

Builds the conic problem from the Round-1 primitive export + V_Q blocks (the
same data Pod1 re-exported), constructs the COLUMN-major PSD rows with an
independently generated upper-triangle permutation, and calls the Rust
`clarabel` solver directly (no CVXPY, no SCS).

Usage:
  python3 -B -W error direct_clarabel.py --time-limit 90 --out outputs/direct_clarabel.json
"""
from __future__ import annotations
import argparse
import json
import os
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
import scipy.sparse as sp
import clarabel

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[7]
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
MODEL = CAMP / "runs/round2/pod1_quantum_upper_vq/model"
P1R1OUT = CAMP / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
OUT = HERE / "outputs"


def evaluate(x, Aeq, Aineq, bineq, Apsd_c, bpsd, dims, q, labels):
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
    ap.add_argument("--time-limit", type=float, default=90.0)
    ap.add_argument("--max-iters", type=int, default=200)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    t0 = time.time()

    # ---- independently rebuild PSD rows from Round-1 primitives ----
    Araw = sp.load_npz(PRIOR / "A.npz").tocsr()
    braw = np.load(PRIOR / "b.npy")
    q = np.load(PRIOR / "q.npy")
    meta = json.loads((PRIOR / "block_metadata.json").read_text())
    old_dims = [int(p["nreal"]) for p in meta["psd_meta"]]
    psd_end = int(sum(p["row_count"] for p in meta["psd_meta"]))
    neq = int(meta["n_zero_rows"])
    nineq = int(meta["n_nonneg_rows"])
    Vnpz = np.load(P1R1OUT / "vq_blocks.npz")
    vmeta = json.loads((P1R1OUT / "vq_blocks_meta.json").read_text())["blocks"]
    Vrows = [sp.csr_matrix(Vnpz[f"R{k}"].astype(np.float64)) for k in range(len(vmeta))]
    # corrected conic sign: A_VQ = -R (slack b-Ax = +R x = +K_V(x) >= 0)
    Vrows_neg = [-v for v in Vrows]
    Apsd_rm = sp.vstack([Araw[:psd_end], *Vrows_neg], format="csr")
    Aineq = Araw[psd_end + neq: psd_end + neq + nineq].tocsr()
    bineq = braw[psd_end + neq: psd_end + neq + nineq]
    bpsd = np.concatenate([braw[:psd_end], np.zeros(sum(int(m["rows"]) for m in vmeta))])
    dims = old_dims + [int(m["nreal"]) for m in vmeta]
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())
    Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()

    # ---- independent column-major permutation ----
    exp_perm = []
    off = 0
    for d in dims:
        d = int(d)
        for j in range(d):          # colmajor outer j
            for i in range(j + 1):
                row_index = i * d - i * (i - 1) // 2 + (j - i)
                exp_perm.append(off + row_index)
        off += d * (d + 1) // 2
    exp_perm = np.array(exp_perm, dtype=np.int64)
    # check our independently-generated colmajor ordering equals Pod1 file
    Apsd_c_pod1 = sp.load_npz(MODEL / "VQ_full_Apsd_colmajor.npz").tocsr()
    Apsd_cm = Apsd_rm[exp_perm].tocsr()
    diff_nnz = int((Apsd_cm - Apsd_c_pod1).nnz)
    max_diff = float(np.max(np.abs((Apsd_cm - Apsd_c_pod1).data))) if diff_nnz else 0.0

    n = int(q.shape[0])
    A = sp.vstack([Aeq, Aineq, Apsd_cm], format="csc")
    b = np.concatenate([np.zeros(Aeq.shape[0]), bineq, bpsd])
    n_psd_rows = int(Apsd_cm.shape[0])
    P = sp.csc_matrix((n, n))
    cones = [clarabel.ZeroConeT(int(Aeq.shape[0])),
             clarabel.NonnegativeConeT(int(Aineq.shape[0]))]
    cones += [clarabel.PSDTriangleConeT(int(d)) for d in dims]
    settings = clarabel.DefaultSettings()
    settings.verbose = True
    settings.time_limit = float(args.time_limit)
    settings.max_iter = int(args.max_iters)
    settings.tol_gap_abs = 1e-8
    settings.tol_gap_rel = 1e-8
    settings.tol_feas = 1e-8

    t_setup = time.time() - t0
    t1 = time.time()
    solver = clarabel.DefaultSolver(P, q, A, b, cones, settings)
    sol = solver.solve()
    solve_s = time.time() - t1

    rec = {
        "framework": "direct clarabel (Rust interior point), independently rebuilt PSD rows, explicit column-major svec",
        "clarabel_version": clarabel.__version__,
        "n_vars": n,
        "n_eq": int(Aeq.shape[0]),
        "n_ineq": int(Aineq.shape[0]),
        "n_psd_rows": n_psd_rows,
        "A_nnz": int(A.nnz),
        "dims": [int(d) for d in dims],
        "own_perm_equals_pod1_colmajor": bool(diff_nnz == 0),
        "max_abs_Apsd_cm_minus_pod1": max_diff,
        "setup_s": round(t_setup, 3),
        "solve_s": round(solve_s, 3),
        "total_s": round(time.time() - t0, 3),
        "status": str(sol.status),
        "iterations": int(sol.iterations),
        "solve_time_reported": float(sol.solve_time),
        "obj_val": float(sol.obj_val),
        "obj_val_dual": float(sol.obj_val_dual),
    }
    x = np.asarray(sol.x, dtype=np.float64)
    if x.size == n and np.isfinite(x).all():
        rec["candidate"] = evaluate(x, Aeq, Aineq, bineq, Apsd_c_pod1, bpsd, dims, q, labels)
        rec["p"] = rec["candidate"]["x0"]
        np.savez_compressed(OUT / "direct_clarabel_x.npz", x=x)
    out = Path(args.out) if args.out else (OUT / "direct_clarabel.json")
    out.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n")
    print(json.dumps(rec, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
