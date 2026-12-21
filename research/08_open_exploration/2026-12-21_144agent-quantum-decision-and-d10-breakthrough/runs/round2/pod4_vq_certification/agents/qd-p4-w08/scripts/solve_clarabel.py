#!/usr/bin/env python3
"""qd-p4-w08 Round 2: independent scaled/high-precision Clarabel attempt on
the V_Q-strengthened reduced 4208-variable model.

IMPORTANT AUDIT FINDING (verified in outputs/sign_audit.json by build/audit):
The exported V_Q rows in runs/round2/pod1_quantum_upper_vq/model equal
+VQ_blocks_rowmajor R_k = svec(K_V(x)) with POSITIVE sign, while the old 22
PSD blocks use the conic A=-R convention.  In conic form A x + s = b with
s in PSD this makes the VQ blocks enforce -K_V(x) >= 0 (reversed cone).
This script by default CORRECTS that by negating the 10 V_Q blocks' rows
(after mapping column-major rows back through VQ_svec_col_row_perm), so the
PSD slack is +svec(K_V(x)).  Use --sign exported to reproduce the exported
(reversed) model for comparison.

Usage:
  python -B -W error solve_clarabel.py --sign correct --prescale none \
     --equil 1 --time-limit 120 --max-iter 200 --tag probe1
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import clarabel

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "outputs"
ROOT = Path(".").resolve()
MODEL = (ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/"
         "runs/round2/pod1_quantum_upper_vq/model")
OLD_ROWS = 22


def cone_blocks(dims):
    return [clarabel.PSDTriangleConeT(int(d)) for d in dims]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sign", choices=["correct", "exported"], default="correct")
    ap.add_argument("--prescale", choices=["none", "blockcol", "ruiz2"], default="none")
    ap.add_argument("--equil", type=int, default=1)
    ap.add_argument("--equil-max-iter", type=int, default=10)
    ap.add_argument("--equil-max-scale", type=float, default=1e4)
    ap.add_argument("--equil-min-scale", type=float, default=1e-4)
    ap.add_argument("--chordal", type=int, default=1)
    ap.add_argument("--presolve", type=int, default=1)
    ap.add_argument("--tol", type=float, default=1e-8)
    ap.add_argument("--time-limit", type=float, default=60.0)
    ap.add_argument("--max-iter", type=int, default=200)
    ap.add_argument("--tag", default="run")
    args = ap.parse_args()

    t0 = time.time()
    dims = np.load(MODEL / "VQ_psd_dims.npy").astype(int)
    n_old = int(sum(int(d) * (int(d) + 1) // 2 for d in dims[:OLD_ROWS]))
    perm = np.load(MODEL / "VQ_svec_col_row_perm.npy")
    is_vq_colrow = perm >= n_old

    Ar = sp.load_npz(MODEL / "VQ_red4208_Apsd_colmajor.npz").tocsr()
    Air = sp.load_npz(MODEL / "VQ_red4208_Aineq44.npz").tocsr()
    bineq = np.load(MODEL / "VQ_red4208_bineq.npy")
    bpsd = np.load(MODEL / "VQ_red4208_bpsd.npy")
    q = np.load(MODEL / "VQ_red4208_q.npy")

    sign_stats = {"n_vq_colmajor_rows": int(is_vq_colrow.sum()), "sign": args.sign}
    if args.sign == "correct":
        # Negate VQ rows in column-major order (cone-preserving row permutation undone by perm)
        Ar = Ar.tolil()
        idx = np.flatnonzero(is_vq_colrow)
        for i in idx:
            Ar.rows[i] = Ar.rows[i]  # no-op, keep structure
        # efficient row scaling via diagonal matrix
        D = sp.diags(np.where(is_vq_colrow, -1.0, 1.0))
        Ar = (D @ Ar).tocsr()
        sign_stats["negated_rows"] = int(is_vq_colrow.sum())

    # ---- external prescaling (cone-aware)
    col_scale = np.ones(Ar.shape[1])
    row_scale = np.ones(Ar.shape[0])
    ineq_row_scale = np.ones(Air.shape[0])
    if args.prescale in ("blockcol", "ruiz2"):
        # scale each PSD block by its max absolute entry (positive scalar on whole block)
        off = 0
        for d in dims:
            cnt = int(d) * (int(d) + 1) // 2
            blk = Ar[off:off + cnt]
            mx = float(np.max(np.abs(blk.data))) if blk.nnz else 1.0
            if mx > 0:
                row_scale[off:off + cnt] = 1.0 / mx
            off += cnt
        mxineq = np.max(np.abs(Air.data)) if Air.nnz else 1.0
        ineq_row_scale[:] = 1.0 / max(mxineq, 1e-30)
        for it in range(2 if args.prescale == "ruiz2" else 1):
            # column max abs after row scaling
            As = sp.diags(row_scale) @ Ar
            Ai = sp.diags(ineq_row_scale) @ Air
            cmax = np.zeros(Ar.shape[1])
            cmax = np.maximum(cmax, np.asarray(np.abs(As).max(axis=0)).ravel())
            cmax = np.maximum(cmax, np.asarray(np.abs(Ai).max(axis=0)).ravel())
            cmax[cmax == 0] = 1.0
            cs = 1.0 / cmax
            col_scale *= cs
            Ar = (As @ sp.diags(cs)).tocsr()
            Air = (Ai @ sp.diags(cs)).tocsr()
            q = q * cs
            row_scale[:] = 1.0
            ineq_row_scale[:] = 1.0
            # repeated row scaling for ruiz2 only
            if it == 0 and args.prescale == "ruiz2":
                off = 0
                for d in dims:
                    cnt = int(d) * (int(d) + 1) // 2
                    blk = Ar[off:off + cnt]
                    mx = float(np.max(np.abs(blk.data))) if blk.nnz else 1.0
                    if mx > 0:
                        row_scale[off:off + cnt] = 1.0 / mx
                    off += cnt
                mxineq = np.max(np.abs(Air.data)) if Air.nnz else 1.0
                ineq_row_scale[:] = 1.0 / max(mxineq, 1e-30)
        # final row scaling
        Ar = (sp.diags(row_scale) @ Ar).tocsr()
        Air = (sp.diags(ineq_row_scale) @ Air).tocsr()
        bpsd = bpsd * row_scale
        bineq = bineq * ineq_row_scale
    A = sp.vstack([Air, Ar], format="csc")
    b = np.concatenate([bineq, bpsd])
    P = sp.csc_matrix((Ar.shape[1], Ar.shape[1]))
    cones = [clarabel.NonnegativeConeT(int(Air.shape[0]))] + cone_blocks(dims)

    settings = clarabel.DefaultSettings()
    settings.verbose = True
    settings.time_limit = float(args.time_limit)
    settings.max_iter = int(args.max_iter)
    settings.tol_gap_abs = args.tol
    settings.tol_gap_rel = args.tol
    settings.tol_feas = args.tol
    settings.equilibrate_enable = bool(args.equil)
    settings.equilibrate_max_iter = int(args.equil_max_iter)
    settings.equilibrate_max_scaling = float(args.equil_max_scale)
    settings.equilibrate_min_scaling = float(args.equil_min_scale)
    settings.chordal_decomposition_enable = bool(args.chordal)
    settings.presolve_enable = bool(args.presolve)

    print(f"[qd-p4-w08] tag={args.tag} sign={args.sign} prescale={args.prescale} "
          f"nvar={Ar.shape[1]} nrow={A.shape[0]} nnz={A.nnz} "
          f"equil={args.equil} chordal={args.chordal} time_limit={args.time_limit}", flush=True)
    t_setup0 = time.time()
    solver = clarabel.DefaultSolver(P, q, A, b, cones, settings)
    t_setup = time.time() - t_setup0
    sol = solver.solve()
    elapsed = time.time() - t0
    print(f"[qd-p4-w08] done status={sol.status} iters={sol.iterations} "
          f"obj={sol.obj_val} dual={sol.obj_val_dual} time={elapsed:.1f}s", flush=True)

    # ---- post-solve diagnostics in the UNSCALED corrected-variable coordinates
    z = np.asarray(sol.x, dtype=float)
    # undo prescale: A_scaled z = A_orig x with x = col_scale * z?  We applied
    # column scaling on the original variables: A_new = A_orig diag(cs); z are
    # coordinates with x_orig = cs * z.  Record both.
    x_red = col_scale * z if args.prescale != "none" else z.copy()
    T = sp.load_npz(MODEL / "VQ_T_4208_float.npz").tocsr()
    xfull = np.asarray(T @ x_red).ravel()

    # equality residual on official full augmented basis (749 rows)
    Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
    eq_res = float(np.max(np.abs(Aeq @ xfull))) if Aeq.nnz else 0.0

    # inequality residual using official full data (Aineq44 x <= bineq)
    Aineq_full = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
    bineq_full = np.load(MODEL / "VQ_full_bineq.npy")
    ineq_viol = float(np.max(Aineq_full @ xfull - bineq_full))

    # PSD blocks using official full ROW-major Apsd and b (old rows A=-R, VQ rows +R)
    Apsd_full_row = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    bpsd_full = np.load(MODEL / "VQ_full_bpsd.npy")
    v_raw = bpsd_full - Apsd_full_row @ xfull
    block_eigs = []
    off = 0
    for k, d in enumerate(dims):
        d = int(d)
        cnt = d * (d + 1) // 2
        vv = np.asarray(v_raw[off:off + cnt]).ravel()
        Mat = np.zeros((d, d))
        r = 0
        for i in range(d):
            for j in range(i, d):
                val = vv[r] / np.sqrt(2.0) if i != j else vv[r]
                Mat[i, j] = Mat[j, i] = val
                r += 1
        ev = np.linalg.eigvalsh(Mat)
        block_eigs.append({"row_block": k, "dim": d, "min_eig": float(ev[0]),
                           "max_eig": float(ev[-1]),
                           "is_vq": bool(k >= OLD_ROWS)})
        off += cnt
    # NOTE: for VQ blocks v_raw = b - A_export x = -R x (reversed).  The true
    # K_V(x) eigenvalues are -v_raw for VQ blocks.
    true_eigs = []
    for e in block_eigs:
        if e["is_vq"]:
            true_eigs.append({"row_block": e["row_block"], "min_eig": -e["max_eig"],
                              "max_eig": -e["min_eig"]})
        else:
            true_eigs.append({"row_block": e["row_block"],
                              "min_eig": e["min_eig"], "max_eig": e["max_eig"]})
    min_true = min(e["min_eig"] for e in true_eigs)
    min_old = min(e["min_eig"] for e in true_eigs if e["row_block"] < OLD_ROWS)
    min_vq = min(e["min_eig"] for e in true_eigs if e["row_block"] >= OLD_ROWS)

    p_val = float(x_red[0])
    out = {
        "tag": args.tag, "script": "solve_clarabel.py",
        "sign_mode": args.sign, "prescale": args.prescale,
        "settings": {"equilibrate_enable": bool(args.equil),
                     "equilibrate_max_iter": int(args.equil_max_iter),
                     "equilibrate_max_scaling": float(args.equil_max_scale),
                     "chordal_decomposition_enable": bool(args.chordal),
                     "presolve_enable": bool(args.presolve),
                     "tol": args.tol, "time_limit": args.time_limit,
                     "max_iter": args.max_iter},
        "nvar": int(Ar.shape[1]), "nrow": int(A.shape[0]), "nnz": int(A.nnz),
        "setup_s": float(t_setup), "elapsed_s": float(elapsed),
        "status": str(sol.status), "iterations": int(sol.iterations),
        "solve_time": float(sol.solve_time),
        "obj_val": float(sol.obj_val), "obj_val_dual": float(sol.obj_val_dual),
        "r_prim": float(sol.r_prim), "r_dual": float(sol.r_dual),
        "p": p_val,
        "p_times_49": 49.0 * p_val,
        "x_norm": float(np.linalg.norm(x_red)),
        "z_norm": float(np.linalg.norm(z)),
        "eq_residual_max": eq_res,
        "ineq_violation_max": ineq_viol,
        "min_true_psd_eig_all": float(min_true),
        "min_true_psd_eig_old": float(min_old),
        "min_true_psd_eig_vq": float(min_vq),
        "block_true_eigs": true_eigs,
        "block_export_cone_eigs": block_eigs,
        "sign_audit_n_vq_colmajor_rows": int(is_vq_colrow.sum()),
    }
    outp = OUT / f"clarabel_{args.tag}.json"
    outp.write_text(json.dumps(out, indent=2))
    print(f"[qd-p4-w08] p={p_val:.6e} 49p={49*p_val:.6e} "
          f"eq_res={eq_res:.3e} ineq_viol={ineq_viol:.3e} "
          f"min_true_eig={min_true:.3e} (old {min_old:.3e}, vq {min_vq:.3e})", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
