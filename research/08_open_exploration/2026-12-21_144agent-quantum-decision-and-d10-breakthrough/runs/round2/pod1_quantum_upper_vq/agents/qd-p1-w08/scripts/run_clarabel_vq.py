#!/usr/bin/env python3
"""Round-2 w08: direct CLARABEL benchmark on the reduced VQ-strengthened model.

Usage:
  python3 -B -W error run_clarabel_vq.py --tag bench_full_maxp \
      --objective maxp --time-limit 120 --max-iter 20 --tol 1e-8 \
      [--blocks full|vq_triv|triv_only] [--fixed-p 0.0204081632653] \
      [--column-equilibrate] [--chordal on|off] [--equilibrate on|off] [--presolve on|off]

Model (read-only): ../../model/VQ_red4208_* (column-major svec for CLARABEL PSDTriangleConeT).
Writes only under this agent's outputs/ and outputs/logs/.
"""
from __future__ import annotations

import argparse
import json
import resource
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp


HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
R2 = AGENT.parents[1]
MODEL = R2 / "model"
OUT = AGENT / "outputs"
LOGS = OUT / "logs"
OUT.mkdir(parents=True, exist_ok=True)
LOGS.mkdir(parents=True, exist_ok=True)


def _sha256(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def mem_mb():
    v = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # macOS ru_maxrss is bytes; Linux kilobytes
    if sys.platform == "darwin":
        return v / (1024.0 * 1024.0)
    return v / 1024.0


def log(msg):
    print(f"[w08] {msg}", flush=True)


def build_model(blocks="full", fixed_p=None, column_equilibrate=False):
    t0 = time.perf_counter()
    dims_all = np.load(MODEL / "VQ_psd_dims.npy").astype(int)
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())["labels"]
    Apsd_all = sp.load_npz(MODEL / "VQ_red4208_Apsd_colmajor.npz").tocsr()
    Aineq = sp.load_npz(MODEL / "VQ_red4208_Aineq44.npz").tocsr()
    bineq = np.load(MODEL / "VQ_red4208_bineq.npy")
    bpsd_all = np.load(MODEL / "VQ_red4208_bpsd.npy")
    qred = np.load(MODEL / "VQ_red4208_q.npy")
    nvar = Apsd_all.shape[1]

    # block row offsets (column-major svec triangle rows per block)
    rows_of = np.array([int(d) * (int(d) + 1) // 2 for d in dims_all])
    offs = np.concatenate([[0], np.cumsum(rows_of)])

    select = []
    if blocks == "full":
        select = list(range(len(labels)))
    elif blocks == "vq_triv":
        for k, lab in enumerate(labels):
            if lab.startswith("VQ:") and lab.endswith("_triv"):
                select.append(k)
            elif not lab.startswith("VQ:"):
                select.append(k)
    elif blocks == "triv_only":
        for k, lab in enumerate(labels):
            if lab.endswith("_triv"):
                select.append(k)
    elif blocks == "vq_triv_plus_old":
        for k, lab in enumerate(labels):
            if lab.startswith("VQ:"):
                if lab.endswith("_triv"):
                    select.append(k)
            elif not lab.startswith("clique_K:"):
                select.append(k)
    else:
        raise SystemExit("unknown blocks " + blocks)

    row_parts = []
    b_parts = []
    dims_sel = []
    labels_sel = []
    for k in select:
        a, b = int(offs[k]), int(offs[k + 1])
        row_parts.append(Apsd_all[a:b, :])
        b_parts.append(bpsd_all[a:b])
        dims_sel.append(int(dims_all[k]))
        labels_sel.append(labels[k])

    A_psd = sp.vstack(row_parts, format="csc") if row_parts else sp.csc_matrix((0, nvar))
    b_psd = np.concatenate(b_parts) if b_parts else np.zeros(0)

    # ---- column equilibration (optional) ----
    col_scale = np.ones(nvar)
    if column_equilibrate:
        # scale column j by 1/max(||col_j||_2, floor) over PSD rows + ineq rows
        cn2 = np.asarray(A_psd.multiply(A_psd).sum(axis=0)).ravel() + np.asarray(
            Aineq.multiply(Aineq).sum(axis=0)
        ).ravel()
        cn = np.sqrt(cn2)
        col_scale = 1.0 / np.maximum(cn, 1e-12)
        A_psd = A_psd @ sp.diags(col_scale)
        Aineq_s = Aineq @ sp.diags(col_scale)
    else:
        Aineq_s = Aineq
    A_psd = A_psd.tocsc()
    Aineq_s = Aineq_s.tocsc()

    # ---- assemble conic data: rows = [zero rows][nonneg rows][PSD rows] ----
    b = np.concatenate([bineq, b_psd])
    A = sp.vstack([Aineq_s, A_psd], format="csc")
    q = qred.copy() * col_scale
    if fixed_p is not None:
        # add equality z[0] = fixed_p : row A=e_0, b=fixed_p, Objective q=0 (feasibility)
        e0 = sp.csc_matrix(([ -1.0 ], ([0], [0])), shape=(1, nvar))
        # conic form: s = b - A z; want z[0]=fixed_p -> s=0 with A_row=e0, b_row=fixed_p
        e0 = sp.csc_matrix((np.array([float(col_scale[0])]), (np.array([0]), np.array([0]))), shape=(1, nvar))
        A = sp.vstack([e0, A], format="csc")
        b = np.concatenate([np.array([fixed_p]), b])
        q = np.zeros(nvar)
    # convert to CSC, drop explicit zeros but keep shape
    A.sum_duplicates()
    A.eliminate_zeros()

    load_meta = {
        "model_files_sha256": {
            "VQ_red4208_Apsd_colmajor.npz": _sha256(MODEL / "VQ_red4208_Apsd_colmajor.npz"),
            "VQ_red4208_Aineq44.npz": _sha256(MODEL / "VQ_red4208_Aineq44.npz"),
            "VQ_red4208_q.npy": _sha256(MODEL / "VQ_red4208_q.npy"),
            "VQ_psd_dims.npy": _sha256(MODEL / "VQ_psd_dims.npy"),
        },
        "model_status": "CORRECTED export (2026-12-21 ~11:23 ET; VQ rows stored -R; red4208 colmajor sha256 starts 5fcc30dc)",
        "blocks_mode": blocks,
        "n_variables": int(nvar),
        "n_psd_blocks": len(dims_sel),
        "psd_dims": dims_sel,
        "psd_rows": int(sum(rows_of[k] for k in select)),
        "n_nonneg_rows": int(Aineq_s.shape[0]),
        "n_zero_rows": int(1 if fixed_p is not None else 0),
        "A_total_shape": [int(A.shape[0]), int(A.shape[1])],
        "A_nnz": int(A.nnz),
        "b_nonzero": int(np.count_nonzero(b)),
        "q_nonzero": [[int(x), float(q[x])] for x in np.nonzero(q)[0]],
        "column_equilibrate": bool(column_equilibrate),
        "col_scale_minmax": [float(col_scale.min()), float(col_scale.max())],
        "build_time_s": float(time.perf_counter() - t0),
        "mem_mb_after_build": float(mem_mb()),
    }
    return A, b, q, dims_sel, labels_sel, col_scale, load_meta


def solve_svec_to_dense(v, n, colmajor=True):
    M = np.zeros((n, n))
    r = 0
    if colmajor:
        for j in range(n):
            for i in range(j + 1):
                val = v[r] / np.sqrt(2.0) if i != j else v[r]
                M[i, j] = val
                M[j, i] = val
                r += 1
    else:
        for i in range(n):
            for j in range(i, n):
                val = v[r] / np.sqrt(2.0) if i != j else v[r]
                M[i, j] = val
                M[j, i] = val
                r += 1
    return M


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--objective", choices=["maxp", "fixedp"], default="maxp")
    ap.add_argument("--blocks", default="full")
    ap.add_argument("--fixed-p", type=float, default=None)
    ap.add_argument("--time-limit", type=float, default=120.0)
    ap.add_argument("--max-iter", type=int, default=20)
    ap.add_argument("--tol", type=float, default=1e-8)
    ap.add_argument("--column-equilibrate", action="store_true")
    ap.add_argument("--chordal", choices=["on", "off", "default"], default="default")
    ap.add_argument("--equilibrate", choices=["on", "off", "default"], default="default")
    ap.add_argument("--presolve", choices=["on", "off", "default"], default="default")
    ap.add_argument("--max-threads", type=int, default=None)
    ap.add_argument("--no-save-vectors", action="store_true")
    args = ap.parse_args()

    fixed_p = args.fixed_p if args.objective == "fixedp" else None
    if fixed_p is None and args.objective == "fixedp":
        fixed_p = 1.0 / 49.0

    t_start = time.perf_counter()
    log(f"tag={args.tag} objective={args.objective} blocks={args.blocks} fixed_p={fixed_p} time_limit={args.time_limit} max_iter={args.max_iter} tol={args.tol}")
    log(f"cwd={Path.cwd()} mem_start={mem_mb():.1f}MB")
    A, b, q, dims, labels, col_scale, meta = build_model(
        blocks=args.blocks, fixed_p=fixed_p, column_equilibrate=args.column_equilibrate
    )
    log(f"model built: {json.dumps(meta)}")

    import clarabel

    settings = clarabel.DefaultSettings()
    settings.verbose = True
    settings.time_limit = float(args.time_limit)
    settings.max_iter = int(args.max_iter)
    settings.tol_gap_abs = float(args.tol)
    settings.tol_gap_rel = float(args.tol)
    settings.tol_feas = float(args.tol)
    if args.chordal != "default":
        settings.chordal_decomposition_enable = (args.chordal == "on")
    if args.equilibrate != "default":
        settings.equilibrate_enable = (args.equilibrate == "on")
    if args.presolve != "default":
        settings.presolve_enable = (args.presolve == "on")
    if args.max_threads is not None:
        settings.max_threads = int(args.max_threads)

    cones = []
    if fixed_p is not None:
        cones.append(clarabel.ZeroConeT(1))
    cones.append(clarabel.NonnegativeConeT(int(A.shape[0] - (sum(int(d) * (int(d) + 1) // 2 for d in dims)) - (1 if fixed_p is not None else 0))))
    for d in dims:
        cones.append(clarabel.PSDTriangleConeT(int(d)))

    settings_dict = {}
    for k in [
        "tol_gap_abs", "tol_gap_rel", "tol_feas", "max_iter", "time_limit", "verbose",
        "chordal_decomposition_enable", "equilibrate_enable", "equilibrate_max_iter",
        "presolve_enable", "max_threads", "direct_solve_method", "static_regularization_enable",
        "dynamic_regularization_enable",
    ]:
        try:
            settings_dict[k] = getattr(settings, k)
        except Exception:
            pass
    log(f"settings with equals: {json.dumps(settings_dict, default=str)}")

    P = sp.csc_matrix((A.shape[1], A.shape[1]))
    t0 = time.perf_counter()
    log("constructing clarabel.DefaultSolver ...")
    solver = clarabel.DefaultSolver(P, q, A, b, cones, settings)
    t_setup = time.perf_counter() - t0
    log(f"solver constructed setup_s={t_setup:.2f} mem_mb={mem_mb():.1f}")

    log("calling solve() ...")
    t0 = time.perf_counter()
    sol = None
    err = None
    try:
        sol = solver.solve()
    except Exception as exc:  # noqa: BLE001
        err = f"{type(exc).__name__}: {exc}"
        log("solve exception: " + err)
    solve_wall = time.perf_counter() - t0
    log(f"solve returned wall={solve_wall:.2f}s err={err} mem_mb={mem_mb():.1f}")

    rec = {
        "tag": args.tag,
        "agent": "qd-p1-w08",
        "pod": "pod1_quantum_upper_vq",
        "round": 2,
        "task": "task-41",
        "solver": "CLARABEL " + getattr(clarabel, "__version__", "?"),
        "svec_order": "column-major upper triangle sqrt2 realified (PSDTriangleConeT)",
        "model": meta,
        "settings": settings_dict,
        "fixed_p": fixed_p,
        "setup_s": float(t_setup),
        "solve_wall_s": float(solve_wall),
        "total_wall_s": float(time.perf_counter() - t_start),
        "error": err,
        "mem_mb_peak": float(mem_mb()),
    }
    if sol is not None:
        rec.update({
            "status": str(getattr(sol, "status", "?")),
            "iterations": int(getattr(sol, "iterations", -1)),
            "solve_time_clarabel_s": float(getattr(sol, "solve_time", float("nan"))),
            "obj_val_primal": float(getattr(sol, "obj_val", float("nan"))),
            "obj_val_dual": float(getattr(sol, "obj_val_dual", float("nan"))),
            "r_prim": float(getattr(sol, "r_prim", float("nan"))),
            "r_dual": float(getattr(sol, "r_dual", float("nan"))),
        })
        x = getattr(sol, "x", None)
        z = getattr(sol, "z", None)
        if x is not None:
            x = np.asarray(x, dtype=float)
            rec["x_l2"] = float(np.linalg.norm(x))
            rec["x_linf"] = float(np.max(np.abs(x)))
            rec["p_value"] = float(x[0]) if len(x) else None
            # residuals for the conic system s = b - A x in K
            s = b - A @ x
            n_nonneg = int(meta["n_nonneg_rows"])
            n_zero = int(meta["n_zero_rows"])
            off = n_zero
            rec["zero_resid_max"] = float(np.max(np.abs(s[:n_zero]))) if n_zero else 0.0
            rec["nonneg_min"] = float(np.min(s[off:off + n_nonneg])) if n_nonneg else None
            rec["nonneg_violation"] = float(max(0.0, -np.min(s[off:off + n_nonneg]))) if n_nonneg else 0.0
            # PSD block min eigenvalues: svec(s) in column-major order
            off += n_nonneg
            block_min = {}
            mine = 1e30
            for d, lab in zip(dims, labels):
                cnt = d * (d + 1) // 2
                M = solve_svec_to_dense(s[off:off + cnt], d, colmajor=True)
                ev = float(np.linalg.eigvalsh(0.5 * (M + M.T))[0])
                block_min[lab] = ev
                mine = min(mine, ev)
                off += cnt
            rec["primal_block_min_eigs"] = block_min
            rec["primal_min_psd_eig"] = float(mine)
        if z is not None:
            z = np.asarray(z, dtype=float)
            rec["z_l2"] = float(np.linalg.norm(z))
            rec["z_linf"] = float(np.max(np.abs(z)))
            rec["bTz"] = float(b @ z)
            stat = A.T @ z + q
            rec["dual_stationarity_linf"] = float(np.max(np.abs(stat)))
            rec["dual_stationarity_l2"] = float(np.linalg.norm(stat))
            n_nonneg = int(meta["n_nonneg_rows"])
            n_zero = int(meta["n_zero_rows"])
            off_z = n_zero + n_nonneg
            # dual PSD blocks: z[off_z:] in column-major svec
            dual_min = {}
            dmin = 1e30
            for d, lab in zip(dims, labels):
                cnt = d * (d + 1) // 2
                M = solve_svec_to_dense(z[off_z:off_z + cnt], d, colmajor=True)
                ev = float(np.linalg.eigvalsh(0.5 * (M + M.T))[0])
                dual_min[lab] = ev
                dmin = min(dmin, ev)
                off_z += cnt
            rec["dual_block_min_eigs"] = dual_min
            rec["dual_min_psd_eig"] = float(dmin)
            rec["dual_nonneg_min"] = float(np.min(z[n_zero:n_zero + n_nonneg])) if n_nonneg else None
            if not args.no_save_vectors:
                np.savez_compressed(OUT / f"{args.tag}_arrays.npz", x=x, z=z, s=(b - A @ x) if x is not None else np.zeros(len(b)))
                rec["arrays_file"] = f"{args.tag}_arrays.npz"
    # save receipt
    rec_path = OUT / f"{args.tag}.json"
    rec_path.write_text(json.dumps(rec, indent=1, default=str))
    log("wrote " + str(rec_path))
    # concise summary line
    keys = ["status", "iterations", "obj_val_primal", "obj_val_dual", "r_prim", "r_dual", "p_value",
            "setup_s", "solve_wall_s", "primal_min_psd_eig", "dual_min_psd_eig", "bTz", "error"]
    log("SUMMARY " + json.dumps({k: rec.get(k) for k in keys if k in rec}, default=str))


if __name__ == "__main__":
    main()
