#!/usr/bin/env python3
"""R2 seat 6: export exact full-K-lift SDP data and run direct CLARABEL.

Writes only under runs/round2/pod4_upper_round2/agents/lq-p4u-w06/.
Round-1 clique_localizers.py is read-only source (copied here as
scripts/clique_localizers.py).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
import warnings
from pathlib import Path

for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import numpy as np

SCRIPTS = Path(__file__).resolve().parent
AGENT_DIR = SCRIPTS.parent
OUT = AGENT_DIR / "outputs"
EXPORT = OUT / "sdp_export"
OUT.mkdir(parents=True, exist_ok=True)
EXPORT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(SCRIPTS))
import clique_localizers as CL  # noqa: E402


def _sha_arr(a):
    a = np.ascontiguousarray(a)
    return hashlib.sha256(a.tobytes()).hexdigest()


def _sha_file(p: Path):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_everything(m, build_blocks=True):
    t0 = time.perf_counter()
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    groups = CL.build_group_bases(m)
    funcs = CL.build_old_functionals(m, layout, orb)
    blocks = CL.build_reduced_blocks(m, layout, orb, funcs, groups)["blocks"]
    rng = np.random.default_rng(20261221 + m)
    val = CL.validate_reduction(m, layout, orb, funcs, groups, blocks, rng, n_trials=1)
    t1 = time.perf_counter()
    print(f"[r2] m={m} reduction built in {t1-t0:.1f}s; npar={layout['npar']}; validation={val}", flush=True)
    return orb, layout, groups, funcs, blocks, val, t1 - t0


def export_problem(m, orb, layout, groups, funcs, blocks, val, build, export_blocks=True):
    """Export exact sparse SDP matrices, rhs, objective, variable ordering, block metadata."""
    import scipy.sparse as sp

    d = EXPORT / f"m{m:02d}"
    d.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    hashes = {}
    # sparse matrix A (already csc), b, q
    sp.save_npz(d / "A.npz", build["A"], compressed=True)
    np.save(d / "b.npy", build["b"])
    np.save(d / "q.npy", build["q"])
    for fn in ("A.npz", "b.npy", "q.npy"):
        hashes[fn] = _sha_file(d / fn)
    # variable ordering and block metadata
    par = layout["par_old"]
    ordering = {
        "m": m,
        "npar": layout["npar"],
        "variable_order": ["old_degree3(392)", "X(20)", "E(1463)", "T(3082)"],
        "offsets": {
            "old": 0,
            "X": layout["offset_X"],
            "E": layout["offset_E"],
            "T": layout["offset_T"],
        },
        "old_slot_names_tail": par["names"][-5:] if len(par["names"]) >= 5 else par["names"],
        "old_slot_names_full": list(par["names"]),
        "X_orbit_key": orb.get("orbX_key"),
        "X_index_map": "variable at offset_X + orbX_key index (same/diff msg x sorted vertex-diff orbit a,b)",
        "E_param_map_note": "complex Hermitian paired params at offset_E; see clique_localizers.build_layout",
        "T_param_map_note": "complex params at offset_T (2 real per active T orbit); see clique_localizers.build_layout",
        "orbit_counts": layout["orbit_counts"],
        "active_E_count": layout["active_E_count"],
        "active_T_count": layout["active_T_count"],
        "zero_E_count": layout["zero_E_count"],
        "zero_T_count": layout["zero_T_count"],
    }
    (d / "variable_ordering.json").write_text(json.dumps(ordering, indent=2), encoding="utf-8")
    hashes["variable_ordering.json"] = _sha_file(d / "variable_ordering.json")
    meta = {
        "m": m,
        "mode": build["mode"],
        "shape_A": build["shape"],
        "nnz_A": build["nnz"],
        "n_zero_rows": build["neq"],
        "n_nonneg_rows": build["nineq"],
        "n_psd_blocks": len(build["psd_meta"]),
        "psd_meta": build["psd_meta"],
        "eq_labels": build["eq_labels"],
        "ineq_labels": build["ineq_labels"],
        "reduction_validation": val,
        "block_sizes_plain": [b["b"] for b in blocks],
        "block_sizes_doubled_complex": [b["size"] for b in blocks],
        "block_copies": [b["copies"] for b in blocks],
        "block_names": [b["name"] for b in blocks],
        "cones": {
            "zero_dim": build["neq"],
            "nonneg_dim": build["nineq"],
            "psd_dims_real_svec": [pm["nreal"] for pm in build["psd_meta"]],
        },
        "row_order_in_A": "PSD blocks first (row 0..psd_end), then zero-cone equalities, then nonnegative inequalities; reorder to zero,nonneg,PSD for Clarabel",
        "psd_end_row": int(sum(pm["row_count"] for pm in build["psd_meta"])),
        "build_time_s": build["build_time_s"],
    }
    (d / "block_metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    hashes["block_metadata.json"] = _sha_file(d / "block_metadata.json")
    # equality / inequality matrices separately (rows of A, rhs)
    psd_end = int(sum(pm["row_count"] for pm in build["psd_meta"]))
    neq, ni = build["neq"], build["nineq"]
    Aeq = build["A"][psd_end:psd_end + neq, :]
    Aineq = build["A"][psd_end + neq:psd_end + neq + ni, :]
    sp.save_npz(d / "A_eq.npz", Aeq, compressed=True)
    sp.save_npz(d / "A_ineq.npz", Aineq, compressed=True)
    np.save(d / "b_eq.npy", build["b"][psd_end:psd_end + neq])
    np.save(d / "b_ineq.npy", build["b"][psd_end + neq:psd_end + neq + ni])
    hashes["A_eq.npz"] = _sha_file(d / "A_eq.npz")
    hashes["A_ineq.npz"] = _sha_file(d / "A_ineq.npz")
    hashes["b_eq.npy"] = _sha_file(d / "b_eq.npy")
    hashes["b_ineq.npy"] = _sha_file(d / "b_ineq.npy")
    # block coefficient arrays (exact complex, restricted columns; sparse COO for compactness)
    if export_blocks:
        from scipy import sparse as sps

        blkdict = {}
        for i, blk in enumerate(blocks):
            for fam in ("HH", "HA", "AA"):
                arr = blk[fam + "_coef"]  # (b,b,ncol) complex
                b = blk["b"]
                ncol = arr.shape[2]
                dense2 = arr.reshape((b * b, ncol), order="F")
                nzr, nzc = np.nonzero(np.abs(dense2) > 1e-14)
                vals = dense2[nzr, nzc]
                pref = f"b{i:02d}_{blk['name']}_{fam}"
                blkdict[pref + "_row"] = nzr.astype(np.int32)
                blkdict[pref + "_col"] = nzc.astype(np.int32)
                blkdict[pref + "_data"] = vals.astype(np.complex128)
                blkdict[pref + "_shape"] = np.array([b, b, ncol], dtype=np.int64)
            blkdict[f"b{i:02d}_meta"] = np.array(
                [blk["b"], blk["size"], blk["copies"], blk["dimrho"]], dtype=np.int64
            )
        np.savez_compressed(d / "block_coefficients_sparse.npz", **blkdict)
        hashes["block_coefficients_sparse.npz"] = _sha_file(d / "block_coefficients_sparse.npz")
    exp_summary = {
        "m": m,
        "dir": str(d),
        "sha256": hashes,
        "nnz_A": build["nnz"],
        "shape_A": build["shape"],
        "export_time_s": time.perf_counter() - t0,
    }
    (d / "SHA256.json").write_text(json.dumps(exp_summary, indent=2), encoding="utf-8")
    print(f"[r2] exported m={m} to {d} in {exp_summary['export_time_s']:.1f}s; A nnz={build['nnz']} shape={build['shape']}", flush=True)
    return exp_summary


def _svec_to_mat(v, n):
    """Inverse of upper-triangle sqrt(2)-scaled svec -> symmetric n x n."""
    M = np.zeros((n, n))
    r = 0
    for i in range(n):
        for j in range(i, n):
            val = v[r] / np.sqrt(2.0) if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    return M


def _mat_to_svec(M):
    n = M.shape[0]
    out = []
    for i in range(n):
        for j in range(i, n):
            out.append(M[i, j] * np.sqrt(2.0) if i != j else M[i, i])
    return np.array(out)


def solve_direct(m, build, time_limit=None, max_iter=200, tol=1e-8, settings_preset="default", save=True, tag=None):
    """Direct CLARABEL run with correct cone row ordering and full receipts."""
    import clarabel
    import scipy.sparse as sp

    t0 = time.perf_counter()
    psd_end = int(sum(pm["row_count"] for pm in build["psd_meta"]))
    neq, ni = build["neq"], build["nineq"]
    perm = np.concatenate([
        np.arange(psd_end, psd_end + neq),
        np.arange(psd_end + neq, psd_end + neq + ni),
        np.arange(0, psd_end),
    ])
    A_ord = build["A"][perm, :].tocsc()
    b_ord = build["b"][perm]
    cones = [clarabel.ZeroConeT(neq), clarabel.NonnegativeConeT(ni)]
    psd_meta_ord = []
    off = neq + ni
    for pm in build["psd_meta"]:
        cones.append(clarabel.PSDTriangleConeT(pm["nreal"]))
        pm2 = dict(pm)
        pm2["row_start_ordered"] = off
        off += pm["row_count"]
        psd_meta_ord.append(pm2)
    P = sp.csc_matrix((build["A"].shape[1], build["A"].shape[1]))
    s = clarabel.DefaultSettings()
    s.verbose = True
    s.tol_gap_abs = tol
    s.tol_gap_rel = tol
    s.tol_feas = tol
    s.max_iter = int(max_iter)
    if time_limit is not None:
        s.time_limit = float(time_limit)
    solver = clarabel.DefaultSolver(P, build["q"], A_ord, b_ord, cones, s)
    print(f"[r2] m={m} starting direct CLARABEL: vars={A_ord.shape[1]} rows={A_ord.shape[0]} nnz={A_ord.nnz} max_iter={max_iter} tol={tol} time_limit={time_limit}", flush=True)
    try:
        sol = solver.solve()
        err = None
    except Exception as exc:  # noqa: BLE001
        sol = None
        err = f"{type(exc).__name__}: {exc}"
    elapsed = time.perf_counter() - t0
    rec = {
        "m": m, "tag": tag or "maxp", "solver": "CLARABEL", "mode": "direct",
        "settings": {"tol_gap_abs": tol, "tol_gap_rel": tol, "tol_feas": tol,
                     "max_iter": max_iter, "time_limit": time_limit},
        "wall_time_s": elapsed,
        "nnz_A": int(A_ord.nnz), "shape_A": [int(x) for x in A_ord.shape],
        "neq": int(neq), "nineq": int(ni), "n_psd_blocks": len(psd_meta_ord),
        "psd_dims": [pm["nreal"] for pm in psd_meta_ord],
        "error": err,
    }
    if sol is None:
        rec["status"] = "solver_exception"
        if save:
            fn = OUT / f"direct_m{m}_{tag or 'maxp'}.json"
            fn.write_text(json.dumps(rec, indent=2, default=str), encoding="utf-8")
        return rec
    status_str = str(sol.status)
    rec.update({
        "status": status_str,
        "iterations": int(getattr(sol, "iterations", -1)),
        "solve_time_clarabel_s": float(getattr(sol, "solve_time", float("nan"))),
        "obj_val_primal": float(getattr(sol, "obj_val", float("nan"))),
        "obj_val_dual": float(getattr(sol, "obj_val_dual", float("nan"))),
        "r_prim": float(getattr(sol, "r_prim", float("nan"))),
        "r_dual": float(getattr(sol, "r_dual", float("nan"))),
        "x_available": sol.x is not None,
        "z_available": sol.z is not None,
    })
    if sol.x is None or sol.z is None:
        rec["note"] = "no x/z returned"
        if save:
            (OUT / f"direct_m{m}_{tag or 'maxp'}.json").write_text(json.dumps(rec, indent=2, default=str), encoding="utf-8")
        return rec
    x = np.asarray(sol.x, dtype=float)
    z = np.asarray(sol.z, dtype=float)
    rec["x_l2norm"] = float(np.linalg.norm(x))
    rec["x_linfnorm"] = float(np.max(np.abs(x)))
    rec["x_sha256"] = _sha_arr(x.astype("<f8"))
    rec["z_l2norm"] = float(np.linalg.norm(z))
    # split dual z in ordered cones
    z_eq = z[:neq]
    z_i = z[neq:neq + ni]
    rec["dual_eq_linf"] = float(np.max(np.abs(z_eq))) if neq else 0.0
    rec["dual_ineq_min"] = float(np.min(z_i)) if ni else None
    # PSD duals
    dual_mats = {}
    primal_mats = {}
    psd_min_eigs = {}
    psd_dual_min_eigs = {}
    for pm in psd_meta_ord:
        st = pm["row_start_ordered"]
        cnt = pm["row_count"]
        n = pm["nreal"]
        Z = _svec_to_mat(z[st:st + cnt], n)
        dual_mats[pm["label"]] = Z
        evz = np.linalg.eigvalsh(0.5 * (Z + Z.T))
        psd_dual_min_eigs[pm["label"]] = {"nreal": n, "min_eig": float(evz[0]), "max_eig": float(evz[-1])}
        # primal block matrix: svec(S(x)) = b_ord - (A_ord x); evaluate from ordered rows
        svec_val = b_ord[st:st + cnt] - A_ord[st:st + cnt, :] @ x
        S = _svec_to_mat(svec_val, n)
        primal_mats[pm["label"]] = S
        evs = np.linalg.eigvalsh(0.5 * (S + S.T))
        psd_min_eigs[pm["label"]] = {"nreal": n, "min_eig": float(evs[0]), "max_eig": float(evs[-1])}
    rec["psd_primal_min_eigs"] = psd_min_eigs
    rec["psd_dual_min_eigs"] = psd_dual_min_eigs
    rec["min_psd_primal_eig"] = float(min(v["min_eig"] for v in psd_min_eigs.values()))
    rec["min_psd_dual_eig"] = float(min(v["min_eig"] for v in psd_dual_min_eigs.values()))
    # equality/inequality residuals at x
    psd_end_b = int(sum(pm["row_count"] for pm in build["psd_meta"]))
    Aeq_x_b = build["A"][psd_end_b:psd_end_b + build["neq"], :] @ x - build["b"][psd_end_b:psd_end_b + build["neq"]]
    rec["primal_eq_max_abs"] = float(np.max(np.abs(Aeq_x_b))) if Aeq_x_b.size else 0.0
    Aineq_x = build["A"][psd_end_b + build["neq"]:psd_end_b + build["neq"] + build["nineq"], :] @ x - build["b"][psd_end_b + build["neq"]:psd_end_b + build["neq"] + build["nineq"]]
    # inequality rows are slack = b - A x >= 0 => violation max(Ax-b)
    rec["primal_ineq_max_violation"] = float(np.max(np.maximum(Aineq_x, 0.0))) if Aineq_x.size else 0.0
    # objective p = x[idx_p]
    idx_p = build_par_idx_p if (build_par_idx_p := None) is not None else 0
    # find p via known variable ordering: old idx_p=0 in old clique_localizers
    rec["p_value"] = float(x[0])
    # stationarity ||A_ord^T z + q||
    stat = A_ord.T @ z + build["q"]
    rec["dual_stationarity_linf"] = float(np.max(np.abs(stat)))
    rec["dual_stationarity_l2"] = float(np.linalg.norm(stat))
    rec["bTz"] = float(b_ord @ z)
    rec["farkas_margin_bTz"] = rec["bTz"]
    rec["dual_objective_minus_bTz"] = float(rec["obj_val_dual"] - rec["bTz"])
    # save vectors and dual slack matrices
    if save:
        tag2 = tag or "maxp"
        arrs = {"primal_x": x, "dual_z_ordered": z, "dual_eq": z_eq, "dual_ineq": z_i,
                "perm": perm, "b_ordered": b_ord}
        for lab, Z in dual_mats.items():
            key = "dual_psd_" + lab.replace(":", "_").replace("/", "_")
            arrs[key] = Z
        for lab, S in primal_mats.items():
            key = "primal_psd_" + lab.replace(":", "_").replace("/", "_")
            arrs[key] = S
        npz = OUT / f"direct_m{m}_{tag2}_arrays.npz"
        np.savez_compressed(npz, **arrs)
        rec["arrays_file"] = str(npz)
        rec["arrays_sha256"] = _sha_file(npz)
        # block receipt hashes: per-block dual/primal matrices hashes and min eig
        block_hashes = {}
        for lab in dual_mats:
            key = lab.replace(":", "_").replace("/", "_")
            block_hashes[lab] = {
                "dual_sha256": _sha_arr(dual_mats[lab].astype("<f8")),
                "primal_sha256": _sha_arr(primal_mats[lab].astype("<f8")),
                "dual_min_eig": psd_dual_min_eigs[lab]["min_eig"],
                "primal_min_eig": psd_min_eigs[lab]["min_eig"],
                "nreal": psd_dual_min_eigs[lab]["nreal"],
            }
        rec["block_hashes"] = block_hashes
        fn = OUT / f"direct_m{m}_{tag2}.json"
        fn.write_text(json.dumps(rec, indent=2, default=str), encoding="utf-8")
        rec["json_file"] = str(fn)
        rec["json_sha256"] = _sha_file(fn)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--stage", choices=["build", "export", "solve", "full", "solve_exported"], required=True)
    ap.add_argument("--time-limit", type=float, default=None)
    ap.add_argument("--max-iter", type=int, default=200)
    ap.add_argument("--tol", type=float, default=1e-8)
    ap.add_argument("--tag", default="maxp")
    ap.add_argument("--no-block-export", action="store_true")
    args = ap.parse_args()
    if args.stage == "solve_exported":
        d = EXPORT / f"m{args.m:02d}"
        import scipy.sparse as sp
        meta = json.loads((d / "block_metadata.json").read_text())
        build = {
            "A": sp.load_npz(d / "A.npz").tocsc(),
            "b": np.load(d / "b.npy"),
            "q": np.load(d / "q.npy"),
            "neq": meta["n_zero_rows"],
            "nineq": meta["n_nonneg_rows"],
            "psd_meta": meta["psd_meta"],
            "eq_labels": meta["eq_labels"],
            "ineq_labels": meta["ineq_labels"],
            "nnz": meta["nnz_A"],
            "shape": meta["shape_A"],
            "mode": meta["mode"],
            "build_time_s": meta["build_time_s"],
        }
        build["psd_end"] = sum(pm["row_count"] for pm in build["psd_meta"])
        rec = solve_direct(args.m, build, time_limit=args.time_limit, max_iter=args.max_iter, tol=args.tol, tag=args.tag)
        print(json.dumps({k: rec.get(k) for k in ("status", "obj_val_primal", "obj_val_dual", "p_value", "iterations", "wall_time_s", "r_prim", "r_dual", "min_psd_primal_eig", "min_psd_dual_eig", "primal_eq_max_abs", "primal_ineq_max_violation", "dual_stationarity_linf", "bTz", "error")}, indent=2, default=str))
        return
    t0 = time.perf_counter()
    orb, layout, groups, funcs, blocks, val, bt = build_everything(args.m)
    build = CL.assemble_direct_model(args.m, layout, blocks, mode="K")
    print(f"[r2] m={args.m} direct model assembled in {build['build_time_s']:.1f}s; shape={build['shape']} nnz={build['nnz']}", flush=True)
    if args.stage in ("export",):
        summ = export_problem(args.m, orb, layout, groups, funcs, blocks, val, build, export_blocks=not args.no_block_export)
        print(json.dumps(summ, indent=2)[:2000])
    elif args.stage == "build":
        print(json.dumps({"m": args.m, "shape": build["shape"], "nnz": build["nnz"], "neq": build["neq"], "nineq": build["nineq"], "n_psd": len(build["psd_meta"]), "psd_dims": [pm["nreal"] for pm in build["psd_meta"]]}, indent=2))
    elif args.stage in ("solve", "full"):
        if args.stage == "full":
            summ = export_problem(args.m, orb, layout, groups, funcs, blocks, val, build, export_blocks=not args.no_block_export)
            print(json.dumps({k: summ[k] for k in ("m", "nnz_A", "shape_A", "dir")}, indent=2))
        rec = solve_direct(args.m, build, time_limit=args.time_limit, max_iter=args.max_iter, tol=args.tol, tag=args.tag)
        print(json.dumps({k: rec.get(k) for k in ("status", "obj_val_primal", "obj_val_dual", "p_value", "iterations", "wall_time_s", "r_prim", "r_dual", "min_psd_primal_eig", "min_psd_dual_eig", "primal_eq_max_abs", "primal_ineq_max_violation", "dual_stationarity_linf", "bTz", "error")}, indent=2, default=str))


if __name__ == "__main__":
    main()
