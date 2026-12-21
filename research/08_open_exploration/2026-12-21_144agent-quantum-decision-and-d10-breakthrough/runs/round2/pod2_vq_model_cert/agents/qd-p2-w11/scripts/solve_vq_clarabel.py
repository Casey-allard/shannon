#!/usr/bin/env python3
"""Independent direct CLARABEL assembly/solve for the V_Q-strengthened m=11 SDP.

Model sources (read-only, Pod1 export):
  runs/round2/pod1_quantum_upper_vq/model/
We assemble the conic problem directly with COLUMN-major realified svec rows
for Clarabel PSDTriangleConeT and the exported sign convention
    A x + s = b,  s in K,
where PSD rows are A = -R so s = b + R x = svec_col(B(x)).
Only this agent directory is written.

Modes:
  maxp    : minimize -p = q^T x (q = -e_0) subject to PSD + ineq + eq rows.
  feas_p1 : add equality x[0]=1 and zero objective: direct feasibility test.
  validate: only evaluate the Round-1 SCS VQ probe point on this assembly and
            compare block min eigenvalues with VQ_MODEL_INTERFACE.md.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MY = os.path.dirname(HERE)
CAMP = os.path.abspath(os.path.join(MY, "../../../../.."))
MODEL = os.path.join(
    CAMP, "runs/round2/pod1_quantum_upper_vq/model")
R1POD1 = os.path.join(
    CAMP, "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs")


def sha_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def load_model(variant="full"):
    d = MODEL
    meta = {}
    with open(os.path.join(d, "VQ_MODEL_SHA256.json")) as f:
        hashes = json.load(f)
    # verify all listed files
    mism = []
    for name, info in hashes.get("files", {}).items():
        p = os.path.join(d, name)
        if not os.path.isfile(p) or sha_file(p) != info["sha256"]:
            mism.append(name)
    for name, info in hashes.get("extra_files", {}).items():
        p = os.path.join(d, name)
        if not os.path.isfile(p) or sha_file(p) != info["sha256"]:
            mism.append(name)
    meta["hash_mismatches"] = mism
    meta["model_dir"] = d
    meta["model_sha256_json_sha256"] = sha_file(os.path.join(d, "VQ_MODEL_SHA256.json"))
    dims = np.load(os.path.join(d, "VQ_psd_dims.npy"))
    with open(os.path.join(d, "VQ_psd_labels.json")) as f:
        labels = json.load(f)["labels"]
    bpsd = np.load(os.path.join(d, "VQ_full_bpsd.npy"))
    bineq = np.load(os.path.join(d, "VQ_full_bineq.npy"))
    if variant == "full":
        Apsd = sp.load_npz(os.path.join(d, "VQ_full_Apsd_colmajor.npz")).tocsc()
        Aineq = sp.load_npz(os.path.join(d, "VQ_full_Aineq44.npz")).tocsc()
        Aeq = sp.load_npz(os.path.join(d, "VQ_full_Aeq749.npz")).tocsc()
        q = np.load(os.path.join(d, "VQ_full_q.npy"))
        T = None
    elif variant == "reduced":
        Apsd = sp.load_npz(os.path.join(d, "VQ_red4208_Apsd_colmajor.npz")).tocsc()
        Aineq = sp.load_npz(os.path.join(d, "VQ_red4208_Aineq44.npz")).tocsc()
        q = np.load(os.path.join(d, "VQ_red4208_q.npy"))
        T = sp.load_npz(os.path.join(d, "VQ_T_4208_float.npz")).tocsc()
        Aeq = None
    else:
        raise ValueError(variant)
    return {"variant": variant, "Apsd": Apsd, "Aineq": Aineq, "Aeq": Aeq,
            "bpsd": bpsd, "bineq": bineq, "q": q, "dims": dims,
            "labels": labels, "T": T, "meta": meta}


def block_slices(dims):
    out = []
    off = 0
    for d in dims:
        n = int(d)
        cnt = n * (n + 1) // 2
        out.append((off, off + cnt, n))
        off += cnt
    return out


def svec_col_to_mats(vec, dims):
    """Convert column-major realified sqrt2 svec to real symmetric matrices."""
    vec = np.asarray(vec, dtype=np.float64)
    mats = []
    for off, end, n in block_slices(dims):
        v = vec[off:end]
        M = np.zeros((n, n), dtype=np.float64)
        k = 0
        for j in range(n):
            for i in range(j + 1):
                if i == j:
                    M[i, i] = v[k]
                else:
                    x = v[k] / np.sqrt(2.0)
                    M[i, j] = x
                    M[j, i] = x
                k += 1
        assert k == len(v)
        mats.append(M)
    return mats


def block_min_eigs(vec, dims):
    mats = svec_col_to_mats(vec, dims)
    eigs = [float(np.min(np.linalg.eigvalsh(M))) for M in mats]
    return eigs, mats


def load_scs_vq_x():
    p = os.path.join(R1POD1, "scs_vq_x.npz")
    with np.load(p, allow_pickle=False) as z:
        return np.asarray(z["x"])


def validate_scs_point(model):
    x = load_scs_vq_x()
    s = model["bpsd"] - model["Apsd"] @ x  # PSD slack = b + R x
    eigs, _ = block_min_eigs(s, model["dims"])
    labels = model["labels"]
    out = {
        "point": "round1 scs_vq_x.npz (read-only diagnostic; not a certificate)",
        "psd_slack_min_eig_all": float(min(eigs)),
        "psd_slack_min_eig_by_block": {labels[i]: eigs[i] for i in range(len(labels))},
        "clique_K_min_eig": float(min(eigs[12:22])),
        "VQ_min_eig": float(min(eigs[22:32])),
        "VQ_block_min_eigs": {labels[i]: eigs[i] for i in range(22, 32)},
        "psd_slack_max_abs": float(np.max(np.abs(s))),
    }
    if model["Aeq"] is not None:
        out["eq_residual_max"] = float(np.max(np.abs(model["Aeq"] @ x)))
    else:
        # reduced point not checked here
        out["eq_residual_max"] = None
    # inequalities: s_ineq = b - A x >= 0
    sineq = model["bineq"] - model["Aineq"] @ x
    out["ineq_slack_min"] = float(np.min(sineq))
    out["ineq_violation_max"] = float(max(0.0, -np.min(sineq)))
    return out


def diagnostics(model, x, z, s_solver, b, A, n_psd_rows, dims,
                n_ineq=44, n_eq=0):
    out = {}
    x = np.asarray(x, dtype=np.float64)
    z = np.asarray(z, dtype=np.float64)
    s = np.asarray(s_solver, dtype=np.float64)
    # raw primal residual and slacks
    s_raw = b - A @ x
    out["raw_primal_residual_max"] = float(np.max(np.abs(s_raw - s)))
    out["raw_primal_residual_norm2"] = float(np.linalg.norm(s_raw - s))
    # PSD primal slack min eig
    eigs_p, _ = block_min_eigs(s_raw[:n_psd_rows], dims)
    out["min_eig_primal_psd"] = float(min(eigs_p))
    out["min_eig_primal_psd_by_block"] = [float(e) for e in eigs_p]
    out["n_primal_psd_blocks_negative"] = int(sum(e < 0 for e in eigs_p))
    # dual PSD min eig
    eigs_d, _ = block_min_eigs(z[:n_psd_rows], dims)
    out["min_eig_dual_psd"] = float(min(eigs_d))
    out["n_dual_psd_blocks_negative"] = int(sum(e < 0 for e in eigs_d))
    # ineq slack
    if n_ineq > 0:
        si = s_raw[n_psd_rows:n_psd_rows + n_ineq]
        out["min_ineq_slack"] = float(np.min(si))
        zi = z[n_psd_rows:n_psd_rows + n_ineq]
        out["min_nonneg_dual"] = float(np.min(zi))
    if n_eq > 0:
        se = s_raw[n_psd_rows + n_ineq:n_psd_rows + n_ineq + n_eq]
        out["eq_residual_max"] = float(np.max(np.abs(se)))
        out["eq_residual_norm2"] = float(np.linalg.norm(se))
    # dual stationarity raw
    g = A.T @ z + model["q_solve"] if "q_solve" in model else None
    if g is not None:
        out["raw_dual_stationarity_max"] = float(np.max(np.abs(g)))
        out["raw_dual_stationarity_norm2"] = float(np.linalg.norm(g))
    out["complementarity_abs_dot_zs"] = float(abs(np.dot(z, s)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="maxp",
                    choices=["maxp", "feas_p1", "validate"])
    ap.add_argument("--variant", default="full", choices=["full", "reduced"])
    ap.add_argument("--time-limit", type=float, default=240.0)
    ap.add_argument("--max-iter", type=int, default=200)
    ap.add_argument("--tag", default=None)
    ap.add_argument("--no-verbose", action="store_true")
    ap.add_argument("--tol", type=float, default=1e-8)
    ap.add_argument("--outdir", default=os.path.join(MY, "outputs"))
    ap.add_argument("--correct-vq-sign", dest="correct_vq_sign", action="store_true",
                    default=False,
                    help="Negate exported V_Q PSD rows 19496..33047 (only needed for the initial buggy export; current corrected export must NOT use this).")
    ap.add_argument("--chordal", action="store_true", default=False,
                    help="Enable Clarabel chordal decomposition (default off: direct 32 dense PSD blocks).")
    ap.add_argument("--threads", type=int, default=1)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    t0 = time.time()
    model = load_model(args.variant)
    meta = model["meta"]
    dims0 = model["dims"]
    off_vq = int(sum(int(d) * (int(d) + 1) // 2 for d in dims0[:22]))
    meta["vq_row_start"] = off_vq
    meta["vq_row_end"] = int(model["Apsd"].shape[0])
    meta["exported_vq_rows_sign"] = (
        "see README: initial export sha bcc79eda had VQ rows +R (wrong); "
        "fixed export sha ab7f1a54 has VQ rows -R (correct, independently verified)")
    if args.correct_vq_sign:
        # Negate only the VQ tail PSD rows; old rows already have A=-R.
        signs = np.ones(model["Apsd"].shape[0], dtype=np.float64)
        signs[off_vq:] = -1.0
        model["Apsd"] = (sp.diags(signs, format="csc") @ model["Apsd"]).tocsc()
        model["Apsd"].eliminate_zeros()
        meta["vq_sign_corrected"] = True
    else:
        meta["vq_sign_corrected"] = False
    print("model dir", meta["model_dir"], "hash mismatches", meta["hash_mismatches"],
          "correct_vq_sign", meta["vq_sign_corrected"], "vq rows", off_vq,
          model["Apsd"].shape[0], flush=True)
    print("variant", args.variant, "nvar", model["Apsd"].shape[1],
          "Apsd", model["Apsd"].shape, model["Apsd"].nnz,
          "Aineq", model["Aineq"].shape, model["Aineq"].nnz, flush=True)
    if args.mode == "validate":
        out = validate_scs_point(model)
        out["model_meta"] = meta
        out["elapsed_sec"] = time.time() - t0
        tag = args.tag or f"validate_{args.variant}"
        with open(os.path.join(args.outdir, tag + ".json"), "w") as f:
            json.dump(out, f, indent=2)
        print(json.dumps(out, indent=2))
        return
    import clarabel
    Apsd = model["Apsd"]
    Aineq = model["Aineq"]
    bpsd = model["bpsd"]
    bineq = model["bineq"]
    dims = model["dims"]
    blocks = block_slices(dims)
    n_psd = int(blocks[-1][1])
    assert n_psd == Apsd.shape[0]
    # ---- objective ----
    if args.mode == "maxp":
        q = np.asarray(model["q"], dtype=np.float64).copy()
    else:  # feas_p1
        q = np.zeros(Apsd.shape[1], dtype=np.float64)
    # ---- constraint rows: PSD, nonneg, then zero/equality ----
    rows = [Apsd, Aineq]
    b = [bpsd, bineq]
    n_ineq = Aineq.shape[0]
    n_eq = 0
    if args.variant == "full":
        Aeq = model["Aeq"].tocsr()
        if args.mode == "feas_p1":
            e0 = sp.csr_matrix((np.array([1.0]), (np.array([0]), np.array([0]))),
                               shape=(1, Apsd.shape[1]))
            Aeq = sp.vstack([Aeq, e0], format="csr")
            beq = np.zeros(Aeq.shape[0])
            beq[-1] = 1.0
            n_eq = int(Aeq.shape[0])
        else:
            beq = np.zeros(Aeq.shape[0])
            n_eq = int(Aeq.shape[0])
        rows.append(Aeq.tocsc())
        b.append(beq)
    else:
        # equalities eliminated; for feas_p1 add x0 = (T^T e0)^T z = 1
        if args.mode == "feas_p1":
            T = model["T"].tocsc()
            r = np.asarray(T.T @ np.eye(T.shape[0])[0]).ravel() if False else \
                np.asarray(T.getrow(0).toarray()).ravel()
            # getrow(0) of T gives row x0 as a 4208 row vector
            row = sp.csr_matrix(r.reshape(1, -1))
            rows.append(row.tocsc())
            b.append(np.array([1.0]))
            n_eq = 1
    A = sp.vstack(rows, format="csc")
    b = np.concatenate(b)
    n_psd_rows = n_psd
    n_total_rows = A.shape[0]
    assert n_total_rows == n_psd_rows + n_ineq + n_eq
    cones = [clarabel.PSDTriangleConeT(int(d)) for d in dims]
    if n_ineq > 0:
        cones.append(clarabel.NonnegativeConeT(n_ineq))
    if n_eq > 0:
        cones.append(clarabel.ZeroConeT(n_eq))
    P = sp.csc_matrix((A.shape[1], A.shape[1]))
    settings = clarabel.DefaultSettings()
    settings.time_limit = float(args.time_limit)
    settings.max_iter = int(args.max_iter)
    settings.verbose = not args.no_verbose
    settings.tol_gap_abs = float(args.tol)
    settings.tol_gap_rel = float(args.tol)
    settings.tol_feas = float(args.tol)
    settings.tol_infeas_abs = float(args.tol)
    settings.tol_infeas_rel = float(args.tol)
    # explicit PSD blocks; keep chordal decomposition off by default so the
    # exported 32 realified blocks remain exactly the cones of the model.
    settings.chordal_decomposition_enable = bool(args.chordal)
    settings.max_threads = int(args.threads)
    print(f"assembled A {A.shape} nnz {A.nnz} PSD rows {n_psd_rows} ineq {n_ineq} eq {n_eq} "
          f"cones {len(cones)} mode {args.mode} variant {args.variant}", flush=True)
    print(f"settings time_limit={settings.time_limit} max_iter={settings.max_iter} tol={args.tol} "
          f"chordal={settings.chordal_decomposition_enable} threads={settings.max_threads}", flush=True)
    t_solve0 = time.time()
    solver = clarabel.DefaultSolver(P, q, A, b, cones, settings)
    try:
        sol = solver.solve()
        status = str(sol.status)
        solve_exc = None
    except Exception as e:  # noqa: BLE001
        sol = None
        status = "EXCEPTION"
        solve_exc = repr(e)
        print("solver exception", solve_exc, flush=True)
    t_solve = time.time() - t_solve0
    out = {
        "mode": args.mode, "variant": args.variant,
        "status": status, "exception": solve_exc,
        "solver_wall_sec": float(t_solve), "total_sec": float(time.time() - t0),
        "time_limit": float(args.time_limit), "max_iter": int(args.max_iter),
        "tol": float(args.tol), "nvar": int(A.shape[1]),
        "n_rows": int(n_total_rows), "n_psd_rows": int(n_psd_rows),
        "n_ineq": int(n_ineq), "n_eq": int(n_eq), "A_nnz": int(A.nnz),
        "model_hash_mismatches": meta["hash_mismatches"],
        "model_sha256_json_sha256": meta["model_sha256_json_sha256"],
        "clarabel_version": getattr(clarabel, "__version__", "?"),
    }
    if sol is not None:
        x = np.asarray(sol.x, dtype=np.float64)
        z = np.asarray(sol.z, dtype=np.float64)
        s = np.asarray(sol.s, dtype=np.float64)
        model["q_solve"] = q
        out.update({
            "iterations": int(sol.iterations),
            "solve_time_reported": float(sol.solve_time),
            "obj_val_min": float(sol.obj_val),
            "obj_val_dual_min": float(sol.obj_val_dual),
            "r_prim_reported": float(sol.r_prim),
            "r_dual_reported": float(sol.r_dual),
            "x0": float(x[0]) if x.size else None,
            "q_dot_x": float(np.dot(q, x)),
            "p_primal_x0": float(x[0]) if x.size else None,
            "p_dual_bound": float(-sol.obj_val_dual) if args.mode == "maxp" else None,
            "x_min_max": [float(x.min()), float(x.max())],
            "z_min_max": [float(z.min()), float(z.max())],
            "s_min_max": [float(s.min()), float(s.max())],
        })
        out.update(diagnostics(model, x, z, s, b, A, n_psd_rows, dims,
                               n_ineq=n_ineq, n_eq=n_eq))
        tag = args.tag or f"{args.mode}_{args.variant}"
        np.savez_compressed(
            os.path.join(args.outdir, tag + "_solution.npz"),
            x=x, z=z, s=s, q=q, b=b)
        out["solution_npz"] = os.path.join(os.path.dirname(HERE), "outputs",
                                           tag + "_solution.npz")
    tag = args.tag or f"{args.mode}_{args.variant}"
    with open(os.path.join(args.outdir, tag + ".json"), "w") as f:
        json.dump(out, f, indent=2)
    print("RESULT", json.dumps({k: v for k, v in out.items()
                                if k not in ("min_eig_primal_psd_by_block",)}, indent=2), flush=True)


if __name__ == "__main__":
    main()
