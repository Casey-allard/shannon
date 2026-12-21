#!/usr/bin/env python3
"""qd-p4-w06 (Round 2): independent direct CLARABEL attempt on Pod1's
V_Q-strengthened degree-4 clique-localizer SDP for alpha*(C7 x C7) <= 10.

Model source (read-only): runs/round2/pod1_quantum_upper_vq/model/ (interface
VQ_MODEL_INTERFACE.md).  PSD rows consumed from *_colmajor.npz, which use the
CLARABEL PSDTriangleConeT convention: upper triangle, column-major ordering,
off-diagonal sqrt(2)-scaled, realified complex Hermitian blocks.

Modes
  feas   : direct homogeneous m=11 feasibility  C_VQ ∩ {p=1}  (variables z=(x,tau), q=0)
  maxp   : primal max-p SDP (variables x, q = -e_p, objective = -p)
  --blocks a,b,... : restrict to a subset of PSD blocks (exact relaxation subsystem)
  --reduced : use the 4208-variable exact equality-eliminated parameterization
"""
import argparse, hashlib, json, math, sys, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import clarabel

CAMPAIGN = Path(__file__).resolve().parents[5]
MOD = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"
OUT = Path(__file__).resolve().parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()

def load_model(reduced, sign_fix=False, drop_tol=0.0):
    dims = np.load(MOD / "VQ_psd_dims.npy").tolist()
    with open(MOD / "VQ_psd_labels.json") as _f:
        labels = json.load(_f)["labels"]
    if reduced:
        Apsd = sp.load_npz(MOD / "VQ_red4208_Apsd_colmajor.npz").tocsc()
        Aineq = sp.load_npz(MOD / "VQ_red4208_Aineq44.npz").tocsc()
        q = np.load(MOD / "VQ_red4208_q.npy")
        bpsd = np.load(MOD / "VQ_red4208_bpsd.npy")
        bineq = np.load(MOD / "VQ_red4208_bineq.npy")
        Aeq = None
    else:
        Apsd = sp.load_npz(MOD / "VQ_full_Apsd_colmajor.npz").tocsc()
        Aineq = sp.load_npz(MOD / "VQ_full_Aineq44.npz").tocsc()
        q = np.load(MOD / "VQ_full_q.npy")
        bpsd = np.load(MOD / "VQ_full_bpsd.npy")
        bineq = np.load(MOD / "VQ_full_bineq.npy")
        Aeq = sp.load_npz(MOD / "VQ_full_Aeq749.npz").tocsc()
    # SIGN BUG FIX (w12/w08/lead, 2026-12-21): published VQ rows 19496:33048 are
    # +R instead of -R.  Negate them so that conic slack b - A x is +K_V(x) >= 0.
    if sign_fix:
        Acsr = Apsd.tocsr(copy=True)
        row_of_nz = np.repeat(np.arange(Acsr.shape[0]), np.diff(Acsr.indptr))
        Acsr.data[row_of_nz >= 19496] *= -1.0
        Apsd = Acsr.tocsc()
    # float32 underflow noise: millions of VQ entries are ~1e-32 (numeric zeros).
    if drop_tol and drop_tol > 0:
        Apsd = Apsd.tocsr()
        Apsd.data[np.abs(Apsd.data) < drop_tol] = 0.0
        Apsd.eliminate_zeros()
        Apsd = Apsd.tocsc()
    return Apsd, Aineq, Aeq, q, bpsd, bineq, dims, labels

def block_slices(dims):
    off = 0; out = []
    for d in dims:
        cnt = d * (d + 1) // 2
        out.append((off, off + cnt))
        off += cnt
    return out

def psd_min_eigs(v, dims, order="col"):
    """v: svec vector (sqrt2-scaled) in the given triangle order."""
    out = []
    off = 0
    for d in dims:
        cnt = d * (d + 1) // 2
        vv = v[off:off + cnt]
        M = np.zeros((d, d))
        r = 0
        if order == "row":
            for i in range(d):
                for j in range(i, d):
                    val = vv[r] / math.sqrt(2.0) if i != j else vv[r]
                    M[i, j] = M[j, i] = val; r += 1
        else:
            for j in range(d):
                for i in range(j + 1):
                    val = vv[r] / math.sqrt(2.0) if i != j else vv[r]
                    M[i, j] = M[j, i] = val; r += 1
        out.append(float(np.linalg.eigvalsh(M)[0]))
        off += cnt
    return out

def build(mode, reduced=False, blocks=None, sign_fix=False, drop_tol=0.0):
    Apsd, Aineq, Aeq, q, bpsd, bineq, dims, labels = load_model(reduced, sign_fix=sign_fix, drop_tol=drop_tol)
    sl = block_slices(dims)
    if blocks is not None:
        blocks = list(blocks)
        row_idx = np.concatenate([np.arange(*sl[k]) for k in blocks]).astype(np.int64)
        Apsd = Apsd[row_idx, :].tocsc()
        bpsd = bpsd[row_idx]
        dims = [dims[k] for k in blocks]
        labels = [labels[k] for k in blocks]
    nv = Apsd.shape[1]
    t0 = time.time()
    if mode == "feas":
        # variables z = (x, tau);  A z + s = b, s in K
        n = nv + 1
        zeroblocks = []
        zb = []
        if Aeq is not None:
            Aeq_z = sp.hstack([Aeq, sp.csc_matrix((Aeq.shape[0], 1))]).tocsc()
            zeroblocks.append(Aeq_z); zb.append(np.zeros(Aeq.shape[0]))
        # normalization p = x[0] = 1
        prow = sp.csc_matrix((np.array([1.0]), (np.array([0]), np.array([0]))), shape=(1, n))
        zeroblocks.append(prow); zb.append(np.array([1.0]))
        Az = sp.vstack(zeroblocks).tocsc() if zeroblocks else sp.csc_matrix((0, n))
        bz = np.concatenate(zb) if zb else np.zeros(0)
        An = sp.hstack([Aineq, sp.csc_matrix(-np.asarray(bineq)[:, None])]).tocsc() if Aineq.shape[0] else sp.csc_matrix((0, n))
        bn = np.zeros(Aineq.shape[0])
        Ap = sp.hstack([Apsd, sp.csc_matrix(-np.asarray(bpsd)[:, None])]).tocsc()
        bp = np.zeros(Apsd.shape[0])
        A = sp.vstack([Az, An, Ap]).tocsc()
        b = np.concatenate([bz, bn, bp])
        qv = np.zeros(n)
        nz, nl = Az.shape[0], An.shape[0]
    elif mode == "maxp":
        n = nv
        if Aeq is not None:
            Az = Aeq; bz = np.zeros(Aeq.shape[0])
        else:
            Az = sp.csc_matrix((0, n)); bz = np.zeros(0)
        An = Aineq.tocsc(); bn = np.asarray(bineq, dtype=float)
        Ap = Apsd.tocsc(); bp = np.asarray(bpsd, dtype=float)
        A = sp.vstack([Az, An, Ap]).tocsc()
        b = np.concatenate([bz, bn, bp])
        qv = np.asarray(q, dtype=float)
        nz, nl = Az.shape[0], An.shape[0]
    else:
        raise ValueError(mode)
    cones = []
    if nz > 0: cones.append(clarabel.ZeroConeT(nz))
    if nl > 0: cones.append(clarabel.NonnegativeConeT(nl))
    for d in dims: cones.append(clarabel.PSDTriangleConeT(int(d)))
    build_s = round(time.time() - t0, 2)
    return dict(A=A.tocsc(), b=np.asarray(b, dtype=float), q=qv, cones=cones,
                dims=list(dims), labels=list(labels), nz=int(nz), nl=int(nl), n=int(n),
                nv=int(nv), build_s=build_s, mode=mode, reduced=bool(reduced))

def run(args):
    t_build0 = time.time()
    blocks = None
    if args.blocks:
        blocks = [int(x) for x in args.blocks.split(",") if x.strip() != ""]
    dat = build(args.mode, reduced=args.reduced, blocks=blocks,
                sign_fix=args.legacy_signflip, drop_tol=args.drop_tol)
    A, b, q, cones = dat["A"], dat["b"], dat["q"], dat["cones"]
    print(f"[assemble] mode={args.mode} reduced={args.reduced} blocks={blocks} n={dat['n']} "
          f"zero={dat['nz']} nonneg={dat['nl']} psd_blocks={len(dat['dims'])} "
          f"A={A.shape} nnz={A.nnz} build_s={dat['build_s']} labels={dat['labels']}", flush=True)
    settings = clarabel.DefaultSettings()
    settings.verbose = True
    settings.max_iter = args.max_iter
    settings.time_limit = args.time_limit
    settings.tol_gap_abs = args.tol
    settings.tol_gap_rel = args.tol
    settings.tol_feas = args.tol
    if args.no_chordal:
        settings.chordal_decomposition_enable = False
    t0 = time.time()
    try:
        Pzero = sp.csc_matrix((len(q), len(q)))
        solver = clarabel.DefaultSolver(Pzero, q, A.tocsc(), b, cones, settings)
        t_setup = time.time() - t0
        sol = solver.solve()
        t_solve = time.time() - t0
        err = None
    except Exception as e:
        t_setup = time.time() - t0
        rec = dict(settings=vars(args), error=repr(e), mode=args.mode, reduced=args.reduced,
                   blocks=blocks, sign_fix=args.legacy_signflip, drop_tol=args.drop_tol,
                   n=dat["n"], A_shape=list(A.shape), nnz=int(A.nnz),
                   build_s=dat["build_s"], setup_or_error_s=t_setup)
        (OUT / (args.tag + ".json")).write_text(json.dumps(rec, indent=1))
        print("ERROR", repr(e), flush=True)
        return 2
    status = str(sol.status)
    rec = dict(mode=args.mode, reduced=args.reduced, blocks=blocks,
               n=dat["n"], nz=dat["nz"], nl=dat["nl"], psd_blocks=len(dat["dims"]),
               psd_dims=dat["dims"], labels=dat["labels"],
               A_shape=list(A.shape), nnz=int(A.nnz), build_s=dat["build_s"],
               setup_s=round(t_setup, 3), total_s=round(t_solve, 3),
               status=status, iterations=int(sol.iterations),
               solve_time=float(sol.solve_time), obj_val=float(sol.obj_val),
               obj_val_dual=float(getattr(sol, "obj_val_dual", float("nan"))),
               tol=args.tol, max_iter=args.max_iter, time_limit=args.time_limit,
               chordal=not args.no_chordal, sign_fix=args.legacy_signflip,
               drop_tol=args.drop_tol)
    x = np.asarray(sol.x, dtype=float) if sol.x is not None else None
    if x is not None:
        rec["x_norm"] = float(np.linalg.norm(x))
        rec["x0"] = float(x[0]) if len(x) > 0 else None
        if args.mode == "feas":
            rec["tau"] = float(x[-1])
        # primal residuals from the conic statement A x + s = b
        s = np.asarray(sol.s, dtype=float) if sol.s is not None else None
        if s is not None and len(s) == A.shape[0]:
            r = A @ x + s - b
            rec["primal_residual_2norm"] = float(np.linalg.norm(r))
            rec["primal_residual_max"] = float(np.max(np.abs(r))) if len(r) else 0.0
            if dat["nz"]:
                rec["eq_residual_max"] = float(np.max(np.abs(r[:dat["nz"]])))
            if dat["nl"]:
                sn = s[dat["nz"]:dat["nz"]+dat["nl"]]
                rec["nonneg_slack_min"] = float(np.min(sn))
                rec["ineq_violation"] = float(np.max(np.maximum(-sn, 0.0)))
            # reconstruct PSD slack matrices from s (column-major) and verify A x + s = b
            spsd = s[dat["nz"] + dat["nl"]:]
            rec["psd_min_eigs"] = dict(zip(dat["labels"], psd_min_eigs(spsd, dat["dims"], "col")))
            rec["psd_min_eig_global"] = float(min(rec["psd_min_eigs"].values())) if rec["psd_min_eigs"] else None
            # directly from b - A x, restricted to PSD rows (column-major)
            bpx = b[dat["nz"] + dat["nl"]:] - (A[dat["nz"] + dat["nl"]:] @ x)
            rec["psd_min_eigs_from_Ax"] = dict(zip(dat["labels"], psd_min_eigs(bpx, dat["dims"], "col")))
            rec["psd_min_eig_from_Ax_global"] = float(min(rec["psd_min_eigs_from_Ax"].values())) if dat["dims"] else None
            rec["psd_s_vs_b_minus_Ax_max"] = float(np.max(np.abs(spsd - bpx))) if len(spsd) else 0.0
        # dual residual if z present
        z = np.asarray(sol.z, dtype=float) if sol.z is not None else None
        if z is not None and len(z) == A.shape[1]:
            rec["dual_residual_max"] = float(np.max(np.abs(A.T @ z + q))) if len(q) else 0.0
            rec["dual_residual_2norm"] = float(np.linalg.norm(A.T @ z + q))
        np.savez_compressed(OUT / (args.tag + "_solution.npz"),
                            x=x, s=s if sol.s is not None else np.array([]),
                            z=np.asarray(sol.z) if sol.z is not None else np.array([]))
    (OUT / (args.tag + ".json")).write_text(json.dumps(rec, indent=1))
    print("[result]", json.dumps({k: rec[k] for k in
          ["mode", "status", "iterations", "solve_time", "obj_val",
           "obj_val_dual", "setup_s", "total_s"] if k in rec}, indent=0), flush=True)
    print("x0", rec.get("x0"), "tau", rec.get("tau"), "eq_res", rec.get("eq_residual_max"),
          "ineq_viol", rec.get("ineq_violation"),
          "psd_min", rec.get("psd_min_eig_global"),
          "psd_min_Ax", rec.get("psd_min_eig_from_Ax_global"),
          "dual_res", rec.get("dual_residual_max"), flush=True)
    if rec.get("psd_min_eigs"):
        for k, v in rec["psd_min_eigs"].items():
            print(f"   {k:22s} min_eig_s={v:.4e}  min_eig_Ax={rec['psd_min_eigs_from_Ax'][k]:.4e}", flush=True)
    return 0

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["feas", "maxp"], required=True)
    ap.add_argument("--reduced", action="store_true")
    ap.add_argument("--blocks", default="")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--time-limit", type=float, default=120.0)
    ap.add_argument("--max-iter", type=int, default=200)
    ap.add_argument("--tol", type=float, default=1e-8)
    ap.add_argument("--no-chordal", action="store_true")
    ap.add_argument("--legacy-signflip", action="store_true", help="for OLD pre-11:24 export only: negate VQ rows; corrected export already stores -R")
    ap.add_argument("--drop-tol", type=float, default=1e-12, help="drop |A_ij| below this (float32 underflow noise; 0 disables)")
    args = ap.parse_args()
    sys.exit(run(args))
