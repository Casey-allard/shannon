#!/usr/bin/env python3
"""qd-p1-w17: direct dual Farkas feasibility / margin SDP via the CLARABEL
direct API.

Primal feasibility system:  find x with  A x + s = b,  s in K,
    K = {0}^{n_zero} x R_+^{n_nonneg} x PSD^{dims}
    (rows of A in order [zero; nonneg; PSD]).

Farkas alternative (conic, self-dual K):
    exists z in K*:  A^T z = 0  and  b^T z < 0.

Margin problem solved here:
    maximize t
    s.t.  z_psd in PSD blocks, z_nonneg >= 0,
          z_zero = u - v with u,v >= 0,
          A^T z = 0,
          b^T z + t <= 0,
          trace_norm(z) + |z_zero|_1 := sum diag(z_psd)+sum z_nonneg+sum(u+v) = 1,
          t >= 0 is NOT imposed (t* > 0 is the certificate; t* = 0 no certificate).

The normalization makes the problem bounded without changing the sign of the
optimal margin (the Farkas cone is homogeneous).
All receipts recorded (status, iterations, residuals, dual objective, cone
eigenvalues, timings).  Independent check of any returned z is in
verify_certificate.py.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w17lib as L  # noqa: E402

LEAD = L.POD1 / "qd-pod1" / "outputs"


def diag_svec_positions(dims):
    pos = []
    off = 0
    for d in dims:
        for i in range(d):
            # upper-triangle row-major index of (i,i)
            pos.append(off + i * d - i * (i - 1) // 2)
        off += d * (d + 1) // 2
    return pos


def build_farkas(A, b, dims, n_zero, n_nonneg, row_layout="zero_nonneg_psd"):
    """Return CLARABEL data (P,c,A_f,h_f,cones metadata) for the Farkas margin SDP.

    A rows given in 'zero_nonneg_psd' order (or 'psd_zero_nonneg', converted).
    """
    n = A.shape[1]
    if row_layout == "psd_zero_nonneg":
        nP = sum(d * (d + 1) // 2 for d in dims)
        perm = np.concatenate([np.arange(nP, nP + n_zero + n_nonneg), np.arange(0, nP)])
        # -> [zero,nonneg,PSD]
        perm = np.concatenate([np.arange(nP, nP + n_zero + n_nonneg), np.arange(0, nP)])
        A = A[perm, :]
        b = b[perm]
    nP = sum(d * (d + 1) // 2 for d in dims)
    assert A.shape[0] == n_zero + n_nonneg + nP
    Az = A[:n_zero, :]
    An = A[n_zero:n_zero + n_nonneg, :]
    Ap = A[n_zero + n_nonneg:, :]
    bz = b[:n_zero]
    bn = b[n_zero:n_zero + n_nonneg]
    bp = b[n_zero + n_nonneg:]
    # variables w = [t, z_psd(nP), z_nonneg(n_nonneg), u(n_zero), v(n_zero)]
    N = 1 + nP + n_nonneg + 2 * n_zero
    it = 0
    izp = 1
    izn = 1 + nP
    iu = 1 + nP + n_nonneg
    iv = iu + n_zero
    rows = []
    hs = []
    # --- PSD slack rows: s = z_psd ---
    # M row: -1 at z_psd coordinate -> s = h - M w = z_psd
    for k in range(nP):
        rows.append(sp.csc_matrix(([-1.0], ([0], [izp + k])), shape=(1, N)))
        hs.append(0.0)
    # --- zero rows: stationarity A^T z = 0 ---
    # A^T z = Ap^T z_psd + An^T z_nonneg + Az^T (u - v)
    Mstat = sp.hstack(
        [
            sp.csc_matrix((n, 1)),
            Ap.T.tocsc(),
            An.T.tocsc(),
            Az.T.tocsc(),
            (-Az.T).tocsc(),
        ],
        format="csc",
    )
    # --- zero row: normalization ---
    normrow = np.zeros((1, N))
    for k in diag_svec_positions(dims):
        normrow[0, izp + k] = 1.0
    normrow[0, izn:izn + n_nonneg] = 1.0
    normrow[0, iu:iu + n_zero] = 1.0
    normrow[0, iv:iv + n_zero] = 1.0
    Mzero = sp.vstack([Mstat, sp.csc_matrix(normrow)], format="csc")
    # --- nonneg rows: z_nonneg, u, v, margin ---
    nn_rows = n_nonneg + 2 * n_zero + 1
    A_nn = sp.lil_matrix((nn_rows, N))
    for k in range(n_nonneg):
        A_nn[k, izn + k] = -1.0
    for k in range(n_zero):
        A_nn[n_nonneg + k, iu + k] = -1.0
    for k in range(n_zero):
        A_nn[n_nonneg + n_zero + k, iv + k] = -1.0
    # margin row: M = [1 on t, bp on z_psd, bn on z_nonneg, bz on u, -bz on v]
    mrow = n_nonneg + 2 * n_zero
    A_nn[mrow, 0] = 1.0
    A_nn[mrow, izp:izp + nP] = bp
    A_nn[mrow, izn:izn + n_nonneg] = bn
    A_nn[mrow, iu:iu + n_zero] = bz
    A_nn[mrow, iv:iv + n_zero] = -bz
    A_nn = A_nn.tocsc()
    # assemble in CLARABEL order psd, zero, nonneg (row_layout default of clarabel_solve)
    Rpsd = sp.vstack(rows, format="csc") if rows else sp.csc_matrix((0, N))
    M = sp.vstack([Rpsd, Mzero, A_nn], format="csc")
    h = np.concatenate([np.array(hs), np.zeros(n), np.array([1.0]), np.zeros(nn_rows)])
    c = np.zeros(N)
    c[0] = -1.0  # minimize -t
    meta = {
        "N": N,
        "nP": nP,
        "n_zero_rows_out": n + 1,
        "n_nonneg_rows_out": nn_rows,
        "psd_dims": dims,
    }
    return M, h, c, meta


def make_case(name):
    import json as _json

    if name.startswith("toy"):
        if name == "toy_infeasible_eq_nonneg":
            A = sp.csc_matrix(np.array([[1.0], [1.0]]))
            b = np.array([1.0, 0.0])
            return A, b, [], 1, 1, "zero_nonneg_psd", {"n_vars": 1}
        if name == "toy_infeasible_psd":
            # zero eq: x = 1 ; PSD slack svec = [-x, 0, 0] (2x2)
            # rows in zero, nonneg, PSD order:
            A = sp.csc_matrix(np.array([[1.0], [1.0], [0.0], [0.0]]))
            b = np.array([1.0, 0.0, 0.0, 0.0])
            return A, b, [2], 1, 0, "zero_nonneg_psd", {"n_vars": 1}
        if name == "toy_feasible":
            A = sp.csc_matrix(np.array([[1.0], [-1.0]]))
            b = np.array([1.0, 0.0])
            return A, b, [], 1, 1, "zero_nonneg_psd", {"n_vars": 1}
        raise ValueError(name)
    # reduced m=11 model
    Ared = sp.load_npz(LEAD / "Ared.npz").tocsc()
    bord = np.load(LEAD / "bord.npy")
    meta = _json.loads((Path(L.PRIOR_W06 / "m11") / "block_metadata.json").read_text())
    dims = [int(p["nreal"]) for p in meta["psd_meta"]]
    Aineq = Ared[53:97, :]
    Apsd = Ared[97:, :]
    bineq = bord[53:97]
    bpsd = bord[97:]
    if name == "reduced_base":
        A = sp.vstack([Aineq, Apsd]).tocsc()
        b = np.concatenate([bineq, bpsd])
        return A, b, dims, 0, 44, "zero_nonneg_psd", {"n_vars": int(A.shape[1])}
    if name in ("reduced_cap", "reduced_p1bad"):
        pval = 1.0 / 49.0 if name == "reduced_cap" else 1.0
        row = sp.csc_matrix(([1.0], ([0], [0])), shape=(1, Ared.shape[1]))
        A = sp.vstack([row, Aineq, Apsd]).tocsc()
        b = np.concatenate([np.array([pval]), bineq, bpsd])
        return A, b, dims, 1, 44, "zero_nonneg_psd", {"n_vars": int(A.shape[1])}
    raise ValueError(name)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", default="toy_infeasible_eq_nonneg")
    ap.add_argument("--time-limit", type=float, default=60.0)
    ap.add_argument("--max-iter", type=int, default=100)
    ap.add_argument("--tol", type=float, default=1e-8)
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()
    tag = args.tag or args.case
    A, b, dims, n_zero, n_nonneg, layout, extra = make_case(args.case)
    M, h, c, meta = build_farkas(A, b, dims, n_zero, n_nonneg, row_layout=layout)
    print(f"[w17-farkas] case={args.case} vars={meta['N']} rows={M.shape[0]} nnz={M.nnz}", flush=True)
    rec, wvec, z = L.clarabel_solve(
        M,
        h,
        c,
        dims,
        n_zero=n_zero + 1,
        n_nonneg=n_nonneg + 2 * n_zero + 1 + 0,
        settings=None,
        verbose=True,
        time_limit=args.time_limit,
        max_iter=args.max_iter,
        tol=args.tol,
        row_layout="psd_zero_nonneg",
    )
    out = {k: v for k, v in rec.items() if not k.startswith("_") and k not in ("perm", "b_ord")}
    out.update(
        {
            "agent": "qd-p1-w17",
            "case": args.case,
            "problem": "farkas_dual_margin",
            "n_vars_primal": int(A.shape[1]),
            "n_rows_primal": int(A.shape[0]),
            "n_zero_primal": n_zero,
            "n_nonneg_primal": n_nonneg,
            "psd_dims": dims,
            "M_shape": list(M.shape),
            "M_nnz": int(M.nnz),
            "settings": {"time_limit": args.time_limit, "max_iter": args.max_iter, "tol": args.tol},
        }
    )
    if wvec is not None:
        w = np.asarray(wvec, dtype=float)
        tval = float(w[0])
        nP = meta["nP"]
        zpsd = w[1:1 + nP]
        znn = w[1 + nP:1 + nP + n_nonneg]
        u = w[1 + nP + n_nonneg:1 + nP + n_nonneg + n_zero]
        v = w[1 + nP + n_nonneg + n_zero:]
        zzero = u - v
        # reconstruct z in primal row order [zero,nonneg,PSD]
        zfull = np.concatenate([zzero, znn, zpsd])
        # evaluate Farkas conditions independently
        stat = A.T @ zfull
        bTz = float(b @ zfull)
        # cone membership of z
        min_eig = float("inf")
        off = 0
        per = {}
        for k, d in enumerate(dims):
            cnt = d * (d + 1) // 2
            Mt = L.svec_to_mat(zpsd[off:off + cnt], d)
            ev = np.linalg.eigvalsh(0.5 * (Mt + Mt.T))
            per[str(k)] = float(ev[0])
            min_eig = min(min_eig, float(ev[0]))
            off += cnt
        normval = float(
            sum(zpsd[k] for k in diag_svec_positions(dims)) + np.sum(znn) + np.sum(u) + np.sum(v)
        )
        out["solution"] = {
            "t_margin": tval,
            "bTz": bTz,
            "minus_bTz": -bTz,
            "A_stationarity_linf": float(np.max(np.abs(stat))) if stat.size else 0.0,
            "z_psd_min_eig": float(min_eig) if np.isfinite(min_eig) else 0.0,
            "z_psd_block_min_eigs": per,
            "z_nonneg_min": float(np.min(znn)) if znn.size else 0.0,
            "u_min": float(np.min(u)) if u.size else 0.0,
            "v_min": float(np.min(v)) if v.size else 0.0,
            "normalization": normval,
            "certificate_positive_margin": bool(tval > 1e-7),
            "t_plus_bTz": float(tval + bTz),
            "z_sha256": L.sha256_arr(zfull),
        }
        np.savez_compressed(L.OUT / f"farkas_{tag}_z.npz", w=w, z=zfull, t=np.array([tval]))
    (L.OUT / f"farkas_{tag}.json").write_text(json.dumps(L.json_safe(out), indent=2))
    print(
        json.dumps(
            {k: rec.get(k) for k in ("status", "iterations", "wall_time_s", "obj_val_primal", "obj_val_dual", "r_prim", "r_dual", "error")},
            indent=1,
        ),
        flush=True,
    )
    if "solution" in out:
        print("FARKAS", json.dumps(out["solution"], indent=1), flush=True)


if __name__ == "__main__":
    main()
