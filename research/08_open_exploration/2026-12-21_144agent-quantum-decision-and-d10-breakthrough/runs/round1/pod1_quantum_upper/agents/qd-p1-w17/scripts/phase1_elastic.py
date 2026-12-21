#!/usr/bin/env python3
"""qd-p1-w17: CLARABEL direct-API elastic / phase-I feasibility solve on the
cleaned reduced m=11 K-lift model (lead's Ared/bord/qred; verified in
verify_reduced_model.py).

Objective (independent of w07's max-p path):
    minimize  t
    s.t.      p = P0                       (zero cone; default P0 = 1/49)
              b_ineq - A_ineq x + t >= 0   (nonneg cone, 44 rows)
              b_psd  - A_psd  x + t I  >= 0 (22 PSDTriangle blocks)
              t >= 0
This is the standard elastic phase-I with a uniform eigenvalue/slack shift.
t* ~ 0 => the normalized constraint set is feasible (within solver accuracy);
t* > 0 => infeasible with an explicit margin (normalization p=P0).
All receipts recorded; no SCS used here.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w17lib as L  # noqa: E402

LEAD = L.POD1 / "qd-pod1" / "outputs"


def build_elastic(Ared, bord, dims, p0: float, n_eq=53, n_ineq=44, shift_scale: float = 1.0):
    n = Ared.shape[1]
    Aineq = Ared[n_eq:n_eq + n_ineq, :]
    Apsd = Ared[n_eq + n_ineq:, :]
    bineq = bord[n_eq:n_eq + n_ineq]
    bpsd = bord[n_eq + n_ineq:]
    # variable u = [x (n), t (1)]
    N = n + 1
    # zero cone row: p = p0  (p is reduced variable 0)
    rows0 = sp.csc_matrix(([1.0], ([0], [0])), shape=(1, N))
    h0 = np.array([float(p0)])
    # nonneg rows: Aineq x - t + s = bineq ; and t >= 0: -t + s = 0
    tcol = sp.csc_matrix((np.full(n_ineq + 1, -1.0), (np.arange(n_ineq + 1), np.full(n_ineq + 1, n))), shape=(n_ineq + 1, N))
    # pad Aineq with zero column for t
    Ax = sp.hstack([Aineq, sp.csc_matrix((n_ineq, 1))]).tocsc()
    rows1 = sp.vstack([Ax, sp.csc_matrix((1, n + 1))]).tocsc() + tcol
    h1 = np.concatenate([bineq, [0.0]])
    # PSD rows: Apsd x - t*d + s = bpsd, with d = svec(I) blockwise
    d_list = []
    for d in dims:
        cnt = d * (d + 1) // 2
        v = np.zeros(cnt)
        r = 0
        for i in range(d):
            for j in range(i, d):
                if i == j:
                    v[r] = shift_scale
                r += 1
        d_list.append(v)
    dvec = np.concatenate(d_list)
    mpsd = Apsd.shape[0]
    tcol2 = sp.csc_matrix((-dvec, (np.arange(mpsd), np.full(mpsd, n))), shape=(mpsd, N))
    rows2 = sp.hstack([Apsd, sp.csc_matrix((mpsd, 1))]).tocsc() + tcol2
    h2 = bpsd
    M = sp.vstack([rows0, rows1, rows2]).tocsc()
    h = np.concatenate([h0, h1, h2])
    c = np.zeros(N)
    c[n] = 1.0  # minimize t
    return M, h, c, n, N


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--p0", type=float, default=1.0 / 49.0)
    ap.add_argument("--time-limit", type=float, default=120.0)
    ap.add_argument("--max-iter", type=int, default=200)
    ap.add_argument("--tol", type=float, default=1e-8)
    ap.add_argument("--shift-scale", type=float, default=1.0)
    ap.add_argument("--tag", default="cap")
    ap.add_argument("--chordal", choices=["on", "off"], default="on")
    ap.add_argument("--no-save", action="store_true")
    args = ap.parse_args()

    Ared = sp.load_npz(LEAD / "Ared.npz").tocsc()
    bord = np.load(LEAD / "bord.npy")
    meta = json.loads((Path(L.PRIOR_W06 / "m11") / "block_metadata.json").read_text())
    dims = [int(p["nreal"]) for p in meta["psd_meta"]]
    M, h, c, n, N = build_elastic(Ared, bord, dims, args.p0, shift_scale=args.shift_scale)
    print(f"[w17-phase1] vars={N} rows={M.shape[0]} nnz={M.nnz} p0={args.p0} shift={args.shift_scale}", flush=True)
    settings = {}
    if args.chordal == "off":
        settings["chordal_decomposition_enable"] = False
    rec, uvec, z = L.clarabel_solve(
        M,
        h,
        c,
        dims,
        n_zero=1,
        n_nonneg=45,
        settings=settings,
        verbose=True,
        time_limit=args.time_limit,
        max_iter=args.max_iter,
        tol=args.tol,
        row_layout="zero_nonneg_psd",
    )
    rec["agent"] = "qd-p1-w17"
    rec["problem"] = "phase1_elastic"
    rec["p0"] = args.p0
    rec["shift_scale"] = args.shift_scale
    rec["tag"] = args.tag
    rec["chordal"] = args.chordal
    rec["M_shape"] = list(M.shape)
    rec["M_nnz"] = int(M.nnz)
    rec["c"] = c.tolist()
    out = {k: v for k, v in rec.items() if not k.startswith("_") and k not in ("perm", "b_ord")}
    # independent evaluation of solution: conic residual h - M u = s
    if uvec is not None:
        u = np.asarray(uvec, dtype=float)
        x = u[:n]
        tval = float(u[n])
        s = h - M @ u
        psd_end_row = 1 + 45  # zero cone 1 + nonneg 45
        off = psd_end_row
        min_eig = float("inf")
        per = {}
        for k, d in enumerate(dims):
            cnt = d * (d + 1) // 2
            Mt = L.svec_to_mat(s[off:off + cnt], d)
            ev = np.linalg.eigvalsh(0.5 * (Mt + Mt.T))
            per[str(k)] = float(ev[0])
            min_eig = min(min_eig, float(ev[0]))
            off += cnt
        # also directly evaluate original model at x
        raw = L.receipt_metrics(_reduced_model_dict(Ared, bord, dims), x=x, z=None)
        out["solution"] = {
            "t": tval,
            "p": float(x[0]),
            "p_minus_p0": float(x[0] - args.p0),
            "eq_residual": float(abs(s[0])),
            "ineq_min_slack_orig": float(np.min(s[1:1 + 44])),
            "min_psd_eig_orig_at_x": float(min_eig - tval) if False else None,
            "min_psd_eig_shifted_cone": float(min_eig),
            "orig_x_psd_min_eig": raw["primal"]["min_psd_eig"],
            "orig_x_ineq_min_slack": raw["primal"]["ineq_min_slack"],
            "orig_x_eq_max_abs": raw["primal"]["eq_max_abs"],
            "t_ge_0": bool(s[1 + 44] >= -1e-12),
            "x_l2": float(np.linalg.norm(x)),
            "x_sha256": L.sha256_arr(x),
            "u_sha256": L.sha256_arr(u),
        }
        if not args.no_save:
            np.savez_compressed(L.OUT / f"phase1_{args.tag}_u.npz", u=u, x=x, t=np.array([tval]))
    if z is not None:
        zorig = rec.get("_z_orig")
        if zorig is not None:
            out["z_sha256"] = L.sha256_arr(zorig)
            out["dual_bTz"] = float(h @ zorig)  # careful: z orig corresponds to M rows already (M rows are ordered by our cones)
    (L.OUT / f"phase1_{args.tag}.json").write_text(json.dumps(L.json_safe(out), indent=2))
    print(
        json.dumps(
            {k: rec.get(k) for k in ("status", "iterations", "wall_time_s", "obj_val_primal", "obj_val_dual", "r_prim", "r_dual", "error")},
            indent=1,
        ),
        flush=True,
    )
    if "solution" in out:
        print("SOLUTION", json.dumps(out["solution"], indent=1), flush=True)


def _reduced_model_dict(Ared, bord, dims):
    # reduced model: rows [53 zero(eq, identically 0), 44 nonneg, PSD...]
    psd = []
    off = 53 + 44
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        psd.append({"label": f"b{k}", "nreal": d, "row_start": off, "row_count": cnt})
        off += cnt
    return {
        "A": Ared,
        "b": bord,
        "q": np.zeros(Ared.shape[1]),
        "n_psd_rows": off,
        "n_zero": 53,
        "n_nonneg": 44,
        "psd": psd,
    }


if __name__ == "__main__":
    main()
