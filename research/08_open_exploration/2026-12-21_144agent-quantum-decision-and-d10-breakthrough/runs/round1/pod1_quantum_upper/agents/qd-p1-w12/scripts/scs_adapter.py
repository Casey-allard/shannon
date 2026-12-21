#!/usr/bin/env python3
"""SCS adapter for the degree-3/degree-4 SDPData objects used in this campaign.

Conventions (verified by explicit 3x3 tests in outputs/svec_convention_check.json):
  * SCS 3.4 's' cone entry is the MATRIX SIZE d (svec length d(d+1)/2).
  * SCS expects ROW-major upper-triangular svec with sqrt(2) off-diagonal scaling:
        v[p] = M[i,j] * (1 if i==j else sqrt(2)),  i outer, j inner (i<=j).
  * w02/direct_sdp SvecBlock stores COLUMN-major upper-triangular svec
    (j outer, i inner) matching CLARABEL PSDTriangleConeT.
  * SDPData Block stores dense real symmetric coef (b,b,n), const (b,b).

Only reads SDPData; writes nothing.  CPU only.
"""
from __future__ import annotations

import time
import numpy as np
import scipy.sparse as sp
import scs

try:
    from direct_sdp import SvecBlock
except Exception:  # pragma: no cover
    SvecBlock = ()  # type: ignore


def rowmajor_indices(d: int):
    """List (i,j,w) in ROW-major upper-triangle order (i outer, j inner)."""
    out = []
    for i in range(d):
        for j in range(i, d):
            out.append((i, j, 1.0 if i == j else np.sqrt(2.0)))
    return out


def rowmajor_to_colmajor_perm(d: int):
    """perm[p_row] = p_col such that v_row[p_row] = v_col[p_col] for same M."""
    col_pos = {}
    p = 0
    for j in range(d):
        for i in range(j + 1):
            col_pos[(i, j)] = p
            p += 1
    perm = np.empty(d * (d + 1) // 2, dtype=np.int64)
    for q, (i, j, _w) in enumerate(rowmajor_indices(d)):
        perm[q] = col_pos[(i, j)]
    return perm


def _block_to_scs_rows(blk, n: int):
    """Return (A_rows (nb,n) sparse csc for SCS, bvec (nb,), d) with
    SCS row-major svec, s = bvec - A_rows x = svec_rowmajor(block(x))."""
    if SvecBlock and isinstance(blk, SvecBlock):
        d = int(blk.d)
        nb = d * (d + 1) // 2
        perm = rowmajor_to_colmajor_perm(d)
        # block(x) svec_col = const_col + coef_col @ x
        coef_row = sp.csc_matrix(blk.coef_svec)[perm, :]
        const_row = np.asarray(blk.const_svec, dtype=float)[perm]
        return (-coef_row).tocsc(), const_row, d
    # dense Block
    M0 = np.asarray(blk.const, dtype=float)
    C = np.asarray(blk.coef, dtype=float)
    d = M0.shape[0]
    idx = rowmajor_indices(d)
    nb = len(idx)
    ii = np.array([t[0] for t in idx], dtype=np.int64)
    jj = np.array([t[1] for t in idx], dtype=np.int64)
    ww = np.array([t[2] for t in idx], dtype=float)
    bvec = M0[ii, jj] * ww
    # Rows: - svec(coef) x
    coeff_rows = np.empty((nb, n), dtype=float)
    for q in range(nb):
        coeff_rows[q, :] = C[ii[q], jj[q], :] * ww[q]
    return sp.csc_matrix(-coeff_rows), bvec, d


def sdpdata_to_scs(data, *, p_fixed=None, objective: str = "max_p",
                   extra_eq_rows=None, extra_eq_rhs=None):
    """Convert SDPData -> (scs_data dict, cone dict, meta)."""
    n = int(data.n)
    rows = []
    bparts = []
    zrows = 0
    lrows = 0
    sdims = []

    eq = np.asarray(data.eq_rows, dtype=float).reshape(-1, n)
    erhs = np.asarray(data.eq_rhs, dtype=float).reshape(-1)
    if p_fixed is not None:
        row = np.zeros((1, n))
        row[0, data.p_idx] = 1.0
        eq = np.vstack([eq, row])
        erhs = np.concatenate([erhs, [float(p_fixed)]])
    if extra_eq_rows is not None:
        xr = np.asarray(extra_eq_rows, dtype=float).reshape(-1, n)
        eq = np.vstack([eq, xr])
        erhs = np.concatenate([erhs, np.asarray(extra_eq_rhs, dtype=float).reshape(-1)])
    if eq.shape[0]:
        rows.append(sp.csc_matrix(eq))
        bparts.append(erhs)
        zrows += eq.shape[0]

    ineq = np.asarray(data.ineq_rows, dtype=float).reshape(-1, n)
    irhs = np.asarray(data.ineq_rhs, dtype=float).reshape(-1)
    if ineq.shape[0]:
        rows.append(sp.csc_matrix(ineq))
        bparts.append(irhs)
        lrows += ineq.shape[0]

    for blk in data.blocks:
        Ak, bk, d = _block_to_scs_rows(blk, n)
        rows.append(Ak)
        bparts.append(bk)
        sdims.append(d)

    A = sp.vstack(rows, format="csc")
    b = np.concatenate(bparts)
    c = np.zeros(n, dtype=float)
    if objective == "max_p":
        c[:] = np.asarray(data.q_max_p, dtype=float)
    elif objective == "min_p":
        c[:] = -np.asarray(data.q_max_p, dtype=float)
    elif objective == "feas":
        pass
    else:
        raise ValueError(objective)
    cone = {"z": zrows, "l": lrows, "s": sdims}
    meta = {
        "n": n, "rows": int(A.shape[0]), "nnz": int(A.nnz),
        "z": zrows, "l": lrows, "s": sdims,
        "p_idx": int(data.p_idx), "p_fixed": p_fixed, "objective": objective,
    }
    return {"A": A, "b": b, "c": c}, cone, meta


def eval_solution(data, x, meta):
    """Return a residual/eigenvalue summary for candidate primal x."""
    x = np.asarray(x, dtype=float)
    n = int(data.n)
    eq = np.asarray(data.eq_rows, dtype=float).reshape(-1, n)
    erhs = np.asarray(data.eq_rhs, dtype=float).reshape(-1)
    ineq = np.asarray(data.ineq_rows, dtype=float).reshape(-1, n)
    irhs = np.asarray(data.ineq_rhs, dtype=float).reshape(-1)
    eqv = float(np.max(np.abs(eq @ x - erhs))) if eq.size else 0.0
    inv = float(np.max(ineq @ x - irhs)) if ineq.size else 0.0
    eig_min = float("inf")
    eig_by = {}
    for k, blk in enumerate(data.blocks):
        M = data.eval_block(k, x)
        M = 0.5 * (M + M.T)
        ev = np.linalg.eigvalsh(M)
        eig_by[blk.name] = float(ev[0])
        eig_min = min(eig_min, float(ev[0]))
    return {
        "p": float(x[data.p_idx]),
        "x_linf": float(np.max(np.abs(x))) if n else 0.0,
        "x_l2": float(np.linalg.norm(x)),
        "eq_max_abs": eqv,
        "ineq_max_violation": inv,
        "min_block_eig": eig_min,
        "min_block_eig_by_block": eig_by,
        "p_fixed": meta.get("p_fixed"),
    }


def solve_scs(data, *, p_fixed=None, objective="max_p", max_iters=100000,
              eps_abs=1e-8, eps_rel=1e-8, eps_infeas=1e-9, time_limit_secs=None,
              verbose=False, extra_eq_rows=None, extra_eq_rhs=None, **kw):
    """Solve SDPData with SCS; return a JSON-serializable receipt dict."""
    prob, cone, meta = sdpdata_to_scs(
        data, p_fixed=p_fixed, objective=objective,
        extra_eq_rows=extra_eq_rows, extra_eq_rhs=extra_eq_rhs,
    )
    settings = dict(verbose=verbose, max_iters=int(max_iters),
                    eps_abs=float(eps_abs), eps_rel=float(eps_rel),
                    eps_infeas=float(eps_infeas))
    if time_limit_secs is not None:
        settings["time_limit_secs"] = float(time_limit_secs)
    settings.update(kw)
    t0 = time.perf_counter()
    err = None
    try:
        res = scs.solve(prob, cone, **settings)
    except Exception as exc:  # noqa: BLE001
        res = None
        err = f"{type(exc).__name__}: {exc}"
    elapsed = time.perf_counter() - t0
    rec = {
        "solver": "SCS", "scs_version": getattr(scs, "__version__", "?"),
        "objective": objective, "p_fixed": p_fixed,
        "settings": {k: v for k, v in settings.items()},
        "meta": meta, "elapsed_s": elapsed, "error": err,
    }
    if res is None:
        rec["status"] = "exception"
        return rec
    info = res.get("info", {})
    rec["status"] = str(info.get("status", "?"))
    rec["info"] = {k: (float(v) if isinstance(v, (int, float, np.floating, np.integer)) else v)
                   for k, v in info.items()}
    x = res.get("x")
    if x is not None:
        x = np.asarray(x, dtype=float)
        rec["primal"] = eval_solution(data, x, meta)
        rec["x_linf"] = float(np.max(np.abs(x)))
    y = res.get("y")
    if y is not None:
        y = np.asarray(y, dtype=float)
        A = prob["A"]
        stat = A.T @ y + prob["c"]
        rec["dual"] = {
            "stationarity_linf": float(np.max(np.abs(stat))) if stat.size else 0.0,
            "y_linf": float(np.max(np.abs(y))) if y.size else 0.0,
            "bTy": float(prob["b"] @ y),
            "minus_bTy": float(-(prob["b"] @ y)),
        }
    s = res.get("s")
    if s is not None:
        rec["primal"]["s_linf"] = float(np.max(np.abs(np.asarray(s, dtype=float))))
    return rec
