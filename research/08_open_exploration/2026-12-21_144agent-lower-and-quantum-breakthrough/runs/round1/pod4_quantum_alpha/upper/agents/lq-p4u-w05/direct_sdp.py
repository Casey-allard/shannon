#!/usr/bin/env python3
"""Direct CLARABEL SDP layer (no CVXPY canonicalisation) for block-structured SDPs.

Standard conic form used by CLARABEL:
    min   q^T x
    s.t.  A x + s = b,   s in K = Zero x Nonnegative x PSD^n1 x ... x PSD^nK.

Every PSD block is a real symmetric affine matrix
    M_k(x) = C_k + sum_i x_i B_{k,i}  >= 0,
stored in ``SDPData.blocks``.  Complex Hermitian blocks are converted with the
standard realification H -> [[Re H, -Im H], [Im H, Re H]].

CLARABEL's PSDTriangleConeT(n) uses the *scaled* upper-triangular column-major
vectorisation: diagonal entries unchanged, off-diagonal entries multiplied by
sqrt(2).  This was verified directly against CLARABEL 0.11.1 (see the script
``selftest`` below).
"""
from __future__ import annotations

import time
import warnings
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp

try:
    import clarabel
except Exception as exc:  # pragma: no cover
    clarabel = None
    _CLARABEL_IMPORT_ERROR = exc


# ---------------------------------------------------------------------------
# svec helpers
# ---------------------------------------------------------------------------
def tri_indices(b: int):
    """Return list of (i,j,w) for upper-triangle column-major svec of size b."""
    out = []
    for j in range(b):
        for i in range(j + 1):
            out.append((i, j, 1.0 if i == j else np.sqrt(2.0)))
    return out


def svec(M: np.ndarray) -> np.ndarray:
    """Scaled upper-triangular column-major vectorisation of symmetric M."""
    b = M.shape[0]
    out = np.empty(b * (b + 1) // 2, dtype=float)
    p = 0
    for j in range(b):
        for i in range(j + 1):
            out[p] = M[i, j] * (1.0 if i == j else np.sqrt(2.0))
            p += 1
    return out


def smat(v: np.ndarray, b: int) -> np.ndarray:
    """Inverse of svec: rebuild symmetric b x b matrix from scaled svec."""
    M = np.zeros((b, b), dtype=float)
    p = 0
    for j in range(b):
        for i in range(j + 1):
            val = v[p] / (1.0 if i == j else np.sqrt(2.0))
            M[i, j] = val
            M[j, i] = val
            p += 1
    return M


def svec_matrix(b: int) -> np.ndarray:
    """Matrix S (nb x b^2) mapping vec(M) to svec(M) for symmetric M."""
    nb = b * (b + 1) // 2
    S = np.zeros((nb, b * b))
    for p, (i, j, w) in enumerate(tri_indices(b)):
        S[p, i * b + j] = w
    return S


# ---------------------------------------------------------------------------
# SDP data container (real symmetric blocks + linear constraints)
# ---------------------------------------------------------------------------
@dataclass
class Block:
    name: str
    coef: np.ndarray  # (b, b, n) real, symmetric in (i,j)
    const: np.ndarray  # (b, b) real symmetric
    kind: str = "psd"

    @property
    def size(self) -> int:
        return int(self.const.shape[0])


@dataclass
class SvecBlock:
    """PSD block supplied directly in CLARABEL svec coordinates.

    d          : realized real symmetric block size
    const_svec : (nb,) scaled upper-triangle vector of the constant block
    coef_svec  : scipy sparse (nb, n) matrix; block(x) = smat(const + coef@x, d)
    """

    name: str
    d: int
    const_svec: np.ndarray
    coef_svec: object
    kind: str = "psd"

    @property
    def size(self) -> int:
        return int(self.d)


@dataclass
class SDPData:
    n: int
    blocks: list
    eq_rows: np.ndarray  # (me, n)
    eq_rhs: np.ndarray  # (me,)
    ineq_rows: np.ndarray  # (mi, n)
    ineq_rhs: np.ndarray  # (mi,)
    p_idx: int
    q_max_p: np.ndarray  # (n,) objective for max p  (min -p)
    meta: dict = field(default_factory=dict)
    eq_names: list = field(default_factory=list)
    ineq_names: list = field(default_factory=list)

    def copy(self):
        import copy as _copy

        return _copy.deepcopy(self)

    def eval_block(self, k: int, x: np.ndarray) -> np.ndarray:
        blk = self.blocks[k]
        if isinstance(blk, SvecBlock):
            v = blk.const_svec + blk.coef_svec @ x
            return smat(np.asarray(v, dtype=float), blk.d)
        M = blk.const + np.tensordot(blk.coef, x, axes=([2], [0]))
        return 0.5 * (M + M.T)

    def eval_scalars(self, x: np.ndarray):
        """Return (max|E x - rhs|, max inequality violation)."""
        eqv = (
            float(np.max(np.abs(self.eq_rows @ x - self.eq_rhs)))
            if self.eq_rows.size
            else 0.0
        )
        ineqv = (
            float(np.max(self.ineq_rows @ x - self.ineq_rhs))
            if self.ineq_rows.size
            else 0.0
        )
        return eqv, ineqv


def realify_block(name: str, coef_c: np.ndarray, const_c: np.ndarray, kind: str = "psd"):
    """Convert a complex Hermitian block to a real symmetric block (double size)."""
    b = const_c.shape[0]
    n = coef_c.shape[2]
    coef_r = np.empty((2 * b, 2 * b, n), dtype=float)
    const_r = np.empty((2 * b, 2 * b), dtype=float)
    const_r[:b, :b] = const_c.real
    const_r[:b, b:] = -const_c.imag
    const_r[b:, :b] = const_c.imag
    const_r[b:, b:] = const_c.real
    for i in range(n):
        C = coef_c[:, :, i]
        coef_r[:b, :b, i] = C.real
        coef_r[:b, b:, i] = -C.imag
        coef_r[b:, :b, i] = C.imag
        coef_r[b:, b:, i] = C.real
    return Block(name=name, coef=coef_r, const=const_r, kind=kind)


# ---------------------------------------------------------------------------
# Conic assembly with optional scaling
# ---------------------------------------------------------------------------
@dataclass
class ConicProblem:
    A: sp.csc_matrix
    b: np.ndarray
    q: np.ndarray
    cones: list
    meta: dict
    n_orig: int
    n_total: int
    row_offsets: dict


def _tri_cols(b: int):
    """Return (i,j,w) arrays for fast vectorised svec over coefficient stacks."""
    idx = tri_indices(b)
    ii = np.array([t[0] for t in idx])
    jj = np.array([t[1] for t in idx])
    ww = np.array([t[2] for t in idx])
    return ii, jj, ww


def build_conic(
    data: SDPData,
    *,
    var_scale: np.ndarray | None = None,
    block_scale: np.ndarray | None = None,
    block_congruence: list | None = None,
    eq_row_scale: np.ndarray | None = None,
    ineq_row_scale: np.ndarray | None = None,
    phase1: bool = False,
    phase1_block_coeff: np.ndarray | None = None,
    phase1_t_scale: float = 1.0,
    p_fixed: float | None = None,
    objective: str = "max_p",  # 'max_p' | 'feas' | 'phase1'
) -> ConicProblem:
    """Assemble the conic data for CLARABEL.

    Scaling: x = var_scale * y  (y are solver variables).
    Block scaling: M_k -> w_k * L_k M_k L_k^T with L_k = diag(cong_k).
    phase1: add variable t >= 0 (t = phase1_t_scale * tau) relaxing PSD blocks
    by + t * alpha_k I and inequalities by -t; equality rows are kept hard.
    """
    n = data.n
    if var_scale is None:
        var_scale = np.ones(n)
    var_scale = np.asarray(var_scale, dtype=float)
    K = len(data.blocks)
    if block_scale is None:
        block_scale = np.ones(K)
    block_scale = np.asarray(block_scale, dtype=float)
    if block_congruence is None:
        block_congruence = [None] * K
    if phase1_block_coeff is None:
        phase1_block_coeff = np.ones(K)
    phase1_block_coeff = np.asarray(phase1_block_coeff, dtype=float)
    ntot = n + (1 if phase1 else 0)
    extra = n  # index of tau (phase1) in scaled coordinates

    rows = []
    bparts = []
    cones = []
    row_offsets = {"eq": [], "ineq": [], "psd": []}

    # --- equality rows (ZeroCone) ------------------------------------
    eq_rows = np.asarray(data.eq_rows, dtype=float).reshape(-1, n)
    eq_rhs = np.asarray(data.eq_rhs, dtype=float).reshape(-1)
    if p_fixed is not None:
        row = np.zeros(n)
        row[data.p_idx] = 1.0
        eq_rows = np.vstack([eq_rows, row[None, :]])
        eq_rhs = np.concatenate([eq_rhs, [float(p_fixed)]])
    if eq_row_scale is not None:
        eq_row_scale = np.asarray(eq_row_scale, dtype=float)
        eq_rows = eq_rows * eq_row_scale[:, None]
        eq_rhs = eq_rhs * eq_row_scale
    me = eq_rows.shape[0]
    if me:
        # sparse assembly (avoid dense 6000 x n columns)
        coo = sp.coo_matrix(eq_rows * var_scale[None, :])
        coo = coo.tocoo()
        if phase1 and coo.nnz:
            rc = np.column_stack([coo.row, coo.col, coo.data])
            Ae = sp.csr_matrix((rc[:, 2], (rc[:, 0].astype(int), rc[:, 1].astype(int))), shape=(me, ntot))
        else:
            Ae = sp.csr_matrix((coo.data, (coo.row, coo.col)), shape=(me, ntot))
        rows.append(Ae)
        bparts.append(eq_rhs)
        cones.append(clarabel.ZeroConeT(me))
    row_offsets["eq"] = [0, me]

    # --- scalar inequalities (NonnegativeCone) -----------------------
    ineq_rows = np.asarray(data.ineq_rows, dtype=float).reshape(-1, n)
    ineq_rhs = np.asarray(data.ineq_rhs, dtype=float).reshape(-1)
    if ineq_row_scale is not None:
        ineq_row_scale = np.asarray(ineq_row_scale, dtype=float)
        ineq_rows = ineq_rows * ineq_row_scale[:, None]
        ineq_rhs = ineq_rhs * ineq_row_scale
    mi = ineq_rows.shape[0]
    if phase1:
        mi_total = mi + 1  # t >= 0 row
    else:
        mi_total = mi
    if mi_total:
        rows_i, cols_i, data_i = [], [], []
        gr, gc = np.nonzero(ineq_rows)
        rows_i.append(gr.astype(int))
        cols_i.append(gc.astype(int))
        data_i.append(ineq_rows[gr, gc] * var_scale[gc])
        if phase1:
            rows_i.append(np.concatenate([np.arange(mi), [mi]]).astype(int))
            cols_i.append(np.full(mi + 1, extra, dtype=int))
            data_i.append(np.full(mi + 1, -phase1_t_scale))
        Ai = sp.csr_matrix(
            (np.concatenate(data_i), (np.concatenate(rows_i), np.concatenate(cols_i))),
            shape=(mi_total, ntot),
        )
        rows.append(Ai)
        bi = np.zeros(mi_total)
        bi[:mi] = ineq_rhs
        bparts.append(bi)
        cones.append(clarabel.NonnegativeConeT(mi_total))
    row_offsets["ineq"] = [me, me + mi_total]

    # --- PSD blocks (sparse assembly) ---------------------------------
    for k, blk in enumerate(data.blocks):
        w = float(block_scale[k])
        if isinstance(blk, SvecBlock):
            bsz = blk.d
            ii, jj, ww = _tri_cols(bsz)
            nb = len(ii)
            cong = block_congruence[k]
            if cong is not None:
                cong = np.asarray(cong, dtype=float)
                mult = cong[ii] * cong[jj]
            else:
                mult = np.ones(nb)
            b_k = blk.const_svec * (w * mult)
            Ablk0 = sp.diags(w * mult) @ sp.csr_matrix(blk.coef_svec)
            Ablk = sp.hstack(
                [Ablk0 @ sp.diags(var_scale), sp.csr_matrix((nb, 1 if phase1 else 0))],
                format="csr",
            )
            if phase1:
                diag_positions = np.nonzero(ii == jj)[0]
                add = sp.csr_matrix(
                    (
                        np.full(diag_positions.size, -phase1_block_coeff[k] * phase1_t_scale),
                        (diag_positions, np.full(diag_positions.size, extra)),
                    ),
                    shape=(nb, ntot),
                )
                Ablk = (Ablk + add).tocsr()
            rows.append(Ablk)
            bparts.append(b_k)
            cones.append(clarabel.PSDTriangleConeT(bsz))
            row_offsets["psd"].append([int(sum(len(x) for x in bparts[:-1])), nb])
            continue
        bsz = blk.size
        ii, jj, ww = _tri_cols(bsz)
        nb = len(ii)
        cong = block_congruence[k]
        if cong is not None:
            cong = np.asarray(cong, dtype=float)
            mult = cong[ii] * cong[jj]
        else:
            mult = np.ones(nb)
        # scaled constant C' = w * D C D ; svec(C') entries: ww * (w*cong_i*cong_j*C_ij)
        C = blk.const
        if cong is not None:
            C = (cong[:, None] * C) * cong[None, :]
        C = C * w
        b_k = C[ii, jj] * ww
        # coefficient rows: A row = - svec(B_i * var_scale_i)
        rr, pp, dd = [], [], []
        for q in range(nb):
            i0, j0 = ii[q], jj[q]
            row_coef = blk.coef[i0, j0, :]
            nz = np.nonzero(row_coef)[0]
            if nz.size:
                rr.append(np.full(nz.size, q, dtype=int))
                pp.append(nz)
                dd.append(-row_coef[nz] * (w * mult[q] * ww[q] * var_scale[nz]))
        if phase1:
            diag_positions = np.nonzero(ii == jj)[0]
            rr.append(diag_positions.astype(int))
            pp.append(np.full(diag_positions.size, extra, dtype=int))
            dd.append(np.full(diag_positions.size, -phase1_block_coeff[k] * phase1_t_scale))
        if rr:
            Ablk = sp.csr_matrix(
                (np.concatenate(dd), (np.concatenate(rr), np.concatenate(pp))),
                shape=(nb, ntot),
            )
        else:
            Ablk = sp.csr_matrix((nb, ntot))
        rows.append(Ablk)
        bparts.append(b_k)
        cones.append(clarabel.PSDTriangleConeT(bsz))
        row_offsets["psd"].append([sum(len(x) for x in bparts[:-1]), nb])

    A = sp.vstack(rows, format="csc")
    b = np.concatenate(bparts) if bparts else np.zeros(0)
    q = np.zeros(ntot)
    if objective == "max_p":
        q[:n] = data.q_max_p * var_scale
    elif objective == "phase1":
        q[extra] = phase1_t_scale
    elif objective == "feas":
        pass
    else:
        raise ValueError(objective)
    return ConicProblem(
        A=A,
        b=b,
        q=q,
        cones=cones,
        meta={
            "var_scale": var_scale,
            "block_scale": block_scale,
            "phase1": phase1,
            "phase1_t_scale": phase1_t_scale,
            "p_fixed": p_fixed,
            "objective": objective,
            "n_orig": n,
            "extra": extra if phase1 else None,
        },
        n_orig=n,
        n_total=ntot,
        row_offsets=row_offsets,
    )


# ---------------------------------------------------------------------------
# Solve + receipt
# ---------------------------------------------------------------------------
def settings_dict(**kw):
    """Return a CLARABEL settings object with selected overrides."""
    if clarabel is None:  # pragma: no cover
        raise RuntimeError("clarabel not available") from _CLARABEL_IMPORT_ERROR
    s = clarabel.DefaultSettings()
    s.verbose = False
    for k, v in kw.items():
        if not hasattr(s, k):
            raise KeyError(f"unknown CLARABEL setting {k}")
        setattr(s, k, v)
    return s


def solve_conic(prob: ConicProblem, settings):
    if clarabel is None:  # pragma: no cover
        raise RuntimeError("clarabel not available") from _CLARABEL_IMPORT_ERROR
    P = sp.csc_matrix((prob.n_total, prob.n_total))
    t0 = time.perf_counter()
    err = None
    sol = None
    try:
        solver = clarabel.DefaultSolver(P, prob.q, prob.A, prob.b, prob.cones, settings)
        sol = solver.solve()
    except Exception as exc:  # noqa: BLE001
        err = f"{type(exc).__name__}: {exc}"
    elapsed = time.perf_counter() - t0
    return sol, err, elapsed


def _eigmin(M: np.ndarray) -> float:
    if M.size == 0:
        return float("inf")
    M = 0.5 * (M + M.T)
    try:
        return float(np.linalg.eigvalsh(M)[0])
    except np.linalg.LinAlgError:
        return float("nan")


def _eigmax(M: np.ndarray) -> float:
    if M.size == 0:
        return 0.0
    M = 0.5 * (M + M.T)
    try:
        return float(np.linalg.eigvalsh(M)[-1])
    except np.linalg.LinAlgError:
        return float("nan")


def receipt(data: SDPData, prob: ConicProblem, sol, err, elapsed, status_override=None):
    """Evaluate primal/dual residuals and all certificate quantities."""
    n = data.n
    out = {
        "solver": "CLARABEL",
        "exception": err,
        "wall_time_s": float(elapsed),
        "objective": prob.meta["objective"],
        "phase1": bool(prob.meta.get("phase1", False)),
    }
    if sol is None:
        out["status"] = "EXCEPTION"
        out["solver_message"] = err
        return out
    out["status"] = status_override if status_override is not None else str(sol.status)
    out["raw_status"] = str(sol.status)
    out["iterations"] = int(getattr(sol, "iterations", -1))
    out["solve_time_s"] = float(getattr(sol, "solve_time", float("nan")))
    xall = np.asarray(sol.x, dtype=float)
    sall = np.asarray(sol.s, dtype=float)
    zall = np.asarray(sol.z, dtype=float)
    y = xall[:n]
    x = y * prob.meta["var_scale"]
    out["x"] = x
    out["y"] = y
    out["s"] = sall
    out["z"] = zall
    out["raw_obj_primal"] = float(getattr(sol, "obj_val", float("nan")))
    out["raw_obj_dual"] = float(getattr(sol, "obj_val_dual", float("nan")))
    out["r_prim_clarabel"] = float(getattr(sol, "r_prim", float("nan")))
    out["r_dual_clarabel"] = float(getattr(sol, "r_dual", float("nan")))
    # ---- primal residuals on original data ----
    eqv, ineqv = data.eval_scalars(x)
    out["primal"] = {
        "max_abs_eq_residual": eqv,
        "max_ineq_violation": max(0.0, ineqv),
        "p": float(x[data.p_idx]),
        "max_abs_x": float(np.max(np.abs(x))),
        "l2_x": float(np.linalg.norm(x)),
    }
    if prob.meta.get("p_fixed") is not None:
        out["primal"]["p_fixed_residual"] = float(abs(x[data.p_idx] - float(prob.meta["p_fixed"])))
    if prob.meta.get("phase1"):
        ts = float(prob.meta["phase1_t_scale"])
        t = float(xall[n] * ts)
        out["primal"]["phase1_t"] = t
    blk_eigs = []
    for k, blk in enumerate(data.blocks):
        M = data.eval_block(k, x)
        ev0 = _eigmin(M)
        ev1 = _eigmax(M)
        blk_eigs.append(
            {
                "name": blk.name,
                "size": blk.size,
                "min_eig": ev0,
                "max_eig": ev1,
                "norm_max_abs": float(np.max(np.abs(M))),
                "rel_min_eig": ev0 / max(1.0, abs(ev1)),
            }
        )
    out["primal"]["blocks"] = blk_eigs
    out["primal"]["min_block_eig"] = float(min((b["min_eig"] for b in blk_eigs), default=float("inf")))
    out["primal"]["min_rel_block_eig"] = float(min((b["rel_min_eig"] for b in blk_eigs), default=float("inf")))
    # ---- dual residuals / certificate ----
    # row slices
    z = zall
    me = data.eq_rows.shape[0] + (1 if prob.meta.get("p_fixed") is not None else 0)
    mi = data.ineq_rows.shape[0] + (1 if prob.meta.get("phase1") else 0)
    z_eq = z[:me]
    z_ineq = z[me : me + mi]
    pos = me + mi
    dual_blocks = []
    for k, blk in enumerate(data.blocks):
        nb = blk.size * (blk.size + 1) // 2
        zk = z[pos : pos + nb]
        Zk = smat(zk, blk.size)
        scale = float(np.max(np.abs(Zk))) if Zk.size else 0.0
        ev0 = _eigmin(Zk)
        dual_blocks.append(
            {
                "name": blk.name,
                "size": blk.size,
                "min_eig": ev0,
                "max_eig": _eigmax(Zk),
                "norm_max_abs": scale,
                "rel_min_eig": ev0 / max(1e-300, scale),
                "svec_norm": float(np.linalg.norm(zk)),
            }
        )
        pos += nb
    out["dual"] = {
        "blocks": dual_blocks,
        "min_dual_block_eig": float(min((b["min_eig"] for b in dual_blocks), default=float("inf"))),
        "min_dual_rel_eig": float(min((b["rel_min_eig"] for b in dual_blocks), default=float("inf"))),
        "min_z_ineq": float(np.min(z_ineq)) if z_ineq.size else float("inf"),
        "z_eq_l2": float(np.linalg.norm(z_eq)),
        "z_ineq_l2": float(np.linalg.norm(z_ineq)),
        "z_l2": float(np.linalg.norm(z)),
    }
    # dual stationarity residual  ||A^T z + q||
    stat = prob.A.T @ z + prob.q
    out["dual"]["stationarity_inf"] = float(np.max(np.abs(stat))) if stat.size else 0.0
    out["dual"]["stationarity_l2"] = float(np.linalg.norm(stat))
    out["dual"]["stationarity_x_inf"] = float(np.max(np.abs(stat[:n]))) if n else 0.0
    if prob.meta.get("phase1"):
        out["dual"]["stationarity_t"] = float(stat[n])
    out["dual"]["b_dot_z"] = float(prob.b @ z)
    out["dual"]["obj_dual"] = float(-prob.b @ z)
    # normalized dual margin for infeasibility certificate: -b^T z / ||z||
    zn = float(np.linalg.norm(z))
    out["dual"]["farkas_margin_b_dot_z_over_norm"] = float(-(prob.b @ z) / zn) if zn > 0 else 0.0
    out["dual"]["farkas_b_dot_z_over_l2"] = float(-(prob.b @ z) / zn) if zn > 0 else 0.0
    return out


def solve(
    data: SDPData,
    *,
    settings=None,
    var_scale=None,
    block_scale=None,
    block_congruence=None,
    eq_row_scale=None,
    ineq_row_scale=None,
    phase1=False,
    phase1_block_coeff=None,
    phase1_t_scale=1.0,
    p_fixed=None,
    objective="max_p",
):
    prob = build_conic(
        data,
        var_scale=var_scale,
        block_scale=block_scale,
        block_congruence=block_congruence,
        eq_row_scale=eq_row_scale,
        ineq_row_scale=ineq_row_scale,
        phase1=phase1,
        phase1_block_coeff=phase1_block_coeff,
        phase1_t_scale=phase1_t_scale,
        p_fixed=p_fixed,
        objective=objective,
    )
    if settings is None:
        settings = settings_dict()
    sol, err, elapsed = solve_conic(prob, settings)
    rec = receipt(data, prob, sol, err, elapsed)
    rec["conic"] = {
        "n_total": prob.n_total,
        "rows": int(prob.A.shape[0]),
        "nnz": int(prob.A.nnz),
        "block_sizes": [b.size for b in data.blocks],
        "object_scale": float(np.max(np.abs(prob.q))) if prob.q.size else 0.0,
        "A_max_abs": float(np.max(np.abs(prob.A.data))) if prob.A.nnz else 0.0,
        "b_max_abs": float(np.max(np.abs(prob.b))) if prob.b.size else 0.0,
    }
    return rec


# ---------------------------------------------------------------------------
# Scaling factories
# ---------------------------------------------------------------------------
def column_norm_scale(data: SDPData, include_rows: bool = True) -> np.ndarray:
    """1 / sqrt(sum_k ||B_{k,i}||_F^2 (+ equality/ineq row squares))."""
    n = data.n
    sq = np.zeros(n)
    for blk in data.blocks:
        if isinstance(blk, SvecBlock):
            C = blk.coef_svec
            sq += np.asarray(C.multiply(C).sum(axis=0)).ravel()
        else:
            sq += np.sum(blk.coef ** 2, axis=(0, 1))
    if include_rows:
        if data.eq_rows.size:
            sq += np.sum(data.eq_rows ** 2, axis=0)
        if data.ineq_rows.size:
            sq += np.sum(data.ineq_rows ** 2, axis=0)
    norms = np.sqrt(sq)
    out = np.ones(n)
    mask = norms > 0
    out[mask] = 1.0 / norms[mask]
    return out


def column_max_scale(data: SDPData, include_rows: bool = True) -> np.ndarray:
    """1 / max_abs coefficient in column i."""
    n = data.n
    mx = np.zeros(n)
    for blk in data.blocks:
        if isinstance(blk, SvecBlock):
            C = abs(blk.coef_svec)
            cm = np.asarray(C.max(axis=0)).ravel()
            mx = np.maximum(mx, cm)
        else:
            mx = np.maximum(mx, np.max(np.abs(blk.coef), axis=(0, 1)))
    if include_rows:
        if data.eq_rows.size:
            mx = np.maximum(mx, np.max(np.abs(data.eq_rows), axis=0))
        if data.ineq_rows.size:
            mx = np.maximum(mx, np.max(np.abs(data.ineq_rows), axis=0))
    out = np.ones(n)
    mask = mx > 0
    out[mask] = 1.0 / mx[mask]
    return out


def block_scale_frobenius(data: SDPData) -> np.ndarray:
    """Per-block scalar weight 1/max(||C_k||, max_i||B_{k,i}||, tiny)."""
    out = np.ones(len(data.blocks))
    for k, blk in enumerate(data.blocks):
        if isinstance(blk, SvecBlock):
            m = max(
                float(np.max(np.abs(blk.const_svec))) if blk.const_svec.size else 0.0,
                float(np.max(np.abs(blk.coef_svec.data))) if blk.coef_svec.nnz else 0.0,
            )
        else:
            m = max(
                float(np.max(np.abs(blk.const))) if blk.const.size else 0.0,
                float(np.max(np.abs(blk.coef))) if blk.coef.size else 0.0,
            )
        if m > 0:
            out[k] = 1.0 / m
    return out


def row_scale_equalities(data: SDPData) -> np.ndarray:
    out = np.ones(data.eq_rows.shape[0])
    if data.eq_rows.size:
        norms = np.linalg.norm(data.eq_rows, axis=1)
        mask = norms > 0
        out[mask] = 1.0 / norms[mask]
    return out


def row_scale_inequalities(data: SDPData) -> np.ndarray:
    out = np.ones(data.ineq_rows.shape[0])
    if data.ineq_rows.size:
        norms = np.linalg.norm(data.ineq_rows, axis=1)
        mask = norms > 0
        out[mask] = 1.0 / norms[mask]
    return out


def congruence_from_point(data: SDPData, x_ref: np.ndarray, kind: str = "diag"):
    """Diagonal congruence scaling D M D with D_ii = 1/sqrt(max(diag, eps))."""
    out = []
    for k, blk in enumerate(data.blocks):
        M = data.eval_block(k, x_ref)
        d = np.diag(M).copy()
        # use a floor relative to the block scale
        floor = max(1e-12, float(np.max(np.abs(M))) * 1e-10)
        d = np.maximum(d, floor)
        out.append(1.0 / np.sqrt(d))
    return out


def dual_congruence_from_z(data: SDPData, z: np.ndarray, me_total: int, mi_total: int):
    """Diagonal congruence from a dual PSD block Z (D = Z_ii^{1/2})."""
    pos = me_total + mi_total
    out = []
    for k, blk in enumerate(data.blocks):
        b = blk.size
        nb = b * (b + 1) // 2
        zk = z[pos : pos + nb]
        Zk = smat(zk, b)
        d = np.diag(Zk).copy()
        floor = max(1e-30, float(np.max(np.abs(Zk))) * 1e-12)
        d = np.maximum(d, floor)
        out.append(1.0 / np.sqrt(d))
        pos += nb
    return out


# ---------------------------------------------------------------------------
# Small self-test (run with ``python direct_sdp.py``)
# ---------------------------------------------------------------------------
def selftest():
    """Validate conic conversion and dual conventions on a tiny rational SDP."""
    # max x  s.t.  [[2, x],[x, 2]] >= 0, x >= 0, x <= 1.9
    # optimum x = 1.9 (second constraint), PSD not binding
    n = 1
    # M(x)=[[2,x],[x,2]] = C + x B; in raw entries
    coef = np.zeros((2, 2, 1))
    coef[0, 1, 0] = 1.0
    coef[1, 0, 0] = 1.0
    const = np.array([[2.0, 0.0], [0.0, 2.0]])
    data = SDPData(
        n=1,
        blocks=[Block("M", coef, const)],
        eq_rows=np.zeros((0, 1)),
        eq_rhs=np.zeros(0),
        ineq_rows=np.array([[1.0], [-1.0]]),
        ineq_rhs=np.array([1.9, 0.0]),
        p_idx=0,
        q_max_p=np.array([-1.0]),
    )
    s = settings_dict(tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    r = solve(data, settings=s, objective="max_p")
    print("selftest status:", r["status"])
    print("x:", r["x"], "expected 1.9")
    print("min block eig:", r["primal"]["min_block_eig"])
    print("dual min eig:", r["dual"]["min_dual_block_eig"])
    print("stationarity:", r["dual"]["stationarity_inf"])
    print("b^T z (upper bound on p):", r["dual"]["b_dot_z"], "obj_dual:", r["dual"]["obj_dual"])
    # second: infeasible SDP  [[x,1],[1,-1]] >= 0? x >= 2 and x <= 0 etc.
    # M(x)=[[-x-1?]] simpler: x >= 0 and -x >= 1
    data2 = SDPData(
        n=1,
        blocks=[Block("M", coef, const)],
        eq_rows=np.zeros((0, 1)),
        eq_rhs=np.zeros(0),
        ineq_rows=np.array([[1.0], [-1.0]]),
        ineq_rhs=np.array([-1.0, 0.0]),  # x <= -1 and x >= 0
        p_idx=0,
        q_max_p=np.array([-1.0]),
    )
    r2 = solve(data2, settings=s, objective="feas")
    print("infeasible status:", r2["status"], "b.z:", r2["dual"]["b_dot_z"], "margin:", r2["dual"]["farkas_margin_b_dot_z_over_norm"])
    # phase I
    r3 = solve(data2, settings=s, phase1=True, objective="phase1")
    print("phase1 status:", r3["status"], "t:", r3["primal"].get("phase1_t"), "min_eig:", r3["primal"]["min_block_eig"], "b.z:", r3["dual"]["b_dot_z"])


if __name__ == "__main__":
    selftest()
