#!/usr/bin/env python3
"""explicit_sdp.py -- reusable explicit-form SDP + CLARABEL dual receipt machinery.

Explicit SDP (primal, MAXIMIZATION form; seat lq-p4u-w04):

    maximize    c^T x + c0
    subject to  M_j(x) = M_j0 + sum_k x_k M_jk  >= 0      (Hermitian PSD blocks, j=1..J)
                E x = e
                G x <= h

CLARABEL solves the standard conic form (MINIMIZATION):

    minimize    q^T x        (q = -c)
    subject to  A x + s = b,  s in K = ZeroCone x NonnegativeCone x PSDTriangleCones

Mapping used here:
  * equality rows:     A_row = E_row,  b = e         (s = e - Ex = 0)
  * inequality rows:   A_row = G_row,  b = h         (s = h - Gx >= 0)
  * PSD block j:       s_j = svec(M_j(x))            (upper triangle, column-major
                        order, off-diagonals multiplied by sqrt(2); this is the exact
                        ordering CLARABEL's PSDTriangleConeT expects)
      - a REAL symmetric block is passed as a b x b real symmetric PSD cone;
      - a COMPLEX Hermitian block M = X + iY is realified to the real symmetric
        2b x 2b block [[X, -Y], [Y, X]] (same spectrum, each eigenvalue twice).

Dual variables returned by CLARABEL: z = (z_eq, z_ineq, z_psd) in K* with
    A^T z = -q = c,      dual objective (min-form) = -b^T z.
Recovered dual certificate in the original coordinates:
    y   := z_eq  (free),    lam := z_ineq >= 0,
    Z_j := real symmetric PSD matrix un-svec'd from z_psd[j]
           (for a complex block also the Hermitian pull-back
            Z_H = (A+D)/2 + i (B^T - B)/2  of Z = [[A,B],[B^T,D]]).
    D(Z,y,lam) = sum_j Tr_real(Z_j M_j0) + y^T e + lam^T h
    stationarity:  c_k = (E^T y)_k + (G^T lam)_k - sum_j Tr_real(Z_j M_jk)

Weak duality (exact algebra, no solver trust needed):
    if Z_j >= 0, lam >= 0 and stationarity holds, then for every primal feasible x
        c^T x <= D(Z,y,lam).
Also gap = D - c^T x = z^T s = y^T (e - Ex) + lam^T (h - Gx) + sum_j Tr(Z_j M_j(x)).
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np
import scipy.sparse as sp

try:  # CLARABEL is required for any certificate; keep import explicit
    import clarabel
except Exception as exc:  # pragma: no cover
    clarabel = None
    _CLARABEL_IMPORT_ERROR = exc


SQRT2 = float(np.sqrt(2.0))


# ---------------------------------------------------------------------------
# svec helpers (CLARABEL PSDTriangleConeT convention: column-major upper
# triangle, off-diagonals scaled by sqrt(2))
# ---------------------------------------------------------------------------
def tri_pairs(n: int):
    """Rows of CLARABEL's triangle vector: column-major upper triangle."""
    return [(i, j) for j in range(n) for i in range(j + 1)]


def svec_from_sym(M: np.ndarray) -> np.ndarray:
    """Column-major upper-triangle vector with sqrt(2) off-diagonal scaling."""
    n = M.shape[0]
    out = np.empty(n * (n + 1) // 2, dtype=float)
    t = 0
    for j in range(n):
        for i in range(j + 1):
            out[t] = M[i, j] * (SQRT2 if i != j else 1.0)
            t += 1
    return out


def sym_from_svec(v: np.ndarray, n: int) -> np.ndarray:
    """Inverse of svec_from_sym (assumes v is the scaled triangle vector)."""
    M = np.zeros((n, n), dtype=float)
    t = 0
    for j in range(n):
        for i in range(j + 1):
            val = v[t] / (SQRT2 if i != j else 1.0)
            M[i, j] = val
            M[j, i] = val
            t += 1
    return M


def realify(M: np.ndarray) -> np.ndarray:
    """[[Re M, -Im M], [Im M, Re M]] for a complex matrix M."""
    R = np.real(M)
    I = np.imag(M)
    return np.block([[R, -I], [I, R]])


def hermitian_pullback(Z: np.ndarray, b: int) -> np.ndarray:
    """Pull an Hermitian representation back from a 2b x 2b real symmetric Z.

    Projection onto the subspace of realifications is the twirl
    P -> (P + J P J^T)/2, J = [[0,-I],[I,0]]; it preserves PSDness because it is
    a convex combination of P and J P J^T.  For Z = [[A,B],[B^T,D]]:
        Z_H = (A+D)/2 + i (B^T - B)/2.
    Pairing identity:  Tr_real(Z M_real) = 2 Re Tr(Z_H M).
    """
    A = Z[:b, :b]
    B = Z[:b, b:]
    D = Z[b:, b:]
    U = 0.5 * (A + D)
    V = 0.5 * (B.T - B)
    return U + 1j * V


def hermitian_to_real(Z_H: np.ndarray) -> np.ndarray:
    return realify(Z_H)


@dataclass
class PSDBlock:
    name: str
    const: np.ndarray                    # (b,b) Hermitian
    coef: np.ndarray                     # (b,b,n) Hermitian coefficient matrices, or (n,b,b)
    meta: dict = field(default_factory=dict)


class ExplicitSDP:
    """Collection of PSD blocks + linear equalities/inequalities (maximization)."""

    def __init__(self, n: int, c: np.ndarray, c0: float = 0.0,
                 blocks: Optional[list] = None,
                 E: Optional[np.ndarray] = None, e: Optional[np.ndarray] = None,
                 G: Optional[np.ndarray] = None, h: Optional[np.ndarray] = None,
                 name: str = ""):
        self.n = int(n)
        self.c = np.asarray(c, dtype=float).reshape(self.n)
        self.c0 = float(c0)
        self.blocks: list[PSDBlock] = []
        for blk in (blocks or []):
            self.add_block(blk["name"] if isinstance(blk, dict) else blk.name,
                           blk["const"] if isinstance(blk, dict) else blk.const,
                           blk["coef"] if isinstance(blk, dict) else blk.coef,
                           blk.get("meta", {}) if isinstance(blk, dict) else {})
        self.E = np.zeros((0, self.n)) if E is None else np.asarray(E, dtype=float)
        self.e = np.zeros(0) if e is None else np.asarray(e, dtype=float).reshape(-1)
        self.G = np.zeros((0, self.n)) if G is None else np.asarray(G, dtype=float)
        self.h = np.zeros(0) if h is None else np.asarray(h, dtype=float).reshape(-1)
        if self.E.size == 0:
            self.E = self.E.reshape(0, self.n)
        if self.G.size == 0:
            self.G = self.G.reshape(0, self.n)
        self.name = name
        self._validate()

    # -- construction ------------------------------------------------------
    def add_block(self, name: str, const, coef, meta: Optional[dict] = None):
        const = np.asarray(const, dtype=complex)
        coef = np.asarray(coef, dtype=complex)
        # canonical layout: (n, b, b).  Old-style (b, b, n) is accepted only when
        # unambiguous (n != b) and transposed.
        b = const.shape[0]
        if coef.ndim == 3 and coef.shape == (b, b, self.n) and self.n != b:
            coef = np.transpose(coef, (2, 0, 1))
        if coef.ndim != 3 or coef.shape[1:] != const.shape:
            raise ValueError(f"block {name}: coef shape {coef.shape} incompatible with const {const.shape}")
        if coef.shape[0] != self.n:
            raise ValueError(f"block {name}: coef has {coef.shape[0]} params, expected {self.n}")
        self.blocks.append(PSDBlock(name=name, const=const, coef=coef, meta=dict(meta or {})))

    def _validate(self):
        assert self.E.shape[1] == self.n and self.e.shape[0] == self.E.shape[0]
        assert self.G.shape[1] == self.n and self.h.shape[0] == self.G.shape[0]
        for blk in self.blocks:
            b = blk.const.shape[0]
            herm = float(np.max(np.abs(blk.const - blk.const.conj().T)))
            carr = np.transpose(blk.coef, (1, 2, 0))
            hermc = float(np.max(np.abs(carr - np.conjugate(np.transpose(carr, (1, 0, 2)))))) if carr.size else 0.0
            if herm > 1e-9 or hermc > 1e-9:
                raise ValueError(f"block {blk.name} not Hermitian (const {herm}, coef {hermc})")
            blk.meta.setdefault("b", b)

    # -- evaluation --------------------------------------------------------
    def eval_block(self, j: int, x: np.ndarray) -> np.ndarray:
        blk = self.blocks[j]
        return blk.const + np.tensordot(blk.coef, x, axes=([0], [0]))

    def eval_all_blocks(self, x: np.ndarray) -> list:
        return [self.eval_block(j, x) for j in range(len(self.blocks))]

    # -- realization for CLARABEL -----------------------------------------
    def realize(self):
        """Return sparse (A,b,cone_list,layout) in CLARABEL standard form."""
        n = self.n
        layout = []
        rows = []          # list of (nrows, n) dense arrays
        bvals = []         # list of b vectors
        cones = []
        req = self.E.shape[0]
        if req:
            rows.append(self.E.copy())
            bvals.append(self.e.copy())
            cones.append(clarabel.ZeroConeT(req))
        rineq = self.G.shape[0]
        if rineq:
            rows.append(self.G.copy())
            bvals.append(self.h.copy())
            cones.append(clarabel.NonnegativeConeT(rineq))
        off = 0
        for j, blk in enumerate(self.blocks):
            b = blk.const.shape[0]
            cplx = bool(np.max(np.abs(blk.const.imag)) > 0 or
                        (blk.coef.size and np.max(np.abs(blk.coef.imag)) > 0))
            if cplx:
                d = 2 * b
                R0 = realify(blk.const)
                Rs = [realify(blk.coef[k]) for k in range(n)]
            else:
                d = b
                R0 = np.real(blk.const).astype(float)
                Rs = [np.real(blk.coef[k]).astype(float) for k in range(n)]
            m = d * (d + 1) // 2
            A_blk = np.empty((m, n), dtype=float)
            # fill rows using column-major upper order
            t = 0
            for jj in range(d):
                for ii in range(jj + 1):
                    scale = SQRT2 if ii != jj else 1.0
                    for k in range(n):
                        A_blk[t, k] = -Rs[k][ii, jj] * scale
                    t += 1
            b_blk = svec_from_sym(R0)
            rows.append(A_blk)
            bvals.append(b_blk)
            cones.append(clarabel.PSDTriangleConeT(d))
            layout.append({"name": blk.name, "b": b, "complex": cplx, "d": d,
                           "nrows": m, "offset": off, "psd_cone_index": len(cones) - 1})
            off += m
        A = np.vstack(rows) if rows else np.zeros((0, n))
        bvec = np.concatenate(bvals) if bvals else np.zeros(0)
        return {"A": A, "b": bvec, "cones": cones, "layout": layout,
                "req": req, "rineq": rineq, "nrows": int(A.shape[0])}


def clarabel_settings(**kw):
    if clarabel is None:
        raise RuntimeError(f"clarabel unavailable: {_CLARABEL_IMPORT_ERROR}")
    s = clarabel.DefaultSettings()
    s.verbose = bool(kw.pop("verbose", False))
    for k, v in kw.items():
        if not hasattr(s, k):
            raise AttributeError(f"clarabel setting {k}")
        setattr(s, k, v)
    return s


def solve_clarabel(sdp: ExplicitSDP, **settings_kw):
    """Solve the explicit SDP with CLARABEL (direct API); capture everything."""
    real = sdp.realize()
    n = sdp.n
    q = -sdp.c.astype(float)
    P = sp.csc_array((n, n))
    A = sp.csc_array(real["A"])
    b = real["b"].astype(float)
    settings = clarabel_settings(**settings_kw)
    record = {
        "solver": "CLARABEL",
        "clarabel_version": getattr(clarabel, "__version__", "unknown"),
        "settings": {"tol_gap_abs": settings.tol_gap_abs, "tol_gap_rel": settings.tol_gap_rel,
                     "tol_feas": settings.tol_feas, "max_iter": settings.max_iter,
                     "equilibrate_enable": settings.equilibrate_enable},
        "realized": {"nrows": real["nrows"], "req": real["req"], "rineq": real["rineq"],
                     "psd_cones": [l["d"] for l in real["layout"]]},
        "status": None,
        "solved": False,
    }
    sol = None
    t0 = time.perf_counter()
    try:
        solver = clarabel.DefaultSolver(P, q, A, b, real["cones"], settings)
        sol = solver.solve()
    except Exception as exc:  # CLARABEL may raise on NumericalError
        record["exception"] = f"{type(exc).__name__}: {exc}"
        record["raise_time_s"] = time.perf_counter() - t0
    record["wall_time_s"] = time.perf_counter() - t0
    if sol is not None:
        record["status"] = str(sol.status).split(".")[-1]
        record["status_raw"] = str(sol.status)
        record["obj_val"] = None if sol.obj_val is None else float(sol.obj_val)
        record["obj_val_dual"] = None if sol.obj_val_dual is None else float(sol.obj_val_dual)
        record["r_prim"] = None if sol.r_prim is None else float(sol.r_prim)
        record["r_dual"] = None if sol.r_dual is None else float(sol.r_dual)
        record["iterations"] = None if sol.iterations is None else int(sol.iterations)
        record["solve_time_s"] = None if sol.solve_time is None else float(sol.solve_time)
        for key in ("x", "z", "s"):
            arr = getattr(sol, key, None)
            if arr is not None:
                arr = np.asarray(arr, dtype=float).ravel()
                record[key] = arr
        record["solved"] = record["status"] in ("Solved", "AlmostSolved", "MaxIterations",
                                                "AlmostPrimalInfeasible", "AlmostDualInfeasible",
                                                "PrimalInfeasible", "DualInfeasible",
                                                "InsufficientProgress", "NumericalError")
    record["realized_data"] = real
    record["sol_obj"] = sol
    return record


# ---------------------------------------------------------------------------
# Receipt computation
# ---------------------------------------------------------------------------
def _block_pair_realized(Z_real: np.ndarray, M_real: np.ndarray) -> float:
    return float(np.sum(Z_real * M_real))


def compute_receipt(sdp: ExplicitSDP, rec: dict) -> dict:
    """Compute primal/dual objectives, residuals, block eigenvalues, margins.

    All quantities are computed from the explicit SDP data and the raw CLARABEL
    vectors x, z, s.  Solver-reported objectives are only used for cross-checks.
    """
    real = rec["realized_data"]
    n = sdp.n
    layout = real["layout"]
    req, rineq = real["req"], real["rineq"]
    out: dict[str, Any] = {"solver": rec["solver"], "status": rec["status"]}
    for key in ("iterations", "solve_time_s", "r_prim", "r_dual", "wall_time_s",
                "obj_val", "obj_val_dual"):
        out[key] = rec.get(key)
    x = rec.get("x")
    z = rec.get("z")
    s = rec.get("s")
    if x is None or z is None:
        out["receipt_available"] = False
        out["reason"] = "no primal/dual vectors returned by solver (status=%s)" % rec.get("status")
        if "exception" in rec:
            out["exception"] = rec["exception"]
        return out
    x = np.asarray(x, dtype=float)
    z = np.asarray(z, dtype=float)
    out["receipt_available"] = True

    # ---------------- primal objective and residuals --------------------
    p_obj = float(sdp.c @ x + sdp.c0)
    out["primal_objective"] = p_obj
    out["solver_obj_val_minform"] = rec.get("obj_val")
    out["primal_objective_crosscheck_diff"] = (
        None if rec.get("obj_val") is None else float(rec["obj_val"] + p_obj))
    out["x_l2"] = float(np.linalg.norm(x))
    out["x_linf"] = float(np.max(np.abs(x)))

    eq_res = sdp.E @ x - sdp.e if req else np.zeros(0)
    out["max_equality_residual"] = float(np.max(np.abs(eq_res))) if req else 0.0
    out["l2_equality_residual"] = float(np.linalg.norm(eq_res)) if req else 0.0
    ineq_res = sdp.G @ x - sdp.h if rineq else np.zeros(0)
    out["max_inequality_residual"] = float(np.max(ineq_res)) if rineq else 0.0
    out["max_inequality_violation"] = float(max(0.0, np.max(ineq_res))) if rineq else 0.0
    out["min_inequality_slack"] = float(np.min(-ineq_res)) if rineq else None

    # primal PSD blocks
    blocks_out = []
    M_vals = []
    min_eig_primal = np.inf
    for j, blk in enumerate(sdp.blocks):
        M = sdp.eval_block(j, x)
        M_vals.append(M)
        herm = float(np.max(np.abs(M - M.conj().T)))
        if np.max(np.abs(M.imag)) > 0:
            # Hermitian: eigvalsh works on complex Hermitian
            ev = np.linalg.eigvalsh(0.5 * (M + M.conj().T))
        else:
            ev = np.linalg.eigvalsh(np.real(0.5 * (M + M.conj().T)))
        mine = float(ev[0])
        min_eig_primal = min(min_eig_primal, mine)
        blocks_out.append({"name": blk.name, "b": int(M.shape[0]), "hermiticity_error": herm,
                           "min_eig": mine, "max_eig": float(ev[-1]),
                           "n_eig_below_1e-8": int(np.sum(ev < -1e-8)),
                           "n_eig_below_1e-6": int(np.sum(ev < -1e-6)),
                           "trace": float(np.trace(M).real)})
    out["primal_psd_blocks"] = blocks_out
    out["min_eigenvalue_over_primal_blocks"] = float(min_eig_primal) if blocks_out else None
    out["primal_psd_residual_max"] = float(max(0.0, -min_eig_primal)) if blocks_out else 0.0

    # ---------------- split dual variables -------------------------------
    pos = 0
    y = z[pos:pos + req] if req else np.zeros(0)
    pos += req
    lam = z[pos:pos + rineq] if rineq else np.zeros(0)
    pos += rineq
    Z_list = []
    Z_reals = []
    dual_blocks_out = []
    min_eig_dual = np.inf
    for j, blk in enumerate(sdp.blocks):
        lay = layout[j]
        b = lay["b"]
        m = lay["nrows"]
        zj = z[pos:pos + m]
        pos += m
        Z_real = sym_from_svec(zj, lay["d"])
        Z_reals.append(Z_real)
        evZ = np.linalg.eigvalsh(0.5 * (Z_real + Z_real.T))
        mine = float(evZ[0])
        min_eig_dual = min(min_eig_dual, mine)
        if lay["complex"]:
            Z_H = hermitian_pullback(Z_real, b)
            Z_list.append(Z_H)
            evH = np.linalg.eigvalsh(0.5 * (Z_H + Z_H.conj().T))
            minH = float(evH[0])
            # projection residual: Z_real vs realification(Z_H)
            proj_res = float(np.max(np.abs(Z_real - realify(Z_H))))
        else:
            Z_H = Z_real
            Z_list.append(Z_H)
            minH = mine
            proj_res = 0.0
        dual_blocks_out.append({"name": blk.name, "b": b, "complex": lay["complex"],
                                "size_realized": lay["d"],
                                "min_eig_realized": mine,
                                "min_eig_hermitian_pullback": minH,
                                "max_eig_realized": float(evZ[-1]),
                                "n_eig_below_1e-8": int(np.sum(evZ < -1e-8)),
                                "n_eig_below_1e-6": int(np.sum(evZ < -1e-6)),
                                "trace_realized": float(np.trace(Z_real)),
                                "pullback_projection_residual": proj_res})
    assert pos == z.shape[0], (pos, z.shape[0])
    out["dual_psd_blocks"] = dual_blocks_out
    out["min_eigenvalue_over_dual_blocks"] = float(min_eig_dual) if dual_blocks_out else None
    out["dual_psd_margin"] = float(min_eig_dual) if dual_blocks_out else None
    out["dual_psd_violation_max"] = float(max(0.0, -min_eig_dual)) if dual_blocks_out else 0.0
    out["y_l2"] = float(np.linalg.norm(y))
    out["y_linf"] = float(np.max(np.abs(y))) if y.size else 0.0
    out["lambda_min"] = float(np.min(lam)) if lam.size else None
    out["lambda_max"] = float(np.max(lam)) if lam.size else None
    out["dual_ineq_violation_max"] = float(max(0.0, -np.min(lam))) if lam.size else 0.0

    # ---------------- dual objective recomputed from raw z ---------------
    # D = sum_j Tr_real(Z_j M_j0) + y^T e + lam^T h = b^T z
    bvec = real["b"]
    D_from_bz = float(bvec @ z)
    D_terms = []
    for j, blk in enumerate(sdp.blocks):
        lay = layout[j]
        if lay["complex"]:
            M0r = realify(blk.const)
        else:
            M0r = np.real(blk.const).astype(float)
        D_terms.append(_block_pair_realized(Z_reals[j], M0r))
    D_recomp = float(np.sum(D_terms) + (y @ sdp.e if req else 0.0) + (lam @ sdp.h if rineq else 0.0))
    out["dual_objective"] = D_recomp
    out["dual_objective_from_b_dot_z"] = D_from_bz
    out["dual_objective_recompute_diff"] = float(D_recomp - D_from_bz)
    out["dual_objective_vs_solver"] = (None if rec.get("obj_val_dual") is None
                                       else float(D_recomp + rec["obj_val_dual"]))
    out["gap"] = float(D_recomp - p_obj)
    out["solver_gap_minform"] = (None if rec.get("obj_val") is None or rec.get("obj_val_dual") is None
                                 else float(rec["obj_val"] - rec["obj_val_dual"]))
    out["relative_gap"] = float((D_recomp - p_obj) / max(1.0, abs(p_obj), abs(D_recomp)))
    out["z_dot_s"] = float(z @ s) if s is not None else None
    out["z_dot_s_minus_gap"] = None if s is None else float(z @ s - (D_recomp - p_obj))
    if s is not None:
        s = np.asarray(s, dtype=float)
        pos2 = 0
        s_eq = s[pos2:pos2 + req]; pos2 += req
        s_ineq = s[pos2:pos2 + rineq]; pos2 += rineq
        comp = {"eq_term": float(y @ s_eq) if req else 0.0,
                "ineq_term": float(lam @ s_ineq) if rineq else 0.0,
                "psd_term": 0.0}
        # sum_j z_psd^T s_psd = sum_j Tr(Z_j M_j(x))  (both vectors use the same svec)
        comp["psd_term"] = float(z[pos2:] @ s[pos2:])
        comp["sum"] = comp["eq_term"] + comp["ineq_term"] + comp["psd_term"]
        out["complementarity_terms"] = comp

    # ---------------- dual stationarity (dual equality) residual ---------
    # stat_k = (E^T y)_k + (G^T lam)_k - sum_j Tr_real(Z_j M_jk)  should equal c_k
    stat = np.zeros(n)
    if req:
        stat += sdp.E.T @ y
    if rineq:
        stat += sdp.G.T @ lam
    for j, blk in enumerate(sdp.blocks):
        lay = layout[j]
        coef = blk.coef  # (n,b,b)
        Z = Z_reals[j]
        if lay["complex"]:
            # Tr_real(Z * realify(M_k)) = sum_{a,b} Z_ab realify(M_k)_ab
            for k in range(n):
                Mk = coef[k]
                Rk = np.block([[Mk.real, -Mk.imag], [Mk.imag, Mk.real]])
                stat[k] -= float(np.sum(Z * Rk))
        else:
            for k in range(n):
                stat[k] -= float(np.sum(Z * coef[k].real))
    r_stat = sdp.c - stat
    out["dual_stationarity_residual_max_abs"] = float(np.max(np.abs(r_stat))) if n else 0.0
    out["dual_stationarity_residual_l2"] = float(np.linalg.norm(r_stat))
    out["dual_stationarity_residual_linf_rel"] = float(
        np.max(np.abs(r_stat)) / max(1.0, np.max(np.abs(sdp.c)), np.max(np.abs(stat)))) if n else 0.0
    out["dual_stationarity_residual_argmax"] = int(np.argmax(np.abs(r_stat))) if n else -1

    # solver-reported residuals vs recomputed
    out["solver_r_dual"] = rec.get("r_dual")
    out["solver_r_prim"] = rec.get("r_prim")

    # ---------------- feasibility / duality flags at several tolerances --
    flags = {}
    for tol in (1e-6, 1e-8, 1e-9):
        pf = bool(out["max_equality_residual"] <= tol and out["max_inequality_violation"] <= tol
                  and out["primal_psd_residual_max"] <= tol)
        df = bool(out["dual_psd_violation_max"] <= tol and out["dual_ineq_violation_max"] <= tol
                  and out["dual_stationarity_residual_max_abs"] <= tol)
        gap_ok = bool(abs(out["gap"]) <= tol * max(1.0, abs(p_obj), abs(D_recomp)) and out["gap"] >= -tol)
        flags[str(tol)] = {"primal_feasible_numeric": pf, "dual_feasible_numeric": df,
                           "duality_gap_zero_numeric": gap_ok,
                           "numeric_primal_dual_receipt": bool(pf and df and gap_ok)}
    out["flags"] = flags

    # weak-duality sanity: if both feasible, D >= p - error
    out["weak_duality_gap_nonnegative_up_to_tol"] = bool(out["gap"] >= -1e-6)
    return out


# ---------------------------------------------------------------------------
# Small helpers for vector JSON + hashes
# ---------------------------------------------------------------------------
def to_jsonable(obj):
    if isinstance(obj, dict):
        return {str(k): to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return to_jsonable(obj.tolist())
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    if isinstance(obj, complex):
        return {"re": obj.real, "im": obj.imag}
    return obj


__all__ = [
    "ExplicitSDP", "PSDBlock", "clarabel", "clarabel_settings", "solve_clarabel",
    "compute_receipt", "svec_from_sym", "sym_from_svec", "realify", "hermitian_pullback",
    "hermitian_to_real", "tri_pairs", "to_jsonable", "SQRT2",
]
