#!/usr/bin/env python3
"""qd-p1-w17: independent loader / cone algebra / receipt helpers.

Reads the read-only prior export of the degree-4 clique-localizer lift
(lq-p4u-w06 outputs/sdp_export/m11 and m10) and the pod-1 Round-1 agent
outputs.  No code is imported from w07 or from the prior solver scripts; only
the exported numeric matrices (A, b, q) and block metadata are read.

Conic convention (same as CLARABEL):
    min q^T x   s.t.   A x + s = b,   s in K
    K = {0}^{n_zero} x R_+^{n_nonneg} x PSD^{n_blocks}
Rows of A: PSD block rows first (upper-triangle svec, off-diagonal sqrt(2)),
then n_zero equality rows, then n_nonneg inequality rows.
"""
from __future__ import annotations

import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

ROOT = AGENT.parents[7] if len(AGENT.parents) > 7 else AGENT
# Resolve the workspace root robustly by walking up to the campaign root.
def _find_root(start: Path) -> Path:
    rel = Path("research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
    p = start.resolve()
    for cand in [p] + list(p.parents):
        if (cand / rel).is_dir():
            return cand
    raise RuntimeError("workspace root not found from " + str(start))

WS = _find_root(HERE)
CAMPAIGN = WS / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
PRIOR_W06 = (
    WS
    / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough"
    / "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export"
)
POD1 = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_arr(a) -> str:
    a = np.ascontiguousarray(a)
    return hashlib.sha256(a.tobytes()).hexdigest()


# ---------------------------------------------------------------------------
# svec helpers (upper-triangle row-major, sqrt(2) on off-diagonals)
# ---------------------------------------------------------------------------
def svec_to_mat(v: np.ndarray, n: int) -> np.ndarray:
    M = np.zeros((n, n), dtype=float)
    r = 0
    for i in range(n):
        for j in range(i, n):
            val = float(v[r]) / np.sqrt(2.0) if i != j else float(v[r])
            M[i, j] = val
            M[j, i] = val
            r += 1
    return M


def mat_to_svec(M: np.ndarray) -> np.ndarray:
    n = M.shape[0]
    out = np.empty(n * (n + 1) // 2, dtype=float)
    r = 0
    for i in range(n):
        for j in range(i, n):
            out[r] = M[i, j] * (np.sqrt(2.0) if i != j else 1.0)
            r += 1
    return out


def load_export(m: int = 11, base: Path | None = None) -> dict:
    """Load the clean w06 export and verify its SHA256 manifest."""
    d = Path(base) if base is not None else PRIOR_W06 / f"m{m:02d}"
    meta = json.loads((d / "block_metadata.json").read_text())
    A = sp.load_npz(d / "A.npz").tocsc()
    nstored = int(A.nnz)
    A.eliminate_zeros()
    b = np.load(d / "b.npy").astype(float)
    q = np.load(d / "q.npy").astype(float)
    sha_ok = None
    shaf = d / "SHA256.json"
    if shaf.exists():
        man = json.loads(shaf.read_text())["sha256"]
        sha_ok = {}
        for fn, h in man.items():
            fp = d / fn
            sha_ok[fn] = (fp.exists() and sha256_file(fp) == h)
    psd = []
    for pm in meta["psd_meta"]:
        psd.append(
            {
                "label": pm["label"],
                "kind": pm["kind"],
                "nreal": int(pm["nreal"]),
                "row_start": int(pm["row_start"]),
                "row_count": int(pm["row_count"]),
                "complex_block_size": int(pm.get("complex_block_size", pm["nreal"])),
            }
        )
    return {
        "m": int(m),
        "dir": str(d),
        "A": A,
        "b": b,
        "q": q,
        "n_vars": int(A.shape[1]),
        "n_rows": int(A.shape[0]),
        "nnz_stored": nstored,
        "nnz_true": int(A.nnz),
        "n_zero": int(meta["n_zero_rows"]),
        "n_nonneg": int(meta["n_nonneg_rows"]),
        "n_psd_rows": int(sum(p["row_count"] for p in psd)),
        "psd": psd,
        "eq_labels": meta.get("eq_labels"),
        "ineq_labels": meta.get("ineq_labels"),
        "sha_ok": sha_ok,
        "block_metadata": meta,
    }


def split_rows(model: dict):
    """Return (psd_end, zero_slice, nonneg_slice) row indices."""
    psd_end = model["n_psd_rows"]
    nz = model["n_zero"]
    nn = model["n_nonneg"]
    return (
        psd_end,
        slice(psd_end, psd_end + nz),
        slice(psd_end + nz, psd_end + nz + nn),
    )


def slack_matrices(model: dict, s: np.ndarray):
    """Decompose a cone slack vector s (ordered as rows of A) into block matrices."""
    out = {}
    for pm in model["psd"]:
        st = pm["row_start"]
        out[pm["label"]] = svec_to_mat(s[st:st + pm["row_count"]], pm["nreal"])
    return out


def cone_violation(model: dict, s: np.ndarray) -> dict:
    """Independently evaluate s in K: min PSD eig, eq max abs, ineq min."""
    psd_end, zsl, nsl = split_rows(model)
    min_eig = float("inf")
    worst = None
    for pm in model["psd"]:
        st = pm["row_start"]
        M = svec_to_mat(s[st:st + pm["row_count"]], pm["nreal"])
        ev = np.linalg.eigvalsh(0.5 * (M + M.T))
        if ev[0] < min_eig:
            min_eig = float(ev[0])
            worst = pm["label"]
    seq = s[zsl]
    sin = s[nsl]
    return {
        "min_psd_eig": float(min_eig) if np.isfinite(min_eig) else 0.0,
        "worst_psd_block": worst,
        "eq_max_abs": float(np.max(np.abs(seq))) if seq.size else 0.0,
        "ineq_min": float(np.min(sin)) if sin.size else 0.0,
        "psd_block_min_eigs": {
            pm["label"]: float(
                np.linalg.eigvalsh(
                    0.5
                    * (
                        svec_to_mat(s[pm["row_start"]:pm["row_start"] + pm["row_count"]], pm["nreal"])
                        + svec_to_mat(s[pm["row_start"]:pm["row_start"] + pm["row_count"]], pm["nreal"]).T
                    )
                )[0]
            )
            for pm in model["psd"]
        },
    }


def cone_membership_vec(model: dict, z: np.ndarray, tol_psd: float = 0.0) -> dict:
    """z is a dual vector ordered like A rows: z_psd in PSD, z_zero free, z_nonneg>=0."""
    psd_end, zsl, nsl = split_rows(model)
    zpsd = z[:psd_end]
    min_eig = float("inf")
    worst = None
    for pm in model["psd"]:
        st = pm["row_start"]
        M = svec_to_mat(zpsd[st:st + pm["row_count"]], pm["nreal"])
        ev = np.linalg.eigvalsh(0.5 * (M + M.T))
        if ev[0] < min_eig:
            min_eig = float(ev[0])
            worst = pm["label"]
    zin = z[nsl]
    return {
        "dual_min_psd_eig": float(min_eig) if np.isfinite(min_eig) else 0.0,
        "worst_psd_block": worst,
        "dual_ineq_min": float(np.min(zin)) if zin.size else 0.0,
    }


def clarabel_solve(
    A,
    b,
    q,
    psd_dims,
    n_zero,
    n_nonneg,
    *,
    settings: dict | None = None,
    verbose: bool = True,
    time_limit: float | None = None,
    max_iter: int = 200,
    tol: float | None = None,
    row_layout: str = "psd_zero_nonneg",
):
    """Direct CLARABEL API solve with the CLARABEL cone row order
    [Zero(n_zero), Nonnegative(n_nonneg), PSDTriangle(psd_dims...)].

    row_layout of the supplied A/h:
      'psd_zero_nonneg' (default, prior w06 export order): PSD rows, then zero, then nonneg.
      'zero_nonneg_psd': rows already in CLARABEL cone order.
    """
    import clarabel

    A = sp.csc_matrix(A)
    A.eliminate_zeros()
    n = A.shape[1]
    psd_end = int(sum(d * (d + 1) // 2 for d in psd_dims))
    assert psd_end + n_zero + n_nonneg == A.shape[0]
    if row_layout == "zero_nonneg_psd":
        perm = np.arange(A.shape[0])
    else:
        perm = np.concatenate(
            [
                np.arange(psd_end, psd_end + n_zero),
                np.arange(psd_end + n_zero, psd_end + n_zero + n_nonneg),
                np.arange(0, psd_end),
            ]
        )
    A_ord = A[perm, :].tocsc()
    b_ord = np.asarray(b)[perm]
    cones = []
    if n_zero:
        cones.append(clarabel.ZeroConeT(n_zero))
    if n_nonneg:
        cones.append(clarabel.NonnegativeConeT(n_nonneg))
    for d in psd_dims:
        cones.append(clarabel.PSDTriangleConeT(int(d)))
    P = sp.csc_matrix((n, n))
    s = clarabel.DefaultSettings()
    s.verbose = verbose
    s.max_iter = int(max_iter)
    if time_limit is not None:
        s.time_limit = float(time_limit)
    if tol is not None:
        s.tol_gap_abs = float(tol)
        s.tol_gap_rel = float(tol)
        s.tol_feas = float(tol)
        s.tol_infeas_abs = float(tol)
        s.tol_infeas_rel = float(tol)
    if settings:
        for k, v in settings.items():
            setattr(s, k, v)
    t0 = time.perf_counter()
    solver = clarabel.DefaultSolver(P, np.asarray(q, dtype=float), A_ord, np.asarray(b_ord, dtype=float), cones, s)
    error = None
    try:
        sol = solver.solve()
    except Exception as exc:  # noqa: BLE001
        sol = None
        error = f"{type(exc).__name__}: {exc}"
    wall = time.perf_counter() - t0
    rec = {"wall_time_s": wall, "error": error, "perm": perm, "b_ord": b_ord}
    if sol is None:
        rec["status"] = "solver_exception"
        return rec, None, None
    rec["status"] = str(sol.status)
    rec["iterations"] = int(getattr(sol, "iterations", -1))
    rec["solve_time_s"] = float(getattr(sol, "solve_time", float("nan")))
    rec["obj_val_primal"] = float(getattr(sol, "obj_val", float("nan")))
    rec["obj_val_dual"] = float(getattr(sol, "obj_val_dual", float("nan")))
    rec["r_prim"] = float(getattr(sol, "r_prim", float("nan")))
    rec["r_dual"] = float(getattr(sol, "r_dual", float("nan")))
    rec["A_ord_shape"] = [int(x) for x in A_ord.shape]
    rec["A_ord_nnz"] = int(A_ord.nnz)
    x = np.asarray(sol.x, dtype=float) if sol.x is not None else None
    z = np.asarray(sol.z, dtype=float) if sol.z is not None else None
    rec["has_x"] = x is not None
    rec["has_z"] = z is not None
    if z is not None:
        # map z back to original row order: A_ord = A[perm]; z_ord[j] = z[j].
        zorig = np.empty_like(z)
        zorig[perm] = z
        rec["z_ord_sha256"] = sha256_arr(z)
        rec["z_orig_sha256"] = sha256_arr(zorig)
        rec["_z_orig"] = zorig
    if x is not None:
        rec["x_sha256"] = sha256_arr(x)
    return rec, x, z


def receipt_metrics(model: dict, x=None, z=None, q=None, A=None, b=None) -> dict:
    """Independent residual/eigenvalue computations from raw x or z (original row order)."""
    if A is None:
        A = model["A"]
    if b is None:
        b = model["b"]
    if q is None:
        q = model["q"]
    psd_end, zsl, nsl = split_rows(model)
    out = {}
    if x is not None:
        x = np.asarray(x, dtype=float)
        s = b - A @ x
        cv = cone_violation(model, s)
        out["primal"] = {
            "p_value": float(x[0]),
            "obj_qTx": float(q @ x),
            "A_x_minus_b_linf": float(np.max(np.abs(A @ x - b))) if A.shape[0] else 0.0,
            "eq_max_abs": cv["eq_max_abs"],
            "ineq_min_slack": cv["ineq_min"],
            "min_psd_eig": cv["min_psd_eig"],
            "worst_psd_block": cv["worst_psd_block"],
            "psd_block_min_eigs": cv["psd_block_min_eigs"],
            "x_sha256": sha256_arr(x),
        }
    if z is not None:
        z = np.asarray(z, dtype=float)
        cm = cone_membership_vec(model, z)
        stat = A.T @ z + q
        out["dual"] = {
            "min_psd_eig": cm["dual_min_psd_eig"],
            "worst_psd_block": cm["worst_psd_block"],
            "ineq_min": cm["dual_ineq_min"],
            "stationarity_linf": float(np.max(np.abs(stat))),
            "stationarity_l2": float(np.linalg.norm(stat)),
            "bTz": float(b @ z),
            "dual_obj_minus_bTz": float(-(b @ z)),
            "z_sha256": sha256_arr(z),
        }
    return out


def json_safe(o):
    if isinstance(o, dict):
        return {str(k): json_safe(v) for k, v in o.items() if not str(k).startswith("_")}
    if isinstance(o, (list, tuple)):
        return [json_safe(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return o
