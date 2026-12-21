#!/usr/bin/env python3
"""Independent receipt / red-team checker for Pod 4 Upper SDP artifacts.

Seat 11 (lq-p4u-w11).  This module never writes outside the directory of the
invoking output paths the caller passes to it.

What it does
------------
1. Evaluates an explicit SDP receipt (`schema: sdp_receipt_v1`): affine PSD
   blocks, linear equalities/inequalities, primal vector x and optional dual
   (y, lambda, Z_k).  It recomputes, from the raw arrays:
     * objective value,
     * maximum equality residual,
     * maximum inequality violation,
     * minimum eigenvalue of every PSD block (complex Hermitian allowed),
     * dual objective, dual stationarity residual, dual PSD margins and gap.
2. Enforces solver discipline: a certificate claim is accepted only with a
   CLARABEL solver tag and a CLARABEL status; SCS-only data is labelled
   `SCS-only / diagnostic / rejected` even when the numerical residuals pass.
3. Separates "numerical receipt pass at tolerance" from any exact proof.  A
   floating-point CLARABEL point is never promoted to a proved statement by
   this tool; it is at best a numerical certificate with the margins reported.
4. Verifies sha256/size of referenced large arrays when hashes are recorded.
5. Baseline adapter: re-evaluates the old campaign degree-3 NPA-2 saved data
   (`results/npa2_sdp.json`, m=11 fixed-p SCS witness) from its x_vector using
   the old campaign's read-only module, recomputes all block and full-matrix
   eigenvalues and compares with the stored residuals.
6. Audit mode: scans all upper agents' directories, inventories files,
   validates hashes and submission.json required fields, scans JSON outputs
   for SDP-receipt-shaped data, flags overclaims/inconsistencies, and checks
   for observable out-of-scope artifacts.

Run (locked interpreter):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  receipt_checker.py --audit
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import importlib.util
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DEFAULT_UPPER = HERE.parent.parent
DEFAULT_BASELINE = (
    HERE.parents[6]
    / "2026-12-20_alpha-star-c7-sq-close"
)
# Simpler, robust resolution: locate the campaign root by walking upwards.
def _campaign_root() -> Path:
    p = HERE
    while p != p.parent:
        if p.name == "shannon":
            return p
        p = p.parent
    return Path.cwd()

ROOT = _campaign_root()
OLD_CAMPAIGN = (
    ROOT / "research" / "08_open_exploration" / "2026-12-20_alpha-star-c7-sq-close"
)

CHECKER_VERSION = "1.0.0"


# ---------------------------------------------------------------------------
# small utilities
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(path: Path):
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def dump_json(obj, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=2, sort_keys=True, default=_json_default)


def _json_default(o):
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def rel_or_abs_close(a: float, b: float, rtol: float = 1e-6, atol: float = 1e-9) -> bool:
    if not (np.isfinite(a) and np.isfinite(b)):
        return False
    return abs(a - b) <= atol + rtol * max(abs(a), abs(b))


# ---------------------------------------------------------------------------
# loading arrays with optional hash verification
# ---------------------------------------------------------------------------
class ArrayLoadError(Exception):
    pass


def _verify_ref(ref: dict, base: Path, notes: list):
    """Verify sha256/shape/dtype recorded for a file reference."""
    p = Path(ref.get("path") or ref.get("file"))
    if not p.is_absolute():
        p = (base / p).resolve()
    if not p.exists():
        raise ArrayLoadError(f"missing referenced file {p}")
    if "sha256" in ref and ref["sha256"] is not None:
        got = sha256_file(p)
        ok = (got == ref["sha256"])
        notes.append({"kind": "sha256", "path": str(p), "recorded": ref["sha256"],
                      "computed": got, "ok": bool(ok)})
        if not ok:
            raise ArrayLoadError(f"sha256 mismatch for {p}")
    if "size_bytes" in ref:
        ok = p.stat().st_size == int(ref["size_bytes"])
        notes.append({"kind": "size_bytes", "path": str(p),
                      "recorded": int(ref["size_bytes"]), "computed": p.stat().st_size,
                      "ok": bool(ok)})
    return p


def resolve_array(val, base: Path, notes: list):
    """Resolve a JSON value into a numpy array.

    Accepted forms:
      * nested lists / numbers -> asarray (float64; complex if dict carries
        're'/'im'? not supported: use .npy for complex data).
      * dict with 'value' -> recursive on that.
      * dict with 'path'/'file' -> .npy / .npz file (optional 'key'); its
        'sha256'/'shape'/'dtype' are checked if present.
      * string path -> .npy/.npz.
    """
    if isinstance(val, dict):
        if "value" in val and "path" not in val and "file" not in val:
            return resolve_array(val["value"], base, notes)
        if "path" in val or "file" in val:
            p = _verify_ref(val, base, notes)
            if p.suffix == ".npz":
                keys = list(np.load(p, allow_pickle=False).keys())
                key = val.get("key") or (keys[0] if len(keys) == 1 else None)
                if key is None:
                    raise ArrayLoadError(f"npz {p} needs 'key' (keys={keys})")
                with np.load(p, allow_pickle=False) as z:
                    arr = np.asarray(z[key])
            elif p.suffix == ".npy":
                arr = np.asarray(np.load(p, allow_pickle=False))
            elif p.suffix == ".json":
                arr = np.asarray(load_json(p), dtype=float)
            else:
                arr = np.asarray(np.loadtxt(p))
            _check_shape_dtype(arr, val, notes, p)
            return arr
        # dense encoded complex matrix: {"real": ..., "imag": ...}
        if "real" in val and "imag" in val:
            re = resolve_array(val["real"], base, notes)
            im = resolve_array(val["imag"], base, notes)
            return re + 1j * im
        raise ArrayLoadError(f"unrecognised array dict keys {sorted(val)[:8]}")
    if isinstance(val, str) and ("/" in val or val.endswith((".npy", ".npz", ".json", ".txt"))):
        p = (base / val).resolve() if not Path(val).is_absolute() else Path(val)
        if p.exists():
            return resolve_array({"path": val}, base, notes)
    return np.asarray(val, dtype=float)


def _check_shape_dtype(arr: np.ndarray, ref: dict, notes: list, p: Path):
    ok = True
    if "shape" in ref and list(ref["shape"]) is not None:
        ok_shape = (list(arr.shape) == [int(s) for s in ref["shape"]])
        notes.append({"kind": "shape", "path": str(p), "recorded": ref["shape"],
                      "computed": list(arr.shape), "ok": bool(ok_shape)})
        ok = ok and ok_shape
    if "dtype" in ref:
        ok_dtype = (str(arr.dtype) == str(ref["dtype"]))
        notes.append({"kind": "dtype", "path": str(p), "recorded": ref["dtype"],
                      "computed": str(arr.dtype), "ok": bool(ok_dtype)})
        ok = ok and ok_dtype
    if not ok:
        raise ArrayLoadError(f"shape/dtype mismatch for {p}")


# ---------------------------------------------------------------------------
# core receipt evaluation
# ---------------------------------------------------------------------------
def _hermitian_part(M):
    M = np.asarray(M)
    return 0.5 * (M + np.conjugate(np.swapaxes(M, -1, -2)))


def _min_eig(M):
    H = _hermitian_part(M)
    return float(np.linalg.eigvalsh(H)[0])


def _max_eig(M):
    H = _hermitian_part(M)
    return float(np.linalg.eigvalsh(H)[-1])


def _inner_real(A, B):
    """Real Frobenius inner product Re tr(A^H B)."""
    A = np.asarray(A)
    B = np.asarray(B)
    return float(np.real(np.sum(np.conjugate(A) * B)))


def _stack_rows(records, base, notes, key_A="A", key_b="b", key_dual="dual"):
    """Concatenate a list of affine equality/inequality records.

    Each record: {"A"|"G": matrix, "b"|"h": vector, optional duals}.
    Also accepts a single dict with matrix+rhs.
    Returns (M, rhs, dual or None, hashes notes).
    """
    if records is None:
        return None, None, None
    if isinstance(records, dict):
        records = [records]
    mats, rhs, duals = [], [], []
    for rec in records:
        if not isinstance(rec, dict):
            raise ArrayLoadError("constraint record is not a dict")
        Akey = key_A if key_A in rec else ("A" if "A" in rec else "G")
        bkey = key_b if key_b in rec else ("b" if "b" in rec else "h")
        A = np.atleast_2d(resolve_array(rec[Akey], base, notes))
        b = np.asarray(resolve_array(rec[bkey], base, notes), dtype=float).reshape(-1)
        if A.shape[1] == 0 and A.shape[0] == 0:
            continue
        if A.shape[0] != b.shape[0]:
            raise ArrayLoadError(f"{key_A}/{key_b} shape mismatch {A.shape} vs {b.shape}")
        mats.append(A)
        rhs.append(b)
        if key_dual in rec and rec[key_dual] is not None:
            duals.append(np.asarray(resolve_array(rec[key_dual], base, notes),
                                    dtype=float).reshape(-1))
        else:
            duals.append(None)
    if not mats:
        return None, None, None
    M = np.vstack(mats)
    r = np.concatenate(rhs)
    if any(d is not None for d in duals):
        if any(d is None for d in duals):
            raise ArrayLoadError("partial dual data on constraints")
        dual = np.concatenate(duals)
    else:
        dual = None
    return M.astype(float), r.astype(float), dual


def evaluate_receipt(receipt: dict, base: Path, tol_override: dict | None = None):
    """Evaluate one explicit sdp_receipt_v1 manifest.

    The problem is interpreted in internal MAXIMISE form:
        max  c.x + const_obj
        s.t. A_eq x = b_eq
             G_ineq x <= h_ineq
             M_k(x) = const_k + sum_j x_j C_k[j]  >= 0   (Hermitian)
    If the manifest says sense == "min", c is negated internally and reported
    objective/dual values are negated back to the manifest's sense.
    """
    notes: list = []
    res: dict = {"schema": receipt.get("schema", "sdp_receipt_v1"),
                 "claim_id": receipt.get("claim_id") or receipt.get("id") or receipt.get("name"),
                 "checks": notes}
    tols = {"eq": 1e-8, "ineq": 1e-8, "psd": 1e-8, "dual_psd": 1e-8,
            "dual_stat": 1e-7, "gap": 1e-6, "dual_margin_min": 1e-6}
    if receipt.get("tolerances"):
        tols.update({k: float(v) for k, v in receipt["tolerances"].items()})
    if tol_override:
        tols.update(tol_override)
    res["tolerances"] = tols

    # --- solver discipline -------------------------------------------------
    solver_tags = []
    def _walk(o, key=None):
        if isinstance(o, dict):
            for k, v in o.items():
                if isinstance(v, str):
                    vu = v.upper()
                    if ("CLARABEL" in vu or "SCS" in vu
                            or "solver" in k.lower() or k.lower() in ("name", "solver_name")):
                        # only collect name-like values for generic keys
                        if k.lower() in ("name", "solver_name") and not (
                                "CLARABEL" in vu or "SCS" in vu):
                            continue
                        solver_tags.append(v)
                else:
                    _walk(v, k)
        elif isinstance(o, list):
            for v in o:
                _walk(v, key)
    _walk({k: v for k, v in receipt.items() if k not in ("checks",)})
    joined = " ".join(solver_tags).upper()
    has_clarabel = "CLARABEL" in joined
    has_scs = "SCS" in joined
    status = receipt.get("solver_status") or receipt.get("status") or ""
    if isinstance(receipt.get("solver"), dict):
        status = receipt["solver"].get("status", status)
    if not isinstance(status, str):
        status = str(status)
    res["solver_tags"] = sorted(set(solver_tags))
    res["solver_discipline"] = {
        "clarabel_present": has_clarabel,
        "scs_present": has_scs,
        "solver_status": status,
        "scs_only": bool(has_scs and not has_clarabel),
        "verdict": ("rejected_scs_only" if (has_scs and not has_clarabel)
                    else "clarabel" if has_clarabel else "missing_solver_tag"),
    }

    # --- problem data ------------------------------------------------------
    n = int(receipt["n_vars"])
    sense_raw = str(receipt.get("sense", "max")).lower()
    if sense_raw not in ("max", "min"):
        raise ArrayLoadError(f"sense must be max/min, got {sense_raw}")
    obj = receipt["objective"]
    if isinstance(obj, dict):
        c = np.asarray(resolve_array(obj.get("c"), base, notes), dtype=float).reshape(-1)
        const_obj = float(obj.get("const", obj.get("constant", 0.0)))
    else:
        c = np.asarray(resolve_array(obj, base, notes), dtype=float).reshape(-1)
        const_obj = 0.0
    if c.size != n:
        raise ArrayLoadError(f"objective length {c.size} != n_vars {n}")
    sign = 1.0 if sense_raw == "max" else -1.0
    c_int = sign * c
    res["sense"] = sense_raw
    res["objective_constant"] = const_obj

    # primal x
    sol = receipt.get("solution") or {}
    xval = sol.get("x", receipt.get("x"))
    if xval is None:
        # some manifests store x_vector at top level
        xval = receipt.get("x_vector")
    x = np.asarray(resolve_array(xval, base, notes), dtype=float).reshape(-1)
    if x.size != n:
        raise ArrayLoadError(f"x size {x.size} != n_vars {n}")
    res["x_finite"] = bool(np.all(np.isfinite(x)))
    res["x_norm2"] = float(np.linalg.norm(x))
    res["x_min"] = float(np.min(x))
    res["x_argmin"] = int(np.argmin(x))

    primal_obj_signed = float(c @ x + const_obj) * sign
    # report value in the manifest sense
    res["primal_value_reported_sense"] = primal_obj_signed
    res["primal_value_internal_max"] = float(c_int @ x + sign * const_obj)

    # equalities
    eq = receipt.get("equalities")
    Aeq, beq, ydual = _stack_rows(eq, base, notes, "A", "b", "y")
    if Aeq is not None and Aeq.shape[1] != n:
        raise ArrayLoadError(f"equality A has {Aeq.shape[1]} cols != {n}")
    if Aeq is not None and Aeq.shape[0]:
        eq_res_vec = Aeq @ x - beq
        res["equalities"] = {"n_rows": int(Aeq.shape[0]),
                             "max_abs_residual": float(np.max(np.abs(eq_res_vec))),
                             "l2_residual": float(np.linalg.norm(eq_res_vec)),
                             "passed": bool(np.max(np.abs(eq_res_vec)) <= tols["eq"])}
    else:
        res["equalities"] = {"n_rows": 0, "max_abs_residual": 0.0,
                             "l2_residual": 0.0, "passed": True}

    # inequalities G x <= h
    ineq = receipt.get("inequalities")
    G, h, lam = _stack_rows(ineq, base, notes, "G", "h", "lambda")
    if G is None and ineq is not None:
        # try single A/b form for inequalities
        G, h, lam = _stack_rows(ineq, base, notes, "G", "h", "lambda")
    if G is not None and G.shape[0]:
        viol = G @ x - h
        res["inequalities"] = {"n_rows": int(G.shape[0]),
                               "max_violation": float(np.max(np.maximum(viol, 0.0))),
                               "min_slack": float(np.min(-viol)),
                               "passed": bool(np.max(np.maximum(viol, 0.0)) <= tols["ineq"])}
    else:
        res["inequalities"] = {"n_rows": 0, "max_violation": 0.0,
                               "min_slack": 0.0, "passed": True}

    # PSD blocks
    blocks = receipt.get("psd_blocks") or []
    blk_results = []
    Bstar = np.zeros(n, dtype=float) if (Aeq is not None or G is not None) else None
    min_eig_overall = None
    worst_block = None
    if Bstar is None:
        Bstar = np.zeros(n, dtype=float)
    block_mats = []
    for k, blk in enumerate(blocks):
        name = blk.get("name", f"block{k}")
        size = int(blk.get("size", 0))
        const = resolve_array(blk.get("const", 0.0), base, notes) if blk.get("const") is not None else 0.0
        const_arr = np.asarray(const)
        if const_arr.ndim == 0:
            const_arr = np.zeros((size, size), dtype=complex) + const_arr
        if blk.get("coef") is None and blk.get("coef_path") is None:
            raise ArrayLoadError(f"block {name} has no coef")
        coef_raw = blk.get("coef", blk.get("coef_path"))
        if isinstance(coef_raw, dict) and ("path" in coef_raw or "file" in coef_raw):
            coef = resolve_array(coef_raw, base, notes)
        else:
            coef = resolve_array(coef_raw, base, notes)
        coef = np.asarray(coef)
        layout = blk.get("coef_layout")
        # align to (n, size, size): C[j] is the coefficient of x_j
        if coef.ndim != 3:
            raise ArrayLoadError(f"block {name}: coef must be 3-D, got {coef.shape}")
        if layout in ("j_first", "n_first"):
            if coef.shape[0] != n:
                raise ArrayLoadError(f"block {name}: coef shape {coef.shape} mismatch n={n}")
            Cj = coef
        elif layout in ("j_last", "size_size_n"):
            if coef.shape[-1] != n:
                raise ArrayLoadError(f"block {name}: coef shape {coef.shape} mismatch n={n}")
            Cj = np.swapaxes(np.swapaxes(coef, 2, 0), 1, 2)  # (n,size,size)
        else:
            if coef.shape[0] == n and size and coef.shape[1:] == (size, size):
                Cj = coef
            elif coef.shape[-1] == n:
                Cj = np.moveaxis(coef, 2, 0)
            else:
                raise ArrayLoadError(f"block {name}: cannot infer coef layout {coef.shape} (n={n}, size={size})")
        if Cj.shape[1:] != (size, size):
            size = int(Cj.shape[1])
        M = np.array(const_arr, dtype=complex)
        if M.shape != (size, size):
            raise ArrayLoadError(f"block {name}: const shape {M.shape} != {(size, size)}")
        # coefficient slices: (n,size,size) @ (n,) -> (size,size); use einsum
        M = M + np.tensordot(x, Cj, axes=([0], [0]))
        mh = _min_eig(M)
        mx = _max_eig(M)
        asym = float(np.max(np.abs(M - M.conj().T))) if M.size else 0.0
        passed = bool(mh >= -tols["psd"])
        blk_results.append({"name": name, "size": int(size), "min_eig": mh,
                            "max_eig": mx, "hermiticity_err": asym,
                            "passed": passed})
        block_mats.append((M, Cj, const_arr))
        if min_eig_overall is None or mh < min_eig_overall:
            min_eig_overall = mh
            worst_block = name
    res["psd_blocks"] = {"n_blocks": len(blocks), "blocks": blk_results,
                         "min_eig": (min_eig_overall if min_eig_overall is not None else None),
                         "worst_block": worst_block,
                         "passed": bool(min_eig_overall is None or min_eig_overall >= -tols["psd"]),
                         "worst_margin": (None if min_eig_overall is None else -min_eig_overall)}
    # coefficients for stationarity: <Z, coef_j> with real Frobenius
    coef_inners = None

    # --- dual evaluation ---------------------------------------------------
    dual = receipt.get("dual")
    dual_result = None
    if dual:
        # dual may have global vectors or per-constraint duals
        y = dual.get("y", ydual)
        lam_d = dual.get("lambda", dual.get("lam", lam))
        if y is not None:
            y = np.asarray(resolve_array(y, base, notes), dtype=float).reshape(-1)
        if lam_d is not None:
            lam_d = np.asarray(resolve_array(lam_d, base, notes), dtype=float).reshape(-1)
        Zs = dual.get("Z") or dual.get("z_blocks") or dual.get("Z_blocks")
        dual_ok_data = True
        d_parts = {
            "y_present": y is not None, "lambda_present": lam_d is not None,
            "Z_present": Zs is not None,
        }
        stationarity = c_int.copy()
        dconst = sign * const_obj
        if Aeq is not None and Aeq.shape[0]:
            if y is None:
                dual_ok_data = False
                y_for = np.zeros(Aeq.shape[0])
            else:
                if y.size != Aeq.shape[0]:
                    raise ArrayLoadError(f"dual y size {y.size} != m_eq {Aeq.shape[0]}")
                y_for = y
            stationarity -= Aeq.T @ y_for
            dconst += float(y_for @ beq)
        if G is not None and G.shape[0]:
            if lam_d is None:
                dual_ok_data = False
                lam_for = np.zeros(G.shape[0])
            else:
                if lam_d.size != G.shape[0]:
                    raise ArrayLoadError(f"dual lambda size {lam_d.size} != m_ineq {G.shape[0]}")
                lam_for = lam_d
            stationarity -= G.T @ lam_for
            dconst += float(lam_for @ h)
        Z_list = []
        dual_block_results = []
        dual_min_eig = None
        dual_worst = None
        if Zs is None:
            dual_ok_data = False
            Zs = [None] * len(block_mats)
        if isinstance(Zs, dict):
            # map by block name or list-like
            Zs = [Zs.get(b.get("name")) for b in blocks]
        if len(Zs) != len(block_mats):
            raise ArrayLoadError(f"dual Z count {len(Zs)} != n_blocks {len(block_mats)}")
        for k, (Zraw, (M, Cj, const_arr)) in enumerate(zip(Zs, block_mats)):
            name = blocks[k].get("name", f"block{k}")
            if Zraw is None:
                dual_ok_data = False
                Z = np.zeros(M.shape)
            else:
                Z = np.asarray(resolve_array(Zraw, base, notes))
                if Z.shape != M.shape:
                    raise ArrayLoadError(f"dual Z {name} shape {Z.shape} != {M.shape}")
            mh = _min_eig(Z)
            z_pass = bool(mh >= -tols["dual_psd"])
            dual_block_results.append({"name": name, "min_eig": mh,
                                      "max_eig": _max_eig(Z), "passed": z_pass})
            if dual_min_eig is None or mh < dual_min_eig:
                dual_min_eig = mh
                dual_worst = name
            # stationarity contribution + dual objective constant
            inner_coef = np.real(np.einsum("ij,kij->k", np.conjugate(Z), Cj.astype(complex)))
            stationarity += inner_coef
            dconst += _inner_real(Z, const_arr)
            Z_list.append(Z)
        dval = dconst
        stat_res = float(np.max(np.abs(stationarity))) if stationarity.size else 0.0
        gap = float(dval - (float(c_int @ x) + sign * const_obj))
        dual_result = {
            "data_complete": bool(dual_ok_data),
            "dual_value_internal_max": float(dval),
            "gap_dual_minus_primal_internal_max": gap,
            "relative_gap": (gap / max(1.0, abs(dval))),
            "stationarity_max_abs_residual": stat_res,
            "stationarity_passed": bool(stat_res <= tols["dual_stat"]),
            "dual_psd_passed": bool(dual_min_eig is None or dual_min_eig >= -tols["dual_psd"]),
            "dual_min_eig": dual_min_eig,
            "dual_worst_block": dual_worst,
            "dual_margin": (None if dual_min_eig is None else float(dual_min_eig)),
            "dual_lambda_min": (None if lam_d is None else float(np.min(lam_d))),
            "blocks": dual_block_results,
        }
        if lam_d is not None and lam_d.size:
            dual_result["dual_lambda_passed"] = bool(np.min(lam_d) >= -tols["dual_psd"])
        else:
            dual_result["dual_lambda_passed"] = True
        dual_result["dual_feasible"] = bool(
            dual_ok_data and dual_result["stationarity_passed"]
            and dual_result["dual_psd_passed"] and dual_result["dual_lambda_passed"])
        dual_result["gap_within_tol"] = bool(abs(gap) <= tols["gap"])
        dual_result["positive_margin"] = bool(
            dual_min_eig is not None and dual_min_eig >= tols["dual_margin_min"])
        res["dual"] = dual_result

    # --- verdicts ----------------------------------------------------------
    primal_feas = bool(res["equalities"]["passed"] and res["inequalities"]["passed"]
                       and res["psd_blocks"]["passed"])
    res["primal_feasible_at_tol"] = primal_feas
    status_l = status.lower()
    status_ok = status_l in ("optimal", "optimal_inaccurate")
    clarabel_ok = bool(has_clarabel and not (has_scs and not has_clarabel))
    dual_pass = bool(dual_result and dual_result.get("dual_feasible")
                     and dual_result.get("gap_within_tol"))
    certified_numerical = bool(clarabel_ok and status_ok and primal_feas and dual_pass)
    if res["solver_discipline"]["scs_only"]:
        level = "rejected_scs_only"
    elif not clarabel_ok:
        level = "missing_or_unrecognised_solver_tag"
    elif not primal_feas:
        level = "residual_fail"
    elif certified_numerical:
        level = "numerical_certificate_clarabel"
    elif status_ok:
        level = "numerical_primal_feasible_clarabel"
    elif dual_pass:
        level = "numerical_dual_feasible_clarabel"
    else:
        level = "inconclusive"
    res["receipt_level"] = level
    res["exact_proof_verified"] = False
    res["note"] = ("Float64 CLARABEL residuals are a numerical receipt only; an "
                   "exact/interval dual certificate would be needed for a proved claim.")

    # --- claimed statements ------------------------------------------------
    claimed = receipt.get("claimed") or {}
    res["claimed"] = claimed
    claim_flags = []
    claim_text = " ".join(str(claimed.get(k, "")) for k in
                          ("status", "claim", "text", "verdict", "kind")).lower()
    claims_certificate = any(w in claim_text for w in
                             ("certificat", "proved", "proof", "exclu", "upper bound"))
    if res["solver_discipline"]["scs_only"] and claims_certificate:
        claim_flags.append("SCS-only evidence paired with certificate/proof wording")
    if not primal_feas and any(w in claim_text for w in ("feasible", "optimal", "certificate")):
        claim_flags.append("claim says feasible/optimal but recomputed residuals fail tolerance")
    if dual_result is None and any(w in claim_text for w in ("dual certificate", "dual-certificate")):
        claim_flags.append("dual certificate claimed but no dual data present")
    if dual_result is not None and not dual_result.get("dual_feasible", False):
        if any(w in claim_text for w in ("dual certificate", "certified")):
            claim_flags.append("dual not feasible at tolerance; not a certificate")
    res["claim_flags"] = claim_flags
    res["overclaim_suspected"] = bool(claim_flags)
    return res


# ---------------------------------------------------------------------------
# baseline adapter: old campaign results/npa2_sdp.json (read-only)
# ---------------------------------------------------------------------------
def _load_old_npa2():
    sys.dont_write_bytecode = True
    old_mod_path = OLD_CAMPAIGN / "checks" / "npa2_sdp.py"
    if not old_mod_path.exists():
        raise FileNotFoundError(old_mod_path)
    spec = importlib.util.spec_from_file_location("old_npa2_sdp_ro", old_mod_path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def baseline_receipt_check(run_rerun: bool = False):
    """Recompute the old degree-3 NPA-2 saved data from the stored x_vectors."""
    out: dict = {"source": str(OLD_CAMPAIGN / "results" / "npa2_sdp.json"),
                 "checks": []}
    p = OLD_CAMPAIGN / "results" / "npa2_sdp.json"
    if not p.exists():
        out["status"] = "missing"
        return out
    data = load_json(p)
    out["sha256"] = sha256_file(p)
    out["size_bytes"] = p.stat().st_size
    mod = _load_old_npa2()
    old_readme = OLD_CAMPAIGN / "README.md"
    out["old_readme_sha256"] = sha256_file(old_readme) if old_readme.exists() else None

    details = {}
    for m in (10, 11):
        par = mod.build_parameterization(m)
        blocks = mod.build_localizing_blocks(m, par)
        mblocks = mod.build_m_blocks(m, par)
        E_sum, rank = mod.build_sum_constraints(m, par)
        allb = list(blocks) + list(mblocks)
        n = par["npar"]
        # ---- affine description -----------------------------------------
        eq_rows, eq_rhs = [], []
        # closed-orbit b zeros
        for d in mod.CLOSED_ORBITS:
            row = np.zeros(n)
            row[par["idx_b"][d]] = 1.0
            eq_rows.append(row)
            eq_rhs.append(0.0)
        # sum identities
        for i in range(E_sum.shape[0]):
            if np.max(np.abs(E_sum[i])) > 0:
                eq_rows.append(E_sum[i])
                eq_rhs.append(0.0)
        # S_a - S_b row
        row = np.zeros(n)
        for d in range(mod.N_ORBITS):
            row[par["idx_a"][d]] += mod.ORBIT_COUNTS[d]
            row[par["idx_b"][d]] -= mod.ORBIT_COUNTS[d]
        eq_rows.append(row)
        eq_rhs.append(0.0)
        Aeq = np.array(eq_rows)
        beq = np.array(eq_rhs)
        # inequalities G x <= h
        grows, hrows = [], []
        def add_row(r, hh):
            grows.append(np.asarray(r, dtype=float))
            hrows.append(float(hh))
        r = np.zeros(n); r[par["idx_p"]] = -1.0; add_row(r, 0.0)       # p >= 0
        r = np.zeros(n); r[par["idx_p"]] = float(mod.N); add_row(r, 1.0)  # Np <= 1
        S_row = np.zeros(n)
        for d in range(mod.N_ORBITS):
            S_row[par["idx_a"][d]] += mod.ORBIT_COUNTS[d]
        add_row(S_row - np.eye(1, n, par["idx_p"])[0], 0.0)             # S <= p
        for d in range(mod.N_ORBITS):
            r = np.zeros(n); r[par["idx_a"][d]] = 1.0
            add_row(r - S_row, 0.0)                                     # a_d <= S
            r = np.zeros(n); r[par["idx_b"][d]] = 1.0
            add_row(r - S_row, 0.0)                                     # b_d <= S
            r = np.zeros(n); r[par["idx_a"][d]] = -1.0
            add_row(r, 0.0)                                             # a_d >= 0
            r = np.zeros(n); r[par["idx_b"][d]] = -1.0
            add_row(r, 0.0)                                             # b_d >= 0
        G = np.array(grows)
        hvec = np.array(hrows)

        def evaluate_x(xv, extra_eq=None, extra_rhs=None):
            xv = np.asarray(xv, dtype=float)
            A = Aeq if extra_eq is None else np.vstack([Aeq, extra_eq])
            b = beq if extra_rhs is None else np.concatenate([beq, extra_rhs])
            eqres = float(np.max(np.abs(A @ xv - b))) if A.shape[0] else 0.0
            viol = G @ xv - hvec
            ineqviol = float(np.max(np.maximum(viol, 0.0)))
            mins = {}
            for blk in allb:
                name = blk["name"] + ("_" + blk["sector"] if blk["sector"] != "M2" else "")
                C = blk["coef"]
                B = blk["const"] + np.tensordot(C, xv, axes=([2], [0]))
                ev = np.linalg.eigvalsh(0.5 * (B + B.conj().T))
                mins[name] = {"size": int(blk["size"]), "min_eig": float(ev[0]),
                              "max_eig": float(ev[-1])}
            return {"max_abs_equality_residual": eqres,
                    "max_inequality_violation": ineqviol,
                    "block_min_eigs": mins,
                    "worst_eig": float(min(v["min_eig"] for v in mins.values())),
                    "worst_block": min(mins, key=lambda k: mins[k]["min_eig"]),
                    "primal_objective_p": float(xv[par["idx_p"]])}

        rec = {"m": m, "n_vars": int(n), "n_psd_blocks": len(allb),
               "eq_rows": int(Aeq.shape[0]), "E_sum_rows": int(E_sum.shape[0]),
               "E_sum_rank": int(rank), "ineq_rows": int(G.shape[0]),
               "block_sizes": [int(b["size"]) for b in allb]}
        # ---- m=11 fixed-p SCS witness ------------------------------------
        if m == 11:
            w = data["m11"]["fixed_p_SCS"]["0.0005"]
            xv = np.asarray(w["x_vector"], dtype=float)
            ev = evaluate_x(xv, np.eye(1, n, par["idx_p"])[0:1],
                            np.array([0.0005]))
            rec["m11_scs_0005_recomputed"] = ev
            stored = w["residuals"]
            cmp = {}
            for key in ("p", "S", "Np", "S_minus_p", "S_minus_Np",
                        "sum_constraint_max_abs_residual", "max_abs_b_closed",
                        "min_a", "min_b"):
                # recompute from xv
                if key == "p":
                    val = float(xv[par["idx_p"]])
                elif key == "S":
                    val = float(sum(mod.ORBIT_COUNTS[d] * xv[par["idx_a"][d]]
                                    for d in range(mod.N_ORBITS)))
                elif key == "Np":
                    val = float(mod.N * xv[par["idx_p"]])
                elif key == "S_minus_p":
                    val = float(sum(mod.ORBIT_COUNTS[d] * xv[par["idx_a"][d]]
                                    for d in range(mod.N_ORBITS)) - xv[par["idx_p"]])
                elif key == "S_minus_Np":
                    val = float(sum(mod.ORBIT_COUNTS[d] * xv[par["idx_a"][d]]
                                    for d in range(mod.N_ORBITS)) - mod.N * xv[par["idx_p"]])
                elif key == "sum_constraint_max_abs_residual":
                    val = float(np.max(np.abs(E_sum @ xv))) if E_sum.shape[0] else 0.0
                elif key == "max_abs_b_closed":
                    val = max(abs(float(xv[par["idx_b"][d]])) for d in mod.CLOSED_ORBITS)
                elif key == "min_a":
                    val = float(min(xv[par["idx_a"]]))
                elif key == "min_b":
                    val = float(min(xv[par["idx_b"]]))
                else:
                    val = float("nan")
                cmp[key] = {"stored": float(stored[key]), "recomputed": val,
                            "abs_diff": abs(val - float(stored[key])),
                            "match": rel_or_abs_close(val, float(stored[key]), 1e-7, 1e-14)}
            # block minima compare
            blk_cmp = {}
            for name, sd in stored["block_min_eigs"].items():
                gv = ev["block_min_eigs"].get(name)
                blk_cmp[name] = {"stored": float(sd["min_eig"]),
                                 "recomputed": (None if gv is None else gv["min_eig"]),
                                 "match": (gv is not None and rel_or_abs_close(
                                     gv["min_eig"], float(sd["min_eig"]), 1e-6, 1e-12))}
            rec["m11_scs_0005_vs_stored"] = {
                "scalar": cmp, "block_min_eigs": blk_cmp,
                "all_match": bool(all(v["match"] for v in cmp.values())
                                  and all(v["match"] for v in blk_cmp.values())),
            }
            rec["solver_tag"] = w.get("solver")
            rec["recorded_status"] = w.get("status")
            rec["receipt_level"] = "rejected_scs_only_diagnostic"
            # full 540x540 witness recomputation
            try:
                t0 = time.time()
                full = mod.full_matrix_checks(m, par, xv)
                rec["full_matrix_recomputed"] = full
                rec["full_matrix_elapsed_s"] = time.time() - t0
                st_full = data["m11"]["witness_full_matrix_checks"]
                rec["full_matrix_vs_stored"] = {
                    k: {"stored": float(v), "recomputed": float(full[k]),
                        "abs_diff": abs(float(full[k]) - float(v)),
                        "match": rel_or_abs_close(float(full[k]), float(v), 1e-6, 1e-12)}
                    for k, v in st_full.items() if k in full
                }
            except Exception as exc:  # pragma: no cover
                rec["full_matrix_error"] = f"{type(exc).__name__}: {exc}"
        # ---- m=10: stored CLARABEL residuals, no x_vector saved ----------
        if m == 10:
            r10 = data["m10_sanity"]["residuals"]
            rec["m10_stored_only"] = {
                "solver": data["m10_sanity"]["CLARABEL_max_p"].get("solver"),
                "status": data["m10_sanity"]["CLARABEL_max_p"].get("status"),
                "objective_p": data["m10_sanity"]["CLARABEL_max_p"].get("objective_p"),
                "x_vector_saved": False,
                "note": ("the old results JSON stores block eigenvalues/residuals and "
                         "solver status but NOT the m=10 primal vector; these numbers "
                         "cannot be independently recomputed from the saved file alone"),
            }
            # recompute structural counts at least
            rec["m10_structural_recompute"] = {
                "block_sizes_ok": ([int(b["size"]) for b in allb[:len(data["expected_block_sizes"]["sizes"])]] ==
                                   [int(s) for s in data["expected_block_sizes"]["sizes"]]),
                "expected_sizes": data["expected_block_sizes"]["sizes"],
                "recomputed_sizes": [int(b["size"]) for b in allb],
                "E_sum_rows": int(E_sum.shape[0]),
            }
        if m == 11:
            rec["m11_structural_recompute"] = {
                "block_sizes_ok": ([int(b["size"]) for b in allb[:len(data["expected_block_sizes"]["sizes"])]] ==
                                   [int(s) for s in data["expected_block_sizes"]["sizes"]]),
                "expected_sizes": data["expected_block_sizes"]["sizes"],
                "recomputed_sizes": [int(b["size"]) for b in allb],
                "E_sum_rows": int(E_sum.shape[0]),
            }
        details[str(m)] = rec
    out["details"] = details
    # ---- optional fresh CLARABEL rerun of old SDPs (in memory, no writes) --
    if run_rerun:
        out["fresh_reruns"] = baseline_fresh_rerun(mod)
    return out


def baseline_fresh_rerun(mod):
    """Fresh in-memory reruns of the old degree-3 SDP solving paths."""
    rr = {}
    import cvxpy as cp
    for m, tag in ((10, "CLARABEL_max_p"), (11, "CLARABEL_unscaled_max_p")):
        par = mod.build_parameterization(m)
        blocks = mod.build_localizing_blocks(m, par)
        mblocks = mod.build_m_blocks(m, par)
        E_sum, rank = mod.build_sum_constraints(m, par)
        prob, x, cons = mod.assemble_sdp(m, par, blocks, mblocks, E_sum)
        t0 = time.perf_counter()
        status = None
        warns = []
        try:
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
            status = prob.status
        except Exception as exc:
            warns.append(f"{type(exc).__name__}: {exc}")
        elapsed = time.perf_counter() - t0
        xval = None if x.value is None else np.asarray(x.value, dtype=float)
        item = {"solver": "CLARABEL", "status": status, "warnings": warns,
                "elapsed_s": elapsed,
                "x_value_available": bool(xval is not None),
                "prob_value": None if prob.value is None else float(prob.value)}
        if xval is not None:
            item["residuals"] = mod.residual_summary(xval, blocks, mblocks, E_sum, par)
            item["x_vector"] = [float(v) for v in xval]
        rr[f"m{m}_{tag}"] = item
        # fixed p feasibility runs: m=11 scaled p=0.001 (CLARABEL) and m=11 p=0.0005, m=10 fixed p
        if m == 11:
            for pfix, scaled in ((0.001, True), (0.0005, False)):
                scale = mod.column_norm_scale(blocks, mblocks, par) if scaled else None
                prob2, y, cons2, scale2, z = mod.assemble_sdp2(
                    m, par, blocks, mblocks, E_sum, scale=scale,
                    p_fixed=pfix, maximize_p=False)
                t0 = time.perf_counter()
                st2, w2 = None, []
                try:
                    prob2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9,
                                tol_gap_rel=1e-9, tol_feas=1e-9)
                    st2 = prob2.status
                except Exception as exc:
                    w2.append(f"{type(exc).__name__}: {exc}")
                el = time.perf_counter() - t0
                xv = None
                if y.value is not None:
                    xv = np.asarray(scale2, dtype=float) * np.asarray(y.value, dtype=float)
                it = {"solver": "CLARABEL", "status": st2, "warnings": w2,
                      "elapsed_s": el, "scaled": bool(scaled), "p_fixed": pfix,
                      "x_value_available": bool(xv is not None)}
                if xv is not None:
                    it["residuals"] = mod.residual_summary(xv, blocks, mblocks, E_sum, par)
                    it["x_vector"] = [float(v) for v in xv]
                rr[f"m11_CLARABEL_fixed_p_{pfix}" + ("_scaled" if scaled else "_unscaled")] = it
    return rr


# ---------------------------------------------------------------------------
# generic artifact / submission audit
# ---------------------------------------------------------------------------
REQUIRED_SUBMISSION_FIELDS = [
    "agent", "pod", "seat", "claim", "status", "scripts", "outputs", "files",
    "falsifier", "closed_bucket_check", "evidence", "verified_by",
]
ALLOWED_STATUS = {
    "proved (Lean)", "proved (written proof)", "computer-assisted (exact arithmetic)",
    "numerical", "refuted", "conjecture", "killed",
}


def _safe_scan_for_solver(o, acc):
    if isinstance(o, dict):
        for k, v in o.items():
            kl = str(k).lower()
            if isinstance(v, str) and ("clarabel" in v.lower() or "scs" in v.lower()):
                if any(t in kl for t in ("solver", "status", "backend", "tag")):
                    acc.append(f"{k}={v}")
            _safe_scan_for_solver(v, acc)
    elif isinstance(o, list):
        for v in o:
            _safe_scan_for_solver(v, acc)


def _find_json_files(d: Path):
    return sorted(p for p in d.rglob("*.json") if p.is_file())


# ---- adapter for campaign shared-verifier `npa_degree4` manifests --------
NPA_LEVEL = 4
NPA_GAP_TOL = 1e-6
NPA_RESIDUAL_TOL = 1e-6
NPA_PSD_TOL = 1e-7
NPA_EIG_MATCH_TOL = 1e-6
NPA_MIN_MARGIN = 1e-6


def _is_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and np.isfinite(x)


def _extract_solver_names_npa(obj):
    names = []
    def add(v):
        if isinstance(v, str):
            names.append(v)
        elif isinstance(v, list):
            for item in v:
                if isinstance(item, str):
                    names.append(item)
                elif isinstance(item, dict):
                    for k in ("name", "solver", "solver_name"):
                        if isinstance(item.get(k), str):
                            names.append(item[k])
        elif isinstance(v, dict):
            for k in ("name", "solver", "solver_name", "names", "solvers", "used"):
                if k in v:
                    add(v[k])
    for key in ("solver", "solver_name", "solvers", "solver_names", "solvers_used"):
        if key in obj:
            add(obj[key])
    return names


def _load_declared_matrix_check(entry, base: Path, notes: list):
    """Load a declared matrix entry and recompute its spectral min eigenvalue.

    entry: {"path","sha256"?, "shape"?, "dtype"?, "key"?, "min_eigenvalue"?}
    or {"matrix": [[...]]}.  Returns dict or raises.
    """
    if not isinstance(entry, dict):
        raise ArrayLoadError("matrix entry is not a dict")
    rec: dict = {"path": entry.get("path", entry.get("file")), "sha256_verified": None,
                 "shape_matches": None, "dtype_matches": None}
    if "matrix" in entry:
        M = np.asarray(resolve_array({"value": entry["matrix"]}, base, notes))
    elif "path" in entry or "file" in entry:
        p = _verify_ref(entry, base, notes)
        rec["path"] = str(p)
        rec["sha256_verified"] = ("sha256" in entry and entry["sha256"] is not None)
        if p.suffix == ".npz":
            with np.load(p, allow_pickle=False) as z:
                keys = list(z.keys())
            key = entry.get("key") or (keys[0] if len(keys) == 1 else None)
            if key is None:
                raise ArrayLoadError(f"npz {p} needs key; keys={keys}")
            with np.load(p, allow_pickle=False) as z:
                M = np.asarray(z[key])
            rec["key"] = key
        elif p.suffix == ".npy":
            M = np.asarray(np.load(p, allow_pickle=False))
        else:
            raise ArrayLoadError(f"unsupported matrix suffix {p.suffix}")
        rec["shape"] = list(M.shape)
        rec["dtype"] = str(M.dtype)
        if "shape" in entry:
            rec["shape_matches"] = (list(M.shape) == [int(s) for s in entry["shape"]])
        if "dtype" in entry:
            rec["dtype_matches"] = (str(M.dtype) == str(entry["dtype"]))
    else:
        raise ArrayLoadError("matrix entry has neither path nor matrix")
    if M.ndim != 2 or M.shape[0] != M.shape[1]:
        raise ArrayLoadError(f"matrix is not square 2-D: shape {M.shape}")
    if not np.all(np.isfinite(M)):
        raise ArrayLoadError("matrix has non-finite entries")
    ev = np.linalg.eigvalsh(0.5 * (M + np.conjugate(np.swapaxes(M, -1, -2))))
    rec["size"] = int(M.shape[0])
    rec["min_eigenvalue_recomputed"] = float(ev[0])
    rec["max_eigenvalue_recomputed"] = float(ev[-1])
    rec["hermiticity_err"] = float(np.max(np.abs(M - np.conjugate(np.swapaxes(M, -1, -2)))))
    rec["min_eigenvalue_declared"] = entry.get("min_eigenvalue")
    if _is_num(entry.get("min_eigenvalue")):
        rec["min_eigenvalue_claim_matches"] = bool(
            abs(float(ev[0]) - float(entry["min_eigenvalue"]))
            <= NPA_EIG_MATCH_TOL * max(1.0, abs(float(ev[0]))))
    else:
        rec["min_eigenvalue_claim_matches"] = None
    return rec


def evaluate_npa_degree4(manifest_path: Path):
    """Independent red-team evaluation of a campaign `npa_degree4` manifest."""
    obj = load_json(manifest_path)
    base = manifest_path.parent
    notes: list = []
    out = {"schema": "npa_degree4_independent", "path": str(manifest_path),
           "manifest_sha256": sha256_file(manifest_path),
           "claim_id": obj.get("claim_id", obj.get("witness_id", obj.get("id"))),
           "checks": []}
    problems = []
    flags = []
    # kind / claim type / level / definition
    kind = obj.get("manifest_kind", obj.get("kind"))
    out["manifest_kind"] = kind
    if kind != "npa_degree4":
        problems.append(f"manifest_kind={kind!r} != npa_degree4")
    claim_type_raw = obj.get("claim_type")
    claim_type = (claim_type_raw.strip().lower() if isinstance(claim_type_raw, str)
                  else ("upper" if any(s in str(obj.get("claim", "")).lower()
                                       for s in ("<=", "upper", "exclude")) else "diagnostic"))
    out["claim_type"] = claim_type
    level = obj.get("level", obj.get("npa_level", obj.get("degree", obj.get("moment_degree"))))
    out["level"] = level
    if not (isinstance(level, int) and not isinstance(level, bool) and level == NPA_LEVEL):
        problems.append(f"level={level!r} != 4")
    definition = obj.get("definition")
    has_def = (isinstance(definition, str) and bool(definition.strip())) or (
        isinstance(definition, (dict, list)) and len(definition) > 0) or all(
        k in obj for k in ("moment_basis", "localizers"))
    out["definition_present"] = bool(has_def)
    if not has_def:
        problems.append("missing definition")
    # solver discipline
    names = sorted({s.strip().upper() for s in _extract_solver_names_npa(obj)
                    if isinstance(s, str) and s.strip()})
    out["solver_names"] = names
    solver_obj = obj.get("solver") if isinstance(obj.get("solver"), dict) else {}
    scs_flag = bool(obj.get("scs_only")) or bool(obj.get("only_scs")) or bool(
        obj.get("scs_only_claim")) or bool(solver_obj.get("scs_only")) or bool(
        solver_obj.get("only_scs"))
    out["scs_only_flag"] = scs_flag
    clarabel_only = (names == ["CLARABEL"]) and not scs_flag
    if not clarabel_only:
        problems.append(f"solver discipline fails: names={names}, scs_only_flag={scs_flag}")
        if any("SCS" in n for n in names):
            flags.append("SCS mentioned in solver fields")
    out["solver_status"] = solver_obj.get("status", obj.get("status"))
    out["solver_discipline"] = "clarabel_only" if clarabel_only else "rejected"
    # objectives
    objectives = obj.get("objectives") if isinstance(obj.get("objectives"), dict) else {}
    primal = objectives.get("primal", objectives.get("primal_objective",
             obj.get("primal_objective", obj.get("primal"))))
    dual = objectives.get("dual", objectives.get("dual_objective",
           obj.get("dual_objective", obj.get("dual"))))
    out["primal_objective"] = primal
    out["dual_objective"] = dual
    p_ok, d_ok = _is_num(primal), _is_num(dual)
    if not (p_ok and d_ok):
        problems.append("primal/dual objectives missing or non-numeric")
        gap = None
        gap_tol = None
        gap_ok = False
    else:
        gap = abs(float(primal) - float(dual))
        gap_tol = NPA_GAP_TOL * max(1.0, abs(float(primal)), abs(float(dual)))
        gap_ok = gap <= gap_tol
        out["primal_dual_gap_recomputed"] = gap
        out["primal_dual_gap_tol"] = gap_tol
        if not gap_ok:
            problems.append(f"primal/dual gap {gap:.3e} > tol {gap_tol:.3e}")
        for key in ("primal_dual_gap", "gap"):
            if key in objectives and _is_num(objectives[key]):
                if abs(float(objectives[key]) - gap) > 1e-6 * max(1.0, gap):
                    problems.append(f"claimed objectives.{key} inconsistent with gap")
    # residuals: claimed-only unless raw data exists
    residuals = obj.get("residuals")
    res_dict = {}
    if isinstance(residuals, dict):
        for k, v in residuals.items():
            if _is_num(v):
                res_dict[k] = float(v)
            elif isinstance(v, dict):
                for kk, vv in v.items():
                    if _is_num(vv):
                        res_dict[f"{k}.{kk}"] = float(vv)
    elif _is_num(residuals):
        res_dict["residual"] = float(residuals)
    out["residuals_declared"] = res_dict
    res_ok = bool(res_dict) and all(0.0 <= v <= NPA_RESIDUAL_TOL for v in res_dict.values())
    out["residuals_bounded_claimed"] = bool(res_ok)
    if not res_ok:
        problems.append("residuals missing/negative/above 1e-6")
    # locate raw solution data for independent recomputation
    raw_keys = [k for k in ("x_vector", "primal_vector", "dual_vector", "dual_blocks",
                            "sdp_description", "equalities", "psd_blocks")
                if k in obj]
    out["raw_solution_keys_present"] = raw_keys
    out["residuals_independently_recomputed"] = False
    if raw_keys:
        flags.append("raw data keys present; manual/structured adapter needed to recompute residuals")
    else:
        flags.append("residuals and objectives are manifest claims only: no primal x, "
                     "no SDP affine description and no dual multipliers are stored, so "
                     "they cannot be independently recomputed from the manifest alone")
    # declared eigenvalues
    psd_raw = obj.get("psd_min_eigenvalues", obj.get("psd"))
    psd_vals = {}
    if isinstance(psd_raw, dict):
        for k, v in psd_raw.items():
            if _is_num(v):
                psd_vals[k] = float(v)
            elif isinstance(v, dict):
                for kk, vv in v.items():
                    if _is_num(vv):
                        psd_vals[f"{k}.{kk}"] = float(vv)
    elif _is_num(psd_raw):
        psd_vals["psd"] = float(psd_raw)
    out["psd_min_eigenvalues_declared"] = psd_vals
    psd_ok = bool(psd_vals) and all(v >= -NPA_PSD_TOL for v in psd_vals.values())
    out["psd_declared_ok"] = bool(psd_ok)
    if not psd_ok:
        problems.append("psd_min_eigenvalues missing/below -1e-7")
    # top-level matrices
    top_matrices = obj.get("matrices", [])
    top_loaded = []
    if isinstance(top_matrices, list):
        for i, entry in enumerate(top_matrices):
            try:
                top_loaded.append(_load_declared_matrix_check(entry, base, notes))
            except Exception as exc:
                problems.append(f"matrices[{i}]: {type(exc).__name__}: {exc}")
    else:
        problems.append("matrices is not a list")
    out["matrices_recomputed"] = top_loaded
    if top_matrices and top_loaded:
        mn = min(m["min_eigenvalue_recomputed"] for m in top_loaded)
        out["matrices_min_eigenvalue_recomputed"] = mn
        if mn < -NPA_PSD_TOL:
            problems.append(f"top-level matrix min eig {mn:.3e} < -1e-7")
        for i, m in enumerate(top_loaded):
            if m["sha256_verified"] is False:
                flags.append(f"matrices[{i}] has no sha256 recorded")
            if m["shape_matches"] is False or m["dtype_matches"] is False:
                problems.append(f"matrices[{i}] shape/dtype mismatch")
    # dual receipt
    receipt = obj.get("dual_receipt")
    out["dual_receipt_present"] = isinstance(receipt, dict)
    receipt_res = {"present": isinstance(receipt, dict)}
    computed_min_eig = None
    if isinstance(receipt, dict):
        rec_mats = receipt.get("matrices", [])
        rec_loaded = []
        if isinstance(rec_mats, list):
            for i, entry in enumerate(rec_mats):
                try:
                    rec_loaded.append(_load_declared_matrix_check(entry, base, notes))
                except Exception as exc:
                    problems.append(f"dual_receipt.matrices[{i}]: {type(exc).__name__}: {exc}")
        else:
            problems.append("dual_receipt.matrices is not a list")
        receipt_res["matrices_recomputed"] = rec_loaded
        eig_list = receipt.get("eigenvalues", receipt.get("dual_eigenvalues"))
        eig_vals = []
        if isinstance(eig_list, list) and eig_list:
            eig_vals = [float(x) for x in eig_list if _is_num(x)]
            if len(eig_vals) != len(eig_list):
                problems.append("dual_receipt.eigenvalues has non-numeric entries")
            else:
                receipt_res["eigenvalues_min"] = min(eig_vals)
                if min(eig_vals) < -NPA_PSD_TOL:
                    problems.append(f"dual_receipt eigenvalues min {min(eig_vals):.3e} < -1e-7")
        elif eig_list is not None:
            problems.append("dual_receipt.eigenvalues non-empty list required")
        cands = []
        if rec_loaded:
            cands.append(min(m["min_eigenvalue_recomputed"] for m in rec_loaded))
        if eig_vals:
            cands.append(min(eig_vals))
        if cands:
            computed_min_eig = min(cands)
            receipt_res["computed_min_eigenvalue"] = computed_min_eig
        if not cands:
            problems.append("dual_receipt has no matrices or eigenvalues")
        claimed_min = receipt.get("claimed_min_eigenvalue", receipt.get("min_eigenvalue"))
        if claimed_min is not None:
            if _is_num(claimed_min) and computed_min_eig is not None:
                ok = abs(float(claimed_min) - computed_min_eig) <= NPA_EIG_MATCH_TOL * max(
                    1.0, abs(computed_min_eig))
                receipt_res["claimed_min_eigenvalue_matches"] = bool(ok)
                if not ok:
                    problems.append("dual_receipt.claimed_min_eigenvalue mismatch")
            else:
                problems.append("claimed_min_eigenvalue invalid while computed exists")
        claimed_dual = receipt.get("claimed_dual_objective", receipt.get("dual_objective"))
        if claimed_dual is not None:
            if _is_num(claimed_dual) and d_ok:
                ok = abs(float(claimed_dual) - float(dual)) <= NPA_GAP_TOL * max(
                    1.0, abs(float(dual)), abs(float(claimed_dual)))
                receipt_res["claimed_dual_objective_matches"] = bool(ok)
                if not ok:
                    problems.append("dual_receipt.claimed_dual_objective mismatch")
            else:
                problems.append("claimed_dual_objective non-numeric or no dual objective")
        threshold = receipt.get("threshold", obj.get("threshold", 11.0))
        receipt_res["threshold"] = threshold
        if not _is_num(threshold):
            problems.append("dual_receipt.threshold non-numeric")
        elif d_ok:
            thr = float(threshold)
            margin = thr - float(dual)
            receipt_res["margin_recomputed"] = margin
            if claim_type == "upper":
                ok = margin >= NPA_MIN_MARGIN
                receipt_res["margin_ge_1e-6"] = bool(ok)
                if not ok:
                    problems.append(f"dual threshold margin {margin:.3e} < 1e-6")
                claimed_margin = receipt.get("margin")
                if claimed_margin is not None:
                    if _is_num(claimed_margin):
                        okm = abs(float(claimed_margin) - margin) <= NPA_EIG_MATCH_TOL * max(
                            1.0, abs(margin))
                        receipt_res["claimed_margin_matches"] = bool(okm)
                        if not okm:
                            problems.append("dual_receipt.claimed_margin mismatch")
                    else:
                        problems.append("claimed margin non-numeric")
            claimed_bound = obj.get("claimed_bound", obj.get("claimed_upper_bound"))
            if claimed_bound is not None and _is_num(claimed_bound):
                if float(claimed_bound) < float(dual) - NPA_EIG_MATCH_TOL * max(
                        1.0, abs(float(dual))):
                    problems.append("claimed_bound smaller than dual objective")
        # completeness of dual receipt as a real dual certificate
        receipt_res["full_dual_feasibility_recomputed"] = False
        flags.append("dual_receipt gives PSD matrix eigenvalues only; dual affine "
                     "stationarity/equality multipliers (y, Z_k vs block coefficients) "
                     "are not stored, so full dual feasibility is NOT independently verified")
        for i, m in enumerate(rec_loaded):
            if m["sha256_verified"] is False:
                flags.append(f"dual_receipt.matrices[{i}] has no sha256 recorded")
            if m["shape_matches"] is False or m["dtype_matches"] is False:
                problems.append(f"dual_receipt.matrices[{i}] shape/dtype mismatch")
    out["dual_receipt"] = receipt_res
    out["hash_and_shape_notes"] = notes
    out["problems"] = problems
    out["red_team_flags"] = flags
    # overall verdict
    if problems:
        out["receipt_level"] = "manifest_fail"
    elif claim_type == "upper" and clarabel_only:
        out["receipt_level"] = "manifest_pass_upper_exclusion_numerical_only"
    else:
        out["receipt_level"] = "manifest_pass_non_certificate"
    out["accepted_as_exact_certificate_by_this_checker"] = False
    out["note"] = ("manifest-level acceptance is a numerical receipt (CLARABEL, float64). "
                   "This checker does not promote it to an exact proof; raw primal/dual "
                   "vectors/SDP description are required for independent residual recomputation.")
    return out


def _candidate_receipts(d: Path):
    """Heuristically find SDP-receipt-shaped JSON outputs."""
    cands = []
    for p in _find_json_files(d):
        if "selftest_fixtures" in str(p):
            continue
        try:
            obj = load_json(p)
        except Exception:
            continue
        if not isinstance(obj, dict):
            continue
        keys = set(obj.keys())
        looks = False
        why = []
        for k in ("psd_blocks", "blocks", "dual", "x_vector", "solution", "equalities", "solver"):
            if k in keys:
                looks = True
                why.append(k)
        if obj.get("schema") == "sdp_receipt_v1":
            cands.append({"path": str(p), "schema": "sdp_receipt_v1", "keys_hit": why})
            continue
        if obj.get("manifest_kind") == "npa_degree4" or obj.get("kind") == "npa_degree4":
            cands.append({"path": str(p), "schema": "npa_degree4",
                          "claim_id": obj.get("claim_id"),
                          "claim_type": obj.get("claim_type")})
            continue
        # nested search for solver/status data
        found = []
        def _find_nested(o, prefix=""):
            if isinstance(o, dict):
                for k, v in o.items():
                    if k in ("psd_blocks", "x_vector", "dual", "equality_residual",
                             "min_eig", "solver"):
                        found.append(prefix + k)
                    if isinstance(v, dict) and len(found) < 50:
                        _find_nested(v, prefix + k + "/")
        _find_nested(obj)
        if found and looks:
            cands.append({"path": str(p), "schema": "unknown_heuristic",
                          "keys_hit": sorted(set(why + found))[:20]})
    return cands


def scan_agent_dir(d: Path, upper_root: Path):
    """Inventory one agent directory and audit submission/artifacts."""
    rec: dict = {"agent_dir": str(d), "exists": d.exists()}
    if not d.exists():
        rec["status"] = "missing"
        return rec
    files = sorted(p for p in d.rglob("*") if p.is_file())
    inv = []
    for p in files:
        rel = str(p.relative_to(d))
        inv.append({"path": rel, "size": p.stat().st_size,
                    "mtime": p.stat().st_mtime, "sha256": sha256_file(p)
                    if p.stat().st_size < 50_000_000 else "skipped_large"})
    rec["files"] = inv
    rec["n_files"] = len(inv)
    rec["n_py"] = sum(1 for x in inv if x["path"].endswith(".py"))
    rec["n_json"] = sum(1 for x in inv if x["path"].endswith(".json"))
    rec["n_npy_npz"] = sum(1 for x in inv if x["path"].endswith((".npy", ".npz")))
    rec["has_readme"] = any(x["path"].lower() == "readme.md" for x in inv)
    rec["has_submission"] = any(x["path"] == "submission.json" for x in inv)
    rec["pycache_or_pyc"] = [x["path"] for x in inv
                             if "__pycache__" in x["path"] or x["path"].endswith(".pyc")]
    # ---- submission.json ----
    subp = d / "submission.json"
    sub = None
    if subp.exists():
        try:
            sub = load_json(subp)
        except Exception as exc:
            rec["submission_parse_error"] = f"{type(exc).__name__}: {exc}"
    rec["submission_present"] = sub is not None
    if isinstance(sub, dict):
        rec["submission_fields_present"] = [k for k in REQUIRED_SUBMISSION_FIELDS if k in sub]
        rec["submission_missing_fields"] = [k for k in REQUIRED_SUBMISSION_FIELDS
                                            if k not in sub]
        rec["submission_agent"] = sub.get("agent")
        rec["submission_pod"] = sub.get("pod")
        rec["submission_seat"] = sub.get("seat")
        rec["submission_status"] = sub.get("status")
        rec["submission_claim"] = sub.get("claim")
        rec["submission_evidence"] = sub.get("evidence")
        rec["submission_falsifier"] = sub.get("falsifier")
        rec["submission_closed_bucket_check"] = sub.get("closed_bucket_check")
        rec["submission_verified_by"] = sub.get("verified_by")
        rec["submission_status_valid"] = sub.get("status") in ALLOWED_STATUS
        # referenced files existence check
        import glob as _glob
        refmiss = []
        def _collect_refs(x):
            if isinstance(x, str):
                return [x]
            if isinstance(x, list):
                out = []
                for y in x:
                    out += _collect_refs(y)
                return out
            if isinstance(x, dict):
                out = []
                for y in x.values():
                    out += _collect_refs(y)
                return out
            return []
        for fld in ("scripts", "outputs", "files"):
            for s in _collect_refs(sub.get(fld, [])):
                s = s.strip()
                base_s = s.split("::")[0].split(" (")[0]
                file_like = (base_s.endswith((".py", ".json", ".txt", ".md", ".npy",
                                              ".npz", ".log", ".csv", ".tar", ".gz"))
                             or ("/" in base_s and " " not in base_s))
                if not file_like:
                    continue
                cand = d / base_s
                found = cand.exists()
                if not found and any(ch in base_s for ch in "*?["):
                    found = bool(_glob.glob(str(d / base_s))) or bool(
                        _glob.glob(str(upper_root / base_s)))
                if not found:
                    if not (upper_root / base_s).exists():
                        refmiss.append({"field": fld, "ref": s})
        rec["submission_missing_refs"] = refmiss
        # solver tags in submission text
        solver_acc = []
        _safe_scan_for_solver(sub, solver_acc)
        rec["submission_solver_tags"] = sorted(set(solver_acc))[:20]
        rec["submission_mentions_clarabel"] = (
            "clarabel" in json.dumps(sub, default=str).lower())
    # ---- scripts: static compile check under locked interpreter ----------
    py_files = [p for p in files if p.suffix == ".py"]
    compile_results = []
    for p in py_files:
        src_l = ""
        try:
            src = p.read_text(encoding="utf-8")
            src_l = src.lower()
            ast.parse(src, filename=str(p))
            compile(src, str(p), "exec")
            ok, err = True, None
        except Exception as exc:
            ok, err = False, f"{type(exc).__name__}: {exc}"
        # static solver mentions
        compile_results.append({"path": str(p.relative_to(d)), "compiles": ok,
                                "error": err,
                                "mentions_scs": ("scs" in src_l),
                                "mentions_clarabel": ("clarabel" in src_l),
                                "has_main_guard": ("__main__" in src_l)})
    rec["scripts_static"] = compile_results
    # ---- candidate SDP receipts ------------------------------------------
    rec["candidate_receipts"] = _candidate_receipts(d)
    # evaluate explicit sdp_receipt_v1 manifests
    evaluated = []
    for c in rec["candidate_receipts"]:
        if c["schema"] == "sdp_receipt_v1":
            try:
                obj = load_json(Path(c["path"]))
                ev = evaluate_receipt(obj, Path(c["path"]).parent)
                evaluated.append({"path": c["path"], "result": ev})
            except Exception as exc:
                evaluated.append({"path": c["path"],
                                  "error": f"{type(exc).__name__}: {exc}"})
        elif c["schema"] == "npa_degree4":
            try:
                ev = evaluate_npa_degree4(Path(c["path"]))
                evaluated.append({"path": c["path"], "result": ev})
            except Exception as exc:
                evaluated.append({"path": c["path"],
                                  "error": f"{type(exc).__name__}: {exc}"})
    rec["evaluated_receipts"] = evaluated
    # ---- claim-language samples from JSON outputs -------------------------
    import re as _re
    claim_hits = []
    pat = _re.compile(r"(certif|proved|proof|exclud|infeasib|upper bound|alpha\*?\s*(?:=|<=|≤)\s*10)", _re.I)
    def _scan_claims(o, jp):
        if len(claim_hits) >= 40:
            return
        if isinstance(o, dict):
            for k, v in o.items():
                if isinstance(v, str) and pat.search(v):
                    # skip obvious negative contexts
                    if _re.search(r"\b(not|no|never|without|non|cannot|can't|un)\b[\w\s-]{0,20}"
                                  r"(certif|proved|proof|exclud)", v, _re.I):
                        continue
                    claim_hits.append({"json": jp, "key": str(k), "text": v[:400]})
                else:
                    _scan_claims(v, jp)
        elif isinstance(o, list):
            for v in o:
                _scan_claims(v, jp)
    for p in files:
        if p.suffix != ".json" or p.stat().st_size > 2_000_000:
            continue
        if "selftest_fixtures" in str(p):
            continue
        try:
            obj = load_json(p)
        except Exception:
            continue
        _scan_claims(obj, str(p.relative_to(d)))
    rec["claim_language_samples"] = claim_hits
    # ---- sidecar hash files ----------------------------------------------
    hash_files = {}
    for p in files:
        if p.name.lower() in ("sha256sums.txt", "hashes.json", "manifest_hashes.json",
                              "checksums.sha256", "sha256.txt"):
            hash_files[str(p.relative_to(d))] = p.stat().st_size
    rec["hash_sidecars"] = hash_files
    rec["status"] = "present"
    return rec


def scope_audit(upper_root: Path, agents_root: Path):
    """Observable scope check: locations, pycache, mtimes outside agent dirs."""
    res: dict = {"upper_root": str(upper_root), "agents_root": str(agents_root)}
    if not upper_root.exists():
        res["status"] = "missing upper root"
        return res
    expected_agent_dirs = {f"lq-p4u-w{i:02d}" for i in range(1, 12)}
    actual = {p.name for p in agents_root.iterdir() if p.is_dir()} if agents_root.exists() else set()
    res["expected_agent_dirs"] = sorted(expected_agent_dirs)
    res["actual_agent_dirs"] = sorted(actual)
    res["unexpected_agent_dirs"] = sorted(actual - expected_agent_dirs)
    # all files in upper tree, classified
    allowed_prefixes = [agents_root / f"lq-p4u-w{i:02d}" for i in range(1, 12)]
    # ROSTER lists the lead's own directory as agents/lq-pod4-upper (inside agents/).
    allowed_prefixes.append(agents_root / "lq-pod4-upper")
    outside = []
    for p in sorted(upper_root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(upper_root)
        inside = any(str(p).startswith(str(pref) + os.sep) or p == pref
                     for pref in allowed_prefixes)
        if not inside and p.name not in (
                "COORDINATION.md", "ROUPER_REPORT.md", "ROUPER_REPORT.json",
                "ROSTER.json", "ROSTER.md", "README.md", "audit_notes.md"):
            outside.append({"path": str(rel), "size": p.stat().st_size,
                            "mtime": p.stat().st_mtime})
    res["files_outside_agent_dirs"] = outside
    res["pycache_pyc_anywhere"] = [str(p.relative_to(upper_root))
                                   for p in upper_root.rglob("*")
                                   if p.is_file() and ("__pycache__" in str(p) or p.suffix == ".pyc")]
    # old campaign read-only check: mtimes must predate this session
    old = OLD_CAMPAIGN
    old_mod = []
    if old.exists():
        for p in old.rglob("*"):
            if p.is_file() and p.stat().st_mtime > time.time() - 3600:
                old_mod.append({"path": str(p.relative_to(old)),
                                "mtime": p.stat().st_mtime})
    res["old_campaign_files_modified_last_hour"] = old_mod
    return res


# ---------------------------------------------------------------------------
# audit driver
# ---------------------------------------------------------------------------
def _latest_mtime(d: Path):
    if not d.exists():
        return None
    ms = [p.stat().st_mtime for p in d.rglob("*") if p.is_file()]
    return max(ms) if ms else None


def replay_agent_scripts(agent_name: str, d: Path, timeout: int = 300):
    """Copy an agent dir into our replay/ sandbox and run verification scripts.

    Only scripts whose names suggest a verifier/checker/receipt/audit/selftest
    are run; everything else is compile-checked only.  The original directory
    is never executed in or written to.
    """
    import shutil
    replay_root = HERE / "replay" / agent_name
    if replay_root.exists():
        shutil.rmtree(replay_root)
    replay_root.mkdir(parents=True, exist_ok=True)
    src = replay_root / "src"
    shutil.copytree(d, src, dirs_exist_ok=True)
    keys = ("verify", "check", "receipt", "audit", "selftest", "test_")
    cand = []
    for p in sorted(src.rglob("*.py")):
        nm = p.name.lower()
        if any(k in nm for k in keys):
            cand.append(p)
    results = []
    env = dict(os.environ)
    env.update({"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1",
                "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"})
    for p in cand:
        rel = str(p.relative_to(src))
        t0 = time.time()
        try:
            cp = subprocess.run([LOCKED_PYTHON, "-B", "-W", "error", str(p)],
                                cwd=str(p.parent), env=env, capture_output=True,
                                text=True, timeout=timeout)
            rc_ = cp.returncode
            out_tail = cp.stdout[-3000:]
            err_tail = cp.stderr[-3000:]
        except subprocess.TimeoutExpired as exc:
            rc_ = "timeout"
            out_tail = (exc.stdout or b"")[-1000:].decode("utf-8", "replace") if isinstance(exc.stdout, bytes) else str(exc.stdout or "")[-1000:]
            err_tail = f"timeout after {timeout}s"
        results.append({"script": rel, "returncode": rc_, "elapsed_s": time.time() - t0,
                        "stdout_tail": out_tail, "stderr_tail": err_tail})
        try:
            dump_json(results, HERE / "outputs" / "replay" / f"{agent_name}.json")
        except Exception:
            pass
    return {"sandbox": str(replay_root), "candidates": [str(p.relative_to(src)) for p in cand],
            "results": results}


LOCKED_PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
SHARED_VERIFIER = (ROOT / "research" / "08_open_exploration" /
                   "2026-12-21_144agent-lower-and-quantum-breakthrough" /
                   "checks" / "verify_lower_and_quantum.py")


def run_shared_verifier(manifest_path: Path, outdir: Path):
    """Invoke Pod 6's shared verifier on one manifest (locked Python/env)."""
    if not SHARED_VERIFIER.exists():
        return {"error": f"shared verifier missing: {SHARED_VERIFIER}"}
    env = dict(os.environ)
    env.update({"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1",
                "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"})
    cmd = [LOCKED_PYTHON, "-B", "-W", "error", str(SHARED_VERIFIER),
           "--manifest", str(manifest_path)]
    t0 = time.time()
    try:
        cp = subprocess.run(cmd, cwd=str(SHARED_VERIFIER.parent.parent),
                            env=env, capture_output=True, text=True, timeout=900)
        out = {"cmd": cmd, "returncode": cp.returncode,
               "elapsed_s": time.time() - t0,
               "stderr_tail": cp.stderr[-2000:]}
        try:
            rep = json.loads(cp.stdout)
            out["report"] = rep
            res0 = (rep.get("results") or [{}])[0]
            out["summary"] = {
                "ok": rep.get("ok"), "accepted": res0.get("accepted"),
                "status": res0.get("status"),
                "failed_checks": [c["name"] for c in res0.get("checks", []) if not c.get("ok")],
                "n_checks": len(res0.get("checks", [])),
            }
            # dump report inside own outputs only
            try:
                rel = manifest_path.name
                dump_json(rep, outdir / (rel + ".shared_verifier.json"))
            except Exception:
                pass
        except Exception as exc:
            out["parse_error"] = f"{type(exc).__name__}: {exc}"
            out["stdout_tail"] = cp.stdout[-2000:]
        return out
    except subprocess.TimeoutExpired:
        return {"cmd": cmd, "error": "timeout", "elapsed_s": time.time() - t0}
    except Exception as exc:
        return {"cmd": cmd, "error": f"{type(exc).__name__}: {exc}"}


def run_audit(upper_root: Path, include_baseline: bool = True, run_shared: bool = True):
    t0 = time.time()
    agents_root = upper_root / "agents"
    audit = {
        "meta": {
            "checker": "receipt_checker.py", "version": CHECKER_VERSION,
            "generated_unix": time.time(), "generated_iso": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "numpy": np.__version__,
            "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES"),
            "openblas_threads": os.environ.get("OPENBLAS_NUM_THREADS"),
            "omp_threads": os.environ.get("OMP_NUM_THREADS"),
            "upper_root": str(upper_root),
            "cwd": os.getcwd(),
            "scope_note": ("only upper-half agent directories and the old campaign "
                           "baseline (read-only) are read; lower/ and other pods are not read"),
        },
        "solver_versions": {},
        "baseline": None,
        "agents": {},
        "scope": None,
        "summary": {},
    }
    try:
        import clarabel  # type: ignore
        audit["solver_versions"]["clarabel"] = getattr(clarabel, "__version__", "unknown")
    except Exception as exc:
        audit["solver_versions"]["clarabel"] = f"import_error: {exc}"
    try:
        import scs  # type: ignore
        audit["solver_versions"]["scs"] = getattr(scs, "__version__", "unknown")
    except Exception as exc:
        audit["solver_versions"]["scs"] = f"import_error: {exc}"
    try:
        import cvxpy
        audit["solver_versions"]["cvxpy"] = cvxpy.__version__
    except Exception as exc:
        audit["solver_versions"]["cvxpy"] = f"import_error: {exc}"

    if include_baseline:
        try:
            audit["baseline"] = baseline_receipt_check(run_rerun=False)
        except Exception as exc:
            audit["baseline"] = {"error": f"{type(exc).__name__}: {exc}"}
        # attach summaries of any saved fresh-CLARABEL rerun outputs
        fresh_summary = {}
        f1 = HERE / "outputs" / "baseline_clarabel_fresh.json"
        if f1.exists():
            try:
                d1 = load_json(f1)
                for k, v in (d1.get("runs") or {}).items():
                    r = v.get("residuals") or {}
                    fresh_summary["old_wrapper:" + k] = {
                        "status": (v.get("solve") or {}).get("status"),
                        "warnings": [(w or "")[:160] for w in
                                     (v.get("solve") or {}).get("warnings", [])],
                        "elapsed_s": v.get("elapsed_s"),
                        "x_value_available": v.get("x_value_available"),
                        "prob_value": v.get("prob_value"),
                        "p": r.get("p"),
                        "worst_block_eig": (min((x["min_eig"] for x in
                                                 r.get("block_min_eigs", {}).values()),
                                                default=None)),
                        "max_abs_equality_residual": r.get("sum_constraint_max_abs_residual"),
                    }
            except Exception as exc:
                fresh_summary["old_wrapper_error"] = f"{type(exc).__name__}: {exc}"
        f2 = HERE / "outputs" / "baseline_receipt.json"
        if f2.exists():
            try:
                d2 = load_json(f2)
                for k, v in (d2.get("fresh_reruns") or {}).items():
                    r = v.get("residuals") or {}
                    fresh_summary["strict_werror:" + k] = {
                        "status": v.get("status"),
                        "warnings": [(w or "")[:160] for w in v.get("warnings", [])],
                        "elapsed_s": v.get("elapsed_s"),
                        "x_value_available": v.get("x_value_available"),
                        "prob_value": v.get("prob_value"),
                        "p": r.get("p"),
                        "worst_block_eig": (min((x["min_eig"] for x in
                                                 r.get("block_min_eigs", {}).values()),
                                                default=None) if r else None),
                    }
            except Exception as exc:
                fresh_summary["strict_werror_error"] = f"{type(exc).__name__}: {exc}"
        audit["baseline_fresh_summary"] = fresh_summary

    for i in range(1, 12):
        name = f"lq-p4u-w{i:02d}"
        d = agents_root / name
        try:
            audit["agents"][name] = scan_agent_dir(d, upper_root)
        except Exception as exc:
            audit["agents"][name] = {"agent_dir": str(d),
                                     "error": f"{type(exc).__name__}: {exc}"}

    # ---- independent calls to Pod 6 shared verifier on npa manifests -------
    shared_dir = HERE / "outputs" / "shared_verifier"
    if run_shared:
        for name, rec in audit["agents"].items():
            sv = []
            for c in rec.get("candidate_receipts", []):
                if c.get("schema") == "npa_degree4":
                    r = run_shared_verifier(Path(c["path"]), shared_dir / name)
                    sv.append({"path": c["path"], "shared": r})
            if sv:
                rec["shared_verifier_results"] = sv

    audit["scope"] = scope_audit(upper_root, agents_root)

    # ---- summary ----------------------------------------------------------
    s = {"n_agents_present": 0, "n_submissions": 0, "n_readme": 0,
         "n_scripts": 0, "n_outputs_json": 0,
         "scs_only_flags": [], "overclaim_flags": [], "inconsistencies": [],
         "certified_numerical": [], "primal_feasible_only": [],
         "manifest_pass_upper_numerical_only": [], "manifest_fail": [],
         "receipts_evaluated": 0, "shared_verifier_accepts": []}
    for name, rec in audit["agents"].items():
        if rec.get("status") == "present":
            s["n_agents_present"] += 1
        if rec.get("has_submission"):
            s["n_submissions"] += 1
        if rec.get("has_readme"):
            s["n_readme"] += 1
        s["n_scripts"] += rec.get("n_py", 0)
        s["n_outputs_json"] += rec.get("n_json", 0)
        if rec.get("submission_missing_fields"):
            s["inconsistencies"].append(
                {"agent": name, "kind": "submission_missing_fields",
                 "detail": rec["submission_missing_fields"]})
        if rec.get("submission_status") not in (None,) and not rec.get("submission_status_valid", False):
            s["inconsistencies"].append(
                {"agent": name, "kind": "invalid_status",
                 "detail": rec.get("submission_status")})
        if rec.get("submission_missing_refs"):
            s["inconsistencies"].append(
                {"agent": name, "kind": "submission_missing_refs",
                 "detail": rec["submission_missing_refs"]})
        tags = rec.get("submission_solver_tags", [])
        if (any("SCS" in t.upper() for t in tags)
                and not any("CLARABEL" in t.upper() for t in tags)
                and not rec.get("submission_mentions_clarabel", False)):
            s["scs_only_flags"].append({"agent": name, "tags": tags})
        for ev in rec.get("evaluated_receipts", []):
            s["receipts_evaluated"] += 1
            r = ev.get("result") or {}
            lvl = r.get("receipt_level")
            if lvl == "numerical_certificate_clarabel":
                s["certified_numerical"].append(
                    {"agent": name, "path": ev["path"],
                     "min_eig": r.get("psd_blocks", {}).get("min_eig"),
                     "dual_margin": (r.get("dual") or {}).get("dual_margin"),
                     "gap": (r.get("dual") or {}).get("gap_dual_minus_primal_internal_max")})
            if lvl == "manifest_pass_upper_exclusion_numerical_only":
                s["manifest_pass_upper_numerical_only"].append(
                    {"agent": name, "path": ev["path"], "claim_id": r.get("claim_id"),
                     "dual": r.get("dual_objective"),
                     "margin": (r.get("dual_receipt") or {}).get("margin_recomputed"),
                     "psd_min_recomputed": r.get("matrices_min_eigenvalue_recomputed")
                     if r.get("matrices_min_eigenvalue_recomputed") is not None
                     else (r.get("dual_receipt") or {}).get("computed_min_eigenvalue"),
                     "flags": r.get("red_team_flags")})
            if lvl == "manifest_fail":
                s["manifest_fail"].append(
                    {"agent": name, "path": ev["path"], "problems": r.get("problems")})
            if r.get("overclaim_suspected"):
                s["overclaim_flags"].append({"agent": name, "path": ev["path"],
                                             "flags": r.get("claim_flags")})
        for sv in rec.get("shared_verifier_results", []):
            summ = (sv.get("shared") or {}).get("summary") or {}
            if summ.get("accepted"):
                s["shared_verifier_accepts"].append(
                    {"agent": name, "path": sv["path"], "status": summ.get("status")})
    audit["summary"] = s
    audit["elapsed_s"] = time.time() - t0
    return audit


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--audit", action="store_true",
                    help="scan all upper agents + baseline and write audit JSON")
    ap.add_argument("--upper-root", default=str(DEFAULT_UPPER))
    ap.add_argument("--out", default=str(HERE / "outputs" / "audit.json"))
    ap.add_argument("--check-receipt", default=None,
                    help="evaluate one sdp_receipt_v1 JSON file")
    ap.add_argument("--baseline", action="store_true",
                    help="run baseline recomputation only")
    ap.add_argument("--rerun-baseline", action="store_true",
                    help="fresh in-memory CLARABEL rerun of old SDP (slow ~25s)")
    ap.add_argument("--baseline-out", default=str(HERE / "outputs" / "baseline_receipt.json"))
    ap.add_argument("--replay-agent", default=None,
                    help="copy one agent dir into replay/ and run its verify/check scripts")
    ap.add_argument("--replay-timeout", type=int, default=300)
    args = ap.parse_args(argv)

    if args.replay_agent:
        d = Path(args.upper_root).resolve() / "agents" / args.replay_agent
        out = replay_agent_scripts(args.replay_agent, d, timeout=args.replay_timeout)
        print(json.dumps({"agent": args.replay_agent,
                          "candidates": out["candidates"],
                          "results": [{k: r[k] for k in
                                       ("script", "returncode", "elapsed_s")}
                                      for r in out["results"]]}, indent=2))
        return 0

    if args.check_receipt:
        p = Path(args.check_receipt).resolve()
        obj = load_json(p)
        out = evaluate_receipt(obj, p.parent)
        dump_json(out, Path(args.out))
        print(json.dumps({k: out[k] for k in
                          ("claim_id", "receipt_level", "overclaim_suspected",
                           "solver_discipline") if k in out}, indent=2))
        return 0

    if args.baseline or args.rerun_baseline:
        b = baseline_receipt_check(run_rerun=args.rerun_baseline)
        dump_json(b, Path(args.baseline_out))
        print(json.dumps({"baseline_out": args.baseline_out,
                          "m11_level": b.get("details", {}).get("11", {}).get("receipt_level"),
                          "m11_scs_vs_stored": b.get("details", {}).get("11", {}).get(
                              "m11_scs_0005_vs_stored", {}).get("all_match"),
                          "m11_full_vs_stored": {
                              k: v["match"] for k, v in b.get("details", {}).get("11", {}).get(
                                  "full_matrix_vs_stored", {}).items()},
                          "fresh_reruns": list((b.get("fresh_reruns") or {}).keys())},
                         indent=2, default=_json_default))
        return 0

    if args.audit:
        out = run_audit(Path(args.upper_root).resolve())
        dump_json(out, Path(args.out))
        s = out["summary"]
        print(json.dumps({k: s[k] for k in
                          ("n_agents_present", "n_submissions", "n_readme",
                           "n_scripts", "n_outputs_json", "receipts_evaluated",
                           "certified_numerical", "scs_only_flags", "overclaim_flags")},
                         indent=2, default=_json_default))
        return 0

    ap.print_help()
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
