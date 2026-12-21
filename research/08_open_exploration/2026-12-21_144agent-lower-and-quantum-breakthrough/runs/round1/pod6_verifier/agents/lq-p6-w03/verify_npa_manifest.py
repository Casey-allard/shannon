#!/usr/bin/env python3
"""Independent residual / dual-eigenvalue verifier for CLARABEL-only degree-4
NPA manifests (prototype, task lq-p6-w03).

This module is deliberately independent of CVXPY and of any Pod-4 producer
code.  It uses only the Python standard library and numpy.  It loads the
machine-readable manifest plus the producer's `.npz` data/solution arrays,
rebuilds every primal block from the stored affine coefficients, recomputes
every residual, objective, and eigenvalue, cross-checks the producer's
receipt, and applies the fixed acceptance inequalities documented in
`NPA_DEGREE4_MANIFEST_SCHEMA.md`.

Standard form (all NPA SDPs in this schema are written as MAXIMISATION):

    primal:   maximize   c0 + c^T x
              subject to A_i(x) = A0_i + sum_j x_j A_ij  >=  0   (i = 1..I)
                         E x = d

    dual:     minimize   c0 + sum_i <A0_i, Y_i> + d^T z
              subject to Y_i >= 0,
                         r := c + sum_i A_i^*(Y_i) - E^T z = 0

where A_i^*(Y)_j = <A_ij, Y> = trace(A_ij^T Y).  This matches CVXPY's
`constraint.dual_value` convention for `cp.Maximize` with `A_i(x) >> 0` and
`E @ x == d` (verified numerically in the toy fixtures).

Weak duality: for primal feasible x and dual feasible (Y, z),
    c0 + c^T x = D - sum_i <Y_i, A_i(x)> + r^T x <= D,
so a dual feasible point with dual objective D certifies SDP_opt <= D
(an UPPER bound), and a primal feasible point with objective P certifies
SDP_opt >= P (a LOWER bound).

CLI:
    python verify_npa_manifest.py MANIFEST.json [--json-out OUT.json]

Exit codes: 0 = pass, 1 = fail, 2 = malformed invocation / unreadable file.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np

# ---------------------------------------------------------------------------
# Fixed acceptance constants (schema v1.0).  Do not tune per artifact.
# ---------------------------------------------------------------------------
SCHEMA_VERSION = "npa-degree4-manifest/1.0"
SUPPORTED_SCHEMA_VERSIONS = (SCHEMA_VERSION,)

REQUIRED_DEGREE = 4

ALLOWED_SOLVER_NAME = "CLARABEL"
ALLOWED_SOLVER_STATUS = ("optimal", "optimal_inaccurate")
ALLOWED_BLOCK_ROLES = ("moment", "localizer", "scalar_inequality")
REQUIRED_BLOCK_ROLES = ("moment", "localizer")
ALLOWED_CLAIM_DIRECTIONS = ("upper", "lower")
ALLOWED_RELATIONS = ("<=", "<", ">=", ">")
ALLOWED_BOUND_TYPES = ("relaxation_upper", "restriction_lower", "sdp_optimum")

#: claim.direction -> required certificate.direction, per model.bound_type.
#: "dual" means the dual feasible point bounds SDP_opt from above;
#: "primal" means the primal feasible point bounds SDP_opt from below.
DIRECTION_MAP = {
    "relaxation_upper": {"upper": "dual"},
    "restriction_lower": {"lower": "primal"},
    "sdp_optimum": {"upper": "dual", "lower": "primal"},
}

#: Acceptance inequalities (all must hold; see schema doc for the exact text).
DEFAULT_TOLERANCES = {
    # symmetrized primal and dual block min eigenvalues must be >= -psd
    "psd": 1e-8,
    # ||E x - d||_inf <= eq * max(1, ||d||_inf)
    "eq": 1e-8,
    # ||c + sum_i A_i^*(Y_i) - E^T z||_inf <= stat * stat_scale
    "stat": 1e-8,
    # |P - D| <= gap_rel * max(1, |P|, |D|)
    "gap_rel": 1e-7,
    # reported receipt values must agree with recomputed values:
    # |reported - recomputed| <= receipt * max(1, |recomputed|, |reported|)
    "receipt": 1e-7,
}


def _R(code: str, detail: str = "") -> dict:
    return {"code": code, "detail": str(detail)}


def _is_int(x: Any) -> bool:
    return isinstance(x, int) and not isinstance(x, bool)


def _is_num(x: Any) -> bool:
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        return False
    return math.isfinite(float(x))


def _dget(d: Any, key: str, default: Any = None) -> Any:
    return d.get(key, default) if isinstance(d, dict) else default


# ---------------------------------------------------------------------------
# Structural validation
# ---------------------------------------------------------------------------
def validate_structure(m: Any) -> list[dict]:
    """Validate the manifest JSON structure.  Returns a list of reason dicts."""
    reasons: list[dict] = []
    if not isinstance(m, dict):
        return [_R("manifest_not_object", "top-level JSON value must be an object")]

    sv = m.get("schema_version")
    if sv not in SUPPORTED_SCHEMA_VERSIONS:
        reasons.append(_R("schema_version_invalid", f"got {sv!r}, expected {SCHEMA_VERSION!r}"))
    aid = m.get("artifact_id")
    if not (isinstance(aid, str) and aid.strip()):
        reasons.append(_R("artifact_id_missing", "artifact_id must be a non-empty string"))
    if m.get("kind") != "npa_sdp_certificate":
        reasons.append(_R("kind_invalid", "kind must be 'npa_sdp_certificate'"))
    prov = m.get("provenance")
    if not isinstance(prov, dict) or not (
        isinstance(prov.get("pod"), str) and prov.get("pod").strip()
        and isinstance(prov.get("agent"), str) and prov.get("agent").strip()
    ):
        reasons.append(_R("provenance_missing", "provenance object with non-empty 'pod' and 'agent' strings required"))

    # ---- solver -----------------------------------------------------------
    solver = m.get("solver")
    if not isinstance(solver, dict):
        reasons.append(_R("solver_missing", "solver object required"))
    else:
        name = solver.get("name")
        if isinstance(name, str) and "scs" in name.lower():
            reasons.append(_R("solver_scs_only_rejected", f"solver.name={name!r} is SCS-only; CLARABEL is required"))
        if name != ALLOWED_SOLVER_NAME:
            reasons.append(_R("solver_not_clarabel", f"solver.name={name!r}, expected 'CLARABEL'"))
        status = solver.get("status")
        if status not in ALLOWED_SOLVER_STATUS:
            reasons.append(_R("solver_status_invalid", f"solver.status={status!r} not in {ALLOWED_SOLVER_STATUS}"))

    # ---- model ------------------------------------------------------------
    model = m.get("model")
    basis_registry: dict[str, int] = {}
    block_names: list[str] = []
    roles: list[str] = []
    blocks_decl: list[dict] = []
    if not isinstance(model, dict):
        reasons.append(_R("model_missing", "model object required"))
    else:
        degree = model.get("npa_degree")
        if not (_is_int(degree) and degree == REQUIRED_DEGREE):
            reasons.append(_R("degree_invalid", f"model.npa_degree={degree!r}, expected integer 4"))
        if "degree" in model and model.get("degree") != REQUIRED_DEGREE:
            reasons.append(_R("degree_invalid", f"model.degree={model.get('degree')!r}, expected 4"))
        formulation = model.get("formulation")
        if not (isinstance(formulation, str) and formulation.strip()):
            reasons.append(_R("formulation_missing", "model.formulation must be a non-empty string"))
        bound_type = model.get("bound_type")
        if bound_type not in ALLOWED_BOUND_TYPES:
            reasons.append(_R("bound_type_invalid", f"model.bound_type={bound_type!r} not in {ALLOWED_BOUND_TYPES}"))

        # moment basis
        mb = model.get("moment_basis")
        if not isinstance(mb, dict):
            reasons.append(_R("moment_basis_missing", "model.moment_basis object required"))
        else:
            bname = mb.get("name")
            words = mb.get("words")
            bsize = mb.get("size")
            if not (isinstance(bname, str) and bname.strip()):
                reasons.append(_R("moment_basis_invalid", "moment_basis.name must be a non-empty string"))
            if not (isinstance(words, list) and len(words) > 0 and all(isinstance(w, str) and w for w in words)):
                reasons.append(_R("moment_basis_invalid", "moment_basis.words must be a non-empty list of non-empty strings"))
            else:
                if len(set(words)) != len(words):
                    reasons.append(_R("moment_basis_invalid", "moment_basis.words contains duplicates"))
                if not (_is_int(bsize) and bsize == len(words)):
                    reasons.append(_R("moment_basis_size_mismatch", f"moment_basis.size={bsize!r} vs len(words)={len(words)}"))
                    bsize = len(words)
            if isinstance(bname, str) and _is_int(bsize):
                basis_registry[bname] = bsize
            if not (isinstance(mb.get("description", ""), str)):
                reasons.append(_R("moment_basis_invalid", "moment_basis.description must be a string"))

        # localizer bases
        lbs = model.get("localizer_bases")
        if not isinstance(lbs, list) or len(lbs) == 0:
            reasons.append(_R("localizer_basis_missing", "model.localizer_bases must be a non-empty list"))
        else:
            for k, lb in enumerate(lbs):
                if not isinstance(lb, dict):
                    reasons.append(_R("localizer_basis_invalid", f"localizer_bases[{k}] must be an object"))
                    continue
                lname = lb.get("name")
                lwords = lb.get("words")
                lsize = lb.get("size")
                if not (isinstance(lname, str) and lname.strip()):
                    reasons.append(_R("localizer_basis_invalid", f"localizer_bases[{k}].name must be a non-empty string"))
                if not (isinstance(lwords, list) and len(lwords) > 0 and all(isinstance(w, str) and w for w in lwords)):
                    reasons.append(_R("localizer_basis_invalid", f"localizer_bases[{k}].words must be a non-empty list of strings"))
                else:
                    if len(set(lwords)) != len(lwords):
                        reasons.append(_R("localizer_basis_invalid", f"localizer_bases[{k}].words contains duplicates"))
                    if not (_is_int(lsize) and lsize == len(lwords)):
                        reasons.append(_R("localizer_basis_size_mismatch", f"localizer_bases[{k}].size={lsize!r} vs len(words)={len(lwords)}"))
                        lsize = len(lwords)
                if isinstance(lname, str) and _is_int(lsize):
                    if lname in basis_registry:
                        reasons.append(_R("basis_name_duplicate", f"basis name {lname!r} duplicated"))
                    basis_registry[lname] = lsize
                if not (isinstance(lb.get("description", ""), str)):
                    reasons.append(_R("localizer_basis_invalid", f"localizer_bases[{k}].description must be a string"))

        # blocks
        blocks = model.get("blocks")
        if not isinstance(blocks, list) or len(blocks) == 0:
            reasons.append(_R("blocks_missing", "model.blocks must be a non-empty list"))
        else:
            for k, b in enumerate(blocks):
                if not isinstance(b, dict):
                    reasons.append(_R("block_invalid", f"blocks[{k}] must be an object"))
                    continue
                blocks_decl.append(b)
                name = b.get("name")
                role = b.get("role")
                size = b.get("size")
                bref = b.get("basis_ref")
                if not (isinstance(name, str) and name and name.replace("_", "").isalnum() and not name[0].isdigit()):
                    reasons.append(_R("block_name_invalid", f"blocks[{k}].name={name!r} must match [A-Za-z_][A-Za-z0-9_]*"))
                if name in block_names:
                    reasons.append(_R("block_name_duplicate", f"duplicate block name {name!r}"))
                if isinstance(name, str):
                    block_names.append(name)
                if role not in ALLOWED_BLOCK_ROLES:
                    reasons.append(_R("block_role_invalid", f"blocks[{k}].role={role!r} not in {ALLOWED_BLOCK_ROLES}"))
                else:
                    roles.append(role)
                if not (_is_int(size) and size >= 1):
                    reasons.append(_R("block_size_invalid", f"blocks[{k}].size={size!r} must be a positive integer"))
                    continue
                if role == "scalar_inequality":
                    if size != 1:
                        reasons.append(_R("block_size_invalid", f"scalar_inequality block {name!r} must have size 1"))
                    if bref is not None:
                        reasons.append(_R("block_basis_mismatch", f"scalar_inequality block {name!r} must have basis_ref=null"))
                else:
                    if bref not in basis_registry:
                        reasons.append(_R("block_basis_unknown", f"blocks[{k}].basis_ref={bref!r} not declared in moment/localizer bases"))
                    elif basis_registry[bref] != size:
                        reasons.append(_R("block_basis_size_mismatch", f"blocks[{k}] size={size} vs basis size={basis_registry[bref]}"))
                    if role == "moment":
                        if not (isinstance(mb, dict) and bref == mb.get("name")):
                            reasons.append(_R("block_basis_mismatch", f"moment block {name!r} must reference model.moment_basis.name"))
                    if role == "localizer":
                        local_names = {lb.get("name") for lb in lbs if isinstance(lb, dict)} if isinstance(lbs, list) else set()
                        if bref not in local_names:
                            reasons.append(_R("block_basis_mismatch", f"localizer block {name!r} must reference a declared localizer basis"))
            for role in REQUIRED_BLOCK_ROLES:
                if role not in roles:
                    reasons.append(_R("block_role_missing", f"at least one block with role {role!r} is required"))
            if block_names and len(set(block_names)) != len(block_names):
                pass  # duplicate already recorded

        # objective / equalities keys
        obj = model.get("objective")
        if not isinstance(obj, dict):
            reasons.append(_R("objective_missing", "model.objective object required"))
        else:
            if obj.get("sense") != "maximize":
                reasons.append(_R("objective_sense_invalid", "model.objective.sense must be 'maximize' (schema standard form)"))
        if not isinstance(model.get("equalities"), dict):
            reasons.append(_R("equalities_missing", "model.equalities object required"))

    # ---- claim ------------------------------------------------------------
    claim = m.get("claim")
    if not isinstance(claim, dict):
        reasons.append(_R("claim_missing", "claim object required"))
    else:
        direction = claim.get("direction")
        relation = claim.get("relation")
        value = claim.get("value")
        if direction not in ALLOWED_CLAIM_DIRECTIONS:
            reasons.append(_R("claim_direction_invalid", f"claim.direction={direction!r} not in {ALLOWED_CLAIM_DIRECTIONS}"))
        if relation not in ALLOWED_RELATIONS:
            reasons.append(_R("claim_relation_invalid", f"claim.relation={relation!r} not in {ALLOWED_RELATIONS}"))
        if direction == "upper" and relation not in ("<=", "<"):
            reasons.append(_R("direction_relation_mismatch", f"upper claim requires <= or <, got {relation!r}"))
        if direction == "lower" and relation not in (">=", ">"):
            reasons.append(_R("direction_relation_mismatch", f"lower claim requires >= or >, got {relation!r}"))
        if not _is_num(value):
            reasons.append(_R("claim_value_invalid", "claim.value must be a finite number"))
        if "required_margin" in claim and not _is_num(claim.get("required_margin")):
            reasons.append(_R("claim_value_invalid", "claim.required_margin must be a finite number"))
        if not (isinstance(claim.get("quantity"), str) and claim.get("quantity").strip()):
            reasons.append(_R("claim_quantity_missing", "claim.quantity must be a non-empty string"))
        if not (isinstance(claim.get("model_reduction"), str) and claim.get("model_reduction").strip()):
            reasons.append(_R("claim_model_reduction_missing", "claim.model_reduction must describe why SDP_opt bounds the quantity"))

        bt = _dget(model, "bound_type")
        if bt in DIRECTION_MAP and direction in ALLOWED_CLAIM_DIRECTIONS:
            if direction not in DIRECTION_MAP[bt]:
                reasons.append(_R(
                    "claim_direction_inconsistent_with_model",
                    f"model.bound_type={bt!r} cannot support a {direction!r} claim on the quantity "
                    f"(allowed: {sorted(DIRECTION_MAP[bt])})",
                ))

    # ---- certificate ------------------------------------------------------
    cert = m.get("certificate")
    if not isinstance(cert, dict):
        reasons.append(_R("certificate_missing", "certificate object required"))
    else:
        cdir = cert.get("direction")
        if cdir not in ("primal", "dual"):
            reasons.append(_R("certificate_direction_invalid", f"certificate.direction={cdir!r} not in ('primal','dual')"))
        else:
            bt = _dget(model, "bound_type")
            direction = _dget(claim, "direction")
            expected = DIRECTION_MAP.get(bt, {}).get(direction)
            if expected is not None and cdir != expected:
                reasons.append(_R(
                    "certificate_direction_mismatch",
                    f"claim.direction={direction!r} with bound_type={bt!r} requires certificate.direction={expected!r}, got {cdir!r}",
                ))

    # ---- files ------------------------------------------------------------
    data_files = m.get("data_files")
    if not isinstance(data_files, dict) or not all(isinstance(data_files.get(k), str) for k in ("problem", "solution")):
        reasons.append(_R("data_files_missing", "data_files must be an object with string 'problem' and 'solution' keys"))
    files = m.get("files")
    if not isinstance(files, list) or len(files) == 0:
        reasons.append(_R("files_missing", "files must be a non-empty list of {path, sha256}"))
    else:
        file_map: dict[str, str] = {}
        for k, fe in enumerate(files):
            if not isinstance(fe, dict) or not isinstance(fe.get("path"), str):
                reasons.append(_R("files_invalid", f"files[{k}] must be an object with string path"))
                continue
            rel = fe["path"]
            if not _safe_relative(rel):
                reasons.append(_R("unsafe_path", f"files[{k}].path={rel!r} must be a safe relative path"))
                continue
            sha = fe.get("sha256")
            if not (isinstance(sha, str) and len(sha) == 64 and all(c in "0123456789abcdefABCDEF" for c in sha)):
                reasons.append(_R("files_invalid", f"files[{k}].sha256 must be a 64-hex string"))
                continue
            file_map[rel] = sha.lower()
        if isinstance(data_files, dict):
            for key in ("problem", "solution"):
                rel = data_files.get(key)
                if isinstance(rel, str):
                    if not _safe_relative(rel):
                        reasons.append(_R("unsafe_path", f"data_files.{key}={rel!r} must be a safe relative path"))
                    elif rel not in file_map:
                        reasons.append(_R("file_not_hashed", f"data_files.{key}={rel!r} is not listed in files with a sha256"))
    return reasons


def _safe_relative(rel: str) -> bool:
    if not isinstance(rel, str) or not rel or rel.startswith("/") or rel.startswith("\\"):
        return False
    p = Path(rel)
    if p.is_absolute() or ".." in p.parts:
        return False
    return True


# ---------------------------------------------------------------------------
# Array-level numeric evaluation (shared with fixture generator)
# ---------------------------------------------------------------------------
def evaluate_arrays(
    c: np.ndarray,
    c0: float,
    E: np.ndarray,
    d: np.ndarray,
    blocks: list[dict],
    x: np.ndarray,
    z: np.ndarray,
    dual: dict[str, np.ndarray],
    tol: dict | None = None,
) -> dict:
    """Rebuild primal blocks, recompute residuals/objectives/eigenvalues.

    Parameters
    ----------
    blocks : list of {"name", "role", "size", "A0": (s,s), "Acoef": (n,s,s)}
    dual   : mapping block name -> dual PSD matrix Y_i (s,s)
    """
    tol = dict(DEFAULT_TOLERANCES if tol is None else tol)
    n = int(c.shape[0])
    m_eq = int(E.shape[0]) if E.ndim == 2 else 0
    x = np.asarray(x, dtype=np.float64)
    z = np.asarray(z, dtype=np.float64)
    c = np.asarray(c, dtype=np.float64)
    d = np.asarray(d, dtype=np.float64)
    c0 = float(c0)

    primal_obj = c0 + float(c @ x)
    block_rows = []
    dual_obj_terms = 0.0
    trace_Y_total = 0.0
    Astar = np.zeros(n, dtype=np.float64)
    for blk in blocks:
        name = blk["name"]
        A0 = np.asarray(blk["A0"], dtype=np.float64)
        Acoef = np.asarray(blk["Acoef"], dtype=np.float64)
        A0 = 0.5 * (A0 + A0.T)
        Acoef = 0.5 * (Acoef + np.swapaxes(Acoef, 1, 2))
        Apr = A0 + np.tensordot(Acoef, x, axes=([0], [0]))
        Apr = 0.5 * (Apr + Apr.T)
        ev_p = np.linalg.eigvalsh(Apr)
        Y = np.asarray(dual[name], dtype=np.float64)
        Y = 0.5 * (Y + Y.T)
        ev_d = np.linalg.eigvalsh(Y)
        trY = float(np.trace(Y))
        trace_Y_total += trY
        dual_obj_terms += float(np.sum(A0 * Y))
        Astar += np.einsum("jkl,kl->j", Acoef, Y)
        block_rows.append({
            "name": name,
            "role": blk["role"],
            "size": int(blk["size"]),
            "primal_min_eig": float(ev_p[0]),
            "primal_max_eig": float(ev_p[-1]),
            "dual_min_eig": float(ev_d[0]),
            "dual_max_eig": float(ev_d[-1]),
            "dual_trace": trY,
        })

    ETz = E.T @ z if m_eq > 0 else np.zeros(n, dtype=np.float64)
    dual_obj = c0 + dual_obj_terms + (float(d @ z) if m_eq > 0 else 0.0)
    r = c + Astar - ETz
    stat_inf = float(np.max(np.abs(r))) if n > 0 else 0.0
    stat_scale = max(
        1.0,
        float(np.max(np.abs(c))) if n > 0 else 0.0,
        float(np.max(np.abs(Astar))) if n > 0 else 0.0,
        float(np.max(np.abs(ETz))) if n > 0 else 0.0,
    )
    if m_eq > 0:
        eq = E @ x - d
        eq_inf = float(np.max(np.abs(eq)))
        d_inf = float(np.max(np.abs(d)))
        z_l1 = float(np.sum(np.abs(z)))
    else:
        eq_inf = 0.0
        d_inf = 0.0
        z_l1 = 0.0
    eq_scale = max(1.0, d_inf)
    x_l1 = float(np.sum(np.abs(x)))
    gap = primal_obj - dual_obj
    gap_rel = abs(gap) / max(1.0, abs(primal_obj), abs(dual_obj))

    psd_blocks_min_p = min((b["primal_min_eig"] for b in block_rows), default=0.0)
    psd_blocks_min_d = min((b["dual_min_eig"] for b in block_rows), default=0.0)

    err_budget = (
        tol["psd"] * (1.0 + trace_Y_total)
        + tol["stat"] * stat_scale * (1.0 + x_l1)
        + tol["eq"] * eq_scale * (1.0 + z_l1)
        + tol["gap_rel"] * max(1.0, abs(primal_obj), abs(dual_obj))
    )
    computed = {
        "dimension": n,
        "n_equalities": m_eq,
        "primal_objective": primal_obj,
        "dual_objective": dual_obj,
        "duality_gap": float(gap),
        "duality_gap_rel": float(gap_rel),
        "primal_equality_inf": eq_inf,
        "primal_equality_scale": eq_scale,
        "dual_stationarity_inf": stat_inf,
        "dual_stationarity_scale": stat_scale,
        "x_l1": x_l1,
        "z_l1": z_l1,
        "trace_Y_total": trace_Y_total,
        "primal_global_min_eig": float(psd_blocks_min_p),
        "dual_global_min_eig": float(psd_blocks_min_d),
        "blocks": block_rows,
        "error_budget": float(err_budget),
        "upper_certified_bound": float(dual_obj + err_budget),
        "lower_certified_bound": float(primal_obj - err_budget),
        "psd_margin": float(psd_blocks_min_d + tol["psd"]),
    }
    return computed


def reported_sections_from_computed(computed: dict, claim: dict, tol: dict | None = None) -> dict:
    """Build the canonical `objectives` / `residuals` / `psd` / `dual_receipt`
    sections from a computed dict.  Producers may call this so that receipts are
    exactly consistent with the verifier's definitions."""
    tol = dict(DEFAULT_TOLERANCES if tol is None else tol)
    direction = claim["direction"]
    value = float(claim["value"])
    if direction == "upper":
        bound = computed["upper_certified_bound"]
        margin = value - bound
    else:
        bound = computed["lower_certified_bound"]
        margin = bound - value
    return {
        "objectives": {
            "sense": "maximize",
            "primal": computed["primal_objective"],
            "dual": computed["dual_objective"],
            "gap": computed["duality_gap"],
        },
        "residuals": {
            "primal_equality_inf": computed["primal_equality_inf"],
            "dual_stationarity_inf": computed["dual_stationarity_inf"],
            "primal_psd_min_eig": computed["primal_global_min_eig"],
            "dual_psd_min_eig": computed["dual_global_min_eig"],
            "duality_gap_rel": computed["duality_gap_rel"],
        },
        "psd": {
            "blocks": [
                {k: b[k] for k in (
                    "name", "role", "size",
                    "primal_min_eig", "primal_max_eig", "dual_min_eig", "dual_max_eig",
                )}
                for b in computed["blocks"]
            ],
            "primal_global_min_eig": computed["primal_global_min_eig"],
            "dual_global_min_eig": computed["dual_global_min_eig"],
        },
        "dual_receipt": {
            "dual_objective": computed["dual_objective"],
            "dual_min_eig": computed["dual_global_min_eig"],
            "psd_margin": computed["psd_margin"],
            "stationarity_residual_inf": computed["dual_stationarity_inf"],
            "error_budget": computed["error_budget"],
            "certified_bound": bound,
            "margin_to_claim": margin,
        },
    }


# ---------------------------------------------------------------------------
# Receipt cross-check
# ---------------------------------------------------------------------------
def _close(rep: Any, comp: float, tol: float) -> bool:
    if not _is_num(rep):
        return False
    r = float(rep)
    return abs(r - comp) <= tol * max(1.0, abs(comp), abs(r))


def check_receipts(m: dict, computed: dict, tol: dict) -> tuple[list[str], list[str]]:
    """Compare producer-reported fields with independently recomputed values.

    Returns (mismatches, missing_fields).
    """
    mism: list[str] = []
    missing: list[str] = []
    t = tol["receipt"]
    cmp = lambda rep, comp: _close(rep, comp, t)

    def need(section: str, key: str, comp: float) -> None:
        sec = m.get(section)
        if not isinstance(sec, dict) or key not in sec:
            missing.append(f"{section}.{key}")
            return
        if not cmp(sec[key], comp):
            mism.append(f"{section}.{key}: reported={sec.get(key)!r} recomputed={comp!r}")

    objectives = m.get("objectives")
    if not isinstance(objectives, dict):
        missing.append("objectives")
    else:
        if objectives.get("sense") != "maximize":
            mism.append(f"objectives.sense: {objectives.get('sense')!r} != 'maximize'")
        need("objectives", "primal", computed["primal_objective"])
        need("objectives", "dual", computed["dual_objective"])
        need("objectives", "gap", computed["duality_gap"])

    residuals = m.get("residuals")
    if not isinstance(residuals, dict):
        missing.append("residuals")
    else:
        need("residuals", "primal_equality_inf", computed["primal_equality_inf"])
        need("residuals", "dual_stationarity_inf", computed["dual_stationarity_inf"])
        need("residuals", "primal_psd_min_eig", computed["primal_global_min_eig"])
        need("residuals", "dual_psd_min_eig", computed["dual_global_min_eig"])
        need("residuals", "duality_gap_rel", computed["duality_gap_rel"])

    psd = m.get("psd")
    if not isinstance(psd, dict):
        missing.append("psd")
    else:
        need("psd", "primal_global_min_eig", computed["primal_global_min_eig"])
        need("psd", "dual_global_min_eig", computed["dual_global_min_eig"])
        rep_blocks = psd.get("blocks")
        if not isinstance(rep_blocks, list):
            missing.append("psd.blocks")
        else:
            by_name = {b.get("name"): b for b in rep_blocks if isinstance(b, dict)}
            computed_names = {cb["name"] for cb in computed["blocks"]}
            for extra in sorted(set(by_name) - computed_names, key=str):
                mism.append(f"psd.blocks has unknown block {extra!r}")
            for cb in computed["blocks"]:
                rb = by_name.get(cb["name"])
                if rb is None:
                    missing.append(f"psd.blocks[{cb['name']}]")
                    continue
                if rb.get("role") != cb["role"]:
                    mism.append(f"psd.blocks[{cb['name']}].role: {rb.get('role')!r} != {cb['role']!r}")
                if rb.get("size") != cb["size"] or isinstance(rb.get("size"), bool):
                    mism.append(f"psd.blocks[{cb['name']}].size: {rb.get('size')!r} != {cb['size']!r}")
                for key in ("primal_min_eig", "primal_max_eig", "dual_min_eig", "dual_max_eig"):
                    if key not in rb:
                        missing.append(f"psd.blocks[{cb['name']}].{key}")
                    elif not _close(rb[key], cb[key], t):
                        mism.append(f"psd.blocks[{cb['name']}].{key}: reported={rb.get(key)!r} recomputed={cb[key]!r}")

    dr = m.get("dual_receipt")
    if not isinstance(dr, dict):
        missing.append("dual_receipt")
    else:
        need("dual_receipt", "dual_objective", computed["dual_objective"])
        need("dual_receipt", "dual_min_eig", computed["dual_global_min_eig"])
        need("dual_receipt", "psd_margin", computed["psd_margin"])
        need("dual_receipt", "stationarity_residual_inf", computed["dual_stationarity_inf"])
        need("dual_receipt", "error_budget", computed["error_budget"])
        # claim-dependent receipt fields (recomputed from the canonical formulas)
        claim = m.get("claim") if isinstance(m.get("claim"), dict) else {}
        direction = claim.get("direction")
        value = claim.get("value")
        if _is_num(value) and direction in ("upper", "lower"):
            value = float(value)
            if direction == "upper":
                bound = computed["upper_certified_bound"]
                margin = value - bound
            else:
                bound = computed["lower_certified_bound"]
                margin = bound - value
            need("dual_receipt", "certified_bound", bound)
            need("dual_receipt", "margin_to_claim", margin)
    return mism, missing


# ---------------------------------------------------------------------------
# Full manifest verification
# ---------------------------------------------------------------------------
def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_npz(path: Path, reasons: list[dict]) -> dict[str, np.ndarray] | None:
    try:
        with np.load(path, allow_pickle=False) as npz:
            return {k: np.array(npz[k]) for k in npz.files}
    except Exception as exc:  # corrupt / not an npz
        reasons.append(_R("npz_load_failed", f"{path.name}: {type(exc).__name__}: {exc}"))
        return None


def verify_manifest_file(manifest_path: str | Path, tol: dict | None = None) -> dict:
    """Verify one Pod-4 NPA manifest and its referenced arrays.

    Returns a JSON-serialisable report with `ok`, `verdict`, `reasons`,
    `warnings`, `computed`, `certified`, etc.  Never raises on malformed
    artifacts; malformation is reported as reasons.
    """
    tol = dict(DEFAULT_TOLERANCES if tol is None else tol)
    manifest_path = Path(manifest_path)
    reasons: list[dict] = []
    warnings: list[dict] = []
    report: dict[str, Any] = {
        "manifest_path": str(manifest_path),
        "schema_version": SCHEMA_VERSION,
        "verdict": "fail",
        "ok": False,
        "reasons": reasons,
        "warnings": warnings,
        "thresholds": tol,
    }
    try:
        m = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception as exc:
        reasons.append(_R("manifest_unreadable", f"{type(exc).__name__}: {exc}"))
        return report
    report["artifact_id"] = m.get("artifact_id") if isinstance(m, dict) else None
    report["kind"] = m.get("kind") if isinstance(m, dict) else None

    # -- step 1: structure --------------------------------------------------
    struct = validate_structure(m)
    reasons.extend(struct)
    if not isinstance(m, dict):
        return report
    art_dir = manifest_path.parent.resolve()

    # -- step 2: provenance: solver, claim, model (echo for audit) ----------
    solver = m.get("solver") if isinstance(m.get("solver"), dict) else {}
    report["solver"] = {
        "name": solver.get("name"),
        "version": solver.get("version"),
        "status": solver.get("status"),
        "settings": solver.get("settings"),
    }
    if solver.get("status") == "optimal_inaccurate":
        warnings.append(_R("solver_status_optimal_inaccurate", "CLARABEL returned optimal_inaccurate; numeric thresholds still apply"))
    claim = m.get("claim") if isinstance(m.get("claim"), dict) else {}
    report["claim"] = claim

    # -- step 3: hashes -----------------------------------------------------
    file_map: dict[str, str] = {}
    files = m.get("files")
    if isinstance(files, list):
        for fe in files:
            if isinstance(fe, dict) and isinstance(fe.get("path"), str) and _safe_relative(fe["path"]) and isinstance(fe.get("sha256"), str):
                file_map[fe["path"]] = fe["sha256"].lower()
    for rel, sha in file_map.items():
        p = (art_dir / rel).resolve()
        try:
            p.relative_to(art_dir)
        except ValueError:
            reasons.append(_R("unsafe_path", f"resolved path escapes artifact directory: {rel!r}"))
            continue
        if not p.is_file():
            reasons.append(_R("file_missing", f"{rel!r} not found in artifact directory"))
            continue
        actual = _sha256_file(p)
        if actual != sha:
            reasons.append(_R("hash_mismatch", f"{rel!r}: manifest sha256={sha} actual={actual}"))

    # Stop here if we could not even identify the data files.
    data_files = m.get("data_files") if isinstance(m.get("data_files"), dict) else {}
    prob_rel = data_files.get("problem")
    sol_rel = data_files.get("solution")
    model = m.get("model") if isinstance(m.get("model"), dict) else {}
    blocks_decl = model.get("blocks") if isinstance(model.get("blocks"), list) else []
    if not _safe_relative(prob_rel) or not _safe_relative(sol_rel) or not blocks_decl or not isinstance(claim.get("direction"), str):
        report["reasons"] = reasons
        return report

    prob_path = (art_dir / prob_rel).resolve()
    sol_path = (art_dir / sol_rel).resolve()
    try:
        prob_path.relative_to(art_dir)
        sol_path.relative_to(art_dir)
    except ValueError:
        reasons.append(_R("unsafe_path", "data_files resolve outside artifact directory"))
        report["reasons"] = reasons
        return report
    if not prob_path.is_file() or not sol_path.is_file():
        reasons.append(_R("file_missing", "problem_data or solution npz missing"))
        report["reasons"] = reasons
        return report
    prob_npz = _load_npz(prob_path, reasons)
    sol_npz = _load_npz(sol_path, reasons)
    if prob_npz is None or sol_npz is None:
        report["reasons"] = reasons
        return report

    def require_arr(store: dict, key: str, where: str, reasons: list[dict]):
        if key not in store:
            reasons.append(_R("array_missing", f"{where}: key {key!r} missing"))
            return None
        return store[key]

    # -- step 4: load problem/solution arrays -------------------------------
    c = require_arr(prob_npz, "c", "problem", reasons)
    c0 = require_arr(prob_npz, "c0", "problem", reasons)
    E = require_arr(prob_npz, "E", "problem", reasons)
    d = require_arr(prob_npz, "d", "problem", reasons)
    x = require_arr(sol_npz, "x", "solution", reasons)
    z = require_arr(sol_npz, "z", "solution", reasons)
    if any(v is None for v in (c, c0, E, d, x, z)):
        report["reasons"] = reasons
        return report

    # dtype / finiteness
    def as_float(arr: np.ndarray, where: str) -> np.ndarray | None:
        if arr.dtype.kind not in "fiu":
            reasons.append(_R("dtype_invalid", f"{where}: dtype={arr.dtype} is not real numeric"))
            return None
        out = np.asarray(arr, dtype=np.float64)
        if not np.all(np.isfinite(out)):
            reasons.append(_R("nonfinite_value", f"{where}: contains NaN/Inf"))
            return None
        return out

    c = as_float(c, "c")
    c0f = as_float(np.asarray(c0).reshape(-1), "c0")
    E = as_float(E, "E")
    d = as_float(d, "d")
    x = as_float(x, "x")
    z = as_float(z, "z")
    if any(v is None for v in (c, c0f, E, d, x, z)):
        report["reasons"] = reasons
        return report
    if c0f.size != 1:
        reasons.append(_R("shape_mismatch", f"c0 must be scalar, got shape {np.asarray(c0).shape}"))
        c0v = 0.0
    else:
        c0v = float(c0f[0])
    n = int(c.shape[0])
    if c.ndim != 1 or x.ndim != 1 or x.shape[0] != n:
        reasons.append(_R("shape_mismatch", f"c shape {c.shape}, x shape {x.shape}; expected (n,), (n,)"))
    if E.ndim != 2 or E.shape[1] != n:
        reasons.append(_R("shape_mismatch", f"E shape {E.shape}; expected (m_eq, {n})"))
    if d.ndim != 1 or (E.ndim == 2 and d.shape[0] != E.shape[0]):
        reasons.append(_R("shape_mismatch", f"d shape {d.shape}; expected ({E.shape[0] if E.ndim == 2 else '?'},)"))
    if z.ndim != 1 or (E.ndim == 2 and z.shape[0] != E.shape[0]):
        reasons.append(_R("shape_mismatch", f"z shape {z.shape}; expected ({E.shape[0] if E.ndim == 2 else '?'},)"))
    if reasons and any(r["code"] == "shape_mismatch" for r in reasons):
        report["reasons"] = reasons
        return report

    # blocks
    blocks_eval: list[dict] = []
    dual_eval: dict[str, np.ndarray] = {}
    for blk in blocks_decl:
        if not isinstance(blk, dict):
            continue
        name = blk.get("name")
        role = blk.get("role")
        size = blk.get("size")
        if not (isinstance(name, str) and _is_int(size) and size >= 1):
            continue
        a0 = require_arr(prob_npz, f"A0__{name}", "problem", reasons)
        ac = require_arr(prob_npz, f"Acoef__{name}", "problem", reasons)
        ym = require_arr(sol_npz, f"Y__{name}", "solution", reasons)
        if a0 is None or ac is None or ym is None:
            continue
        a0 = as_float(a0, f"A0__{name}")
        ac = as_float(ac, f"Acoef__{name}")
        ym = as_float(ym, f"Y__{name}")
        if a0 is None or ac is None or ym is None:
            continue
        if a0.shape != (size, size):
            reasons.append(_R("shape_mismatch", f"A0__{name} shape {a0.shape} != {(size, size)}"))
            continue
        if ac.shape != (n, size, size):
            reasons.append(_R("shape_mismatch", f"Acoef__{name} shape {ac.shape} != {(n, size, size)}"))
            continue
        if ym.shape != (size, size):
            reasons.append(_R("shape_mismatch", f"Y__{name} shape {ym.shape} != {(size, size)}"))
            continue
        # symmetry requirements
        sym_scale_a0 = max(1.0, float(np.max(np.abs(a0))))
        if float(np.max(np.abs(a0 - a0.T))) > 1e-8 * sym_scale_a0:
            reasons.append(_R("asymmetric_block_coefficient", f"A0__{name} is not symmetric (scale {sym_scale_a0:.3e})"))
        sym_scale_ac = max(1.0, float(np.max(np.abs(ac))))
        if float(np.max(np.abs(ac - np.swapaxes(ac, 1, 2)))) > 1e-8 * sym_scale_ac:
            reasons.append(_R("asymmetric_block_coefficient", f"Acoef__{name} is not symmetric in its matrix axes"))
        sym_scale_y = max(1.0, float(np.max(np.abs(ym))))
        if float(np.max(np.abs(ym - ym.T))) > 1e-8 * sym_scale_y:
            reasons.append(_R("asymmetric_dual_block", f"Y__{name} is not symmetric (scale {sym_scale_y:.3e})"))
        blocks_eval.append({"name": name, "role": role, "size": int(size), "A0": a0, "Acoef": ac})
        dual_eval[name] = ym

    if any(r["code"] in ("shape_mismatch", "nonfinite_value", "dtype_invalid") for r in reasons):
        report["reasons"] = reasons
        return report

    # -- step 5: recompute everything ---------------------------------------
    try:
        computed = evaluate_arrays(c, c0v, E, d, blocks_eval, x, z, dual_eval, tol)
    except Exception as exc:
        reasons.append(_R("evaluation_failed", f"{type(exc).__name__}: {exc}"))
        report["reasons"] = reasons
        return report
    report["computed"] = computed

    # -- step 6: feasibility inequalities -----------------------------------
    psd_ok_p = all(b["primal_min_eig"] >= -tol["psd"] for b in computed["blocks"])
    psd_ok_d = all(b["dual_min_eig"] >= -tol["psd"] for b in computed["blocks"])
    if not psd_ok_p:
        worst = min(computed["blocks"], key=lambda b: b["primal_min_eig"])
        reasons.append(_R(
            "primal_psd_violation",
            f"primal block {worst['name']!r} min eig {worst['primal_min_eig']:.3e} < -{tol['psd']:.1e}",
        ))
    if not psd_ok_d:
        worst = min(computed["blocks"], key=lambda b: b["dual_min_eig"])
        reasons.append(_R(
            "dual_psd_violation",
            f"dual block {worst['name']!r} min eig {worst['dual_min_eig']:.3e} < -{tol['psd']:.1e}",
        ))
    eq_ok = computed["primal_equality_inf"] <= tol["eq"] * computed["primal_equality_scale"]
    if not eq_ok:
        reasons.append(_R(
            "primal_equality_violation",
            f"||E x - d||_inf={computed['primal_equality_inf']:.3e} > {tol['eq']:.1e} * {computed['primal_equality_scale']:.3e}",
        ))
    stat_ok = computed["dual_stationarity_inf"] <= tol["stat"] * computed["dual_stationarity_scale"]
    if not stat_ok:
        reasons.append(_R(
            "dual_stationarity_violation",
            f"||c + A^*(Y) - E^T z||_inf={computed['dual_stationarity_inf']:.3e} > {tol['stat']:.1e} * {computed['dual_stationarity_scale']:.3e}",
        ))
    gap_ok = computed["duality_gap_rel"] <= tol["gap_rel"]
    if not gap_ok:
        reasons.append(_R(
            "duality_gap_violation",
            f"|P-D|/max(1,|P|,|D|)={computed['duality_gap_rel']:.3e} > {tol['gap_rel']:.1e}",
        ))

    # -- step 7: receipt cross-check ----------------------------------------
    mism, missing = check_receipts(m, computed, tol)
    if missing:
        reasons.append(_R("receipt_missing_fields", "; ".join(missing[:20])))
    if mism:
        reasons.append(_R("receipt_mismatch", "; ".join(mism[:20])))
    report["receipt_mismatches"] = mism
    report["receipt_missing"] = missing

    # -- step 8: claim direction / bound ------------------------------------
    direction = claim.get("direction")
    relation = claim.get("relation")
    value = claim.get("value")
    required_margin = float(claim.get("required_margin", 0.0)) if _is_num(claim.get("required_margin", 0.0)) else 0.0
    cert = m.get("certificate") if isinstance(m.get("certificate"), dict) else {}
    cert_dir = cert.get("direction")
    certified: dict[str, Any] = {"direction": direction, "certificate_direction": cert_dir}
    if direction in ("upper", "lower") and _is_num(value) and relation in ALLOWED_RELATIONS:
        float(value)
        if direction == "upper":
            bound = computed["upper_certified_bound"]
            margin = float(value) - bound
            if relation == "<=":
                claim_ok = (bound + required_margin) <= float(value)
            elif relation == "<":
                claim_ok = (bound + required_margin) < float(value)
            else:
                claim_ok = False
        else:
            bound = computed["lower_certified_bound"]
            margin = bound - float(value)
            if relation == ">=":
                claim_ok = (bound - required_margin) >= float(value)
            elif relation == ">":
                claim_ok = (bound - required_margin) > float(value)
            else:
                claim_ok = False
        certified.update({
            "quantity": claim.get("quantity"),
            "relation": relation,
            "value": float(value),
            "certified_bound": float(bound),
            "margin_to_claim": float(margin),
            "required_margin": required_margin,
            "claim_certified": bool(claim_ok),
        })
        if not claim_ok:
            reasons.append(_R(
                "claim_not_certified",
                f"{direction} claim {relation} {value} not implied: certified_bound={bound:.12g}, "
                f"margin_to_claim={margin:.3e}, required_margin={required_margin:.3e}",
            ))
    else:
        certified["claim_certified"] = False
        reasons.append(_R("claim_invalid", "claim direction/relation/value missing or invalid"))
    report["certified"] = certified

    report["ok"] = len(reasons) == 0
    report["verdict"] = "pass" if report["ok"] else "fail"
    report["reasons"] = reasons
    return report


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _summary(report: dict) -> str:
    codes = sorted({r["code"] for r in report.get("reasons", [])})
    cert = report.get("certified", {})
    parts = [f"{report.get('verdict', 'fail').upper()}", str(report.get("artifact_id"))]
    if cert:
        parts.append(f"direction={cert.get('direction')}")
        parts.append(f"bound={cert.get('certified_bound')}")
        parts.append(f"margin={cert.get('margin_to_claim')}")
    if codes:
        parts.append("reasons=" + ",".join(codes))
    return " | ".join(parts)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Verify a CLARABEL-only degree-4 NPA manifest.")
    ap.add_argument("manifest", help="path to manifest.json")
    ap.add_argument("--json-out", default=None, help="optional path to write the full JSON report")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)
    mp = Path(args.manifest)
    if not mp.is_file():
        print(f"ERROR: manifest not found: {mp}", file=sys.stderr)
        return 2
    report = verify_manifest_file(mp)
    if args.json_out:
        out = Path(args.json_out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(report, indent=2, sort_keys=True), encoding="utf-8")
    if not args.quiet:
        print(_summary(report))
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
