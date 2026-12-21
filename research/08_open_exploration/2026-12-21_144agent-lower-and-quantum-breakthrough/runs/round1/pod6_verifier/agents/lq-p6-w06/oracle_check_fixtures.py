#!/usr/bin/env python3
"""Independent reference oracle for the lq-p6-w06 fixture suite (native formats).

Recomputes, from the raw fixture files and their .npz/.npy/.lean/.log assets, the
mathematical verdict and the error category each fixture is designed to trigger,
then checks them against index.json.  It does NOT import gen_fixtures.py or the
shared verifier; its semantics are an independent reference implementation of
the campaign witness/manifest contracts (strictly stronger where noted).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error oracle_check_fixtures.py

Writes reports/oracle_report.json.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import sys
from fractions import Fraction
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
FIX = HERE / "fixtures"
REPORT = HERE / "reports" / "oracle_report.json"

PSD_TOL = 1e-9
HERM_TOL = 1e-9
COMP_TOL = 1e-9
ORTH_TOL = 1e-12
GRAM_TOL = 1e-12
RESID_TOL = 1e-6
NPA_PSD_TOL = 1e-7
NPA_GAP_TOL = 1e-6
NPA_EIG_MATCH_TOL = 1e-6
NPA_MIN_MARGIN = 1e-6
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


class Reject(Exception):
    def __init__(self, category: str, detail: str = ""):
        super().__init__(category + ": " + detail)
        self.category = category
        self.detail = detail


def _is_int(x) -> bool:
    return isinstance(x, int) and not isinstance(x, bool)


def _is_num(x) -> bool:
    return (not isinstance(x, bool)) and isinstance(x, (int, float)) and math.isfinite(float(x))


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# Discrete Z7^d
# ---------------------------------------------------------------------------


def cyc7(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return min(d, 7 - d)


def validate_discrete(obj):
    if not isinstance(obj, dict):
        raise Reject("discrete_bad_type", "top level is not an object")
    if obj.get("kind") != "discrete_z7":
        raise Reject("discrete_bad_type", "kind is not discrete_z7")
    d = obj.get("d")
    if not _is_int(d):
        raise Reject("discrete_bad_type", "d is not a JSON integer")
    if not (1 <= d <= 16):
        raise Reject("discrete_wrong_d", "d=%r outside 1..16" % (d,))
    claimed = obj.get("claimed_M")
    if not _is_int(claimed):
        raise Reject("discrete_bad_type", "claimed_M is not a JSON integer")
    points = obj.get("points")
    if not isinstance(points, list):
        raise Reject("discrete_bad_type", "points is not a list")
    for pi, p in enumerate(points):
        if not isinstance(p, list):
            raise Reject("discrete_bad_type", "point %d is not a list" % pi)
        if len(p) != d:
            raise Reject("discrete_wrong_d", "point %d has length %d != d=%d" % (pi, len(p), d))
        for ci, x in enumerate(p):
            if not _is_int(x):
                raise Reject("discrete_bad_type", "point %d coord %d is not an integer" % (pi, ci))
            if x < 0 or x > 6:
                raise Reject("discrete_coord_out_of_range",
                             "point %d coord %d = %d outside [0,6]" % (pi, ci, x))
    if claimed != len(points):
        raise Reject("discrete_claimed_M_mismatch",
                     "claimed_M=%d != len(points)=%d" % (claimed, len(points)))
    norm = [tuple(p) for p in points]
    if len(set(norm)) != len(norm):
        raise Reject("discrete_duplicate_point", "duplicate integer point")
    n = len(norm)
    for i in range(n):
        for j in range(i + 1, n):
            if all(cyc7(norm[i][c], norm[j][c]) <= 1 for c in range(d)):
                raise Reject("discrete_conflict",
                             "pair (%d,%d) has all cyclic distances <= 1" % (i, j))
    return "valid discrete Z7^%d set of M=%d" % (d, n)


# ---------------------------------------------------------------------------
# Continuous torus (exact Fraction)
# ---------------------------------------------------------------------------

STRICT_FRACTION = re.compile(r"^[+-]?[0-9]+(?:/[0-9]+)?$")
L_TORUS = Fraction(7, 2)


def parse_torus_coord(x):
    if isinstance(x, bool):
        raise Reject("torus_bad_type", "bool coordinate")
    if isinstance(x, int):
        return Fraction(x, 1)
    if isinstance(x, float):
        raise Reject("torus_float_coordinate", "JSON float coordinate")
    if not isinstance(x, str):
        raise Reject("torus_bad_type", "coordinate type %s" % type(x).__name__)
    if STRICT_FRACTION.match(x):
        if "/" in x:
            num, den = x.split("/", 1)
            if int(den) == 0:
                raise Reject("torus_bad_fraction", "zero denominator")
            return Fraction(int(num), int(den))
        return Fraction(int(x), 1)
    try:
        Fraction(x)
    except ZeroDivisionError:
        raise Reject("torus_bad_fraction", "zero denominator")
    except (ValueError, TypeError):
        raise Reject("torus_bad_fraction", "malformed fraction string %r" % x)
    raise Reject("torus_noncanonical_fraction_string",
                 "%r parses with Fraction but violates strict p or p/q grammar" % x)


def cyc_torus(a: Fraction, b: Fraction) -> Fraction:
    delta = a - b if a >= b else b - a
    other = L_TORUS - delta
    return delta if delta <= other else other


def validate_torus(obj):
    if not isinstance(obj, dict):
        raise Reject("torus_bad_type", "top level is not an object")
    if obj.get("kind") != "continuous_torus":
        raise Reject("torus_bad_type", "kind is not continuous_torus")
    d = obj.get("d")
    if not _is_int(d):
        raise Reject("torus_bad_type", "d is not a JSON integer")
    if not (1 <= d <= 16):
        raise Reject("torus_wrong_d", "d=%r outside 1..16" % (d,))
    claimed = obj.get("claimed_M")
    if not _is_int(claimed):
        raise Reject("torus_bad_type", "claimed_M is not a JSON integer")
    points = obj.get("points")
    if not isinstance(points, list):
        raise Reject("torus_bad_type", "points is not a list")
    parsed = []
    for pi, p in enumerate(points):
        if not isinstance(p, list):
            raise Reject("torus_bad_type", "point %d is not a list" % pi)
        if len(p) != d:
            raise Reject("torus_wrong_d", "point %d has length %d != d=%d" % (pi, len(p), d))
        vec = []
        for ci, x in enumerate(p):
            try:
                q = parse_torus_coord(x)
            except Reject as r:
                raise Reject(r.category, "point %d coord %d: %s" % (pi, ci, r.detail))
            if q < 0 or q >= L_TORUS:
                raise Reject("torus_coord_out_of_range",
                             "point %d coord %d = %s outside [0,7/2)" % (pi, ci, q))
            vec.append(q)
        parsed.append(tuple(vec))
    if claimed != len(points):
        raise Reject("torus_claimed_M_mismatch",
                     "claimed_M=%d != len(points)=%d" % (claimed, len(points)))
    if len(set(parsed)) != len(parsed):
        raise Reject("torus_duplicate_point", "duplicate exact rational point")
    n = len(parsed)
    for i in range(n):
        for j in range(i + 1, n):
            dist = max(cyc_torus(parsed[i][c], parsed[j][c]) for c in range(d))
            if dist < 1:
                raise Reject("torus_pair_distance_below_1",
                             "pair (%d,%d) cyclic L_inf = %s < 1" % (i, j, dist))
    return "valid continuous torus packing d=%d M=%d" % (d, n)


# ---------------------------------------------------------------------------
# POVM code manifests
# ---------------------------------------------------------------------------


def _is_c7_square(graph) -> bool:
    if not isinstance(graph, str):
        return False
    g = graph.replace(" ", "").replace("\\boxtimes", "⊠").lower()
    return g in {"c7⊠c7", "c7⊠²", "c7⊠2", "c7^2", "c7×c7", "c7xc7", "c7strongc7", "c7strongsquare"}


def _c7_confusable(p, q) -> bool:
    dx = abs(p[0] - q[0])
    dy = abs(p[1] - q[1])
    return min(dx, 7 - dx) <= 1 and min(dy, 7 - dy) <= 1


def validate_povm(obj, base: Path):
    if not isinstance(obj, dict):
        raise Reject("quantum_bad_type", "top level is not an object")
    if obj.get("manifest_kind") != "povm_code":
        raise Reject("quantum_bad_type", "manifest_kind is not povm_code")
    if not isinstance(obj.get("claim_id"), str) or not obj["claim_id"]:
        raise Reject("quantum_bad_type", "claim_id missing")
    if obj.get("claim_type") not in ("povm_m11_code", "povm_control"):
        raise Reject("quantum_bad_type", "claim_type invalid")
    if not _is_c7_square(obj.get("graph")):
        raise Reject("quantum_bad_type", "graph is not C7 strong C7")
    m = obj.get("m")
    rank = obj.get("rank")
    local_dimension = obj.get("local_dimension")
    for nm, v in (("m", m), ("rank", rank), ("local_dimension", local_dimension)):
        if not _is_int(v) or v < 1:
            raise Reject("quantum_bad_type", nm + " must be a positive integer")
    sites = obj.get("sites")
    if not isinstance(sites, list) or len(sites) != 49:
        raise Reject("quantum_bad_type", "sites must list all 49 vertices of C7^2")
    seen = set()
    for it in sites:
        if not isinstance(it, list) or len(it) != 2 or not all(_is_int(x) and 0 <= x <= 6 for x in it):
            raise Reject("quantum_bad_type", "bad site entry")
        seen.add(tuple(it))
    if len(seen) != 49:
        raise Reject("quantum_bad_type", "sites are not a permutation of all 49 vertices")
    data = obj.get("data")
    if not isinstance(data, dict) or not isinstance(data.get("path"), str):
        raise Reject("quantum_bad_type", "data.path missing")
    target = base / data["path"]
    if not target.is_file():
        raise Reject("quantum_bad_type", "data file missing: " + data["path"])
    if sha256_file(target) != data.get("sha256"):
        raise Reject("quantum_bad_type", "data sha256 mismatch")
    with np.load(target, allow_pickle=False) as z:
        arrays = {k: np.asarray(z[k]) for k in z.files}
    rho = arrays.get(data.get("rho_key", "rho"))
    if rho is None:
        raise Reject("quantum_bad_type", "rho array missing")
    if rho.ndim != 2 or rho.shape[0] != rho.shape[1]:
        raise Reject("quantum_bad_type", "rho not square")
    if rho.dtype.kind not in ("f", "i", "u", "c"):
        raise Reject("quantum_bad_type", "rho non-numeric dtype")
    r = int(rho.shape[0])
    if r != rank:
        raise Reject("quantum_bad_type", "rho dimension != rank")
    if local_dimension < r:
        raise Reject("quantum_bad_type", "local_dimension < rho dimension")
    work = rho.astype(np.complex128)
    if not np.isfinite(work).all():
        raise Reject("quantum_bad_type", "rho non-finite")
    if float(np.max(np.abs(work - work.conj().T))) > 1e-9:
        raise Reject("quantum_non_hermitian", "rho not Hermitian")
    eig = np.linalg.eigvalsh((work + work.conj().T) / 2)
    if float(eig[0]) < -PSD_TOL:
        raise Reject("quantum_non_psd_rho", "rho min eigenvalue %.3g" % float(eig[0]))
    tr = complex(np.trace(work))
    if abs(tr - 1.0) > 1e-9:
        raise Reject("quantum_bad_trace", "rho trace != 1")
    if int(np.sum(eig > 1e-9)) != rank:
        raise Reject("quantum_bad_rank", "rho numeric rank != rank")
    effects = arrays.get(data.get("effects_key", "effects"))
    if effects is None:
        raise Reject("quantum_bad_type", "effects array missing")
    if list(effects.shape) != [m, 49, r, r]:
        raise Reject("quantum_bad_type", "effects shape != [m,49,r,r]")
    if effects.dtype.kind not in ("f", "i", "u", "c"):
        raise Reject("quantum_bad_type", "effects non-numeric dtype")
    ew = effects.astype(np.complex128)
    if not np.isfinite(ew).all():
        raise Reject("quantum_bad_type", "effects non-finite")
    if float(np.max(np.abs(ew - ew.conj().transpose(0, 1, 3, 2)))) > 1e-9:
        raise Reject("quantum_non_hermitian", "effects not Hermitian")
    min_eigs = []
    for i in range(m):
        for u in range(49):
            mat = (ew[i, u] + ew[i, u].conj().T) / 2
            min_eigs.append(float(np.linalg.eigvalsh(mat)[0]))
    emin = min(min_eigs)
    if emin < -PSD_TOL:
        raise Reject("quantum_non_psd_effect",
                     "effect min eigenvalue %.6g < -%g" % (emin, PSD_TOL))
    vec_key = data.get("vectors_key", "vectors")
    vectors = arrays.get(vec_key)
    if vectors is not None:
        vv = np.asarray(vectors)
        if list(vv.shape) != [m, 49, r]:
            raise Reject("quantum_bad_type", "vectors shape != [m,49,r]")
        vw = vv.astype(np.complex128)
        outer = vw[..., :, None] * vw[..., None, :].conj()
        gram_err = float(np.max(np.abs(ew - outer)))
        if gram_err > GRAM_TOL:
            raise Reject("quantum_gram_mismatch",
                         "outer-product residual %.6g > %g" % (gram_err, GRAM_TOL))
    sums = ew.sum(axis=1)
    comp_res = max(float(np.linalg.norm(sums[i] - work)) for i in range(m))
    if comp_res > COMP_TOL:
        raise Reject("quantum_inconsistent_completeness",
                     "max completeness residual %.6g > %g" % (comp_res, COMP_TOL))
    max_fro = 0.0
    worst = None
    for i in range(m):
        for j in range(i + 1, m):
            for u in range(49):
                for v in range(49):
                    if _c7_confusable(sites[u], sites[v]):
                        norm = float(np.linalg.norm(ew[i, u] @ ew[j, v]))
                        if norm > max_fro:
                            max_fro = norm
                            worst = [i, j, u, v]
    if max_fro >= ORTH_TOL:
        raise Reject("quantum_orthogonality_residual",
                     "computed Frobenius residual %.6g >= %g at %r (self-claimed field ignored)"
                     % (max_fro, ORTH_TOL, worst))
    return "valid POVM code m=%d rank=%d effects_min_eig=%.3g orth_residual=%.3g" % (
        m, rank, emin, max_fro)


# ---------------------------------------------------------------------------
# NPA degree-4 receipt manifests
# ---------------------------------------------------------------------------


def _load_matrix_entry(entry, base: Path, label: str, psd_category: str):
    if not isinstance(entry, dict) or not isinstance(entry.get("path"), str):
        raise Reject("quantum_bad_type", label + " needs path")
    target = base / entry["path"]
    if not target.is_file():
        raise Reject("quantum_bad_type", label + " file missing: " + entry["path"])
    if sha256_file(target) != entry.get("sha256"):
        raise Reject("quantum_bad_type", label + " sha256 mismatch")
    if target.suffix == ".npy":
        arr = np.load(target, allow_pickle=False)
    elif target.suffix == ".npz":
        with np.load(target, allow_pickle=False) as z:
            key = entry.get("key")
            if key is None:
                if len(z.files) != 1:
                    raise Reject("quantum_bad_type", label + " ambiguous npz keys")
                key = z.files[0]
            arr = np.asarray(z[key])
    else:
        raise Reject("quantum_bad_type", label + " unsupported suffix")
    arr = np.asarray(arr)
    if arr.ndim != 2 or arr.dtype.kind not in ("f", "i", "u", "c"):
        raise Reject("quantum_bad_type", label + " must be 2-D numeric")
    if "shape" in entry and [int(x) for x in entry["shape"]] != list(arr.shape):
        raise Reject("quantum_bad_type", label + " declared shape mismatch")
    if "dtype" in entry and str(entry["dtype"]) != str(arr.dtype):
        raise Reject("quantum_bad_type", label + " declared dtype mismatch")
    w = arr.astype(np.complex128)
    if not np.isfinite(w).all():
        raise Reject("quantum_bad_type", label + " non-finite")
    if float(np.max(np.abs(w - w.conj().T))) > HERM_TOL:
        raise Reject("quantum_non_hermitian", label + " not Hermitian")
    mineig = float(np.linalg.eigvalsh((w + w.conj().T) / 2)[0])
    if mineig < -NPA_PSD_TOL:
        raise Reject(psd_category, "%s min eigenvalue %.6g < -%g" % (label, mineig, NPA_PSD_TOL))
    return mineig


def validate_npa(obj, base: Path):
    if not isinstance(obj, dict):
        raise Reject("quantum_bad_type", "top level is not an object")
    if obj.get("manifest_kind") != "npa_degree4":
        raise Reject("quantum_bad_type", "manifest_kind is not npa_degree4")
    if not isinstance(obj.get("claim_id"), str) or not obj["claim_id"]:
        raise Reject("quantum_bad_type", "claim_id missing")
    claim_type = obj.get("claim_type")
    if claim_type not in ("upper", "lower", "diagnostic"):
        raise Reject("quantum_bad_type", "claim_type invalid")
    # Solver: CLARABEL-only.
    solver_names = []
    solver = obj.get("solver")
    if isinstance(solver, dict):
        for k in ("name", "solver", "solver_name", "names", "solvers", "used"):
            if k in solver:
                v = solver[k]
                if isinstance(v, str):
                    solver_names.append(v)
                elif isinstance(v, list):
                    solver_names.extend(x if isinstance(x, str) else x.get("name", "")
                                        for x in v if isinstance(x, (str, dict)))
    if isinstance(solver, str):
        solver_names.append(solver)
    normalized = sorted({s.strip().upper() for s in solver_names if isinstance(s, str) and s.strip()})
    scs_flag = bool(obj.get("scs_only")) or bool(obj.get("only_scs"))
    if isinstance(solver, dict):
        scs_flag = scs_flag or bool(solver.get("scs_only")) or bool(solver.get("only_scs"))
    if normalized != ["CLARABEL"] or scs_flag:
        raise Reject("quantum_solver_not_clarabel",
                     "solver names %r, scs_only=%r" % (normalized, scs_flag))
    # Degree / level checks (normative: degree metadata must be consistent with 4).
    if "level" in obj:
        lvl = obj["level"]
        if not _is_int(lvl) or lvl != 4:
            raise Reject("quantum_wrong_level", "level=%r != 4" % (lvl,))
    else:
        fallback = obj.get("npa_level", obj.get("degree", obj.get("moment_degree")))
        if not _is_int(fallback) or fallback != 4:
            raise Reject("quantum_wrong_degree", "degree fallback=%r != 4" % (fallback,))
    definition = obj.get("definition")
    if not isinstance(definition, (dict, str, list)) or not definition:
        raise Reject("quantum_bad_type", "definition missing")
    for label, val in (("degree", obj.get("degree")),
                       ("moment_degree", obj.get("moment_degree")),
                       ("npa_degree", obj.get("npa_degree"))):
        if val is not None and (not _is_int(val) or val != 4):
            raise Reject("quantum_wrong_degree", "%s=%r != 4" % (label, val))
    if isinstance(definition, dict):
        for key in ("moment_degree", "npa_degree", "degree"):
            val = definition.get(key)
            if val is not None and (not _is_int(val) or val != 4):
                raise Reject("quantum_wrong_degree", "definition.%s=%r != 4" % (key, val))
    # Objectives.
    objectives = obj.get("objectives") if isinstance(obj.get("objectives"), dict) else {}
    primal = objectives.get("primal", objectives.get("primal_objective"))
    dual = objectives.get("dual", objectives.get("dual_objective"))
    if not _is_num(primal) or not _is_num(dual):
        raise Reject("quantum_missing_objective", "primal/dual objective missing")
    p, q = float(primal), float(dual)
    gap = abs(p - q)
    if gap > NPA_GAP_TOL * max(1.0, abs(p), abs(q)):
        raise Reject("quantum_duality_gap_mismatch", "|primal-dual|=%.6g" % gap)
    # Residuals: non-empty mapping of bounded non-negative numbers; both
    # primal_residual and dual_residual must be explicitly present and numeric.
    residuals = obj.get("residuals")
    if not isinstance(residuals, dict) or not residuals:
        raise Reject("quantum_missing_residual", "residuals missing or empty")
    for req in ("primal_residual", "dual_residual"):
        if req not in residuals or not _is_num(residuals[req]):
            raise Reject("quantum_missing_residual", "residuals.%s missing/null" % req)
    for k, v in residuals.items():
        if not _is_num(v):
            raise Reject("quantum_missing_residual", "residuals.%s is not a finite number" % k)
        if float(v) < 0 or float(v) > RESID_TOL:
            raise Reject("quantum_residual_out_of_range", "residuals.%s=%r" % (k, v))
    # Declared PSD minima.
    psd = obj.get("psd_min_eigenvalues")
    if not isinstance(psd, dict) or not psd:
        raise Reject("quantum_missing_psd_values", "psd_min_eigenvalues missing/empty")
    for k, v in psd.items():
        if not _is_num(v):
            raise Reject("quantum_missing_psd_values", "psd_min_eigenvalues.%s invalid" % k)
        if float(v) < -NPA_PSD_TOL:
            raise Reject("quantum_non_psd_receipt",
                         "psd_min_eigenvalues.%s=%.6g < -%g" % (k, float(v), NPA_PSD_TOL))
    # Declared PSD matrix blocks.
    for idx, entry in enumerate(obj.get("matrices", []) or []):
        _load_matrix_entry(entry, base, "matrices[%d]" % idx, "quantum_non_psd_matrix")
    # Dual receipt.
    receipt = obj.get("dual_receipt")
    if receipt is None:
        if claim_type == "upper":
            raise Reject("quantum_missing_dual_receipt", "upper claim requires dual_receipt")
        return "diagnostic NPA manifest without dual receipt passes structural checks"
    if not isinstance(receipt, dict):
        raise Reject("quantum_missing_dual_receipt", "dual_receipt is not an object")
    rec_mins = []
    for idx, entry in enumerate(receipt.get("matrices", []) or []):
        rec_mins.append(_load_matrix_entry(entry, base, "dual_receipt.matrix[%d]" % idx,
                                           "quantum_non_psd_receipt"))
    eig_list = receipt.get("eigenvalues", receipt.get("dual_eigenvalues"))
    eig_vals = []
    if eig_list is not None:
        if not isinstance(eig_list, list) or not eig_list or not all(_is_num(x) for x in eig_list):
            raise Reject("quantum_bad_type", "receipt eigenvalues must be non-empty numeric list")
        eig_vals = [float(x) for x in eig_list]
        if min(eig_vals) < -NPA_PSD_TOL:
            raise Reject("quantum_non_psd_receipt",
                         "receipt eigenvalue min %.6g < -%g" % (min(eig_vals), NPA_PSD_TOL))
        rec_mins.append(min(eig_vals))
    if not rec_mins:
        raise Reject("quantum_missing_dual_receipt", "receipt has no matrix or eigenvalue data")
    computed_min = min(rec_mins)
    claimed_min = receipt.get("claimed_min_eigenvalue", receipt.get("min_eigenvalue"))
    if claimed_min is not None:
        if not _is_num(claimed_min) or abs(float(claimed_min) - computed_min) > NPA_EIG_MATCH_TOL * max(1.0, abs(computed_min)):
            raise Reject("quantum_dual_receipt_mismatch",
                         "claimed_min_eigenvalue %r != computed %.6g" % (claimed_min, computed_min))
    claimed_dual = receipt.get("claimed_dual_objective", receipt.get("dual_objective"))
    if claimed_dual is not None:
        if not _is_num(claimed_dual) or abs(float(claimed_dual) - q) > NPA_GAP_TOL * max(1.0, abs(q), abs(float(claimed_dual))):
            raise Reject("quantum_dual_receipt_mismatch", "claimed dual objective mismatch")
    if claim_type == "upper":
        threshold = receipt.get("threshold", obj.get("threshold"))
        if not _is_num(threshold):
            raise Reject("quantum_missing_dual_receipt", "threshold missing/non-numeric")
        margin = float(threshold) - q
        if margin < NPA_MIN_MARGIN:
            raise Reject("quantum_dual_receipt_mismatch",
                         "margin %.6g < %g" % (margin, NPA_MIN_MARGIN))
        claimed_margin = receipt.get("margin")
        if claimed_margin is not None:
            if not _is_num(claimed_margin) or abs(float(claimed_margin) - margin) > NPA_EIG_MATCH_TOL * max(1.0, abs(margin)):
                raise Reject("quantum_dual_receipt_mismatch", "claimed margin mismatch")
    return "valid npa_degree4 manifest (%s): gap=%.3g margin=%s" % (
        claim_type, gap, "n/a" if claim_type != "upper" else "%.6g" % (float(receipt.get("threshold")) - q))


# ---------------------------------------------------------------------------
# Lean modules
# ---------------------------------------------------------------------------


def strip_lean_comments_and_strings(text: str) -> str:
    out = []
    n = len(text)
    i = 0
    while i < n:
        ch = text[i]
        nxt = text[i + 1] if i + 1 < n else ""
        if ch == "-" and nxt == "-":
            j = i
            while j < n and text[j] != "\n":
                j += 1
            out.append(" " * (j - i))
            i = j
        elif ch == "/" and nxt == "-":
            depth = 1
            j = i + 2
            while j < n and depth > 0:
                if text[j] == "/" and j + 1 < n and text[j + 1] == "-":
                    depth += 1
                    j += 2
                elif text[j] == "-" and j + 1 < n and text[j + 1] == "/":
                    depth -= 1
                    j += 2
                else:
                    j += 1
            out.append("".join("\n" if c == "\n" else " " for c in text[i:j]))
            i = j
        elif ch == '"':
            j = i + 1
            while j < n:
                if text[j] == "\\":
                    j += 2
                    continue
                if text[j] == '"':
                    j += 1
                    break
                j += 1
            out.append("".join("\n" if c == "\n" else " " for c in text[i:j]))
            i = j
        else:
            out.append(ch)
            i += 1
    return "".join(out)


LEAN_TOKEN_CATEGORIES = {
    "sorry": "lean_forbidden_sorry",
    "admit": "lean_forbidden_admit",
    "axiom": "lean_forbidden_axiom",
    "native_decide": "lean_forbidden_native_decide",
}


def lean_static_scan(text: str):
    sanitized = strip_lean_comments_and_strings(text)
    hits = []
    for m in re.finditer(r"[A-Za-z_][A-Za-z0-9_'!?]*", sanitized):
        tok = m.group(0)
        if tok in LEAN_TOKEN_CATEGORIES:
            hits.append(tok)
    return hits


AXIOM_DEPENDS_RE = re.compile(
    r"(?:'([^'\n]+)'|([A-Za-z_\u00C0-\uFFFF][\w.'!?]*))\s+depends on axioms:\s*\[([^\]]*)\]", re.S)
AXIOM_NONE_RE = re.compile(
    r"(?:'([^'\n]+)'|([A-Za-z_\u00C0-\uFFFF][\w.'!?]*))\s+does not depend on any axioms")


def parse_print_axioms(text: str):
    parsed = {}
    for m in AXIOM_DEPENDS_RE.finditer(text):
        name = m.group(1) if m.group(1) is not None else m.group(2)
        raw = m.group(3)
        parsed[name] = tuple(sorted({tok.strip() for tok in raw.split(",") if tok.strip()}))
    for m in AXIOM_NONE_RE.finditer(text):
        name = m.group(1) if m.group(1) is not None else m.group(2)
        parsed[name] = ()
    return parsed


def validate_lean(obj, base: Path):
    if not isinstance(obj, dict):
        raise Reject("quantum_bad_type", "top level is not an object")
    if obj.get("manifest_kind") != "lean_module":
        raise Reject("quantum_bad_type", "manifest_kind is not lean_module")
    cid = obj.get("claim_id")
    if not isinstance(cid, str) or not cid:
        raise Reject("quantum_bad_type", "claim_id missing")
    files = obj.get("files")
    if not isinstance(files, list) or not files:
        raise Reject("quantum_bad_type", "files must be a non-empty list")
    declared = set()
    for idx, entry in enumerate(files):
        if not isinstance(entry, dict) or not isinstance(entry.get("path"), str):
            raise Reject("quantum_bad_type", "file[%d] needs path" % idx)
        target = base / entry["path"]
        if not target.is_file():
            raise Reject("quantum_bad_type", "file[%d] missing" % idx)
        raw = target.read_bytes()
        if entry.get("sha256") != sha256_file(target):
            raise Reject("quantum_bad_type", "file[%d] sha256 mismatch" % idx)
        try:
            text = raw.decode("utf-8")
        except UnicodeDecodeError:
            raise Reject("quantum_bad_type", "file[%d] not UTF-8" % idx)
        hits = lean_static_scan(text)
        if hits:
            tok = hits[0]
            raise Reject(LEAN_TOKEN_CATEGORIES[tok],
                         "forbidden Lean token %r in %s" % (tok, entry["path"]))
        decls = entry.get("declarations")
        if isinstance(decls, list):
            declared.update(d for d in decls if isinstance(d, str))
    ax_claim = obj.get("axioms")
    if isinstance(ax_claim, dict):
        declared.update(ax_claim.keys())
    if not declared:
        raise Reject("quantum_bad_type", "no declarations")
    lean_info = obj.get("lean") if isinstance(obj.get("lean"), dict) else {}
    exit_code = lean_info.get("exit_code", obj.get("exit_code"))
    if not _is_int(exit_code) or exit_code != 0:
        raise Reject("lean_nonzero_exit", "lean exit_code=%r" % (exit_code,))
    version = lean_info.get("version", obj.get("lean_version"))
    if not isinstance(version, str) or "4.32.2" not in version:
        raise Reject("lean_wrong_version", "lean.version=%r" % (version,))
    capture_text = ""
    for key in ("print_axioms_output", "capture", "stdout", "output"):
        val = lean_info.get(key)
        if isinstance(val, str):
            capture_text += val + "\n"
    for container in (lean_info, obj):
        for key in ("stdout_path", "log_path", "capture_path", "print_axioms_path"):
            val = container.get(key)
            if isinstance(val, str):
                target = base / val
                if not target.is_file():
                    raise Reject("lean_missing_axiom_capture", "%s missing: %s" % (key, val))
                capture_text += target.read_text(encoding="utf-8", errors="replace") + "\n"
    parsed = parse_print_axioms(capture_text)
    if not parsed:
        raise Reject("lean_disallowed_axiom", "no #print axioms result parsed")
    for name in sorted(declared):
        if name not in parsed:
            raise Reject("lean_missing_axioms_result", "no #print axioms result for %s" % name)
        axioms = set(parsed[name])
        bad = sorted(axioms - ALLOWED_AXIOMS)
        if bad:
            raise Reject("lean_disallowed_axiom",
                         "%s depends on disallowed axiom(s) %r" % (name, bad))
        if isinstance(ax_claim, dict) and name in ax_claim:
            claimed = ax_claim[name]
            if not isinstance(claimed, list) or set(claimed) != axioms:
                raise Reject("lean_claimed_axiom_mismatch",
                             "%s claimed %r vs parsed %r" % (name, claimed, sorted(axioms)))
    return "clean Lean module; %d declaration(s), axioms subset of allowed" % len(declared)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main() -> int:
    index = json.loads((HERE / "index.json").read_text(encoding="utf-8"))
    entries = index["fixtures"]
    vocabulary = set(index["error_category_vocabulary"])
    manifest_paths = {e["file"] for e in entries}
    asset_paths = {a["file"] for a in index.get("assets", [])}
    on_disk = {str(p.relative_to(HERE)) for p in FIX.rglob("*") if p.is_file()}
    report = {
        "suite": index["suite"],
        "checked": len(entries),
        "matched": 0,
        "mismatches": [],
        "hash_mismatches": [],
        "asset_hash_mismatches": [],
        "orphan_files": sorted(on_disk - manifest_paths - asset_paths),
        "missing_files": sorted(p for p in manifest_paths if not (HERE / p).is_file()),
        "missing_assets": sorted(p for p in asset_paths if not (HERE / p).is_file()),
        "fixtures": [],
    }
    ok_all = True
    for a in index.get("assets", []):
        p = HERE / a["file"]
        if p.is_file() and sha256_file(p) != a["sha256"]:
            report["asset_hash_mismatches"].append({"file": a["file"], "expected": a["sha256"]})
            ok_all = False
    for e in entries:
        path = HERE / e["file"]
        row = {
            "id": e["id"],
            "file": e["file"],
            "kind": e["kind"],
            "expect": e["expect"],
            "expected_category": e["error_category"],
        }
        if not path.is_file():
            row.update({"match": False, "error": "file missing"})
            report["fixtures"].append(row)
            report["mismatches"].append({"id": e["id"], "error": "file missing"})
            ok_all = False
            continue
        actual_hash = sha256_file(path)
        if actual_hash != e["sha256"]:
            report["hash_mismatches"].append(
                {"id": e["id"], "expected": e["sha256"], "actual": actual_hash})
            ok_all = False
        if e["error_category"] is not None and e["error_category"] not in vocabulary:
            report["mismatches"].append({"id": e["id"], "error": "category not in vocabulary"})
            ok_all = False
        computed_verdict = None
        computed_cat = None
        detail = ""
        try:
            obj = json.loads(path.read_text(encoding="utf-8"))
            kind = e["kind"]
            if kind == "discrete_z7":
                detail = validate_discrete(obj)
            elif kind == "continuous_torus":
                detail = validate_torus(obj)
            elif kind == "povm_code":
                detail = validate_povm(obj, path.parent)
            elif kind == "npa_degree4":
                detail = validate_npa(obj, path.parent)
            elif kind == "lean_module":
                detail = validate_lean(obj, path.parent)
            else:
                raise Reject("unknown_kind", "kind=%r" % (kind,))
            computed_verdict = "pass"
        except Reject as r:
            computed_verdict = "fail"
            computed_cat = r.category
            detail = r.detail
        except Exception as ex:
            computed_verdict = "error"
            computed_cat = "oracle_exception"
            detail = "%s: %s" % (type(ex).__name__, ex)
        expected_cat = e["error_category"] if e["expect"] == "fail" else None
        match = (computed_verdict == e["expect"]) and (computed_cat == expected_cat)
        row.update({
            "computed_verdict": computed_verdict,
            "computed_category": computed_cat,
            "match": bool(match),
            "detail": detail,
        })
        report["fixtures"].append(row)
        if match:
            report["matched"] += 1
            print("ORACLE PASS %-10s %-72s -> %s%s" %
                  (e["id"], e["file"], computed_verdict,
                   "" if computed_cat is None else " [" + computed_cat + "]"))
        else:
            ok_all = False
            report["mismatches"].append({
                "id": e["id"], "file": e["file"], "expect": e["expect"],
                "expected_category": expected_cat, "computed_verdict": computed_verdict,
                "computed_category": computed_cat, "detail": detail,
            })
            print("ORACLE FAIL %-10s %-72s expected %s/%s got %s/%s :: %s" %
                  (e["id"], e["file"], e["expect"], expected_cat,
                   computed_verdict, computed_cat, detail))

    used = {e["error_category"] for e in entries if e["error_category"] is not None}
    report["unused_categories"] = sorted(vocabulary - used)
    report["unknown_categories"] = sorted(used - vocabulary)
    if (report["orphan_files"] or report["missing_files"] or report["missing_assets"]
            or report["hash_mismatches"] or report["asset_hash_mismatches"]):
        ok_all = False
    report["all_ok"] = bool(ok_all)
    REPORT.parent.mkdir(parents=True, exist_ok=True)
    REPORT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print("ORACLE SUMMARY: %d/%d fixtures matched; mismatches=%d hash_mismatches=%d "
          "asset_mismatches=%d orphans=%d missing=%d unused_categories=%d all_ok=%s" %
          (report["matched"], report["checked"], len(report["mismatches"]),
           len(report["hash_mismatches"]), len(report["asset_hash_mismatches"]),
           len(report["orphan_files"]), len(report["missing_files"]),
           len(report["unused_categories"]), report["all_ok"]))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
