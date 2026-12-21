#!/usr/bin/env python3
"""verify_self.py -- standalone deterministic verifier for Pod-1 certificate packages.

Independent of build_pod1_manifest.py (no shared code / no imports from it).
Checks a package directory produced by build_pod1_manifest.py:

  * SHA256SUMS.json covers every package file and every hash matches;
  * npa_degree4 submission.json independently against the v1.1.0 schema rules
    (all checks re-implemented here; same check names, no verifier import);
  * dual block .npy matrices: hashes, shape, dtype, finiteness, symmetry, PSD
    (eigenvalues >= -1e-7), claimed min eigenvalue;
  * exact rational Farkas certificate (dual_certificate.json + reduced_sdp.json):
      - exact stationarity identity over fractions.Fraction (must be 0),
      - exact rational PSD decision of every dual slack block by symmetric
        Gaussian elimination / Schur complement,
      - exact dual objective D and claimed D / margin / homogeneous scaling,
      - exclusion rule (c == 0 and D < 0 for farkas_infeasible),
      - consistency with manifest objectives/residuals/dual_receipt;
  * rational_farkas_manifest.json (Pod-6 format): system file hash, canonical
    hashes in reconstruction, certificate consistency with dual_certificate;
  * reconstruction_map.json hash binding and orbit map well-formedness.

Diagnostic packages from ``build_pod1_manifest.py --pod1-data`` (no certificate
exists) are also accepted for verification: they are checked for hash/structure
consistency and for their honest ``claim_type: diagnostic`` status.

Usage:
  python -B -W error scripts/verify_self.py --package PKG_DIR [--json-out PATH]
  python -B -W error scripts/verify_self.py --selftest [--json-out PATH]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import numpy as np

TOOL = "verify_self.py"
VERSION = "1.0.0"
RAT_RE = re.compile(r"^[+-]?[0-9]+(/[0-9]+)?$")


# ---------------------------------------------------------------------------
# strict JSON / hashing / rationals
# ---------------------------------------------------------------------------
def _reject_dup(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"duplicate JSON key {k!r}")
        out[k] = v
    return out


def _reject_const(tok):
    raise ValueError(f"non-finite JSON constant {tok!r}")


def _finite_float(tok):
    v = float(tok)
    if not math.isfinite(v):
        raise ValueError(f"non-finite JSON number {tok!r}")
    return v


def loads_strict(raw: bytes):
    return json.loads(raw.decode("utf-8"), object_pairs_hook=_reject_dup,
                      parse_constant=_reject_const, parse_float=_finite_float)


def load_json(path: Path):
    raw = path.read_bytes()
    return loads_strict(raw), raw


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def canonical_json(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True, allow_nan=False)


def canonical_sha256(obj) -> str:
    return sha256_bytes(canonical_json(obj).encode("utf-8"))


def parse_rat(v, where="rational") -> Fraction:
    if type(v) is int:
        return Fraction(v, 1)
    if type(v) is str:
        if not RAT_RE.fullmatch(v):
            raise ValueError(f"{where}: invalid rational string {v!r}")
        if "/" in v:
            a, b = v.split("/", 1)
            if int(b) <= 0:
                raise ValueError(f"{where}: denominator must be positive: {v!r}")
            return Fraction(int(a), int(b))
        return Fraction(int(v), 1)
    raise ValueError(f"{where}: expected int or rational string, got {type(v).__name__}")


def rat_str(v: Fraction) -> str:
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"


def parse_vec(v, where="vector", length=None):
    if not isinstance(v, list):
        raise ValueError(f"{where}: expected list")
    if length is not None and len(v) != length:
        raise ValueError(f"{where}: expected length {length}, got {len(v)}")
    return [parse_rat(x, f"{where}[{i}]") for i, x in enumerate(v)]


def parse_sym(value, d: int, where="matrix"):
    """Dense dxd symmetric or {'sparse': [[i,j,rat],...]} -> dense list of lists of Fraction."""
    rows = [[Fraction(0)] * d for _ in range(d)]
    if isinstance(value, dict) and "sparse" in value:
        seen = set()
        for t, ent in enumerate(value["sparse"]):
            if not isinstance(ent, list) or len(ent) != 3:
                raise ValueError(f"{where}.sparse[{t}]: expected [i,j,rational]")
            i, j, val = ent
            if type(i) is not int or type(j) is not int or not (0 <= i <= j < d):
                raise ValueError(f"{where}.sparse[{t}]: bad indices")
            if (i, j) in seen:
                raise ValueError(f"{where}.sparse: duplicate ({i},{j})")
            seen.add((i, j))
            f = parse_rat(val, f"{where}.sparse[{t}][2]")
            rows[i][j] = f
            rows[j][i] = f
        return rows
    if not isinstance(value, list) or len(value) != d:
        raise ValueError(f"{where}: expected {d}x{d} matrix")
    for i, row in enumerate(value):
        if not isinstance(row, list) or len(row) != d:
            raise ValueError(f"{where}: row {i} has wrong length")
        for j, x in enumerate(row):
            rows[i][j] = parse_rat(x, f"{where}[{i}][{j}]")
    for i in range(d):
        for j in range(i + 1, d):
            if rows[i][j] != rows[j][i]:
                raise ValueError(f"{where}: not symmetric at ({i},{j})")
    return rows


# ---------------------------------------------------------------------------
# exact PSD (symmetric elimination over Q)
# ---------------------------------------------------------------------------
def exact_psd(matrix):
    n = len(matrix)
    A = [row[:] for row in matrix]
    pos = 0
    zero = 0
    for i in range(n):
        diag = A[i][i]
        if diag < 0:
            return False, f"negative diagonal at {i}: {rat_str(diag)}"
        if diag == 0:
            for j in range(i + 1, n):
                if A[i][j] != 0:
                    return False, f"zero diagonal at {i} with nonzero off-diagonal ({i},{j})"
            zero += 1
            continue
        pos += 1
        inv = Fraction(1, 1) / diag
        ri = A[i]
        for r in range(i + 1, n):
            a = A[r][i]
            if a == 0:
                continue
            fac = a * inv
            rr = A[r]
            for c in range(i + 1, n):
                v = ri[c]
                if v != 0:
                    rr[c] -= fac * v
            rr[i] = Fraction(0)
            ri[r] = Fraction(0)
    return True, f"exact PSD ({pos} positive pivots, {zero} zero pivots)"


# ---------------------------------------------------------------------------
# npa_degree4 replica (semantics of verify_lower_and_quantum.py v1.1.0)
# ---------------------------------------------------------------------------
def _is_int(v):
    return type(v) is int


def _is_num(v):
    return type(v) is int or (type(v) is float and math.isfinite(v))


def _nonempty_str(v):
    return isinstance(v, str) and bool(v.strip())


def _collect_numeric(value, prefix=""):
    out = []
    if isinstance(value, dict):
        for k in sorted(value, key=str):
            out.extend(_collect_numeric(value[k], f"{prefix}.{k}" if prefix else str(k)))
    elif isinstance(value, list):
        for i, item in enumerate(value):
            out.extend(_collect_numeric(item, f"{prefix}[{i}]"))
    elif _is_num(value):
        out.append((prefix, float(value) if type(value) is float else int(value)))
    return out


def _bad_leaf_paths(value, prefix=""):
    out = []
    if isinstance(value, dict):
        for k in sorted(value, key=str):
            out.extend(_bad_leaf_paths(value[k], f"{prefix}.{k}" if prefix else str(k)))
    elif isinstance(value, list):
        for i, item in enumerate(value):
            out.extend(_bad_leaf_paths(item, f"{prefix}[{i}]"))
    elif not _is_num(value):
        out.append(prefix)
    return out


def _solver_names(obj):
    names = []

    def add(v):
        if isinstance(v, str):
            names.append(v)
        elif isinstance(v, list):
            for it in v:
                if isinstance(it, str):
                    names.append(it)
                elif isinstance(it, dict):
                    for k in ("name", "solver", "solver_name", "backend", "backend_name"):
                        if isinstance(it.get(k), str):
                            names.append(it[k])
        elif isinstance(v, dict):
            for k in ("name", "solver", "solver_name", "names", "solvers", "used",
                      "backend", "backend_name", "solver_backend"):
                if k in v:
                    add(v[k])

    for key in ("solver", "solver_name", "solvers", "solver_names", "solvers_used", "backend"):
        if key in obj:
            add(obj[key])
    return names


def check_matrix_entry(entry, base: Path, add, label: str):
    if not isinstance(entry, dict):
        add(f"{label}.entry", False, "entry must be object")
        return None
    p = entry.get("path")
    if not _nonempty_str(p):
        add(f"{label}.path", False, "missing path")
        return None
    tgt = Path(p)
    if not tgt.is_absolute():
        tgt = base / p
    if not tgt.is_file():
        add(f"{label}.exists", False, str(p))
        return None
    raw_sha = sha256_file(tgt)
    add(f"{label}.sha256", entry.get("sha256") == raw_sha, raw_sha)
    key = entry.get("key")
    try:
        if tgt.suffix == ".npy":
            arr = np.load(tgt, allow_pickle=False)
        elif tgt.suffix == ".npz":
            with np.load(tgt, allow_pickle=False) as z:
                keys = list(z.files)
                use = key if _nonempty_str(key) else (keys[0] if len(keys) == 1 else None)
                if use is None or use not in keys:
                    add(f"{label}.npz_key", False)
                    return None
                arr = z[use]
        else:
            add(f"{label}.format", False, "unsupported suffix")
            return None
    except Exception as exc:
        add(f"{label}.load", False, str(exc))
        return None
    arr = np.asarray(arr)
    if arr.ndim != 2:
        add(f"{label}.ndim", False, "matrix must be 2-D")
        return None
    ok_dtype = getattr(arr.dtype, "kind", "") in ("f", "i", "u", "c")
    add(f"{label}.numeric_dtype", ok_dtype, str(arr.dtype))
    shape_decl = entry.get("shape")
    shape_ok = (isinstance(shape_decl, list) and len(shape_decl) == 2
                and all(_is_int(x) and x >= 0 for x in shape_decl)
                and list(shape_decl) == list(arr.shape))
    add(f"{label}.shape", shape_ok, {"declared": shape_decl, "actual": list(arr.shape)})
    if "dtype" in entry:
        add(f"{label}.dtype", str(entry.get("dtype")) == str(arr.dtype))
    if not ok_dtype or arr.size == 0:
        return None
    work = arr.astype(np.complex128 if arr.dtype.kind == "c" else np.float64, copy=False)
    finite = bool(np.isfinite(work).all())
    add(f"{label}.finite", finite)
    if not finite:
        return None
    herm_err = float(np.max(np.abs(work - work.conj().T)))
    add(f"{label}.hermitian", herm_err <= 1e-9, herm_err)
    if herm_err > 1e-9:
        return None
    eig = np.linalg.eigvalsh(work)
    mn = float(eig[0])
    add(f"{label}.psd", mn >= -1e-7, {"min_eigenvalue": mn, "tol": 1e-7})
    if "min_eigenvalue" in entry:
        cl = entry.get("min_eigenvalue")
        if _is_num(cl):
            add(f"{label}.min_eigenvalue_match",
                abs(float(cl) - mn) <= 1e-6 * max(1.0, abs(mn)), {"claimed": cl, "computed": mn})
        else:
            add(f"{label}.min_eigenvalue_match", False)
    return {"arr": arr, "min_eigenvalue": mn, "path": tgt}


def check_npa_manifest(obj, base: Path, add):
    """Full replica of verify_npa (same check names)."""
    add("schema.manifest_kind", obj.get("manifest_kind", obj.get("kind")) == "npa_degree4")
    cid = obj.get("claim_id", obj.get("witness_id", obj.get("id")))
    add("schema.claim_id", _nonempty_str(cid))
    ct = obj.get("claim_type")
    claim_type = ct.strip().lower() if isinstance(ct, str) else None
    add("schema.claim_type", claim_type in ("upper", "lower", "diagnostic"), ct)
    names = _solver_names(obj)
    normalized = sorted({s.strip().upper() for s in names if isinstance(s, str) and s.strip()})
    scs_flag = bool(obj.get("scs_only")) or bool(obj.get("only_scs")) or bool(obj.get("scs_only_claim"))
    if isinstance(obj.get("solver"), dict):
        scs_flag = scs_flag or bool(obj["solver"].get("scs_only")) or bool(obj["solver"].get("only_scs"))
    add("solver.clarabel_only", normalized == ["CLARABEL"] and not scs_flag,
        {"names": normalized, "scs_only_flag": scs_flag})
    status_val = obj.get("solver_status")
    if isinstance(obj.get("solver"), dict) and "status" in obj["solver"]:
        status_val = obj["solver"].get("status")
    sn = status_val.strip().lower() if isinstance(status_val, str) else None
    add("solver.status_decisive", sn in ("optimal", "optimal_inaccurate", "solved"), status_val)
    lf = {}
    for key in ("level", "npa_level", "degree", "moment_degree"):
        if key in obj:
            lf[key] = obj[key]
    if isinstance(obj.get("definition"), dict):
        for key in ("moment_degree", "degree", "npa_degree", "level"):
            if key in obj["definition"]:
                lf[f"definition.{key}"] = obj["definition"][key]
    levels_ok = bool(lf) and all(_is_int(v) and v == 4 for v in lf.values())
    add("degree.level_4", levels_ok, lf)
    add("degree.all_level_fields_consistent_4", levels_ok, lf)
    definition = obj.get("definition")
    if isinstance(definition, str):
        has_def = bool(definition.strip())
    elif isinstance(definition, (dict, list)):
        has_def = len(definition) > 0
    else:
        has_def = all(k in obj for k in ("moment_basis", "localizers"))
    add("schema.definition", has_def)
    objectives = obj.get("objectives") if isinstance(obj.get("objectives"), dict) else {}
    primal = objectives.get("primal", objectives.get("primal_objective", obj.get("primal_objective", obj.get("primal"))))
    dual = objectives.get("dual", objectives.get("dual_objective", obj.get("dual_objective", obj.get("dual"))))
    p_ok, d_ok = _is_num(primal), _is_num(dual)
    add("objectives.primal", p_ok, primal if p_ok else None)
    add("objectives.dual", d_ok, dual if d_ok else None)
    if p_ok and d_ok:
        p, q = float(primal), float(dual)
        gap = abs(p - q)
        tol = 1e-6 * max(1.0, abs(p), abs(q))
        add("objectives.primal_dual_agreement", gap <= tol, {"gap": gap, "tol": tol})
        for key in ("primal_dual_gap", "gap"):
            if key in objectives and _is_num(objectives[key]):
                add(f"objectives.{key}_consistent",
                    abs(float(objectives[key]) - gap) <= 1e-6 * max(1.0, gap))
    residuals = obj.get("residuals")
    res_pairs = _collect_numeric(residuals, "residuals") if isinstance(residuals, dict) else []
    for key in ("primal_residual", "dual_residual", "max_residual", "residual"):
        if key in obj and _is_num(obj[key]):
            res_pairs.append((key, obj[key]))
    bad = _bad_leaf_paths(residuals, "residuals") if isinstance(residuals, dict) else []
    add("residuals.entries_numeric", not bad, bad or "none")
    toks = [[t for t in re.split(r"[^a-z0-9]+", n.lower()) if t] for n, _ in res_pairs]
    has_pr = any("primal" in t for t in toks)
    has_du = any(("dual" in t or "duality" in t) for t in toks)
    add("residuals.primal_and_dual_present", has_pr and has_du, {"has_primal": has_pr, "has_dual": has_du})
    res_ok = bool(res_pairs) and not bad and has_pr and has_du
    rv = {}
    for n, v in res_pairs:
        if v < 0 or float(v) > 1e-6:
            res_ok = False
        rv[n] = float(v)
    add("residuals.bounded", res_ok, {"tol": 1e-6, "values": rv})
    psd_raw = obj.get("psd_min_eigenvalues", obj.get("psd"))
    psd_pairs = []
    if isinstance(psd_raw, dict):
        psd_pairs = _collect_numeric(psd_raw, "psd")
    elif _is_num(psd_raw):
        psd_pairs = [("psd", float(psd_raw))]
    if not psd_pairs:
        for key in ("psd_min_eigenvalue", "min_eigenvalue"):
            if key in obj and _is_num(obj[key]):
                psd_pairs.append((key, float(obj[key])))
    psd_bad = _bad_leaf_paths(psd_raw, "psd") if isinstance(psd_raw, (dict, list)) else []
    add("psd.entries_numeric", not psd_bad, psd_bad or "none")
    psd_ok = bool(psd_pairs)
    pv = {}
    for n, v in psd_pairs:
        if float(v) < -1e-7:
            psd_ok = False
        pv[n] = float(v)
    add("psd.min_eigenvalues_bounded", psd_ok, {"tol": 1e-7, "values": pv})
    loaded_top = []
    matrices = obj.get("matrices", [])
    if not isinstance(matrices, list):
        add("matrices.list", False, "matrices must be a list")
        matrices = []
    for idx, entry in enumerate(matrices):
        got = check_matrix_entry(entry, base, add, f"matrix[{idx}]")
        if got is not None:
            loaded_top.append(got)
    receipt = obj.get("dual_receipt")
    receipt_ok = isinstance(receipt, dict)
    if claim_type == "upper":
        add("dual_receipt.present", receipt_ok)
    else:
        add("dual_receipt.present_if_supplied", (receipt is None) or receipt_ok)
    rec_loaded = []
    computed_min = None
    if receipt_ok:
        rms = receipt.get("matrices", [])
        if not isinstance(rms, list):
            add("dual_receipt.matrices_list", False)
            rms = []
        for idx, entry in enumerate(rms):
            got = check_matrix_entry(entry, base, add, f"dual_receipt.matrix[{idx}]")
            if got is not None:
                rec_loaded.append(got)
        eig_list = receipt.get("eigenvalues", receipt.get("dual_eigenvalues"))
        eig_vals = []
        if isinstance(eig_list, list) and eig_list:
            eig_vals = [float(x) for x in eig_list if _is_num(x)]
            list_ok = len(eig_vals) == len(eig_list)
            add("dual_receipt.eigenvalues_numeric", list_ok, len(eig_list))
            if list_ok:
                add("dual_receipt.eigenvalues_psd", min(eig_vals) >= -1e-7,
                    {"min_eigenvalue": min(eig_vals), "tol": 1e-7})
        elif eig_list is not None:
            add("dual_receipt.eigenvalues_numeric", False)
        have = bool(rec_loaded) or bool(eig_vals)
        add("dual_receipt.eigenvalue_data_present", have)
        cands = []
        if rec_loaded:
            cands.append(min(x["min_eigenvalue"] for x in rec_loaded))
        if eig_vals:
            cands.append(min(eig_vals))
        computed_min = min(cands) if cands else None
        claimed_min = receipt.get("claimed_min_eigenvalue", receipt.get("min_eigenvalue"))
        if claimed_min is not None:
            if _is_num(claimed_min) and computed_min is not None:
                add("dual_receipt.claimed_min_eigenvalue_matches",
                    abs(float(claimed_min) - computed_min) <= 1e-6 * max(1.0, abs(computed_min)),
                    {"claimed": claimed_min, "computed": computed_min})
            else:
                add("dual_receipt.claimed_min_eigenvalue_matches", False)
        if "claimed_dual_objective" in receipt or "dual_objective" in receipt:
            cd = receipt.get("claimed_dual_objective", receipt.get("dual_objective"))
            if _is_num(cd) and d_ok:
                tol = 1e-6 * max(1.0, abs(float(dual)), abs(float(cd)))
                add("dual_receipt.claimed_dual_objective_matches",
                    abs(float(cd) - float(dual)) <= tol, {"claimed": cd, "dual": dual})
            else:
                add("dual_receipt.claimed_dual_objective_matches", False)
        if claim_type == "upper":
            thr = receipt.get("threshold", obj.get("threshold", 11.0))
            thr_ok = _is_num(thr)
            add("dual_receipt.threshold_numeric", thr_ok, thr if thr_ok else None)
            if thr_ok and d_ok:
                margin = float(thr) - float(dual)
                add("dual_receipt.positive_margin_to_threshold", margin >= 1e-6,
                    {"threshold": float(thr), "dual": float(dual), "margin": margin})
                cm = receipt.get("margin")
                if cm is not None:
                    if _is_num(cm):
                        add("dual_receipt.claimed_margin_matches",
                            abs(float(cm) - margin) <= 1e-6 * max(1.0, abs(margin)),
                            {"claimed": cm, "computed": margin})
                    else:
                        add("dual_receipt.claimed_margin_matches", False)
                cb = obj.get("claimed_bound", obj.get("claimed_upper_bound"))
                if cb is not None:
                    if _is_num(cb):
                        add("claim.claimed_bound_consistent",
                            float(cb) >= float(dual) - 1e-6 * max(1.0, abs(float(dual))))
                    else:
                        add("claim.claimed_bound_consistent", False)
    return {"claim_type": claim_type, "loaded_top": loaded_top,
            "rec_loaded": rec_loaded, "computed_min": computed_min, "dual": dual, "primal": primal}


# ---------------------------------------------------------------------------
# exact certificate checks
# ---------------------------------------------------------------------------
def parse_reduced_sdp(raw):
    n = raw["n_variables"]
    c = parse_vec(raw["objective_c"], "objective_c", length=n)
    eq = raw["equalities"]
    r_eq = len(eq["b"])
    b_eq = parse_vec(eq["b"], "b_eq", length=r_eq)
    A_eq = {}
    for t, e in enumerate(eq["A"].get("sparse", [])):
        r, i, val = e
        f = parse_rat(val, f"A_eq[{t}]")
        if f != 0:
            A_eq[(r, i)] = f
    ineq = raw["inequalities"]
    r_ineq = len(ineq["b"])
    b_ineq = parse_vec(ineq["b"], "b_ineq", length=r_ineq)
    A_ineq = {}
    for t, e in enumerate(ineq["A"].get("sparse", [])):
        j, i, val = e
        f = parse_rat(val, f"A_ineq[{t}]")
        if f != 0:
            A_ineq[(j, i)] = f
    blocks = []
    for blk in raw["psd_blocks"]:
        d = blk["size"]
        S0 = {}
        for e in blk.get("S0_sparse", []):
            i, j, val = e
            f = parse_rat(val, "S0")
            if f != 0:
                S0[(i, j)] = f
        S = {}
        for e in blk.get("S_coeffs_sparse", []):
            vi, i, j, val = e
            f = parse_rat(val, "S_coeffs")
            if f != 0:
                S.setdefault(vi, {})[(i, j)] = f
        blocks.append({"name": blk["name"], "size": d, "S0": S0, "S": S})
    return {"n": n, "c": c, "r_eq": r_eq, "b_eq": b_eq, "A_eq": A_eq,
            "r_ineq": r_ineq, "b_ineq": b_ineq, "A_ineq": A_ineq, "blocks": blocks}


def frob(entries, Z):
    tot = Fraction(0)
    for (i, j), v in entries.items():
        tot += v * Z[i][j] if i == j else 2 * v * Z[i][j]
    return tot


def exact_dual_audit(sdp, y, z, Zs, add):
    n = sdp["n"]
    ok = len(y) == sdp["r_eq"] and len(z) == sdp["r_ineq"]
    add("exact.dimensions", ok, {"y": len(y), "r_eq": sdp["r_eq"], "z": len(z), "r_ineq": sdp["r_ineq"]})
    add("exact.z_nonnegative", all(v >= 0 for v in z),
        f"{sum(1 for v in z if v < 0)} negative entries")
    psd_ok = True
    for blk, Z in zip(sdp["blocks"], Zs):
        if blk["size"] != len(Z["matrix"]) or blk["name"] != Z["name"]:
            add(f"exact.block_psd:{blk['name']}", False, "size/name mismatch")
            psd_ok = False
            continue
        p_ok, detail = exact_psd(Z["matrix"])
        add(f"exact.block_psd:{blk['name']}", p_ok, detail)
        psd_ok = psd_ok and p_ok
    # stationarity
    res = [-ci for ci in sdp["c"]]
    for (r, i), v in sdp["A_eq"].items():
        res[i] += v * y[r]
    for (j, i), v in sdp["A_ineq"].items():
        res[i] += v * z[j]
    Zmap = {Z["name"]: Z["matrix"] for Z in Zs}
    for blk in sdp["blocks"]:
        Z = Zmap.get(blk["name"])
        if Z is None:
            continue
        for vi, ent in blk["S"].items():
            res[vi] -= frob(ent, Z)
    nz = sum(1 for v in res if v != 0)
    max_abs = max((abs(v) for v in res), default=Fraction(0))
    add("exact.stationarity_zero", nz == 0, {"nonzero": nz, "max_abs": rat_str(max_abs)})
    D = Fraction(0)
    for r in range(sdp["r_eq"]):
        D += y[r] * sdp["b_eq"][r]
    for j in range(sdp["r_ineq"]):
        D += z[j] * sdp["b_ineq"][j]
    for blk in sdp["blocks"]:
        Z = Zmap.get(blk["name"])
        if Z is not None:
            D += frob(blk["S0"], Z)
    return {"ok": ok and psd_ok and nz == 0, "D": D, "stationarity_max_abs": max_abs}


# ---------------------------------------------------------------------------
# package verification
# ---------------------------------------------------------------------------
def verify_package(pkg: Path):
    pkg = pkg.resolve()
    checks = []

    def add(name, ok, detail=None):
        checks.append({"name": name, "ok": bool(ok), "detail": detail})

    report = {"tool": TOOL, "version": VERSION, "package": str(pkg), "checks": checks}
    # ---- SHA256SUMS ----
    sums_path = pkg / "SHA256SUMS.json"
    if not sums_path.is_file():
        add("hashes.present", False, "SHA256SUMS.json missing")
        report["ok"] = False
        return report
    sums, _ = load_json(sums_path)
    files = sums.get("files", {}) if isinstance(sums, dict) else {}
    actual_files = sorted(str(f.relative_to(pkg)) for f in pkg.rglob("*")
                          if f.is_file() and f.name != "SHA256SUMS.json")
    listed_ok = True
    for rel, h in sorted(files.items()):
        p = pkg / rel
        if not p.is_file():
            add(f"hashes.exists:{rel}", False, "missing file")
            listed_ok = False
            continue
        actual = sha256_file(p)
        if actual != h:
            add(f"hashes.match:{rel}", False, {"declared": h, "actual": actual})
            listed_ok = False
    add("hashes.all_listed_match", listed_ok, f"{len(files)} files")
    add("hashes.complete", sorted(files.keys()) == actual_files,
        {"unlisted": sorted(set(actual_files) - set(files.keys())),
         "extra_listed": sorted(set(files.keys()) - set(actual_files))})

    cert_pkg = (pkg / "dual_certificate.json").is_file() and (pkg / "reduced_sdp.json").is_file()
    diag_pkg = (pkg / "diagnostic_record.json").is_file()
    if diag_pkg and not cert_pkg:
        report["kind"] = "diagnostic_record"
        try:
            rec, _ = load_json(pkg / "diagnostic_record.json")
        except Exception as exc:
            add("diag.parse", False, str(exc))
            report["ok"] = all(c["ok"] for c in checks)
            return report
        add("diag.schema", rec.get("schema") == "pod1-diagnostic-record/1", rec.get("schema"))
        add("diag.honest_status",
            "DIAGNOSTIC" in str(rec.get("honest_status", "")).upper(),
            rec.get("honest_status"))
        sys_path = pkg / rec["rationalized_system"]["path"]
        if sys_path.is_file():
            sys_raw = sys_path.read_bytes()
            sys_sha = sha256_bytes(sys_raw)
            add("diag.system_sha_matches_record", sys_sha == rec["rationalized_system"]["sha256"])
            system = loads_strict(sys_raw)
            ch = {
                "system_sha256": canonical_sha256(system),
                "blocks_sha256": canonical_sha256(system["psd_blocks"]),
                "equations_sha256": canonical_sha256({"rhs": system["rhs"],
                                                      "free_variables": system["free_variables"]}),
            }
            add("diag.system_canonical_hashes_match",
                ch == rec["rationalized_system"].get("canonical_hashes"), ch)
        else:
            add("diag.system_exists", False, str(sys_path))
        mpath = pkg / rec["pod6_diagnostic_manifest"]["path"]
        if mpath.is_file():
            man, _ = load_json(mpath)
            add("diag.manifest_kind", man.get("manifest_kind") == "rational_farkas")
            add("diag.manifest_claim_type_diagnostic", man.get("claim_type") == "diagnostic",
                man.get("claim_type"))
            sref = man.get("system", {})
            add("diag.manifest_system_ref_hash",
                isinstance(sref, dict) and (pkg / str(sref.get("path"))).is_file()
                and sha256_file(pkg / sref["path"]) == sref.get("sha256"))
            if sys_path.is_file():
                system = loads_strict(sys_path.read_bytes())
                ch = {
                    "system_sha256": canonical_sha256(system),
                    "blocks_sha256": canonical_sha256(system["psd_blocks"]),
                    "equations_sha256": canonical_sha256({"rhs": system["rhs"],
                                                          "free_variables": system["free_variables"]}),
                }
                rec_m = man.get("reconstruction", {})
                add("diag.manifest_canonical_hashes",
                    all(rec_m.get(k) == v for k, v in ch.items()), ch)
            # zero multiplier is honestly not a certificate: D == 0
            rec_m = man.get("reconstruction", {})
            ry = rec_m.get("reduced_y", [])
            mp = rec_m.get("map", [])
            zero_y = all(parse_rat(v, "reduced_y") == 0 for v in ry) if isinstance(ry, list) else False
            add("diag.zero_multiplier_not_certificate", zero_y,
                "Y=0 gives dual objective 0, so no exclusion (correctly diagnostic)")
        else:
            add("diag.manifest_exists", False, str(mpath))
        rm_path = pkg / "reconstruction_map.json"
        if rm_path.is_file():
            rm, _ = load_json(rm_path)
            add("diag.reconstruction_present",
                isinstance(rm.get("n_full"), int) and isinstance(rm.get("n_reduced"), int)
                and rm.get("n_reduced", 0) > 0)
            fc = rm.get("free_cols", [])
            pc = rm.get("pivot_cols", [])
            zc = rm.get("zero_cols", [])
            cols = list(fc) + list(pc) + list(zc)
            add("diag.reconstruction_columns_partition",
                len(cols) == len(set(cols)) == rm.get("n_full"),
                {"n_cols": len(cols), "n_unique": len(set(cols)), "n_full": rm.get("n_full")})
        report["ok"] = all(c["ok"] for c in checks)
        report["status"] = "diagnostic_record_consistent" if report["ok"] else "diagnostic_record_failed"
        return report

    if not cert_pkg:
        add("kernel.package_kind", False, "neither certificate package nor diagnostic record detected")
        report["ok"] = False
        return report

    report["kind"] = "certificate_package"
    # ---- load artifacts ----
    manifest, _ = load_json(pkg / "submission.json")
    rc = check_npa_manifest(manifest, pkg, add)
    report["npa_claim_type"] = rc["claim_type"]
    add("npa.status_consistent",
        (rc["claim_type"] == "upper") == (all(c["ok"] for c in checks if c["name"].startswith(("schema.", "solver.", "degree.")))), "")

    # ---- exact reduced sdp + dual certificate ----
    sdp_raw, _ = load_json(pkg / "reduced_sdp.json")
    sdp = parse_reduced_sdp(sdp_raw)
    dc, _ = load_json(pkg / "dual_certificate.json")
    y = parse_vec(dc["y"], "y", length=sdp["r_eq"])
    z = parse_vec(dc["z"], "z", length=sdp["r_ineq"])
    Zs = []
    for k, blk_raw in enumerate(dc["Z_blocks"]):
        d = blk_raw["size"]
        M = parse_sym(blk_raw["matrix"], d, f"Z_blocks[{k}]")
        Zs.append({"name": blk_raw["name"], "size": d, "matrix": M})
    ex = exact_dual_audit(sdp, y, z, Zs, add)
    D = ex["D"]
    add("exact.claimed_dual_objective",
        parse_rat(dc["claimed_dual_objective_D"], "claimed") == D,
        {"claimed": dc["claimed_dual_objective_D"], "computed": rat_str(D)})
    add("exact.claimed_margin", parse_rat(dc["claimed_margin"], "margin") == -D)
    scale = parse_rat(dc.get("homogeneous_scale", "1"), "scale")
    orig_D = parse_rat(dc.get("original_dual_objective_D", rat_str(D)), "orig_D")
    add("exact.homogeneous_scaling_consistent", scale > 0 and orig_D * scale == D,
        {"original_D": rat_str(orig_D), "scale": rat_str(scale), "D": rat_str(D)})
    rule = dc.get("exclusion_rule", manifest.get("exact_certificate", {}).get("exclusion_rule"))
    c_zero = all(ci == 0 for ci in sdp["c"])
    if rule == "farkas_infeasible":
        add("exact.exclusion_rule_holds", bool(c_zero and D < 0),
            {"c_zero": c_zero, "D": rat_str(D)})
    elif rule == "dual_bound_le_zero":
        add("exact.exclusion_rule_holds", bool(D <= 0), {"D": rat_str(D)})
    elif rule == "dual_bound_le_claimed_bound":
        cb = parse_rat(manifest.get("claimed_bound"), "claimed_bound") if manifest.get("claimed_bound") is not None else None
        add("exact.exclusion_rule_holds", bool(cb is not None and D <= cb and float(cb) <= 10.0),
            {"D": rat_str(D), "claimed_bound": manifest.get("claimed_bound")})
    else:
        add("exact.exclusion_rule_holds", False, f"unknown rule {rule!r}")

    # manifest number consistency
    if rc["dual"] is not None and _is_num(rc["dual"]):
        q = float(rc["dual"])
        add("manifest.dual_objective_matches_exact",
            abs(q - float(D)) <= 1e-12 * max(1.0, abs(float(D))),
            {"manifest": q, "exact_float": float(D)})
    # residual consistency
    res = manifest.get("residuals", {})
    if isinstance(res.get("dual_stationarity_max_abs"), (int, float)):
        add("manifest.stationarity_residual_matches_exact",
            abs(float(res["dual_stationarity_max_abs"]) - float(ex["stationarity_max_abs"])) <= 1e-15)
    # dual receipt matrices vs exact Z blocks
    listed = {str(Path(e["path"])): e for e in manifest.get("dual_receipt", {}).get("matrices", [])}
    after_hash_ok = all(c["ok"] for c in checks)
    for k, Z in enumerate(Zs):
        arr = np.array([[float(v) for v in row] for row in Z["matrix"]], dtype=np.float64)
        match = None
        for got in rc["rec_loaded"]:
            if got["arr"].shape == arr.shape and np.array_equal(got["arr"].astype(np.float64), arr):
                match = got
                break
        add(f"exact.matrix_file_matches:{Z['name']}", match is not None,
            "a receipt .npy equals float64(exact Z_k)")

    # ---- rational_farkas manifest structural checks ----
    rf_path = pkg / "rational_farkas_manifest.json"
    if rf_path.is_file():
        rf, _ = load_json(rf_path)
        add("rf.kind", rf.get("manifest_kind") == "rational_farkas")
        sref = rf.get("system", {})
        sys_path = pkg / str(sref.get("path"))
        if sys_path.is_file():
            sys_raw = sys_path.read_bytes()
            add("rf.system_sha256_matches", sha256_bytes(sys_raw) == sref.get("sha256"))
            system = loads_strict(sys_raw)
            ch = {
                "system_sha256": canonical_sha256(system),
                "blocks_sha256": canonical_sha256(system["psd_blocks"]),
                "equations_sha256": canonical_sha256({"rhs": system["rhs"],
                                                      "free_variables": system["free_variables"]}),
            }
            rec = rf.get("reconstruction", {})
            add("rf.reconstruction_hashes_match", all(rec.get(k) == v for k, v in ch.items()), ch)
            try:
                rid = [parse_rat(v, "reduced_y") for v in rec.get("reduced_y", [])]
                rows = rec.get("map", [])
                y_full = [sum(parse_rat(rows[k][j], "map") * rid[j] for j in range(len(rid)))
                          for k in range(len(rows))]
                add("rf.map_dimensions", len(rows) == len(system["rhs"]))
                cert = rf.get("certificate", {})
                if cert.get("kind") == "infeasibility_farkas":
                    add("rf.claim_type_consistent",
                        (rf.get("claim_type") == "exclusion_certificate") or rf.get("claim_type") == "diagnostic")
                    if "y" in cert:
                        cy = parse_vec(cert["y"], "cert.y")
                        add("rf.cert_y_equals_map_reduced_y", cy == y_full)
                elif cert.get("kind") == "feasibility_primal":
                    add("rf.claim_type_consistent",
                        (rf.get("claim_type") == "feasibility_certificate") or rf.get("claim_type") == "diagnostic")
                    blocks = cert.get("blocks", {})
                    add("rf.cert_blocks_cover_system",
                        set(blocks.keys()) == {b["name"] for b in system["psd_blocks"]})
                    fv = parse_vec(cert.get("free_values", []), "free_values")
                    add("rf.free_values_equal_y", fv == y)
                # normalization rhs check for dual-feasibility encoding
                if rf.get("encoding") == "dual_feasibility":
                    add("rf.normalization_rhs_is_minus_D",
                        parse_rat(system["rhs"][-1], "rhs[-1]") == -D,
                        {"rhs[-1]": system["rhs"][-1], "minus_D": rat_str(-D)})
            except Exception as exc:
                add("rf.structure", False, str(exc))
        else:
            add("rf.system_file_exists", False, str(sys_path))
    else:
        add("rf.manifest_exists", False, "rational_farkas_manifest.json missing")

    # ---- reconstruction map ----
    rm_path = pkg / "reconstruction_map.json"
    if rm_path.is_file():
        rm, _ = load_json(rm_path)
        add("recon.reduced_sdp_sha256_binding",
            rm.get("reduced_sdp_sha256") == sha256_file(pkg / "reduced_sdp.json"))
        if rm.get("orbits") is not None:
            orbits = rm["orbits"]
            try:
                n_red = rm.get("reduced_variables", sdp["n"])
                n_full = rm.get("n_full", n_red)
                flat = []
                for orb in orbits:
                    idx = orb.get("full_indices") if isinstance(orb, dict) else orb
                    flat.extend(int(i) for i in idx)
                add("recon.orbits_partition_reduced",
                    len(orbits) == n_red and len(flat) == len(set(flat)) == n_full
                    and set(flat) == set(range(n_full)))
            except Exception as exc:
                add("recon.orbits_partition_reduced", False, str(exc))
        else:
            add("recon.map_kind_declared", isinstance(rm.get("map_kind"), str) and bool(rm.get("map_kind")))
    else:
        add("recon.present", False, "reconstruction_map.json missing")

    report["ok"] = all(c["ok"] for c in checks)
    report["status"] = "verified_package" if report["ok"] else "package_checks_failed"
    report["failed_checks"] = [c["name"] for c in checks if not c["ok"]]
    report["exact_D"] = rat_str(D)
    return report


# ---------------------------------------------------------------------------
# selftest: build toy package with builder, verify, then tamper
# ---------------------------------------------------------------------------
def _run(cmd, cwd=None):
    env = dict(os.environ)
    env.update({"CUDA_VISIBLE_DEVICES": "", "OPENBLAS_NUM_THREADS": "1",
                "OMP_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1"})
    return subprocess.run(cmd, capture_output=True, text=True, cwd=cwd, env=env)


def _rehash(pkg: Path):
    sums = {}
    for f in sorted(pkg.rglob("*")):
        if f.is_file() and f.name != "SHA256SUMS.json":
            sums[str(f.relative_to(pkg))] = sha256_file(f)
    (pkg / "SHA256SUMS.json").write_text(json.dumps({"schema": "pod1-sha256sums/1", "files": sums},
                                                    indent=1, sort_keys=True) + "\n", encoding="utf-8")


def run_selftest():
    here = Path(__file__).resolve().parent
    agent = here.parent
    builder = here / "build_pod1_manifest.py"
    bundle = agent / "outputs" / "selftest_toy_bundle" / "bundle.json"
    tests = []
    if not builder.is_file() or not bundle.is_file():
        print(json.dumps({"ok": False, "reason": "builder or toy bundle missing"}, indent=1))
        return 1
    with tempfile.TemporaryDirectory(prefix="qd_p1_w10_selftest_") as td:
        td = Path(td)
        pkg = td / "pkg"
        r = _run([sys.executable, "-B", "-W", "error", str(builder), "--bundle", str(bundle),
                  "--out", str(pkg), "--mode", "require-upper"])
        tests.append({"name": "build.toy.require_upper", "ok": r.returncode == 0,
                      "returncode": r.returncode, "stderr": r.stderr[-500:]})
        rep = verify_package(pkg)
        tests.append({"name": "verify.untampered_package", "ok": bool(rep["ok"]),
                      "failed": rep.get("failed_checks", [])})
        # tamper cases (each rehashed so only the semantic check can catch it)
        def mutate(name, fn, expect_substr):
            tgt = td / name
            if tgt.exists():
                shutil.rmtree(tgt)
            shutil.copytree(pkg, tgt)
            fn(tgt)
            _rehash(tgt)
            rr = verify_package(tgt)
            failed = rr.get("failed_checks", [])
            matched = (not rr["ok"]) and any(expect_substr in f for f in failed)
            tests.append({"name": f"tamper.{name}", "ok": bool(matched),
                          "expected_failure_substring": expect_substr,
                          "failed": failed[:8]})
        def edit_json(path, fn):
            d = loads_strict(path.read_bytes())
            fn(d)
            path.write_text(json.dumps(d, indent=1, sort_keys=True) + "\n", encoding="utf-8")

        def t1(t):
            edit_json(t / "submission.json", lambda d: d["objectives"].__setitem__("dual", 0.0))
        mutate("manifest_dual_zero", t1, "manifest.dual_objective_matches_exact")

        def t2(t):
            edit_json(t / "dual_certificate.json", lambda d: d.__setitem__("z", ["-1/2"]))
        mutate("negative_z", t2, "exact.z_nonnegative")

        def t3(t):
            def f(d):
                d["Z_blocks"][0]["matrix"] = [["1", "1/4"], ["1/4", "-1"]]
            edit_json(t / "dual_certificate.json", f)
        mutate("negative_psd_block", t3, "exact.block_psd:")

        def t4(t):
            edit_json(t / "dual_certificate.json", lambda d: d.__setitem__("y", ["2"]))
        mutate("wrong_y_stationarity", t4, "exact.stationarity_zero")

        def t5(t):
            edit_json(t / "submission.json", lambda d: d["dual_receipt"].__setitem__("margin", 0.0))
        mutate("wrong_margin_claim", t5, "dual_receipt.claimed_margin_matches")

        def t6(t):
            (t / "matrices" / "dual_block_01.npy").unlink()
        mutate("missing_matrix", t6, "dual_receipt.matrix[1].exists")

        def t7(t):
            # claimed_bound must be >= objectives.dual; -1 is below the exact dual (-7.45e-9)
            edit_json(t / "submission.json", lambda d: d.__setitem__("claimed_bound", -1.0))
        mutate("claimed_bound_below_dual", t7, "claim.claimed_bound_consistent")

        def t8(t):
            edit_json(t / "dual_certificate.json", lambda d: d.__setitem__("original_dual_objective_D", "-1"))
        mutate("bad_scaling", t8, "exact.homogeneous_scaling_consistent")

        def t9(t):
            p = t / "SHA256SUMS.json"
            d = loads_strict(p.read_bytes())
            k = sorted(d["files"])[0]
            d["files"][k] = "0" * 64
            p.write_text(json.dumps(d, indent=1, sort_keys=True) + "\n", encoding="utf-8")
        # t9 must NOT be rehashed; special case
        tgt = td / "tamper_bad_sha"
        shutil.copytree(pkg, tgt)
        t9(tgt)
        rr = verify_package(tgt)
        tests.append({"name": "tamper.sha256sums_entry", "ok": (not rr["ok"]) and
                      any("hashes" in f for f in rr.get("failed_checks", [])),
                      "failed": rr.get("failed_checks", [])[:5]})
    ok = all(t["ok"] for t in tests)
    out = {"tool": TOOL, "version": VERSION, "selftest_ok": ok, "total": len(tests),
           "passed": sum(1 for t in tests if t["ok"]), "tests": tests}
    print(json.dumps(out, indent=1, sort_keys=True))
    return 0 if ok else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description="Standalone Pod-1 package verifier")
    ap.add_argument("--package", help="package directory to verify")
    ap.add_argument("--json-out", default=None)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        rc = run_selftest()
        return rc
    if not args.package:
        ap.error("--package DIR or --selftest required")
    rep = verify_package(Path(args.package))
    txt = json.dumps(rep, indent=1, sort_keys=True)
    if args.json_out:
        Path(args.json_out).write_text(txt + "\n", encoding="utf-8")
    print(txt)
    return 0 if rep["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
