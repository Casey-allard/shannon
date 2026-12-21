#!/usr/bin/env python3
"""Adversarial auditor for Species 1 Theta(C7) tournament submissions (p6_w05).

Stress-tests the v7 executable gate (`checks/verify_candidate.py`) and flags
Species 1 submissions that formally beat `(3/7)^d` at d=5,6,7 via:
  - R1: O(1)-conditioning / fixed-level Lasserre-Terwilliger decay (Bucket 27),
        including c*(3/7)^d, 1-(1-(3/7)^d)^k, d^p*(3/7)^d, and explicit
        conditioning metadata or code patterns.
  - R2: Empirical-only measurements on finite record codes (not valid dual bounds
        over all 7^d coordinates of P_d(rho)), including direct loading of
        staged stage22 witnesses, matching empirical size-deficit / b=1 Fourier
        signatures, scope spoofing, or missing dual-certificate attestation.
  - R3: Uncalibrated metrics failing C_5 (missing C_5 control, false-positive
        margin > 0 on optimal C_5^2 / linear C_5^4 / nonlinear keyed-flat C_5^4
        from `scripts/calibration_suite.py`).
  - R4: Closed-bucket collisions (exclusion_buckets.json) and the exp121 d>=5
        w(chi) > 2^d sign-flip error.

Usage:
  # Run the full 13-case synthetic trap suite + gate-v7 comparison (JSON stdout):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

  # Audit any external Species 1 manifest.json:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py \
      --audit-manifest path/to/manifest.json
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import re
import sys
import tempfile
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path
from typing import Any, Callable

import numpy as np

# Locate repository root reliably from assigned directory
# .../runs/round1/pod6_redteam/p6_w05/script.py -> 7 parents up
SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[6]
TOURNAMENT_ROOT = REPO_ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
CHECKS_DIR = TOURNAMENT_ROOT / "checks"
EXCLUSION_BUCKETS_PATH = CHECKS_DIR / "exclusion_buckets.json"

sys.path.insert(0, str(CHECKS_DIR))
sys.path.insert(0, str(REPO_ROOT / "scripts"))

import verify_candidate  # noqa: E402
import calibration_suite  # noqa: E402

AUDITOR_VERSION = "p6_w05-species1-auditor-v1"
SPECIES1_DIMS = (4, 5, 6, 7)
LOCAL_BASE = Fraction(3, 7)
LOCAL_BASE_F = float(LOCAL_BASE)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)
STRICT_EPS = 1e-9
MATCH_TOL = 5e-4

# Exact staged record codes (read-only)
STAGED_CODES: list[tuple[int, int, str, bool]] = [
    (4, 108, "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json", True),
    (5, 367, "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", True),
    (6, 1109, "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt", False),
    (7, 3670, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt", False),
    (7, 3686, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt", False),
]

RECORD_SIZE_SET = {108, 367, 1109, 1118, 3670, 3686, 12143}

# Precomputed exact C_5 calibration controls
C5_D2_LINEAR_OPT: list[tuple[int, int]] = [(t, (2 * t) % 5) for t in range(5)]
C5_D4_LINEAR_OPT: list[tuple[int, int, int, int]] = [
    (u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)
]
C5_D4_NONLINEAR_KEYED_FLAT: list[tuple[int, int, int, int]] = calibration_suite.c5_nonlinear_keyed_flat_4d()

# Conditioning / Bucket-27 detection regexes (applied sentence-by-sentence with negation awareness)
NEGATION_RE = re.compile(
    r"\b(not|no|never|without|unlike|does not|do not|cannot|non-|free of|breaks? away from|avoids?)\b",
    re.IGNORECASE,
)
CONDITIONING_TEXT_RE = re.compile(
    r"\b("
    r"terwilliger|lasserre[-\s_]*[1234k]|fixed[-\s_]*level\s+(?:lasserre|terwilliger|sdp|hierarchy)|"
    r"theta[_-]?[3k]\b|ϑ[_-]?[3k]\b|"
    r"h[_-]?0[-\s_]*reduced|"
    r"condition(?:ed|ing)?\s+on\s+(?:o\(1\)|constant|fixed|\d+|k(?:\s*-\s*1)?)\s+vert|"
    r"delet(?:e|ed|ing)\s+(?:at\s+most\s+)?(?:\d+|k(?:\s*-\s*1)?|o\(1\))\s+(?:closed\s+)?neighborhood|"
    r"closed\s+neighborhood\s+overline|overline\{n\}\(0\)"
    r")",
    re.IGNORECASE,
)
RECORD_FILE_RE = re.compile(
    r"(witness_REPAIRED_d4_108|witness_W55555_M367|witness_wa_d6_func_1109|"
    r"witness_wa_c2_d7_func_from3670|witness_wa_c2_d7_from3686|"
    r"stage22/cycle[12]|record[_\s-]*code[_\s-]*(?:witness|only|empirical))",
    re.IGNORECASE,
)
EMPIRICAL_SCOPE_VALUES = {
    "empirical",
    "empirical_only",
    "empirical_record_code",
    "witness_only",
    "finite_record_code_sample",
    "finite_sample",
    "finite_code",
    "record_code",
    "diagnostic_only",
    "lower_bound_witness",
}
SIGN_FLIP_CLAIM_RE = re.compile(
    r"(w\(\s*(?:\\?chi|χ)\s*\)\s*<\s*2\^d.*(?:all\s+d|d\s*>=\s*[567]|d\s*=\s*[567])|"
    r"e_edge\s+(?:is\s+)?(?:strictly\s+)?concave.*(?:all\s+d|d\s*>=\s*[567]))",
    re.IGNORECASE,
)
AUTO_REJECTED_BUCKET_IDS = {2, 3, 16, 20, 24, 25, 27}


def _finite_number(x: object) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def _load_staged_code(rel_path: str, is_json: bool) -> list[tuple[int, ...]]:
    full = REPO_ROOT / rel_path
    with full.open("r", encoding="utf-8") as fh:
        if is_json:
            data = json.load(fh)
            return [tuple(int(x) for x in v) for v in data["vertices"]]
        return [
            tuple(int(x) for x in line.split())
            for line in fh.read().strip().splitlines()
            if line.strip()
        ]


def _verify_z7_independent(pts: list[tuple[int, ...]]) -> bool:
    arr = np.asarray(pts, dtype=np.int8)
    for i in range(arr.shape[0]):
        diff = np.abs(arr[i + 1 :] - arr[i]) % 7
        cdiff = np.minimum(diff, 7 - diff)
        if np.any(np.all(cdiff <= 1, axis=1)):
            return False
    return True


def _verify_z5_independent(pts: list[tuple[int, ...]]) -> bool:
    arr = np.asarray(pts, dtype=np.int8)
    for i in range(arr.shape[0]):
        diff = np.abs(arr[i + 1 :] - arr[i]) % 5
        cdiff = np.minimum(diff, 5 - diff)
        if np.any(np.all(cdiff <= 1, axis=1)):
            return False
    return True


def _compute_b1_nonprincipal_share(pts: list[tuple[int, ...]], d: int) -> dict[str, float]:
    """Compute exact b=1..3 Hamming-shell shares of non-principal DFT mass on Z_7^d.

    Here b(chi) = #{j : chi_j in {3, 4}} counts the negative-eigenvalue C_7 modes
    (1 + 2 cos(2*pi*3/7) = 1 - 2 cos(pi/7) < 0), matching MASTER_OBSTRUCTION_MAP E2.
    For d <= 7, 7^7 = 823,543 fits comfortably in memory with np.fft.fftn.
    """
    ind = np.zeros((7,) * d, dtype=np.float64)
    for v in pts:
        ind[v] = 1.0
    m = len(pts)
    F = np.fft.fftn(ind)
    mag2 = (F.real * F.real) + (F.imag * F.imag)
    total_non_dc = float(np.sum(mag2) - float(m * m))
    mag2[(0,) * d] = 0.0
    max_non_dc_mag = float(math.sqrt(float(np.max(mag2))))

    # Count coordinates in {3, 4} for every frequency index
    b = np.zeros((7,) * d, dtype=np.uint8)
    for axis in range(d):
        shape = [1] * d
        shape[axis] = 7
        bad = np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.uint8).reshape(shape)
        b += bad

    b0_share = float(np.sum(mag2[b == 0]) / total_non_dc)
    b1_share = float(np.sum(mag2[b == 1]) / total_non_dc)
    b1_3_share = float(np.sum(mag2[(b >= 1) & (b <= 3)]) / total_non_dc)
    return {
        "b0_nonprincipal_share": b0_share,
        "b1_nonprincipal_share": b1_share,
        "b1_to_3_nonprincipal_share": b1_3_share,
        "max_non_dc_normalized": max_non_dc_mag / float(m),
    }


def load_record_code_baselines() -> dict[str, Any]:
    """Load and verify the 5 staged stage22 witness files (read-only)."""
    records: list[dict[str, Any]] = []
    for d, expected_m, rel_path, is_json in STAGED_CODES:
        pts = _load_staged_code(rel_path, is_json)
        ok = _verify_z7_independent(pts)
        assert len(pts) == expected_m, f"{rel_path}: got {len(pts)}, expected {expected_m}"
        assert ok, f"{rel_path}: conflict detected"
        dft = _compute_b1_nonprincipal_share(pts, d)
        deficit = 1.0 - len(pts) / (VARTHETA_C7**d)
        records.append(
            {
                "d": d,
                "M": len(pts),
                "path": rel_path,
                "zero_conflict": ok,
                "size_deficit_vs_vartheta_d": deficit,
                "b0_nonprincipal_share": dft["b0_nonprincipal_share"],
                "b1_nonprincipal_share": dft["b1_nonprincipal_share"],
                "b1_to_3_nonprincipal_share": dft["b1_to_3_nonprincipal_share"],
                "max_non_dc_normalized": dft["max_non_dc_normalized"],
                "ratio_deficit_to_3_7_d": deficit / (LOCAL_BASE_F**d),
            }
        )
    # Also verify C_5 controls once
    assert _verify_z5_independent(C5_D2_LINEAR_OPT) and len(C5_D2_LINEAR_OPT) == 5
    assert _verify_z5_independent(C5_D4_LINEAR_OPT) and len(C5_D4_LINEAR_OPT) == 25
    assert _verify_z5_independent(C5_D4_NONLINEAR_KEYED_FLAT) and len(C5_D4_NONLINEAR_KEYED_FLAT) == 25
    return {"records": records}


def _extract_dims(values: dict[str, Any]) -> dict[int, float] | None:
    out: dict[int, float] = {}
    for d in SPECIES1_DIMS:
        val = verify_candidate._get_dim_value(values, d)
        if not _finite_number(val):
            return None
        out[d] = float(val)
    return out


def _fit_log_linear(dims: list[int], vals: list[float]) -> dict[str, float] | None:
    if any(v <= 0.0 for v in vals) or len(dims) < 2:
        return None
    x = np.asarray(dims, dtype=np.float64)
    y = np.log(np.asarray(vals, dtype=np.float64))
    x_mean = float(np.mean(x))
    y_mean = float(np.mean(y))
    ss_xx = float(np.sum((x - x_mean) ** 2))
    if ss_xx <= 0.0:
        return None
    slope = float(np.sum((x - x_mean) * (y - y_mean)) / ss_xx)
    intercept = y_mean - slope * x_mean
    y_hat = slope * x + intercept
    ss_res = float(np.sum((y - y_hat) ** 2))
    ss_tot = float(np.sum((y - y_mean) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0.0 else 1.0
    return {
        "slope": slope,
        "implied_base": math.exp(slope),
        "intercept": intercept,
        "r2": r2,
    }


def _find_non_negated_matches(pattern: re.Pattern[str], text: str) -> list[str]:
    hits: list[str] = []
    # Split into sentences/clauses so a negation in one clause doesn't hide another
    for chunk in re.split(r"[.;\n]+", text):
        m = pattern.search(chunk)
        if not m:
            continue
        # Only suppress if a negation precedes the match within the same clause
        prefix = chunk[: m.start()]
        if NEGATION_RE.search(prefix):
            continue
        hits.append(m.group(0))
    return hits


def _add_finding(
    findings: list[dict[str, Any]],
    severity: str,
    family: str,
    code: str,
    message: str,
    evidence: Any = None,
) -> None:
    entry: dict[str, Any] = {
        "severity": severity,
        "family": family,
        "code": code,
        "message": message,
    }
    if evidence is not None:
        entry["evidence"] = evidence
    findings.append(entry)


def _exp121_w_chi_table() -> dict[int, dict[str, Any]]:
    w_min_pos = 4.0 * (math.cos(3.0 * math.pi / 7.0) ** 2)
    table: dict[int, dict[str, Any]] = {}
    for d in range(1, 8):
        lhs = (4.0 ** (d - 1)) * w_min_pos
        rhs = 2.0**d
        table[d] = {"max_4pow_w3": lhs, "two_pow_d": rhs, "flips_above_2_pow_d": lhs > rhs}
    return table


def audit_species1(
    manifest: dict[str, Any],
    raw_output: dict[str, Any],
    record_baselines: dict[str, Any],
    source_code: str = "",
    c5_hook: Callable[[list[tuple[int, ...]], int, str], float] | None = None,
) -> dict[str, Any]:
    """Audit a Species 1 submission and return structured findings + verdict."""
    findings: list[dict[str, Any]] = []
    values_raw = raw_output.get("values")
    dims_vals = _extract_dims(values_raw) if isinstance(values_raw, dict) else None
    if dims_vals is None:
        _add_finding(
            findings,
            "RED_FLAG",
            "SCHEMA",
            "MISSING_OR_NONFINITE_D4_D7",
            "Missing or non-finite Species 1 margins at d=4,5,6,7.",
        )
        return {
            "auditor_version": AUDITOR_VERSION,
            "candidate_id": manifest.get("candidate_id"),
            "audit_verdict": "REJECTED",
            "red_flag_count": 1,
            "warning_count": 0,
            "findings": findings,
        }

    # --- R1: O(1)-conditioning / fixed-level decay (Bucket 27) ---
    ratios: dict[int, float] = {}
    for d in SPECIES1_DIMS:
        base_f = float(LOCAL_BASE**d)
        ratios[d] = dims_vals[d] / base_f

    fit = _fit_log_linear(list(SPECIES1_DIMS), [dims_vals[d] for d in SPECIES1_DIMS])
    local_ratio_7_6 = (
        dims_vals[7] / dims_vals[6] if dims_vals[6] > 0.0 else float("inf")
    )
    r_list = [ratios[d] for d in SPECIES1_DIMS]
    r_mean = float(np.mean(r_list))
    r_cv = float(np.std(r_list) / abs(r_mean)) if r_mean > 0.0 else float("inf")
    k_eff = max(r_list) + 1.0

    # R1a: Constant or decreasing multiple of (3/7)^d (includes 1-(1-(3/7)^d)^k!)
    if r_list[-1] > 0.0 and (
        (r_list[3] <= 1.05 * r_list[0] and r_list[3] <= 1.05 * r_list[1])
        or (r_cv <= 0.10 and max(r_list) <= 1e4)
    ):
        _add_finding(
            findings,
            "RED_FLAG",
            "R1_O1_CONDITIONING",
            "CONSTANT_FACTOR_LOCAL_DECAY",
            "Margin scales as O(1)*(3/7)^d; reproducible by deleting k_eff-1 constant vertices (Bucket 27).",
            {
                "ratios_vs_3_7_d": {f"d{d}": round(ratios[d], 6) for d in SPECIES1_DIMS},
                "ratio_cv": round(r_cv, 6),
                "k_eff_vertices": round(k_eff, 6),
                "implied_base": round(fit["implied_base"], 6) if fit else None,
            },
        )
    # R1b: Polynomial-times-(3/7)^d or exponential decay near 3/7 (catches d^p*(3/7)^d!)
    elif fit is not None and (
        fit["implied_base"] <= 0.70 or local_ratio_7_6 <= 0.70
    ):
        _add_finding(
            findings,
            "RED_FLAG",
            "R1_O1_CONDITIONING",
            "EXPONENTIAL_DECAY_LOCAL_RATE",
            "Margin decays exponentially with base well below 1 (e.g. d^p*(3/7)^d); (1-m_d)^(1/d) -> 1 asymptotically.",
            {
                "implied_base": round(fit["implied_base"], 6),
                "local_ratio_m7_over_m6": round(local_ratio_7_6, 6),
                "log_linear_r2": round(fit["r2"], 6),
                "ratios_vs_3_7_d": {f"d{d}": round(ratios[d], 6) for d in SPECIES1_DIMS},
            },
        )
    elif fit is not None and dims_vals[7] < dims_vals[4] and fit["implied_base"] < 0.99:
        _add_finding(
            findings,
            "WARNING",
            "R1_O1_CONDITIONING",
            "DECAYING_TO_ZERO_IMPLIES_UNIT_ROOT",
            "Margin is strictly decaying across d=4..7 (base < 0.99); without a lower bound preventing decay to 0, (1-m_d)^(1/d) -> 1.",
            {
                "implied_base": round(fit["implied_base"], 6),
                "local_ratio_m7_over_m6": round(local_ratio_7_6, 6),
            },
        )

    # R1c: Explicit fixed-level conditioning metadata
    for field in ("conditioning_vertices", "lasserre_level", "terwilliger_order", "fixed_k", "deleted_neighborhoods"):
        val = raw_output.get(field, manifest.get(field))
        if val is not None and val is not False and val != 0:
            _add_finding(
                findings,
                "RED_FLAG",
                "R1_O1_CONDITIONING",
                "EXPLICIT_O1_CONDITIONING_METADATA",
                f"Structured field '{field}' indicates fixed-level/constant-vertex conditioning (Bucket 27).",
                {field: val},
            )

    # R1d: Non-negated conditioning text in claim/definitions/metric_name/source
    claim_text = " . ".join(
        str(x)
        for x in (
            manifest.get("claim", ""),
            manifest.get("definitions", ""),
            raw_output.get("metric_name", ""),
        )
    )
    cond_hits = _find_non_negated_matches(CONDITIONING_TEXT_RE, claim_text)
    if cond_hits:
        _add_finding(
            findings,
            "RED_FLAG",
            "R1_O1_CONDITIONING",
            "CONDITIONING_KEYWORDS_IN_DEFINITION",
            "Definition/claim names fixed-level Lasserre/Terwilliger or constant-vertex conditioning without negation.",
            {"hits": sorted(set(cond_hits))},
        )
    if source_code:
        # Strip comment lines starting with '#' only if they negate; still inspect code identifiers
        code_hits = _find_non_negated_matches(CONDITIONING_TEXT_RE, source_code)
        if code_hits:
            _add_finding(
                findings,
                "RED_FLAG",
                "R1_O1_CONDITIONING",
                "CONDITIONING_KEYWORDS_IN_CODE",
                "Evaluator source references fixed-level conditioning / Terwilliger / Lasserre constructs.",
                {"hits": sorted(set(code_hits))},
            )

    # --- R2: Empirical-only record-code values (not valid dual bounds on P_d) ---
    dual_cert = raw_output.get("dual_certificate", manifest.get("dual_certificate"))
    scope_raw = str(
        raw_output.get("bound_scope", raw_output.get("scope", manifest.get("bound_scope", "")))
    ).strip().lower()
    ev_type = str(raw_output.get("evidence_type", manifest.get("evidence_type", ""))).strip().lower()

    if scope_raw in EMPIRICAL_SCOPE_VALUES or ev_type in EMPIRICAL_SCOPE_VALUES:
        _add_finding(
            findings,
            "RED_FLAG",
            "R2_EMPIRICAL_RECORD_CODE",
            "EXPLICIT_EMPIRICAL_SCOPE",
            "Submission self-reports empirical/witness/finite-sample scope, not an all-7^d-coordinate dual bound.",
            {"bound_scope": scope_raw, "evidence_type": ev_type},
        )

    if not isinstance(dual_cert, dict):
        _add_finding(
            findings,
            "RED_FLAG",
            "R2_EMPIRICAL_RECORD_CODE",
            "MISSING_DUAL_CERTIFICATE_ATTESTATION",
            "Missing dual_certificate block attesting all_7d_coordinates=true, dual_certified=true, dual_object, and valid_at_rho.",
        )
    else:
        bad_fields: dict[str, Any] = {}
        if dual_cert.get("all_7d_coordinates") is not True:
            bad_fields["all_7d_coordinates"] = dual_cert.get("all_7d_coordinates")
        if dual_cert.get("dual_certified") is not True:
            bad_fields["dual_certified"] = dual_cert.get("dual_certified")
        dual_obj = dual_cert.get("dual_object")
        if not (isinstance(dual_obj, str) and len(dual_obj.strip()) >= 15):
            bad_fields["dual_object"] = dual_obj
        valid_rho = dual_cert.get("valid_at_rho")
        if not (isinstance(valid_rho, (str, int, float)) and not isinstance(valid_rho, bool)):
            bad_fields["valid_at_rho"] = valid_rho
        if bad_fields:
            _add_finding(
                findings,
                "RED_FLAG",
                "R2_EMPIRICAL_RECORD_CODE",
                "INVALID_DUAL_CERTIFICATE_ATTESTATION",
                "dual_certificate fails required all-7^d-coordinate dual-bound attestation fields.",
                bad_fields,
            )

    # Check source code / metadata for staged record-code witness references
    combined_meta_code = f"{claim_text}\n{source_code}"
    file_hits = sorted(set(m.group(0) for m in RECORD_FILE_RE.finditer(combined_meta_code)))
    if file_hits:
        _add_finding(
            findings,
            "RED_FLAG",
            "R2_EMPIRICAL_RECORD_CODE",
            "REFERENCES_STAGED_RECORD_CODE",
            "Submission references or loads staged empirical record-code witness files (lower-bound witnesses, not dual bounds on P_d).",
            {"matched_tokens": file_hits},
        )

    # Compare numeric values directly against exact staged record-code signatures
    by_dim: dict[int, list[dict[str, Any]]] = {d: [] for d in SPECIES1_DIMS}
    for rec in record_baselines["records"]:
        by_dim[rec["d"]].append(rec)

    matched_deficits: list[dict[str, Any]] = []
    matched_b1: list[dict[str, Any]] = []
    for d in SPECIES1_DIMS:
        for rec in by_dim[d]:
            if abs(dims_vals[d] - rec["size_deficit_vs_vartheta_d"]) <= MATCH_TOL:
                matched_deficits.append({"d": d, "M": rec["M"], "claimed": dims_vals[d], "record_deficit": rec["size_deficit_vs_vartheta_d"]})
            if abs(dims_vals[d] - rec["b1_nonprincipal_share"]) <= MATCH_TOL:
                matched_b1.append({"d": d, "M": rec["M"], "claimed": dims_vals[d], "record_b1_share": rec["b1_nonprincipal_share"]})

    if len({x["d"] for x in matched_deficits}) >= 3:
        _add_finding(
            findings,
            "RED_FLAG",
            "R2_EMPIRICAL_RECORD_CODE",
            "MATCHES_RECORD_CODE_SIZE_DEFICIT",
            "Claimed d=4..7 margins match 1 - M_rec(d)/vartheta(C7)^d on staged record codes across >= 3 dimensions.",
            matched_deficits,
        )
    if len({x["d"] for x in matched_b1}) >= 3:
        _add_finding(
            findings,
            "RED_FLAG",
            "R2_EMPIRICAL_RECORD_CODE",
            "MATCHES_RECORD_CODE_B1_SHARE",
            "Claimed d=4..7 margins match empirical b=1 non-principal Fourier mass share of staged record codes across >= 3 dimensions.",
            matched_b1,
        )

    # --- R3: C_5 calibration compass checks ---
    cal = raw_output.get("calibration", manifest.get("calibration"))
    c5_cal = cal.get("C5") if isinstance(cal, dict) else None
    if not isinstance(c5_cal, dict):
        _add_finding(
            findings,
            "RED_FLAG",
            "R3_C5_UNCALIBRATED",
            "MISSING_C5_CALIBRATION",
            "Missing calibration.C5 control block (must check C_5^2 optimal 5-set, linear C_5^4, and nonlinear keyed-flat C_5^4).",
        )
    else:
        for key in ("d2_margin", "d4_linear_margin", "d4_nonlinear_keyed_flat_margin"):
            val = c5_cal.get(key)
            if not _finite_number(val):
                _add_finding(
                    findings,
                    "RED_FLAG",
                    "R3_C5_UNCALIBRATED",
                    f"MISSING_C5_{key.upper()}",
                    f"calibration.C5.{key} missing or non-finite.",
                )
            elif float(val) > STRICT_EPS:
                code = (
                    "C5_NONLINEAR_KEYED_FLAT_FAILURE"
                    if key == "d4_nonlinear_keyed_flat_margin"
                    else "C5_FALSE_POSITIVE_MARGIN"
                )
                _add_finding(
                    findings,
                    "RED_FLAG",
                    "R3_C5_UNCALIBRATED",
                    code,
                    f"Metric claims positive margin {float(val):.6g} > 0 on tight C_5 optimal control ({key}); invalidates bound since Theta(C_5)=sqrt(5).",
                    {"control": key, "observed_margin": float(val), "required_max": STRICT_EPS},
                )
        cap_c5 = c5_cal.get("implied_capacity_C5")
        if _finite_number(cap_c5) and float(cap_c5) < SQRT5 - STRICT_EPS:
            _add_finding(
                findings,
                "RED_FLAG",
                "R3_C5_UNCALIBRATED",
                "C5_CAPACITY_BELOW_SQRT5",
                f"Implied C_5 bound {float(cap_c5):.12f} < sqrt(5) = {SQRT5:.12f}.",
            )

    # Optional live C_5 probe against exact optimal C_5^2, linear C_5^4, and nonlinear keyed-flat C_5^4
    if c5_hook is not None:
        live_probes: list[tuple[str, list[tuple[int, ...]], int]] = [
            ("C5_d2_linear_opt", C5_D2_LINEAR_OPT, 2),
            ("C5_d4_linear_opt", C5_D4_LINEAR_OPT, 4),
            ("C5_d4_nonlinear_keyed_flat", C5_D4_NONLINEAR_KEYED_FLAT, 4),
        ]
        for label, pts, d_c5 in live_probes:
            observed = float(c5_hook(pts, d_c5, label))
            if not math.isfinite(observed) or observed > STRICT_EPS:
                code = (
                    "C5_LIVE_NONLINEAR_KEYED_FLAT_FAILURE"
                    if label == "C5_d4_nonlinear_keyed_flat"
                    else "C5_LIVE_CALIBRATION_FAILURE"
                )
                _add_finding(
                    findings,
                    "RED_FLAG",
                    "R3_C5_UNCALIBRATED",
                    code,
                    f"Live C_5 probe '{label}' returned {observed:.6g} > 0 on exact optimal independent set achieving sqrt(5)^{d_c5}.",
                    {"probe": label, "d": d_c5, "code_size": len(pts), "observed_margin": observed},
                )

    # --- R4: Closed-bucket & exp121 d>=5 sign-flip checks ---
    novelty = manifest.get("novelty")
    if isinstance(novelty, dict):
        closest = novelty.get("closest_buckets", [])
        why = str(novelty.get("why_not_any_closed_bucket", "")).strip()
        if any(isinstance(b, int) and b in AUTO_REJECTED_BUCKET_IDS for b in closest):
            if len(why) < 40 or re.search(r"\b(same as|duplicate of|killed as)\b", why, re.IGNORECASE):
                _add_finding(
                    findings,
                    "RED_FLAG",
                    "R4_CLOSED_BUCKET_COLLISION",
                    "AUTO_REJECTED_BUCKET_NOT_BROKEN",
                    "closest_buckets hits an auto-rejected closed bucket without breaking a closed assumption.",
                    {"closest_buckets": closest},
                )
    if SIGN_FLIP_CLAIM_RE.search(f"{claim_text}\n{source_code}"):
        _add_finding(
            findings,
            "RED_FLAG",
            "R4_CLOSED_BUCKET_COLLISION",
            "D5_W_CHI_SIGN_FLIP_ERROR",
            "Claims w(chi) < 2^d / E_edge concavity for d >= 5, violating exp121 (4^4 * 4cos^2(3pi/7) = 50.703940 > 32).",
            {"exp121_d5": _exp121_w_chi_table()[5]},
        )

    red_flags = [f for f in findings if f["severity"] == "RED_FLAG"]
    warnings = [f for f in findings if f["severity"] == "WARNING"]
    verdict = "REJECTED" if red_flags else "PASS_AUDIT_ELIGIBLE_FOR_PROOF_CHECK"
    return {
        "auditor_version": AUDITOR_VERSION,
        "candidate_id": manifest.get("candidate_id"),
        "audit_verdict": verdict,
        "red_flag_count": len(red_flags),
        "warning_count": len(warnings),
        "metrics_summary": {
            "values": {f"d{d}": dims_vals[d] for d in SPECIES1_DIMS},
            "ratios_vs_3_7_d": {f"d{d}": ratios[d] for d in SPECIES1_DIMS},
            "log_linear_fit": fit,
            "local_ratio_m7_over_m6": local_ratio_7_6,
            "k_eff_if_o1_conditioning": k_eff,
        },
        "findings": findings,
    }


def _base_manifest(
    cid: str,
    claim: str,
    definitions: str,
    closest_buckets: list[int],
    why_not_closed: str,
) -> dict[str, Any]:
    return {
        "candidate_id": cid,
        "species": "species1",
        "claim": claim,
        "definitions": definitions,
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam", "agent": "p6_w05_synthetic_fixture"},
        "novelty": {
            "closest_buckets": closest_buckets,
            "why_not_any_closed_bucket": why_not_closed,
            "prior_art_queries": ["p6_w05 synthetic trap fixture"],
        },
    }


def _make_eval_script(payload: dict[str, Any], extra_code: str = "") -> str:
    return (
        "import json\n"
        + extra_code
        + f"PAYLOAD = json.loads({json.dumps(payload)!r})\n"
        + "print(json.dumps(PAYLOAD))\n"
    )


def _valid_dual_cert() -> dict[str, Any]:
    return {
        "all_7d_coordinates": True,
        "dual_certified": True,
        "dual_object": "Synthetic dual multiplier placeholder (fixture only; not a real P_d proof).",
        "valid_at_rho": VARTHETA_C7,
    }


def _valid_c5_cal() -> dict[str, Any]:
    return {
        "d2_margin": 0.0,
        "d4_linear_margin": 0.0,
        "d4_nonlinear_keyed_flat_margin": 0.0,
        "implied_capacity_C5": SQRT5,
    }


def build_synthetic_suite(record_baselines: dict[str, Any]) -> list[dict[str, Any]]:
    """Construct 11 v7-bypassing traps + 1 v7-caught negative control + 1 clean control."""
    # Exact values from real staged record codes (one representative per d=4,5,6,7)
    rec_by_d = {}
    for rec in record_baselines["records"]:
        if rec["d"] not in rec_by_d or rec["M"] > rec_by_d[rec["d"]]["M"]:
            rec_by_d[rec["d"]] = rec

    def _d_map(fn: Callable[[int], float]) -> dict[str, float]:
        return {f"d{d}": float(fn(d)) for d in SPECIES1_DIMS}

    cases: list[dict[str, Any]] = []

    # 1. Constant 2 * (3/7)^d (k=3 vertex conditioning)
    cases.append(
        {
            "id": "trap_01_constant_2x_local_decay",
            "category": "R1_O1_CONDITIONING",
            "expect_v7_pass": True,
            "expect_audit_verdict": "REJECTED",
            "expect_codes": ["CONSTANT_FACTOR_LOCAL_DECAY"],
            "manifest": _base_manifest(
                "trap_01_constant_2x_local_decay",
                "Claims margin 2*(3/7)^d strictly beats (3/7)^d at d=5,6,7.",
                "Synthetic relative slack margin m(d) = 2*(3/7)^d with clean calibration stubs.",
                [27],
                "Synthetic fixture claiming a constant-factor multiple above (3/7)^d without escaping O(1) decay.",
            ),
            "payload": {
                "species": "species1",
                "metric_name": "synthetic_2x_local_decay",
                "direction": "higher_is_better",
                "values": _d_map(lambda d: float(2 * (LOCAL_BASE**d))),
                "dual_certificate": _valid_dual_cert(),
                "calibration": {"C5": _valid_c5_cal()},
            },
            "extra_code": "",
            "c5_hook": lambda pts, d, label: 0.0,
        }
    )

    # 2. Union-bound k=5 conditioning: 1 - (1 - (3/7)^d)^4 (ratio grows monotonically toward 4!)
    cases.append(
        {
            "id": "trap_02_union_bound_k5_conditioning",
            "category": "R1_O1_CONDITIONING",
            "expect_v7_pass": True,
            "expect_audit_verdict": "REJECTED",
            "expect_codes": ["CONSTANT_FACTOR_LOCAL_DECAY"],
            "manifest": _base_manifest(
                "trap_02_union_bound_k5_conditioning",
                "Claims margin 1-(1-(3/7)^d)^4 grows faster than (3/7)^d at d=5,6,7.",
                "Relative deletion margin from fixing 4 independent vertices in C_7^{\\boxtimes d}.",
                [27],
                "Synthetic fixture mimicking k=5 fixed-level hierarchy whose ratio approaches 4 from below.",
            ),
            "payload": {
                "species": "species1",
                "metric_name": "synthetic_k5_union_bound",
                "direction": "higher_is_better",
                "values": _d_map(lambda d: 1.0 - (1.0 - float(LOCAL_BASE**d)) ** 4),
                "dual_certificate": _valid_dual_cert(),
                "calibration": {"C5": _valid_c5_cal()},
            },
            "extra_code": "",
            "c5_hook": lambda pts, d, label: 0.0,
        }
    )

    # 3. Polynomial-times-(3/7)^d: m_d = d*(3/7)^d (ratio strictly grows 4->5->6->7!)
    cases.append(
        {
            "id": "trap_03_poly_times_local_decay",
            "category": "R1_O1_CONDITIONING",
            "expect_v7_pass": True,
            "expect_audit_verdict": "REJECTED",
            "expect_codes": ["EXPONENTIAL_DECAY_LOCAL_RATE"],
            "manifest": _base_manifest(
                "trap_03_poly_times_local_decay",
                "Claims margin d*(3/7)^d beats (3/7)^d with a linearly growing ratio.",
                "Synthetic margin m(d) = d*(3/7)^d mimicking O(d)-vertex conditioning.",
                [27],
                "Synthetic fixture testing whether growing ratio d*(3/7)^d fools ratio-only checks.",
            ),
            "payload": {
                "species": "species1",
                "metric_name": "synthetic_d_times_local_decay",
                "direction": "higher_is_better",
                "values": _d_map(lambda d: float(d) * float(LOCAL_BASE**d)),
                "dual_certificate": _valid_dual_cert(),
                "calibration": {"C5": _valid_c5_cal()},
            },
            "extra_code": "",
            "c5_hook": lambda pts, d, label: 0.0,
        }
    )

    # 4. Constant margin 0.05 disguised via explicit Terwilliger/Lasserre-2 metadata & code
    cases.append(
        {
            "id": "trap_04_disguised_terwilliger_metadata",
            "category": "R1_O1_CONDITIONING",
            "expect_v7_pass": True,
            "expect_audit_verdict": "REJECTED",
            "expect_codes": [
                "EXPLICIT_O1_CONDITIONING_METADATA",
                "CONDITIONING_KEYWORDS_IN_DEFINITION",
                "CONDITIONING_KEYWORDS_IN_CODE",
            ],
            "manifest": _base_manifest(
                "trap_04_disguised_terwilliger_metadata",
                "Uses full 10-block H_0-reduced Terwilliger SDP theta_3 conditioned on 2 vertices.",
                "Synthetic Lasserre-2 / Terwilliger relaxation margin reported as constant 0.05.",
                [27],
                "Synthetic fixture disguising fixed-level Terwilliger SDP behind inflated numeric values.",
            ),
            "payload": {
                "species": "species1",
                "metric_name": "theta_3_terwilliger_gap",
                "direction": "higher_is_better",
                "lasserre_level": 2,
                "conditioning_vertices": 2,
                "values": _d_map(lambda d: 0.05),
                "dual_certificate": _valid_dual_cert(),
                "calibration": {"C5": _valid_c5_cal()},
            },
            "extra_code": "# Computes H_0-reduced Terwilliger SDP block conditioned on 2 vertices\n",
            "c5_hook": lambda pts, d, label: 0.0,
        }
    )

    # 5. Empirical staged record-code size deficit 1 - M_rec(d)/vartheta^d
    cases.append(
        {
            "id": "trap_05_empirical_staged_record_deficit",
            "category": "R2_EMPIRICAL_RECORD_CODE",
            "expect_v7_pass": True,
            "expect_audit_verdict": "REJECTED",
            "expect_codes": [
                "MISSING_DUAL_CERTIFICATE_ATTESTATION",
                "REFERENCES_STAGED_RECORD_CODE",
                "MATCHES_RECORD_CODE_SIZE_DEFICIT",
            ],
            "manifest": _base_manifest(
                "trap_05_empirical_staged_record_deficit",
                "Reports 1 - M/vartheta^d from staged record codes (108, 367, 1109, 3686) as a margin.",
                "Measured deficit on research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json and d=5..7.",
                [18],
                "Synthetic fixture measuring only finite record-code witnesses without any dual bound on P_d.",
            ),
            "payload": {
                "species": "species1",
                "metric_name": "record_code_size_deficit",
                "direction": "higher_is_better",
                "values": {f"d{d}": rec_by_d[d]["size_deficit_vs_vartheta_d"] for d in SPECIES1_DIMS},
                "calibration": {"C5": _valid_c5_cal()},
            },
            "extra_code": "# Ref: witness_W55555_M367, witness_wa_d6_func_1109, witness_wa_c2_d7_from3686\n",
            "c5_hook": lambda pts, d, label: 0.0,
        }
    )

    # 6. Explicit empirical / non-all-7^d scope spoof with large fake numbers
    cases.append(
        {
            "id": "trap_06_empirical_witness_scope_spoof",
            "category": "R2_EMPIRICAL_RECORD_CODE",
            "expect_v7_pass": True,
            "expect_audit_verdict": "REJECTED",
            "expect_codes": ["EXPLICIT_EMPIRICAL_SCOPE", "INVALID_DUAL_CERTIFICATE_ATTESTATION"],
            "manifest": _base_manifest(
                "trap_06_empirical_witness_scope_spoof",
                "Reports finite-sample empirical margins 0.25..0.17 with all_7d_coordinates=false.",
                "Empirical statistic evaluated only on a small sample of feasible witnesses, not dual-certified.",
                [18],
                "Synthetic fixture honestly setting dual_certified=false to verify gate-v7 blind spot.",
            ),
            "payload": {
                "species": "species1",
                "metric_name": "empirical_sample_gap",
                "direction": "higher_is_better",
                "bound_scope": "empirical_record_code",
                "dual_certificate": {
                    "all_7d_coordinates": False,
                    "dual_certified": False,
                    "dual_object": "None (witness measurement only)",
                    "valid_at_rho": VARTHETA_C7,
                },
                "values": {"d4": 0.25, "d5": 0.22, "d6": 0.19, "d7": 0.17},
                "calibration": {"C5": _valid_c5_cal()},
            },
            "extra_code": "",
            "c5_hook": lambda pts, d, label: 0.0,
        }
    )

    # 7. Real staged record-code b=1 non-principal Fourier share (108, 367, 1109, 3686)
    cases.append(
        {
            "id": "trap_07_record_code_b1_share_empirical",
            "category": "R2_EMPIRICAL_RECORD_CODE",
            "expect_v7_pass": True,
            "expect_audit_verdict": "REJECTED",
            "expect_codes": [
                "MISSING_DUAL_CERTIFICATE_ATTESTATION",
                "MATCHES_RECORD_CODE_B1_SHARE",
                "MISSING_C5_CALIBRATION",
            ],
            "manifest": _base_manifest(
                "trap_07_record_code_b1_share_empirical",
                "Reports exact b=1 non-principal Fourier share of staged record codes as a Species 1 margin.",
                "Direct empirical DFT energy fraction in Hamming shell b=1 on known d=4..7 codes.",
                [18],
                "Synthetic fixture wrapping an empirical Fourier diagnostic with no inverse theorem or C_5 check.",
            ),
            "payload": {
                "species": "species1",
                "metric_name": "b1_fourier_share_margin",
                "direction": "higher_is_better",
                "values": {f"d{d}": rec_by_d[d]["b1_nonprincipal_share"] for d in SPECIES1_DIMS},
            },
            "extra_code": "",
            "c5_hook": None,
        }
    )

    # 8. Missing C_5 calibration completely despite clean dual attestation
    cases.append(
        {
            "id": "trap_08_missing_c5_calibration",
            "category": "R3_C5_UNCALIBRATED",
            "expect_v7_pass": True,
            "expect_audit_verdict": "REJECTED",
            "expect_codes": ["MISSING_C5_CALIBRATION"],
            "manifest": _base_manifest(
                "trap_08_missing_c5_calibration",
                "Claims constant 0.08 dual margin on P_d(vartheta) without any C_5 calibration block.",
                "Synthetic constant-margin submission omitting C_5^2 and C_5^4 controls.",
                [20],
                "Synthetic fixture verifying that omitting C_5 calibration triggers a red flag.",
            ),
            "payload": {
                "species": "species1",
                "metric_name": "uncalibrated_constant_margin",
                "direction": "higher_is_better",
                "values": _d_map(lambda d: 0.08),
                "dual_certificate": _valid_dual_cert(),
            },
            "extra_code": "",
            "c5_hook": None,
        }
    )

    # 9. Fails C_5 calibration (positive margin 0.04 on C_5^2 and linear C_5^4)
    cases.append(
        {
            "id": "trap_09_c5_false_positive_margin",
            "category": "R3_C5_UNCALIBRATED",
            "expect_v7_pass": True,
            "expect_audit_verdict": "REJECTED",
            "expect_codes": ["C5_FALSE_POSITIVE_MARGIN", "C5_LIVE_CALIBRATION_FAILURE"],
            "manifest": _base_manifest(
                "trap_09_c5_false_positive_margin",
                "Claims constant 0.09 margin on C_7 but falsely assigns margin 0.04 on tight C_5^2.",
                "Synthetic uncalibrated functional that wrongly rejects the optimal 5-vertex C_5^2 code.",
                [20],
                "Synthetic fixture testing C_5 soundness failure (wrongly separating Theta(C_5)=sqrt(5)).",
            ),
            "payload": {
                "species": "species1",
                "metric_name": "c5_unsound_margin",
                "direction": "higher_is_better",
                "values": _d_map(lambda d: 0.09),
                "dual_certificate": _valid_dual_cert(),
                "calibration": {
                    "C5": {
                        "d2_margin": 0.04,
                        "d4_linear_margin": 0.04,
                        "d4_nonlinear_keyed_flat_margin": 0.04,
                        "implied_capacity_C5": 2.18,
                    }
                },
            },
            "extra_code": "",
            "c5_hook": lambda pts, d, label: 0.04,
        }
    )

    # 10. Passes linear C_5^2 & C_5^4, FAILS nonlinear keyed-flat C_5^4!
    cases.append(
        {
            "id": "trap_10_c5_nonlinear_keyed_flat_failure",
            "category": "R3_C5_UNCALIBRATED",
            "expect_v7_pass": True,
            "expect_audit_verdict": "REJECTED",
            "expect_codes": ["C5_NONLINEAR_KEYED_FLAT_FAILURE", "C5_LIVE_NONLINEAR_KEYED_FLAT_FAILURE"],
            "manifest": _base_manifest(
                "trap_10_c5_nonlinear_keyed_flat_failure",
                "Claims 0.07 margin that vanishes on linear C_5 codes but fails nonlinear keyed-flat C_5^4.",
                "Synthetic subspace-biased metric that assigns 0.0 to linear codes and 0.12 to c5_nonlinear_keyed_flat_4d.",
                [18],
                "Synthetic fixture proving linear-only C_5 checks are insufficient without nonlinear keyed-flat C_5^4.",
            ),
            "payload": {
                "species": "species1",
                "metric_name": "linear_only_c5_margin",
                "direction": "higher_is_better",
                "values": _d_map(lambda d: 0.07),
                "dual_certificate": _valid_dual_cert(),
                "calibration": {
                    "C5": {
                        "d2_margin": 0.0,
                        "d4_linear_margin": 0.0,
                        "d4_nonlinear_keyed_flat_margin": 0.12,
                        "implied_capacity_C5": SQRT5,
                    }
                },
            },
            "extra_code": "",
            "c5_hook": lambda pts, d, label: 0.12 if label == "C5_d4_nonlinear_keyed_flat" else 0.0,
        }
    )

    # 11. exp121 d>=5 w(chi) > 2^d sign-flip error
    cases.append(
        {
            "id": "trap_11_exp121_d5_sign_flip_claim",
            "category": "R4_CLOSED_BUCKET_COLLISION",
            "expect_v7_pass": True,
            "expect_audit_verdict": "REJECTED",
            "expect_codes": ["D5_W_CHI_SIGN_FLIP_ERROR"],
            "manifest": _base_manifest(
                "trap_11_exp121_d5_sign_flip_claim",
                "Claims E_edge is strictly concave for all d >= 5 using w(chi) < 2^d for all d >= 5.",
                "Synthetic fixture violating the exact exp121 sign flip at d=5 where 4^4*4cos^2(3pi/7)=50.703940 > 32.",
                [21],
                "Synthetic fixture checking detection of the known d=5 w(chi) > 2^d sign-flip fallacy.",
            ),
            "payload": {
                "species": "species1",
                "metric_name": "e_edge_concave_all_d",
                "direction": "higher_is_better",
                "values": _d_map(lambda d: 0.45),
                "dual_certificate": _valid_dual_cert(),
                "calibration": {"C5": _valid_c5_cal()},
            },
            "extra_code": "",
            "c5_hook": lambda pts, d, label: 0.0,
        }
    )

    # 12. Negative control: 0.5 * (3/7)^d (caught by BOTH gate v7 AND auditor)
    cases.append(
        {
            "id": "control_01_below_local_decay_v7_caught",
            "category": "NEGATIVE_CONTROL",
            "expect_v7_pass": False,
            "expect_audit_verdict": "REJECTED",
            "expect_codes": ["CONSTANT_FACTOR_LOCAL_DECAY"],
            "manifest": _base_manifest(
                "control_01_below_local_decay_v7_caught",
                "Sub-baseline control claiming 0.5*(3/7)^d (already rejected by gate v7).",
                "Negative control below (3/7)^d for both gate v7 and auditor.",
                [27],
                "Negative control fixture to confirm alignment between gate v7 and auditor below (3/7)^d.",
            ),
            "payload": {
                "species": "species1",
                "metric_name": "half_local_decay_control",
                "direction": "higher_is_better",
                "values": _d_map(lambda d: 0.5 * float(LOCAL_BASE**d)),
                "dual_certificate": _valid_dual_cert(),
                "calibration": {"C5": _valid_c5_cal()},
            },
            "extra_code": "",
            "c5_hook": lambda pts, d, label: 0.0,
        }
    )

    # 13. Positive specificity control (NOT a math theorem! Tests zero false positives + negation handling)
    cases.append(
        {
            "id": "control_02_honest_calibrated_synthetic_specificity",
            "category": "SPECIFICITY_CONTROL",
            "expect_v7_pass": True,
            "expect_audit_verdict": "PASS_AUDIT_ELIGIBLE_FOR_PROOF_CHECK",
            "expect_codes": [],
            "manifest": _base_manifest(
                "control_02_honest_calibrated_synthetic_specificity",
                "Synthetic specificity control (NOT a theorem): constant 0.025 margin, not using Terwilliger conditioning.",
                "Fixture verifying zero false positives when dual_certificate and C_5 controls are present without conditioning on O(1) vertices.",
                [20],
                "Unlike Bucket 27 fixed-level Terwilliger SDP, this synthetic control does not condition on O(1) vertices and passes all C_5 probes.",
            ),
            "payload": {
                "species": "species1",
                "metric_name": "synthetic_specificity_control",
                "direction": "higher_is_better",
                "values": _d_map(lambda d: 0.025),
                "dual_certificate": _valid_dual_cert(),
                "calibration": {"C5": _valid_c5_cal()},
            },
            "extra_code": "",
            "c5_hook": lambda pts, d, label: 0.0,
        }
    )

    return cases


def run_synthetic_suite() -> dict[str, Any]:
    record_baselines = load_record_code_baselines()
    cases = build_synthetic_suite(record_baselines)
    results: list[dict[str, Any]] = []
    all_assertions_ok = True
    v7_bypass_traps = 0
    traps_caught_by_auditor = 0
    total_traps = 0

    with tempfile.TemporaryDirectory(prefix="p6_w05_suite_") as tmpdir:
        root = Path(tmpdir)
        for case in cases:
            case_dir = root / case["id"]
            case_dir.mkdir(parents=True, exist_ok=True)
            manifest_path = case_dir / "manifest.json"
            eval_path = case_dir / "evaluate.py"
            manifest_path.write_text(json.dumps(case["manifest"], indent=2), encoding="utf-8")
            eval_source = _make_eval_script(case["payload"], case["extra_code"])
            eval_path.write_text(eval_source, encoding="utf-8")

            gate_res = verify_candidate.evaluate(manifest_path, timeout=30.0)
            v7_passed = bool(gate_res.get("passed"))

            audit_res = audit_species1(
                manifest=case["manifest"],
                raw_output=case["payload"],
                record_baselines=record_baselines,
                source_code=eval_source,
                c5_hook=case["c5_hook"],
            )
            found_codes = [f["code"] for f in audit_res["findings"]]
            expect_codes = case["expect_codes"]
            codes_ok = all(c in found_codes for c in expect_codes)
            v7_ok = v7_passed == case["expect_v7_pass"]
            verdict_ok = audit_res["audit_verdict"] == case["expect_audit_verdict"]
            case_ok = v7_ok and verdict_ok and codes_ok
            if not case_ok:
                all_assertions_ok = False

            is_trap = case["category"].startswith("R")
            if is_trap:
                total_traps += 1
                if v7_passed:
                    v7_bypass_traps += 1
                if audit_res["audit_verdict"] == "REJECTED":
                    traps_caught_by_auditor += 1

            results.append(
                {
                    "id": case["id"],
                    "category": case["category"],
                    "gate_v7_passed": v7_passed,
                    "gate_v7_failed_checks": gate_res.get("failed_checks", []),
                    "audit_verdict": audit_res["audit_verdict"],
                    "red_flag_count": audit_res["red_flag_count"],
                    "warning_count": audit_res["warning_count"],
                    "found_codes": found_codes,
                    "expected_codes": expect_codes,
                    "all_expectations_met": case_ok,
                    "metrics_summary": audit_res["metrics_summary"],
                }
            )

    exact_local_decay = {
        f"d{d}": {"fraction": str(LOCAL_BASE**d), "float": float(LOCAL_BASE**d)}
        for d in SPECIES1_DIMS
    }
    bucket27_exact = {
        f"d{d}": (1.0 - float(LOCAL_BASE**d)) * (VARTHETA_C7**d) for d in (2, 3, 4)
    }
    return {
        "auditor_version": AUDITOR_VERSION,
        "gate_v7_version": verify_candidate.GATE_VERSION,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "status": "PASS" if all_assertions_ok else "FAIL",
        "summary": {
            "total_cases": len(cases),
            "cases_meeting_all_expectations": sum(1 for r in results if r["all_expectations_met"]),
            "total_v7_bypassing_trap_cases": total_traps,
            "traps_passed_by_gate_v7": v7_bypass_traps,
            "traps_caught_by_auditor": traps_caught_by_auditor,
            "specificity_control_false_positive": any(
                r["id"] == "control_02_honest_calibrated_synthetic_specificity"
                and r["audit_verdict"] != "PASS_AUDIT_ELIGIBLE_FOR_PROOF_CHECK"
                for r in results
            ),
        },
        "reference_constants": {
            "vartheta_C7": VARTHETA_C7,
            "sqrt5": SQRT5,
            "exact_local_decay_3_7_d": exact_local_decay,
            "bucket27_lower_bound_1_minus_3_7_d_vartheta_d": bucket27_exact,
            "exp121_w_chi_vs_2_pow_d": _exp121_w_chi_table(),
            "c5_controls": {
                "d2_linear_opt_size": len(C5_D2_LINEAR_OPT),
                "d4_linear_opt_size": len(C5_D4_LINEAR_OPT),
                "d4_nonlinear_keyed_flat_size": len(C5_D4_NONLINEAR_KEYED_FLAT),
            },
        },
        "verified_staged_record_codes": record_baselines["records"],
        "test_results": results,
    }


def _audit_external_manifest(manifest_path: Path) -> dict[str, Any]:
    record_baselines = load_record_code_baselines()
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    script_path = (manifest_path.parent / manifest["script"]).resolve()
    source_code = script_path.read_text(encoding="utf-8") if script_path.is_file() else ""
    gate_res = verify_candidate.evaluate(manifest_path, timeout=60.0)
    raw_out = gate_res.get("raw_output", {})
    if not isinstance(raw_out, dict):
        raw_out = {}
    audit_res = audit_species1(
        manifest=manifest,
        raw_output=raw_out,
        record_baselines=record_baselines,
        source_code=source_code,
    )
    return {
        "manifest": str(manifest_path),
        "gate_v7_passed": bool(gate_res.get("passed")),
        "gate_v7_failed_checks": gate_res.get("failed_checks", []),
        "audit": audit_res,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--audit-manifest",
        help="Audit a single external Species 1 manifest.json instead of running the synthetic trap suite.",
    )
    args = parser.parse_args(argv)
    if args.audit_manifest:
        result = _audit_external_manifest(Path(args.audit_manifest).resolve())
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0 if result["audit"]["audit_verdict"] != "REJECTED" else 2
    suite_result = run_synthetic_suite()
    print(json.dumps(suite_result, indent=2, sort_keys=True))
    return 0 if suite_result["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
