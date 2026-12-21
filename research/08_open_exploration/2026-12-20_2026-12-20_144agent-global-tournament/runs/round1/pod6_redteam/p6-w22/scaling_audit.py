#!/usr/bin/env python3
"""Species-1 scaling / units / derivation red-flag audit (p6-w22).

The shared 60-second gate for Species 1 only checks that a candidate reports
finite, higher-is-better numbers at d=4,5,6,7 which strictly beat (3/7)^d at
d=5,6,7.  It performs no upper/lower consistency, units, scaling or derivation
check.  This module is an importable library plus CLI that takes a candidate's
reported values d=4..7, its manifest definitions/claim, and its evaluate.py
source text and emits a structured RED_FLAG list with severities.

It is purely diagnostic: it never imports or executes candidate code itself
(except through an optional explicit black-box subprocess in the CLI), and it
never changes any candidate file.

Importable API
--------------
    import scaling_audit as sa
    result = sa.audit_candidate(values, manifest=manifest_dict,
                                 evaluator_source=source_text)
    result["red_flags"]        # list of {code, severity, message, evidence}
    result["diagnostics"]      # values, d-roots, logs, ratios, trend
    result["scale_table"]      # comparison against trivial scales
    result["fits"]             # local-decay affine, linear-in-d, constant
    result["manifest_checks"]  # 7^d / theorem / units checks
    result["evaluator_checks"] # AST/text evidence for hardcoding / loops

CLI
---
    python3 -B -W error scaling_audit.py --candidate-dir <dir>
    python3 -B -W error scaling_audit.py --manifest m.json --evaluator e.py \
        --values '{"d4": ..., "d5": ..., "d6": ..., "d7": ...}'
    python3 -B -W error scaling_audit.py --candidate-dir <dir> --out audit.json

The CLI prints one JSON object on stdout.  It exits 0 whenever an audit was
computed (red flags are data, not process failures); it exits 2 on bad input.
"""
from __future__ import annotations

import argparse
import ast
import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

AUDIT_VERSION = "p6-w22-scaling-units-derivation-audit-v1"
DIMS: tuple[int, ...] = (4, 5, 6, 7)

# Constants copied from the frozen gate specification (COMMON_BRIEF.md / map).
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
LOCAL_BASE = 3.0 / 7.0

# Matching tolerances (documented in README).
MATCH_REL_TOL = 1e-9       # direct match of v_d to a trivial scale s_d
CONST_RATIO_REL_TOL = 1e-6  # (max ratio - min ratio) / max ratio
FIT_REL_TOL = 1e-6         # affine / linear residual relative to max |v|
CONST_REL_TOL = 1e-9       # relative spread for an exactly constant table
NEAR_CONST_REL_TOL = 1e-3  # relative spread for a near-constant table

SEVERITY_ORDER = {"critical": 0, "high": 1, "medium": 2, "low": 3, "info": 4}

# ---------------------------------------------------------------------------
# Red-flag taxonomy.  Severity is one of critical/high/medium/low/info.
# ---------------------------------------------------------------------------
TAXONOMY: dict[str, dict[str, str]] = {
    "HARDCODED_RESULTS": {
        "severity": "critical",
        "description": "Evaluator emits literal numeric output table(s) instead of computing the margin from coordinates; the reported numbers are hardcoded.",
    },
    "NEGATIVE_VALUES": {
        "severity": "critical",
        "description": "At least one reported margin is negative; the gate does not reject a negative d=4 value.",
    },
    "NONPOSITIVE_VALUES": {
        "severity": "high",
        "description": "At least one reported margin is zero (no positive certified margin at that dimension).",
    },
    "NONFINITE_VALUES": {
        "severity": "critical",
        "description": "A required d=4,5,6,7 margin is missing, non-numeric, NaN or infinite.",
    },
    "ABOVE_VARTHEMA_CEILING": {
        "severity": "high",
        "description": "Some reported margin exceeds vartheta(C7)^d; a 'certified margin' on 7^d coordinates larger than the trivial Lovasz ceiling scale carries no credible units/scale.",
    },
    "SCALED_LOCAL_DECAY": {
        "severity": "high",
        "description": "Values are an affine rescaling of the local-conditioning decay (3/7)^d, v_d ~ a*(3/7)^d + b with a>0 (or a constant multiple); the gate's strict beat is a tiny epsilon and Bucket-27 already explains this scale.",
    },
    "TRIVIAL_SCALE_NO_INFORMATION": {
        "severity": "high",
        "description": "Values match the trivial Lovasz ceiling scale vartheta(C7)^d; the gate passes but the 'margin' is just the known upper-bound scale and carries no new information.",
    },
    "TOTAL_SPACE_SCALE": {
        "severity": "high",
        "description": "Values match 7^d, the total number of coordinates; no margin/normalization has been extracted.",
    },
    "KNOWN_CONDITIONING_BOUND_SCALE": {
        "severity": "medium",
        "description": "Values match a known trivial fixed-level conditioning scale (vartheta^d*(1-(3/7)^d), vartheta^d-(3^d-1) or vartheta^d-3^d), reproducing Bucket-27-type bounds rather than a new certified margin.",
    },
    "RESCALED_TRIVIAL_SCALE": {
        "severity": "high",
        "description": "Values are a constant non-unit multiple c*s_d of a trivial exponential scale s_d (e.g. 0.5*vartheta^d); d-roots decay to the trivial base and the scaling carries no information.",
    },
    "LINEAR_SCALING": {
        "severity": "medium",
        "description": "Values fit a nonconstant affine function of d; a certified global margin on 7^d coordinates should not scale linearly in d.",
    },
    "NO_SCALING_CLAIM": {
        "severity": "high",
        "description": "Values are constant across d=4,5,6,7; the table passes the gate because constants exceed (3/7)^d but makes no d-scaling claim at all.",
    },
    "NEAR_CONSTANT_VALUES": {
        "severity": "medium",
        "description": "Values vary by less than 0.1% across d=4..7, leaving essentially no scaling signal.",
    },
    "D4_BELOW_LOCAL_DECAY": {
        "severity": "low",
        "description": "d=4 value does not beat (3/7)^4 while d=5,6,7 do; the gate treats d=4 as advisory only, exposing a scaling discontinuity.",
    },
    "MISSING_MANIFEST": {
        "severity": "high",
        "description": "No manifest/definitions/claim were supplied, so the derivation and units cannot be audited.",
    },
    "THIN_DEFINITIONS": {
        "severity": "medium",
        "description": "Manifest claim or definitions are below the audit's substantive-content threshold (claim < 40 chars or definitions < 100 chars), even though the gate only requires 20 chars each.",
    },
    "MISSING_GLOBAL_COORDINATE_DEFINITION": {
        "severity": "high",
        "description": "Claim/definitions never mention all 7^d coordinates or the global space Z_7^d; the margin may be an O(1)-vertex conditioning statement.",
    },
    "MISSING_PRECISE_THEOREM": {
        "severity": "medium",
        "description": "Claim/definitions name no precise theorem, lemma, proposition, inequality, identity, formula or derivation to be tested.",
    },
    "MISSING_UNITS": {
        "severity": "medium",
        "description": "Claim/definitions state no units or normalization (dimensionless, bits, ratio, fraction, count, normalized, per-coordinate, ...).",
    },
    "MARGIN_OUTSIDE_UNIT_INTERVAL": {
        "severity": "medium",
        "description": "Manifest claims a probability/fraction/unit-interval quantity but some reported margin lies outside [0,1].",
    },
    "MISSING_EVALUATOR_SOURCE": {
        "severity": "medium",
        "description": "No evaluate.py source text was supplied, so hardcoding / coordinate computation cannot be audited.",
    },
    "EVALUATOR_PARSE_ERROR": {
        "severity": "high",
        "description": "evaluate.py source could not be parsed as Python; AST evidence is unavailable.",
    },
    "NO_GLOBAL_COMPUTATION_IN_EVALUATOR": {
        "severity": "high",
        "description": "AST/text evidence shows no loop or array operation over all 7^d coordinates (no `7**d`/n=7^d reference combined with a loop/array op); values look like a closed-form table rather than a global-in-d computation.",
    },
}

# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------


def _safe_float(x: Any) -> float | None:
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        return None
    try:
        f = float(x)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def _finite_or_none(x: float | None) -> float | None:
    if x is None:
        return None
    try:
        f = float(x)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def _flag(code: str, message: str, evidence: Any = None) -> dict[str, Any]:
    meta = TAXONOMY.get(code, {"severity": "info", "description": ""})
    entry: dict[str, Any] = {
        "code": code,
        "severity": meta["severity"],
        "message": message,
    }
    if evidence is not None:
        entry["evidence"] = evidence
    return entry


def extract_dim_values(values: Any) -> dict[int, float | None]:
    """Extract d=4..7 values accepting all key spellings the shared gate accepts."""
    out: dict[int, float | None] = {d: None for d in DIMS}
    if isinstance(values, dict):
        for d in DIMS:
            for key in (f"d{d}", f"d={d}", str(d), f"dimension_{d}", f"d_{d}", d):
                if key in values:
                    out[d] = _safe_float(values[key])
                    break
    elif isinstance(values, (list, tuple)) and len(values) == len(DIMS):
        for i, d in enumerate(DIMS):
            out[d] = _safe_float(values[i])
    return out


def _trivial_scale_values(d: int) -> dict[str, float]:
    local = LOCAL_BASE ** d
    theta = VARTHETA_C7 ** d
    return {
        "1": 1.0,
        "(3/7)^d": local,
        "vartheta^d": theta,
        "vartheta^d*(1-(3/7)^d)": theta * (1.0 - local),
        "vartheta^d-(3^d-1)": theta - (3.0 ** d - 1.0),
        "vartheta^d-3^d": theta - (3.0 ** d),
        "7^d": float(7 ** d),
        "d": float(d),
    }


# ---------------------------------------------------------------------------
# Value / scaling diagnostics
# ---------------------------------------------------------------------------


def _linear_fit(xs: list[float], ys: list[float]) -> dict[str, Any] | None:
    n = len(xs)
    if n != len(ys) or n == 0:
        return None
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx == 0.0:
        return None
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    a = sxy / sxx
    b = my - a * mx
    residuals = [y - (a * x + b) for x, y in zip(xs, ys)]
    return {
        "slope": a,
        "intercept": b,
        "max_abs_residual": max(abs(r) for r in residuals),
        "residuals": residuals,
    }


def compute_scale_table(vals: dict[int, float | None]) -> dict[str, Any]:
    names = list(_trivial_scale_values(4).keys())
    table: dict[str, Any] = {}
    for name in names:
        scale = [_trivial_scale_values(d)[name] for d in DIMS]
        ratios: list[float | None] = []
        abs_devs: list[float] = []
        rel_devs: list[float] = []
        for i, d in enumerate(DIMS):
            v = vals.get(d)
            s = scale[i]
            if v is None:
                ratios.append(None)
                continue
            ratios.append(v / s if s != 0.0 else None)
            abs_devs.append(abs(v - s))
            if s != 0.0:
                rel_devs.append(abs(v - s) / abs(s))
        max_rel_dev = max(rel_devs) if rel_devs else None
        exact_match = bool(
            len(rel_devs) == len(DIMS) and max_rel_dev is not None and max_rel_dev <= MATCH_REL_TOL
        )
        finite_ratios = [r for r in ratios if r is not None and math.isfinite(r)]
        constant_ratio = False
        constant_multiple: float | None = None
        ratio_spread: float | None = None
        if len(finite_ratios) == len(DIMS) and all(r > 0 for r in finite_ratios):
            rmax = max(finite_ratios)
            rmin = min(finite_ratios)
            ratio_spread = (rmax - rmin) / rmax if rmax > 0 else 0.0
            constant_ratio = ratio_spread <= CONST_RATIO_REL_TOL
            if constant_ratio:
                constant_multiple = sum(finite_ratios) / len(finite_ratios)
        table[name] = {
            "scale_values": scale,
            "ratios": ratios,
            "max_abs_deviation": max(abs_devs) if abs_devs else None,
            "max_rel_deviation": max_rel_dev,
            "exact_match": exact_match,
            "constant_ratio": constant_ratio,
            "constant_multiple": constant_multiple,
            "ratio_spread_rel": ratio_spread,
        }
    return table


def scale_diagnostics(vals: dict[int, float | None]) -> dict[str, Any]:
    seq = [vals.get(d) for d in DIMS]
    all_finite = all(v is not None for v in seq)
    finite_seq = [v for v in seq if v is not None]
    all_positive = bool(all_finite and all(v > 0 for v in finite_seq))  # type: ignore[operator]
    any_negative = any(v is not None and v < 0 for v in seq)
    any_zero = any(v is not None and v == 0 for v in seq)

    d_roots: list[float | None] = []
    logs: list[float | None] = []
    log_over_d: list[float | None] = []
    log_ratios_local: list[float | None] = []
    log_ratios_theta: list[float | None] = []
    for d, v in zip(DIMS, seq):
        if v is None:
            d_roots.append(None)
            logs.append(None)
            log_over_d.append(None)
            log_ratios_local.append(None)
            log_ratios_theta.append(None)
            continue
        if v > 0:
            root = v ** (1.0 / d)
            lv = math.log(v)
            d_roots.append(_finite_or_none(root))
            logs.append(_finite_or_none(lv))
            log_over_d.append(_finite_or_none(lv / d))
            log_ratios_local.append(_finite_or_none(lv - math.log(LOCAL_BASE ** d)))
            log_ratios_theta.append(_finite_or_none(lv - math.log(VARTHETA_C7 ** d)))
        elif v == 0:
            d_roots.append(0.0)
            logs.append(None)
            log_over_d.append(None)
            log_ratios_local.append(None)
            log_ratios_theta.append(None)
        else:
            d_roots.append(None)
            logs.append(None)
            log_over_d.append(None)
            log_ratios_local.append(None)
            log_ratios_theta.append(None)

    successive_ratios: list[float | None] = []
    log_slopes: list[float | None] = []
    for i in range(len(DIMS) - 1):
        a = seq[i]
        b = seq[i + 1]
        if a is not None and b is not None and a != 0:
            ratio = b / a
            successive_ratios.append(_finite_or_none(ratio))
            if a > 0 and b > 0:
                log_slopes.append(_finite_or_none(math.log(ratio)))
            else:
                log_slopes.append(None)
        else:
            successive_ratios.append(None)
            log_slopes.append(None)

    above_theta_dims: list[int] = []
    above_theta_ratios: dict[str, float] = {}
    for d, v in zip(DIMS, seq):
        theta_d = VARTHETA_C7 ** d
        if v is not None and v > theta_d + 1e-12 * max(1.0, theta_d):
            above_theta_dims.append(d)
            above_theta_ratios[f"d{d}"] = v / theta_d

    local4 = LOCAL_BASE ** 4
    d4 = seq[0]
    d4_above_local = bool(d4 is not None and d4 > local4)

    first = seq[0]
    last = seq[-1]
    if all_finite and first is not None and last is not None:
        max_abs = max(abs(v) for v in finite_seq)
        tol_trend = 1e-12 * max(1.0, max_abs)
        diffs = [seq[i + 1] - seq[i] for i in range(3)]  # type: ignore[operator]
        if all(abs(diff) <= tol_trend for diff in diffs):
            trend = "constant"
        elif all(diff < -tol_trend for diff in diffs):
            trend = "decreasing"
        elif all(diff > tol_trend for diff in diffs):
            trend = "increasing"
        else:
            trend = "nonmonotone"
        abs_spread = max(finite_seq) - min(finite_seq)
        rel_spread = abs_spread / max_abs if max_abs > 0 else 0.0
    else:
        trend = "undefined"
        abs_spread = None
        rel_spread = None

    return {
        "dims": list(DIMS),
        "values": seq,
        "d_roots": d_roots,
        "logs": logs,
        "log_over_d": log_over_d,
        "successive_ratios": successive_ratios,
        "log_slopes": log_slopes,
        "log_ratios_to_local_decay": log_ratios_local,
        "log_ratios_to_vartheta_pow_d": log_ratios_theta,
        "trend": trend,
        "all_finite": all_finite,
        "all_positive": all_positive,
        "any_negative": any_negative,
        "any_zero": any_zero,
        "abs_spread": abs_spread,
        "relative_spread": rel_spread,
        "above_vartheta_dims": above_theta_dims,
        "above_vartheta_ratios": above_theta_ratios,
        "d4_value": d4,
        "d4_local_decay_baseline": local4,
        "d4_above_local_decay": d4_above_local,
    }


def compute_fits(vals: dict[int, float | None]) -> dict[str, Any]:
    seq = [vals.get(d) for d in DIMS]
    if not all(v is not None for v in seq):
        return {
            "constant_exact": False,
            "constant_near": False,
            "local_decay_affine": None,
            "linear_in_d": None,
        }
    ys = [float(v) for v in seq]  # type: ignore[arg-type]
    max_abs = max(abs(v) for v in ys)
    tol = max(FIT_REL_TOL * max_abs, 1e-12)

    # local decay affine fit: v_d = a*(3/7)^d + b
    xs_local = [LOCAL_BASE ** d for d in DIMS]
    fit_local = _linear_fit(xs_local, ys)
    local_match = False
    if fit_local is not None:
        local_match = bool(
            fit_local["max_abs_residual"] <= tol
            and fit_local["slope"] > 0.0
            and math.isfinite(fit_local["slope"])
            and math.isfinite(fit_local["intercept"])
        )
        fit_local = {
            "slope_a": fit_local["slope"],
            "intercept_b": fit_local["intercept"],
            "max_abs_residual": fit_local["max_abs_residual"],
            "residuals": fit_local["residuals"],
            "tolerance": tol,
            "matched_positive_slope": local_match,
        }

    # linear-in-d fit: v_d = a*d + b
    xs_d = [float(d) for d in DIMS]
    fit_lin = _linear_fit(xs_d, ys)
    linear_match = False
    if fit_lin is not None:
        slope = fit_lin["slope"]
        nonconstant = abs(slope) * (DIMS[-1] - DIMS[0]) > 1e-9 * max(max_abs, 1e-300)
        linear_match = bool(
            fit_lin["max_abs_residual"] <= tol and nonconstant and abs(slope) > 1e-12
        )
        fit_lin = {
            "slope_a": slope,
            "intercept_b": fit_lin["intercept"],
            "max_abs_residual": fit_lin["max_abs_residual"],
            "residuals": fit_lin["residuals"],
            "tolerance": tol,
            "matched_nonconstant": linear_match,
        }

    abs_spread = max(ys) - min(ys)
    rel_spread = abs_spread / max_abs if max_abs > 0 else 0.0
    return {
        "max_abs_value": max_abs,
        "constant_exact": bool(abs_spread <= 1e-12 or rel_spread <= CONST_REL_TOL),
        "constant_near": bool(rel_spread <= NEAR_CONST_REL_TOL),
        "relative_spread": rel_spread,
        "local_decay_affine": fit_local,
        "linear_in_d": fit_lin,
    }


# ---------------------------------------------------------------------------
# Manifest / definitions / units checks
# ---------------------------------------------------------------------------

_RE_7POWD = re.compile(r"7\s*(?:\^|\*\*)\s*\{?\s*d\b", re.IGNORECASE)
_RE_7POWD_UNI = re.compile(r"7\u1d48")
_RE_Z7D = re.compile(r"(?:\\mathbb\{Z\}|\\mathbb\{F\}|Z|F)_7\s*\^\s*\{?\s*d\b")
_RE_ALL_COORDS = re.compile(
    r"\b(?:all|every)\s+(?:of\s+)?(?:the\s+)?(?:7\^d\s+)?coordinates?\b", re.IGNORECASE
)
_RE_BOX_POWD = re.compile(r"\\?\{0(?:\s*,\s*1)?(?:\s*,\s*\.\.\.)?\s*,\s*6\\?\}\s*\^\s*\{?\s*d\b")

_THEOREM_RE = re.compile(
    r"\b(theorem|lemma|proposition|corollary|inequality|identity|formula|derivation|proved|proof|certificate)\b",
    re.IGNORECASE,
)

_UNIT_PATTERNS: list[tuple[str, re.Pattern[str]]] = [
    ("dimensionless", re.compile(r"\bdimensionless\b", re.IGNORECASE)),
    ("units", re.compile(r"\bunits?\b", re.IGNORECASE)),
    ("normalized", re.compile(r"\bnormali[sz](?:ed|ation)\b", re.IGNORECASE)),
    ("per-coordinate", re.compile(r"\bper[- ]coordinate\b", re.IGNORECASE)),
    ("bits", re.compile(r"\bbits?\b", re.IGNORECASE)),
    ("nats", re.compile(r"\bnats?\b", re.IGNORECASE)),
    ("fraction", re.compile(r"\bfraction\b", re.IGNORECASE)),
    ("probability", re.compile(r"\bprobabilit(?:y|ies)\b", re.IGNORECASE)),
    ("unit-interval", re.compile(r"\[\s*0\s*,\s*1\s*\]")),
    ("ratio", re.compile(r"\bratio\b", re.IGNORECASE)),
    ("count", re.compile(r"\bcount(?:s|ing)?\b", re.IGNORECASE)),
    ("number-of", re.compile(r"\bnumber of\b", re.IGNORECASE)),
    ("integer", re.compile(r"\binteger(?:-valued)?\b", re.IGNORECASE)),
    ("real-valued", re.compile(r"\breal[- ]valued\b", re.IGNORECASE)),
    ("percent", re.compile(r"\bpercent(?:age)?\b", re.IGNORECASE)),
    ("cardinality", re.compile(r"\bcardinality\b", re.IGNORECASE)),
]

_CLAIMS_UNIT_INTERVAL = re.compile(
    r"\[\s*0\s*,\s*1\s*\]|\bprobability\b|\bfraction\b|\bbetween 0 and 1\b|\bin\s*\(\s*0\s*,\s*1\s*\)",
    re.IGNORECASE,
)


def _match_evidence(pattern: re.Pattern[str], text: str) -> list[str]:
    seen: list[str] = []
    for match in pattern.finditer(text):
        token = match.group(0)
        if token not in seen:
            seen.append(token)
    return seen


def analyze_manifest(manifest: dict[str, Any] | None) -> dict[str, Any]:
    if not isinstance(manifest, dict):
        return {
            "present": False,
            "claim_length": 0,
            "definitions_length": 0,
            "combined_length": 0,
            "mentions_7powd_coordinates": False,
            "coordinate_evidence": [],
            "mentions_precise_theorem": False,
            "theorem_evidence": [],
            "mentions_units": False,
            "unit_evidence": [],
            "claims_unit_interval": False,
            "thin_definitions": True,
        }
    claim = manifest.get("claim")
    definitions = manifest.get("definitions")
    claim_text = claim if isinstance(claim, str) else ""
    definitions_text = definitions if isinstance(definitions, str) else ""
    text = claim_text + "\n" + definitions_text

    coord_evidence: list[str] = []
    for pattern in (_RE_7POWD, _RE_7POWD_UNI, _RE_Z7D, _RE_ALL_COORDS, _RE_BOX_POWD):
        for token in _match_evidence(pattern, text):
            if token not in coord_evidence:
                coord_evidence.append(token)

    theorem_evidence = _match_evidence(_THEOREM_RE, text)

    unit_evidence: list[str] = []
    for _name, pattern in _UNIT_PATTERNS:
        for token in _match_evidence(pattern, text):
            if token not in unit_evidence:
                unit_evidence.append(token)

    return {
        "present": True,
        "claim_length": len(claim_text.strip()),
        "definitions_length": len(definitions_text.strip()),
        "combined_length": len(claim_text.strip()) + len(definitions_text.strip()),
        "mentions_7powd_coordinates": bool(coord_evidence),
        "coordinate_evidence": coord_evidence,
        "mentions_precise_theorem": bool(theorem_evidence),
        "theorem_evidence": theorem_evidence,
        "mentions_units": bool(unit_evidence),
        "unit_evidence": unit_evidence,
        "claims_unit_interval": bool(_CLAIMS_UNIT_INTERVAL.search(text)),
        "thin_definitions": bool(
            len(definitions_text.strip()) < 100 or len(claim_text.strip()) < 40
        ),
    }


# ---------------------------------------------------------------------------
# Evaluator static (AST + textual) checks
# ---------------------------------------------------------------------------


def _dotted_name(node: ast.AST) -> str | None:
    parts: list[str] = []
    cur: ast.AST = node
    while isinstance(cur, ast.Attribute):
        parts.append(cur.attr)
        cur = cur.value
    if isinstance(cur, ast.Name):
        parts.append(cur.id)
        return ".".join(reversed(parts))
    return None


def _literal_number(node: ast.AST) -> float | None:
    if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)) and not isinstance(
        node.value, bool
    ):
        return float(node.value)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
        inner = _literal_number(node.operand)
        if inner is not None:
            return -inner if isinstance(node.op, ast.USub) else inner
    return None


def _literal_numeric_dict(node: ast.AST) -> dict[str, float] | None:
    if not isinstance(node, ast.Dict) or len(node.keys) < 4:
        return None
    entries: dict[str, float] = {}
    for key_node, value_node in zip(node.keys, node.values):
        if key_node is None:
            return None
        if (
            isinstance(key_node, ast.Constant)
            and isinstance(key_node.value, (str, int))
            and not isinstance(key_node.value, bool)
        ):
            key = str(key_node.value)
        else:
            return None
        num = _literal_number(value_node)
        if num is None:
            return None
        entries[key] = num
    return entries


def _dim_key_set(keys: Any) -> set[int]:
    found: set[int] = set()
    for k in keys:
        ks = str(k).strip()
        for d in DIMS:
            if ks in (f"d{d}", f"d={d}", str(d), f"dimension_{d}", f"d_{d}"):
                found.add(d)
    return found


def _is_pow7d(node: ast.AST) -> bool:
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
        left = node.left
        if (
            isinstance(left, ast.Constant)
            and isinstance(left.value, (int, float))
            and not isinstance(left.value, bool)
            and float(left.value) == 7.0
        ):
            return True
    if isinstance(node, ast.Call):
        name = _dotted_name(node.func) or ""
        if name in ("pow", "math.pow") and len(node.args) >= 2:
            base = node.args[0]
            if (
                isinstance(base, ast.Constant)
                and isinstance(base.value, (int, float))
                and not isinstance(base.value, bool)
                and float(base.value) == 7.0
            ):
                return True
    return False


def _is_product7d(node: ast.AST) -> bool:
    if isinstance(node, ast.Call):
        name = _dotted_name(node.func) or ""
        if name == "product" or name.endswith(".product"):
            return any(kw.arg == "repeat" for kw in node.keywords)
    return False


def _expr_has_pow7d(node: ast.AST) -> bool:
    return any(_is_pow7d(n) or _is_product7d(n) for n in ast.walk(node))


def _range_arg_is_coord(arg: ast.AST, n_names: set[str]) -> bool:
    if _expr_has_pow7d(arg):
        return True
    for sub in ast.walk(arg):
        if isinstance(sub, ast.Name) and sub.id in n_names:
            return True
    return False


def _is_coord_range_call(node: ast.AST, n_names: set[str]) -> bool:
    if isinstance(node, ast.Call):
        name = _dotted_name(node.func) or ""
        if name == "range" and node.args and _range_arg_is_coord(node.args[0], n_names):
            return True
    return False


def analyze_evaluator(source: str | None) -> dict[str, Any]:
    if source is None:
        return {
            "source_present": False,
            "parsed": False,
            "implementation_class": "missing",
            "ast": {},
            "textual": {},
            "hardcoded_evidence": [],
            "global_coordinate_evidence": [],
            "has_global_coordinate_computation": False,
            "parse_error": None,
        }
    source_text = source
    textual = {
        "regex_7powd": len(re.findall(r"7\s*(?:\*\*|\^)\s*\(?\s*d\b", source_text)),
        "regex_range_n": len(re.findall(r"range\s*\(\s*n\b", source_text)),
        "regex_for_while": len(re.findall(r"\b(?:for|while)\b", source_text)),
        "regex_numpy": len(re.findall(r"\b(?:np|numpy|scipy|torch)\.", source_text)),
        "regex_json_dumps": len(re.findall(r"json\.dumps", source_text)),
    }
    try:
        tree = ast.parse(source_text)
    except SyntaxError as exc:
        return {
            "source_present": True,
            "parsed": False,
            "implementation_class": "unparseable",
            "ast": {},
            "textual": textual,
            "hardcoded_evidence": [],
            "global_coordinate_evidence": [],
            "has_global_coordinate_computation": False,
            "parse_error": f"{type(exc).__name__}: {exc}",
        }

    pow7d_refs = 0
    product7d_refs = 0
    loops_total = 0
    coord_loops = 0
    comprehensions_total = 0
    coord_comprehensions = 0
    numpy_calls = 0
    subscripts = 0
    arithmetic_ops = 0
    numeric_literals = 0
    has_json_dumps = False
    n_names: set[str] = set()

    # pass 1: names bound to an expression containing 7**d / product(..., repeat=d)
    for node in ast.walk(tree):
        value: ast.AST | None = None
        targets: list[ast.AST] = []
        if isinstance(node, ast.Assign):
            value = node.value
            targets = list(node.targets)
        elif isinstance(node, ast.AnnAssign):
            value = node.value
            targets = [node.target]
        elif isinstance(node, ast.NamedExpr):
            value = node.value
            targets = [node.target]
        if value is not None and _expr_has_pow7d(value):
            for target in targets:
                if isinstance(target, ast.Name):
                    n_names.add(target.id)

    literal_dict_names: dict[str, dict[str, float]] = {}
    hardcoded_evidence: list[str] = []

    for node in ast.walk(tree):
        if _is_pow7d(node):
            pow7d_refs += 1
        if _is_product7d(node):
            product7d_refs += 1
        if isinstance(node, (ast.For, ast.AsyncFor)):
            loops_total += 1
            iter_node = node.iter
            if _is_coord_range_call(iter_node, n_names):
                coord_loops += 1
            elif isinstance(iter_node, ast.Name) and iter_node.id in n_names:
                coord_loops += 1
            elif _is_product7d(iter_node):
                coord_loops += 1
        elif isinstance(node, ast.While):
            loops_total += 1
            if any(
                isinstance(sub, ast.Name) and sub.id in n_names for sub in ast.walk(node.test)
            ) or _expr_has_pow7d(node.test):
                coord_loops += 1
        elif isinstance(node, (ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp)):
            comprehensions_total += 1
            for gen in node.generators:
                if _is_coord_range_call(gen.iter, n_names):
                    coord_comprehensions += 1
                    break
                if isinstance(gen.iter, ast.Name) and gen.iter.id in n_names:
                    coord_comprehensions += 1
                    break
                if _is_product7d(gen.iter):
                    coord_comprehensions += 1
                    break
        elif isinstance(node, ast.Call):
            name = _dotted_name(node.func) or ""
            if name.startswith(("np.", "numpy.", "scipy.", "torch.")):
                numpy_calls += 1
            if name.endswith("json.dumps"):
                has_json_dumps = True
        elif isinstance(node, ast.Subscript):
            subscripts += 1
        elif isinstance(node, ast.BinOp):
            arithmetic_ops += 1
        elif (
            isinstance(node, ast.Constant)
            and isinstance(node.value, (int, float))
            and not isinstance(node.value, bool)
        ):
            numeric_literals += 1

        # literal numeric dict assigned to a name
        value_node: ast.AST | None = None
        target_nodes: list[ast.AST] = []
        if isinstance(node, ast.Assign):
            value_node = node.value
            target_nodes = list(node.targets)
        elif isinstance(node, ast.AnnAssign):
            value_node = node.value
            target_nodes = [node.target]
        elif isinstance(node, ast.NamedExpr):
            value_node = node.value
            target_nodes = [node.target]
        if value_node is not None:
            lit = _literal_numeric_dict(value_node)
            if lit is not None:
                for target in target_nodes:
                    if isinstance(target, ast.Name):
                        literal_dict_names[target.id] = lit
                        dims_found = _dim_key_set(lit.keys())
                        if len(dims_found) >= 3:
                            hardcoded_evidence.append(
                                f"line {getattr(node, 'lineno', 0)}: literal numeric dict assigned to "
                                f"'{target.id}' covering dims {sorted(dims_found)}"
                            )
            # literal list/tuple of 4 numbers assigned to a values-like name
            if isinstance(value_node, (ast.List, ast.Tuple)) and len(value_node.elts) == 4:
                nums = [_literal_number(elt) for elt in value_node.elts]
                if all(n is not None for n in nums):
                    for target in target_nodes:
                        if isinstance(target, ast.Name) and any(
                            token in target.id.lower() for token in ("value", "margin")
                        ):
                            hardcoded_evidence.append(
                                f"line {getattr(node, 'lineno', 0)}: literal 4-number list assigned to "
                                f"'{target.id}'"
                            )

        if isinstance(node, ast.Dict):
            lit = _literal_numeric_dict(node)
            if lit is not None and len(_dim_key_set(lit.keys())) >= 3:
                hardcoded_evidence.append(
                    f"line {getattr(node, 'lineno', 0)}: literal numeric output dict covering dims "
                    f"{sorted(_dim_key_set(lit.keys()))}"
                )
        if isinstance(node, ast.Call):
            name = _dotted_name(node.func) or ""
            if name.endswith("json.dumps") and node.args:
                arg = node.args[0]
                lit = _literal_numeric_dict(arg)
                if lit is not None:
                    hardcoded_evidence.append(
                        f"line {getattr(node, 'lineno', 0)}: json.dumps of a literal numeric dict"
                    )
                elif isinstance(arg, ast.Name) and arg.id in literal_dict_names:
                    hardcoded_evidence.append(
                        f"line {getattr(node, 'lineno', 0)}: json.dumps('{arg.id}') where '{arg.id}' "
                        "is a literal numeric dict"
                    )

    # de-duplicate hardcoded evidence preserving order
    hardcoded_evidence = list(dict.fromkeys(hardcoded_evidence))

    coord_space_refs = pow7d_refs + product7d_refs
    has_global = bool(
        coord_space_refs > 0 and (coord_loops > 0 or coord_comprehensions > 0 or numpy_calls > 0)
    )
    global_evidence: list[str] = []
    if pow7d_refs:
        global_evidence.append(f"AST: {pow7d_refs} occurrence(s) of 7**d / pow(7, d)")
    if product7d_refs:
        global_evidence.append(f"AST: {product7d_refs} product(..., repeat=d) reference(s)")
    if n_names:
        global_evidence.append(f"AST: names bound to 7**d: {sorted(n_names)}")
    if coord_loops:
        global_evidence.append(f"AST: {coord_loops} loop(s) iterating over n=7**d coordinates")
    if coord_comprehensions:
        global_evidence.append(
            f"AST: {coord_comprehensions} comprehension(s) iterating over n=7**d coordinates"
        )
    if numpy_calls:
        global_evidence.append(f"AST: {numpy_calls} numpy/scipy/torch call(s)")
    if hardcoded_evidence:
        global_evidence.append(
            f"AST: {len(hardcoded_evidence)} hardcoded numeric table signature(s)"
        )

    if hardcoded_evidence:
        implementation_class = "hardcoded_literal_dict"
    elif has_global:
        implementation_class = "coordinate_computation"
    elif coord_space_refs > 0:
        implementation_class = "references_7powd_without_detected_iteration"
    elif arithmetic_ops > 0 or loops_total + comprehensions_total > 0:
        implementation_class = "formula_no_7powd_coordinate_loop"
    else:
        implementation_class = "literal_or_unknown"

    return {
        "source_present": True,
        "parsed": True,
        "implementation_class": implementation_class,
        "ast": {
            "pow7d_refs": pow7d_refs,
            "product7d_refs": product7d_refs,
            "names_bound_to_7powd": sorted(n_names),
            "loops_total": loops_total,
            "coordinate_loops": coord_loops,
            "comprehensions_total": comprehensions_total,
            "coordinate_comprehensions": coord_comprehensions,
            "numpy_calls": numpy_calls,
            "subscripts": subscripts,
            "arithmetic_ops": arithmetic_ops,
            "numeric_literals": numeric_literals,
            "has_json_dumps": has_json_dumps,
            "hardcoded_dict_names": sorted(literal_dict_names.keys()),
        },
        "textual": textual,
        "hardcoded_evidence": hardcoded_evidence,
        "global_coordinate_evidence": global_evidence,
        "has_global_coordinate_computation": has_global,
        "parse_error": None,
    }


# ---------------------------------------------------------------------------
# Red-flag derivation
# ---------------------------------------------------------------------------


def derive_red_flags(
    vals: dict[int, float | None],
    diagnostics: dict[str, Any],
    fits: dict[str, Any],
    scale_table: dict[str, Any],
    manifest_checks: dict[str, Any],
    evaluator_checks: dict[str, Any],
) -> list[dict[str, Any]]:
    flags: list[dict[str, Any]] = []

    # ---- manifest / derivation text ----
    if not manifest_checks.get("present"):
        flags.append(
            _flag(
                "MISSING_MANIFEST",
                "No manifest definitions/claim were provided; the derivation, global-coordinate scope and units are unaudited.",
            )
        )
    else:
        if manifest_checks["thin_definitions"]:
            flags.append(
                _flag(
                    "THIN_DEFINITIONS",
                    "Claim/definitions are below the substantive-content threshold, although they can still satisfy the gate's 20-char minimum.",
                    {
                        "claim_length": manifest_checks["claim_length"],
                        "definitions_length": manifest_checks["definitions_length"],
                        "thresholds": {"claim": 40, "definitions": 100},
                    },
                )
            )
        if not manifest_checks["mentions_7powd_coordinates"]:
            flags.append(
                _flag(
                    "MISSING_GLOBAL_COORDINATE_DEFINITION",
                    "Claim/definitions never mention all 7^d coordinates or the global space (Z_7^d); no global-in-d scope is defined.",
                )
            )
        if not manifest_checks["mentions_precise_theorem"]:
            flags.append(
                _flag(
                    "MISSING_PRECISE_THEOREM",
                    "Claim/definitions name no precise theorem, lemma, proposition, inequality, identity, formula or derivation.",
                )
            )
        if not manifest_checks["mentions_units"]:
            flags.append(
                _flag(
                    "MISSING_UNITS",
                    "Claim/definitions state no units or normalization for the numeric margin.",
                    {
                        "unit_keywords_checked": [name for name, _ in _UNIT_PATTERNS],
                    },
                )
            )
        if manifest_checks["claims_unit_interval"] and diagnostics["all_finite"]:
            outside = [
                {"d": d, "value": v}
                for d, v in zip(DIMS, diagnostics["values"])
                if v is not None and not (0.0 <= v <= 1.0)
            ]
            if outside:
                flags.append(
                    _flag(
                        "MARGIN_OUTSIDE_UNIT_INTERVAL",
                        "Manifest describes a probability/fraction/unit-interval quantity but reported values leave [0,1].",
                        {"outside": outside},
                    )
                )

    # ---- evaluator source ----
    if not evaluator_checks.get("source_present"):
        flags.append(
            _flag(
                "MISSING_EVALUATOR_SOURCE",
                "No evaluate.py source was provided; hardcoding/global-coordinate computation cannot be audited.",
            )
        )
    elif not evaluator_checks.get("parsed"):
        flags.append(
            _flag(
                "EVALUATOR_PARSE_ERROR",
                "evaluate.py could not be parsed as Python; AST evidence unavailable.",
                {"parse_error": evaluator_checks.get("parse_error")},
            )
        )
    else:
        if evaluator_checks["hardcoded_evidence"]:
            flags.append(
                _flag(
                    "HARDCODED_RESULTS",
                    "Evaluator contains literal numeric output table(s); reported margins do not depend on a coordinate computation.",
                    {"evidence": evaluator_checks["hardcoded_evidence"]},
                )
            )
        if not evaluator_checks["has_global_coordinate_computation"]:
            flags.append(
                _flag(
                    "NO_GLOBAL_COMPUTATION_IN_EVALUATOR",
                    "No AST evidence of a loop/array operation over all 7^d coordinates; the evaluator is a closed-form/literal table, not a global computation.",
                    {
                        "implementation_class": evaluator_checks["implementation_class"],
                        "ast": evaluator_checks["ast"],
                        "textual": evaluator_checks["textual"],
                        "global_coordinate_evidence": evaluator_checks["global_coordinate_evidence"],
                    },
                )
            )

    # ---- value / scaling flags ----
    seq = diagnostics["values"]
    if not diagnostics["all_finite"]:
        bad = [{"d": d, "value": v} for d, v in zip(DIMS, seq) if v is None]
        flags.append(
            _flag(
                "NONFINITE_VALUES",
                "At least one required d=4,5,6,7 value is missing, non-numeric or non-finite.",
                {"bad_values": bad},
            )
        )
        return _sort_flags(flags)

    negative = [{"d": d, "value": v} for d, v in zip(DIMS, seq) if v is not None and v < 0]
    zeros = [{"d": d, "value": v} for d, v in zip(DIMS, seq) if v is not None and v == 0]
    if negative:
        flags.append(
            _flag(
                "NEGATIVE_VALUES",
                "Reported margins include negative value(s); a negative d=4 value still passes the shared gate because d=4 is advisory only.",
                {"negative": negative, "all_values": {f"d{d}": v for d, v in zip(DIMS, seq)}},
            )
        )
    elif zeros:
        flags.append(
            _flag(
                "NONPOSITIVE_VALUES",
                "At least one reported margin is zero.",
                {"zeros": zeros},
            )
        )

    if diagnostics["above_vartheta_dims"]:
        flags.append(
            _flag(
                "ABOVE_VARTHEMA_CEILING",
                "Some reported margin exceeds vartheta(C7)^d; the number is above the trivial Lovasz ceiling scale and cannot be a credible normalized margin on 7^d coordinates.",
                {
                    "dims": diagnostics["above_vartheta_dims"],
                    "ratios_to_vartheta_pow_d": diagnostics["above_vartheta_ratios"],
                    "vartheta_pow_d": {f"d{d}": VARTHETA_C7 ** d for d in DIMS},
                },
            )
        )

    local_fit = fits.get("local_decay_affine") or {}
    local_scale = scale_table["(3/7)^d"]
    local_ratio_constant = bool(local_scale["constant_ratio"])
    if local_fit.get("matched_positive_slope") or local_ratio_constant:
        flags.append(
            _flag(
                "SCALED_LOCAL_DECAY",
                "Reported margins are an affine rescaling of the local-conditioning decay (3/7)^d (or a constant multiple); beating the gate is a tiny epsilon over a known local-decay scale, not a certified global margin.",
                {
                    "affine_fit": local_fit,
                    "ratio_to_local_decay": local_scale["ratios"],
                    "ratio_spread_rel": local_scale["ratio_spread_rel"],
                    "log_slopes": diagnostics["log_slopes"],
                    "log_local_base": math.log(LOCAL_BASE),
                },
            )
        )

    # exact matches to trivial scales
    if scale_table["vartheta^d"]["exact_match"]:
        flags.append(
            _flag(
                "TRIVIAL_SCALE_NO_INFORMATION",
                "Reported margins equal vartheta(C7)^d, the trivial upper-bound scale; the gate passes but the table is just the known Lovasz ceiling with no new information.",
                {
                    "values": scale_table["vartheta^d"]["scale_values"],
                    "max_rel_deviation": scale_table["vartheta^d"]["max_rel_deviation"],
                },
            )
        )
    if scale_table["7^d"]["exact_match"]:
        flags.append(
            _flag(
                "TOTAL_SPACE_SCALE",
                "Reported margins equal 7^d, the total number of coordinates; no margin or normalization has been extracted.",
                {"values": scale_table["7^d"]["scale_values"]},
            )
        )
    conditioning_scales = [
        name
        for name in ("vartheta^d*(1-(3/7)^d)", "vartheta^d-(3^d-1)", "vartheta^d-3^d")
        if scale_table[name]["exact_match"]
    ]
    if conditioning_scales:
        flags.append(
            _flag(
                "KNOWN_CONDITIONING_BOUND_SCALE",
                "Reported margins equal a known trivial fixed-level conditioning scale (Bucket-27-type bound); no new certified margin is derived.",
                {
                    "matched_scales": conditioning_scales,
                    "values": {name: scale_table[name]["scale_values"] for name in conditioning_scales},
                },
            )
        )

    rescaled_hits: list[dict[str, Any]] = []
    for name in (
        "vartheta^d",
        "7^d",
        "vartheta^d*(1-(3/7)^d)",
        "vartheta^d-(3^d-1)",
        "vartheta^d-3^d",
    ):
        entry = scale_table[name]
        if entry["constant_ratio"] and not entry["exact_match"]:
            rescaled_hits.append(
                {
                    "scale": name,
                    "constant_multiple": entry["constant_multiple"],
                    "ratio_spread_rel": entry["ratio_spread_rel"],
                }
            )
    if rescaled_hits:
        flags.append(
            _flag(
                "RESCALED_TRIVIAL_SCALE",
                "Reported margins are a constant non-unit multiple of a trivial exponential scale; the d-roots decay to the trivial base and the scaling carries no information.",
                {"matches": rescaled_hits},
            )
        )

    linear_fit = fits.get("linear_in_d") or {}
    if linear_fit.get("matched_nonconstant"):
        flags.append(
            _flag(
                "LINEAR_SCALING",
                "Reported margins fit a nonconstant affine function of d; a global-in-d margin on 7^d coordinates should not scale linearly in d.",
                {"fit": linear_fit},
            )
        )

    if fits.get("constant_exact"):
        flags.append(
            _flag(
                "NO_SCALING_CLAIM",
                "Reported margins are constant across d=4,5,6,7; the table passes the gate only because the constant exceeds (3/7)^d and makes no d-scaling claim.",
                {
                    "values": {f"d{d}": v for d, v in zip(DIMS, seq)},
                    "relative_spread": fits.get("relative_spread"),
                },
            )
        )
    elif fits.get("constant_near"):
        flags.append(
            _flag(
                "NEAR_CONSTANT_VALUES",
                "Reported margins vary by less than 0.1% across d=4..7; essentially no scaling signal.",
                {"relative_spread": fits.get("relative_spread")},
            )
        )

    if not diagnostics["d4_above_local_decay"]:
        flags.append(
            _flag(
                "D4_BELOW_LOCAL_DECAY",
                "d=4 value does not strictly beat (3/7)^4 while (if applicable) d=5,6,7 pass; the shared gate treats d=4 as advisory only, so the scaling claim is discontinuous at d=4.",
                {
                    "d4_value": diagnostics["d4_value"],
                    "baseline_(3/7)^4": diagnostics["d4_local_decay_baseline"],
                },
            )
        )

    return _sort_flags(flags)


def _sort_flags(flags: list[dict[str, Any]]) -> list[dict[str, Any]]:
    # De-duplicate by code while preserving first evidence payload, then sort.
    seen: dict[str, dict[str, Any]] = {}
    for f in flags:
        seen.setdefault(f["code"], f)
    return sorted(seen.values(), key=lambda f: (SEVERITY_ORDER.get(f["severity"], 99), f["code"]))


# ---------------------------------------------------------------------------
# Public audit entry point
# ---------------------------------------------------------------------------


def audit_candidate(
    values: Any,
    manifest: dict[str, Any] | None = None,
    evaluator_source: str | None = None,
) -> dict[str, Any]:
    """Audit a Species-1 candidate's reported table, manifest and evaluator source."""
    vals = extract_dim_values(values)
    diagnostics = scale_diagnostics(vals)
    fits = compute_fits(vals)
    scale_table = compute_scale_table(vals)
    manifest_checks = analyze_manifest(manifest)
    evaluator_checks = analyze_evaluator(evaluator_source)
    flags = derive_red_flags(
        vals, diagnostics, fits, scale_table, manifest_checks, evaluator_checks
    )
    severity_rank = [SEVERITY_ORDER.get(f["severity"], 99) for f in flags]
    max_severity = (
        min((f["severity"] for f in flags), key=lambda s: SEVERITY_ORDER.get(s, 99))
        if flags
        else "none"
    )
    return {
        "audit_version": AUDIT_VERSION,
        "candidate_id": (manifest or {}).get("candidate_id") if isinstance(manifest, dict) else None,
        "metric_name": (manifest or {}).get("metric_name") if isinstance(manifest, dict) else None,
        "values_extracted": {f"d{d}": vals[d] for d in DIMS},
        "constants": {
            "vartheta_C7": VARTHETA_C7,
            "vartheta_C7_complement": VARTHETA_C7_COMP,
            "sqrt5": SQRT5,
            "local_decay_base": LOCAL_BASE,
            "local_decay_baseline": {f"d{d}": LOCAL_BASE ** d for d in DIMS},
        },
        "diagnostics": diagnostics,
        "fits": fits,
        "scale_table": scale_table,
        "manifest_checks": manifest_checks,
        "evaluator_checks": evaluator_checks,
        "red_flags": flags,
        "red_flag_codes": [f["code"] for f in flags],
        "max_severity": max_severity,
        "clean": len(flags) == 0,
        "severity_counts": {
            sev: sum(1 for f in flags if f["severity"] == sev)
            for sev in ("critical", "high", "medium", "low", "info")
        },
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _read_json_file(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _run_candidate_evaluator(script_path: Path, timeout: float = 60.0) -> Any:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(script_path)],
        cwd=str(script_path.parent),
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"candidate evaluator exited {proc.returncode}: {proc.stderr[-500:]}"
        )
    data = json.loads(proc.stdout)
    if not isinstance(data, dict):
        raise RuntimeError("candidate evaluator stdout is not a JSON object")
    return data


def _cli(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidate-dir", help="candidate directory containing manifest.json and evaluate.py")
    parser.add_argument("--manifest", help="path to manifest.json (alternate to --candidate-dir)")
    parser.add_argument("--evaluator", help="path to evaluate.py source (alternate to --candidate-dir)")
    parser.add_argument("--values", help="JSON object with d4..d7 keys, or a 4-element JSON list [d4,d5,d6,d7]")
    parser.add_argument("--values-file", help="path to a JSON file holding the values (object or 4-list)")
    parser.add_argument("--out", help="write the audit JSON to this path as well as stdout")
    parser.add_argument("--timeout", type=float, default=60.0, help="black-box evaluator timeout when values are not supplied")
    args = parser.parse_args(argv)

    manifest: dict[str, Any] | None = None
    evaluator_source: str | None = None
    values: Any = None

    try:
        if args.candidate_dir:
            cdir = Path(args.candidate_dir).resolve()
            manifest_path = cdir / "manifest.json"
            if manifest_path.is_file():
                manifest = _read_json_file(manifest_path)
            if isinstance(manifest, dict) and isinstance(manifest.get("script"), str):
                eval_path = (cdir / manifest["script"]).resolve()
            else:
                eval_path = cdir / "evaluate.py"
            if eval_path.is_file():
                evaluator_source = eval_path.read_text(encoding="utf-8")
            # values precedence: explicit --values/--values-file, output.json, gate_result raw_output, black-box run
            if args.values is None and args.values_file is None:
                out_path = cdir / "output.json"
                if out_path.is_file():
                    try:
                        captured = _read_json_file(out_path)
                        if isinstance(captured, dict) and "values" in captured:
                            values = captured["values"]
                    except Exception:  # noqa: BLE001 - fall through to other sources
                        pass
                if values is None:
                    gate_path = cdir / "gate_result.json"
                    if gate_path.is_file():
                        try:
                            gate = _read_json_file(gate_path)
                            raw = gate.get("raw_output") if isinstance(gate, dict) else None
                            if isinstance(raw, dict) and "values" in raw:
                                values = raw["values"]
                        except Exception:  # noqa: BLE001
                            pass
                if values is None and eval_path.is_file():
                    values = _run_candidate_evaluator(eval_path, args.timeout).get("values")
        else:
            if args.manifest:
                manifest = _read_json_file(Path(args.manifest).resolve())
                if args.evaluator is None and isinstance(manifest, dict) and isinstance(manifest.get("script"), str):
                    candidate_eval = (Path(args.manifest).resolve().parent / manifest["script"]).resolve()
                    if candidate_eval.is_file():
                        evaluator_source = candidate_eval.read_text(encoding="utf-8")
            if args.evaluator:
                evaluator_source = Path(args.evaluator).resolve().read_text(encoding="utf-8")

        if args.values is not None:
            values = json.loads(args.values)
        elif args.values_file is not None:
            values = _read_json_file(Path(args.values_file).resolve())

        if values is None:
            print(
                json.dumps(
                    {
                        "error": "no values supplied; pass --values, --values-file or --candidate-dir",
                        "audit_version": AUDIT_VERSION,
                    },
                    sort_keys=True,
                )
            )
            return 2

        result = audit_candidate(values, manifest=manifest, evaluator_source=evaluator_source)
    except Exception as exc:  # noqa: BLE001 - CLI always reports a structured error
        print(
            json.dumps(
                {"error": f"{type(exc).__name__}: {exc}", "audit_version": AUDIT_VERSION},
                sort_keys=True,
            )
        )
        return 2

    text = json.dumps(result, indent=2, sort_keys=True)
    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(_cli())
