#!/usr/bin/env python3
"""Independent Pod-2 Species-2 gate verifier (agent p2-w23, subteam audit_kill_ledger).

This is a clean-room re-implementation of the Species-2 inequalities in
`checks/verify_candidate.py` (gate version 2026-12-20-v7, 14 finite keys, verified co-homomorphisms).
It imports no
candidate evaluator and no shared gate module: only the Python standard
library is used.  Candidate evaluators are executed as subprocesses under the
same environment/timeout rules as the shared gate, and the returned JSON is
then audited here.

What is checked for every candidate directory found at runtime under
    <pod_root>/agents/*/candidates/*
(and, additively, <pod_root>/candidates/*):

  1. manifest metadata completeness (candidate_id, claim, definitions, source,
     novelty.closest_buckets in 1..28, why_not_any_closed_bucket,
     prior_art_queries, species, runnable script);
  2. evaluator runtime: exit 0, <= 60 s, one JSON object on stdout;
  3. output.species == species2 and output.candidate_id match/absence;
  4. all fourteen finite v5 keys: Kbar_2, Kbar_3, Kbar_4, P3, C4, P6, C9,
     Pet, C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7 (v4's P3/C4/P6 and v5's
     added C9/Pet; missing C9/Pet fails v5);
  4b. gate0 known lower bounds: C5_sq>=5, C7>=certified Theta(C7) lower
     3.258840066218353, C7_sq>=10, C7_x_Cbar7>=7, P3>=2, C4>=2, P6>=3,
     C9>=4, Pet>=4 (eps 1e-14); plus gate0 monotonicity Cbar7<=C5<=C7;
  5. Kbar validity: Kbar_m >= m - 1e-12 for m = 2,3,4;
  6. the three submultiplicativity inequalities
       C5_sq <= C5*C5, C7_sq <= C7*C7, C7_x_Cbar7 <= C7*Cbar7 (+1e-12);
  7. C5 calibration: C5 >= sqrt(5) - 1e-12;
  8. C7 / Cbar7 thresholds: C7 < vartheta(C7) - 1e-9*max(1,|vartheta|) and
     Cbar7 > 7/vartheta(C7) + 1e-9*max(1,|7/vartheta|) (v6 relative strict margin), plus the lead's
     stronger audit safe-margin screen > 1e-6;
  9. complement duality: C7*Cbar7 >= 7 - 1e-9;
 10. exact margin arithmetic: every margin is recomputed with
     fractions.Fraction on the reported IEEE-754 floats (exact rational
     arithmetic), and the exact verdict is checked against the float gate
     verdict; the exact excess/deficit is stored in decimal and rational form;
 11. independent extra validity screen (not part of the formal gate):
     value(G) >= alpha(G) for the certified exact independence numbers
     alpha = (2,3,4,2,3,2,5,10,7) on the nine gate graphs.  A candidate that
     passes the formal gate but violates alpha-validity is still flagged.

The script rescans the filesystem on every invocation (there is no cache), so
it can be rerun to pick up candidate directories created later.

Usage (from the pod root or from this directory):
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
      python3 -B -W error agents/p2-w23/audit_gate.py --json-out <path>
    python3 -B -W error agents/p2-w23/audit_gate.py --pod-root <pod_root>

Exit code: 0 if the scan ran and no audited candidate failed; 2 if at least
one candidate failed any audit check (including alpha-validity or exact
margin consistency).  No candidates found is a successful empty scan (exit 0).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

AUDIT_VERSION = "p2-w23-round2-independent-audit-2026-12-20-v7"
GATE_VERSION = "2026-12-20-v7"
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7

# Gate v4 added P3, C4, P6; gate v5 (current checks/verify_candidate.py) adds
# C9 and Pet as well, making 14 finite keys.  The audit enforces the current
# v5 14-key contract (a superset of v4's 12-key contract).
ALPHA_C5_SQ = 5.0
ALPHA_C7_SQ = 10.0
ALPHA_C7_X_CBAR7 = 7.0
ALPHA_P3 = 2.0
ALPHA_C4 = 2.0
ALPHA_P6 = 3.0
ALPHA_C9 = 4.0
ALPHA_PET = 4.0
STRICT_MARGIN = 1e-9
LOWER_BOUND_EPS = 1e-14

SPECIES2_KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P3",
    "C4",
    "P6",
    "C9",
    "Pet",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)

# Exact independence numbers of the gate graphs, independently verified by a
# HiGHS 0-1 MILP (alpha(C5)=2, alpha(C7)=3, alpha(Cbar7)=2, alpha(C5^2)=5,
# alpha(C7^2)=10, alpha(C7 x Cbar7)=7; empty graphs Kbar_m=m; alpha(P3)=2,
# alpha(C4)=2, alpha(P6)=3, alpha(C9)=4, alpha(Pet)=4).
# Any valid upper bound must be >= alpha(G).
ALPHA_EXACT = {
    "Kbar_2": 2,
    "Kbar_3": 3,
    "Kbar_4": 4,
    "P3": 2,
    "C4": 2,
    "P6": 3,
    "C9": 4,
    "Pet": 4,
    "C5": 2,
    "C7": 3,
    "Cbar7": 2,
    "C5_sq": 5,
    "C7_sq": 10,
    "C7_x_Cbar7": 7,
}

TOL_VALIDITY = Fraction(1e-12)
TOL_LOWER = Fraction(1e-14)
TOL_SUBMULT = Fraction(1e-12)
TOL_C5 = Fraction(1e-12)
TOL_DUALITY = Fraction(1e-9)

# Lead policy (2026-12-20, relayed to all Pod 2 workers): any candidate whose
# C7 value is within ~1e-6 of vartheta(C7) is a rounding false positive and is
# a KILL, not a survivor.  We apply the same safe-margin screen to the other
# strict target inequality (Cbar7 > vartheta(Cbar7)).  A strict target
# inequality only counts as a provisional survivor with margin > 1e-6.
SAFE_MARGIN = 1e-6

# Certified Lean 4 lower bound on Theta(C7) (RESULTS.md / COMMON_BRIEF.md):
#   Theta(C7) >= 3.258840066218353.
# Any valid asymptotic upper-bound point phi must satisfy phi(C7) >= Theta(C7)
# >= this value.  A candidate with phi(C7) below it is invalid as a bound even
# if it passes the nine-graph formal gate.  The audited d=700 checkpoint
# 3.2588407547461085 is recorded as a stronger advisory screen.
THETA_C7_CERTIFIED_LOWER = 3.258840066218353
THETA_C7_D700_CHECKPOINT = 3.2588407547461085

LEAD_FLAGGED_ROUNDING_KILLS = {
    "p2_w12_nonhermitian_hyperbolic_pencil": (
        "Lead/root flagged as a rounding false positive (C7 at/near vartheta(C7)); "
        "treated as KILLED by the independent auditor regardless of gate arithmetic."
    ),
}


def _finite_number(x: object) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def _normalise_species(raw: object) -> str | None:
    text = str(raw).strip().lower().replace("-", "_").replace(" ", "_")
    if text in {"species2", "species_2", "2", "multiplicative_functional", "multiplicative"}:
        return "species2"
    if text in {"species1", "species_1", "1", "d_asymptotic_obstruction", "d_asymptotic"}:
        return "species1"
    return None


def _frac(x: object) -> Fraction:
    """Exact rational value of the reported IEEE-754 float."""
    return Fraction(float(x))


def _dec(fr: Fraction, prec: int = 24) -> str:
    """Decimal string of a rational, rounded to `prec` significant digits."""
    if fr.denominator == 1:
        return str(fr.numerator)
    with localcontext() as ctx:
        ctx.prec = prec
        val = Decimal(fr.numerator) / Decimal(fr.denominator)
        return format(val, "f")


def _margin_record(excess: Fraction, sign: str) -> dict:
    """sign='excess' means positive is bad; sign='margin' means positive is good."""
    return {
        "kind": sign,
        "exact_rational": f"{excess.numerator}/{excess.denominator}",
        "exact_decimal": _dec(excess),
        "float": float(excess),
    }


def _check(checks: list[dict], check_id: str, passed: bool, observed: object, required: str) -> None:
    checks.append(
        {
            "id": check_id,
            "passed": bool(passed),
            "observed": observed,
            "required": required,
        }
    )


def _metadata_checks(manifest: dict, checks: list[dict]) -> None:
    cid = manifest.get("candidate_id")
    _check(checks, "metadata.candidate_id", isinstance(cid, str) and bool(cid.strip()), cid, "non-empty string")
    claim = manifest.get("claim")
    _check(
        checks,
        "metadata.claim",
        isinstance(claim, str) and len(claim.strip()) >= 20,
        claim,
        "non-empty substantive claim",
    )
    definitions = manifest.get("definitions")
    _check(
        checks,
        "metadata.definitions",
        isinstance(definitions, str) and len(definitions.strip()) >= 20,
        definitions,
        "non-empty definition of the proposed object",
    )
    source = manifest.get("source")
    _check(
        checks,
        "metadata.source",
        isinstance(source, dict)
        and isinstance(source.get("pod"), str)
        and isinstance(source.get("agent"), str)
        and bool(source.get("pod", "").strip())
        and bool(source.get("agent", "").strip()),
        source,
        "source.pod and source.agent strings",
    )
    novelty = manifest.get("novelty")
    if not isinstance(novelty, dict):
        _check(checks, "metadata.novelty", False, novelty, "object with Buckets 1-28 attestation")
        return
    closest = novelty.get("closest_buckets")
    closest_ok = (
        isinstance(closest, list)
        and len(closest) > 0
        and all(isinstance(x, int) and not isinstance(x, bool) and 1 <= x <= 28 for x in closest)
    )
    _check(
        checks,
        "metadata.closest_buckets",
        closest_ok,
        closest,
        "non-empty list of Bucket IDs in 1..28",
    )
    why = novelty.get("why_not_any_closed_bucket")
    _check(
        checks,
        "metadata.why_not_closed",
        isinstance(why, str) and len(why.strip()) >= 40,
        why,
        "specific explanation of which closed assumption is broken",
    )
    queries = novelty.get("prior_art_queries")
    queries_ok = (
        isinstance(queries, list)
        and len(queries) > 0
        and all(isinstance(q, str) and q.strip() for q in queries)
    )
    _check(
        checks,
        "metadata.prior_art_queries",
        queries_ok,
        queries,
        "non-empty list of prior-art search strings",
    )


def _run_evaluator(script: Path, timeout: float) -> tuple[dict | None, dict]:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    try:
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(script)],
            cwd=str(script.parent),
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
    except subprocess.TimeoutExpired as exc:
        return None, {
            "exit_code": None,
            "timeout": True,
            "stdout_tail": (exc.stdout or "")[-400:] if isinstance(exc.stdout, str) else "",
            "stderr_tail": (exc.stderr or "")[-400:] if isinstance(exc.stderr, str) else "",
            "json_error": None,
        }
    meta: dict = {
        "exit_code": proc.returncode,
        "timeout": False,
        "stdout_tail": proc.stdout[-400:],
        "stderr_tail": proc.stderr[-400:],
        "json_error": None,
    }
    if proc.returncode != 0:
        return None, meta
    try:
        parsed = json.loads(proc.stdout)
    except json.JSONDecodeError as exc:
        meta["json_error"] = str(exc)
        return None, meta
    if not isinstance(parsed, dict):
        meta["json_error"] = "top-level JSON value is not an object"
        return None, meta
    return parsed, meta


def _checks_species2(manifest: dict, out: dict, checks: list[dict], margins: dict) -> None:
    sid = _normalise_species(out.get("species"))
    _check(checks, "output.species", sid == "species2", out.get("species"), "species2")
    out_cid = out.get("candidate_id")
    _check(
        checks,
        "output.candidate_id",
        out_cid is None or out_cid == manifest.get("candidate_id"),
        out_cid,
        "absent or equal to manifest.candidate_id",
    )
    values = out.get("values")
    if not isinstance(values, dict):
        _check(checks, "output.values", False, values, "object mapping graph keys to values")
        return
    _check(
        checks,
        "output.values_present",
        all(k in values for k in SPECIES2_KEYS),
        sorted(k for k in SPECIES2_KEYS if k not in values),
        "all required species2 graph keys present",
    )
    if not all(k in values and _finite_number(values[k]) for k in SPECIES2_KEYS):
        _check(
            checks,
            "output.values_finite",
            False,
            {k: values.get(k) for k in SPECIES2_KEYS},
            "all required species2 values finite numbers",
        )
        return
    _check(checks, "output.values_finite", True, "all finite", "all required species2 values finite numbers")
    v = {k: float(values[k]) for k in SPECIES2_KEYS}
    fv = {k: _frac(values[k]) for k in SPECIES2_KEYS}
    margins["reported_values"] = {k: v[k] for k in SPECIES2_KEYS}

    # --- gate0: known lower bounds (v5) ---
    known_lower_bounds = (
        ("C5_sq", ALPHA_C5_SQ),
        ("C7", THETA_C7_CERTIFIED_LOWER),
        ("C7_sq", ALPHA_C7_SQ),
        ("C7_x_Cbar7", ALPHA_C7_X_CBAR7),
        ("P3", ALPHA_P3),
        ("C4", ALPHA_C4),
        ("P6", ALPHA_P6),
        ("C9", ALPHA_C9),
        ("Pet", ALPHA_PET),
    )
    for key, lower in known_lower_bounds:
        gate_pass = v[key] >= lower - LOWER_BOUND_EPS
        deficit = _frac(lower) - fv[key]  # positive = below known lower bound (bad)
        exact_pass = deficit <= TOL_LOWER
        if key == "C7":
            required = f">= certified Theta(C7) lower = {lower:.16f}"
        else:
            required = f">= alpha({key}) = {lower:g}"
        _check(checks, f"gate0.known_lower_bound.{key}", gate_pass, v[key], required)
        margins[f"gate0.known_lower_bound.{key}"] = {
            "deficit_if_positive": _margin_record(deficit, "deficit"),
            "float_margin": v[key] - lower,
            "exact_verdict_matches_float": gate_pass == exact_pass,
        }

    # --- gate0 monotonicity (v6): co-homomorphisms Cbar7 <= C5 <= C7 ---
    for cid, lhs, rhs in (
        ("gate0.monotonicity.Cbar7_le_C5", "Cbar7", "C5"),
        ("gate0.monotonicity.C5_le_C7", "C5", "C7"),
    ):
        gate_pass = v[lhs] <= v[rhs] + 1e-12
        excess = fv[lhs] - fv[rhs]  # positive = monotonicity violation
        exact_pass = excess <= TOL_VALIDITY
        _check(
            checks,
            cid,
            gate_pass,
            {lhs: v[lhs], rhs: v[rhs], "excess": v[lhs] - v[rhs]},
            f"{lhs} <= {rhs} + 1e-12",
        )
        margins[cid] = {
            "excess_if_positive": _margin_record(excess, "excess"),
            "float_excess": v[lhs] - v[rhs],
            "exact_verdict_matches_float": gate_pass == exact_pass,
        }

    # --- gate0 co-homomorphism monotonicity (v7): 4 verified co-homomorphisms ---
    for lower_key, upper_key in (
        ("P3", "Kbar_2"),
        ("C4", "Kbar_2"),
        ("P6", "Kbar_3"),
        ("P6", "C7"),
    ):
        cid = f"gate0.monotonicity.{lower_key}_le_{upper_key}"
        gate_pass = v[lower_key] <= v[upper_key] + 1e-12
        excess = fv[lower_key] - fv[upper_key]  # positive = monotonicity violation
        exact_pass = excess <= TOL_VALIDITY
        _check(
            checks,
            cid,
            gate_pass,
            {lower_key: v[lower_key], upper_key: v[upper_key], "excess": v[lower_key] - v[upper_key]},
            f"{lower_key} <= {upper_key} (verified co-homomorphism)",
        )
        margins[cid] = {
            "excess_if_positive": _margin_record(excess, "excess"),
            "float_excess": v[lower_key] - v[upper_key],
            "exact_verdict_matches_float": gate_pass == exact_pass,
        }

    # --- Kbar validity (gate1.validity.Kbar_m) ---
    for m in (2, 3, 4):
        key = f"Kbar_{m}"
        gate_pass = v[key] >= m - 1e-12
        excess = Fraction(m) - fv[key]  # positive = deficit/bad
        exact_pass = excess <= TOL_VALIDITY
        _check(checks, f"gate1.validity.{key}", gate_pass, v[key], f">= {m}")
        margins[f"gate1.validity.{key}"] = {
            "deficit_if_positive": _margin_record(excess, "deficit"),
            "exact_verdict_matches_float": gate_pass == exact_pass,
        }

    # --- three submultiplicativity inequalities ---
    products = (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    )
    for lhs_key, a_key, b_key in products:
        rhs_float = v[a_key] * v[b_key]
        gate_pass = v[lhs_key] <= rhs_float + 1e-12
        # exact rational margin on the reported floats (exact product)
        excess = fv[lhs_key] - fv[a_key] * fv[b_key]
        exact_pass = excess <= TOL_SUBMULT
        _check(
            checks,
            f"gate1.submultiplicative.{lhs_key}",
            gate_pass,
            {"lhs": v[lhs_key], "rhs": rhs_float, "excess": v[lhs_key] - rhs_float},
            f"{lhs_key} <= {a_key} * {b_key}",
        )
        margins[f"gate1.submultiplicative.{lhs_key}"] = {
            "excess_if_positive": _margin_record(excess, "excess"),
            "float_excess": v[lhs_key] - rhs_float,
            "exact_verdict_matches_float": gate_pass == exact_pass,
        }

    # --- C5 calibration ---
    gate_pass = v["C5"] >= SQRT5 - 1e-12
    excess = _frac(SQRT5) - fv["C5"]  # positive = deficit below sqrt5 float
    exact_pass = excess <= TOL_C5
    _check(checks, "gate2.C5", gate_pass, v["C5"], f">= sqrt(5) = {SQRT5:.16f}")
    margins["gate2.C5"] = {
        "deficit_if_positive": _margin_record(excess, "deficit"),
        "float_margin": v["C5"] - SQRT5,
        "exact_verdict_matches_float": gate_pass == exact_pass,
    }

    # --- C7 below vartheta(C7) - relative STRICT_MARGIN (v6 strict target) ---
    c7_required_margin = STRICT_MARGIN * max(1.0, abs(VARTHETA_C7))
    c7_threshold = VARTHETA_C7 - c7_required_margin
    gate_pass = v["C7"] < c7_threshold
    excess = fv["C7"] - _frac(c7_threshold)  # positive = not separated by strict margin (bad)
    exact_pass = excess < 0
    _check(
        checks,
        "gate3.C7_below_vartheta",
        gate_pass,
        {
            "value": v["C7"],
            "vartheta": VARTHETA_C7,
            "margin": VARTHETA_C7 - v["C7"],
            "required_margin": c7_required_margin,
        },
        f"< vartheta(C7) - relative margin {STRICT_MARGIN:g} = {c7_threshold:.16f}",
    )
    margins["gate3.C7_below_vartheta"] = {
        "excess_if_positive": _margin_record(excess, "excess"),
        "float_margin_vartheta_minus_value": VARTHETA_C7 - v["C7"],
        "required_strict_margin": c7_required_margin,
        "exact_verdict_matches_float": gate_pass == exact_pass,
    }

    # --- Cbar7 above vartheta(Cbar7) + relative STRICT_MARGIN (v6 strict target) ---
    cbar7_required_margin = STRICT_MARGIN * max(1.0, abs(VARTHETA_C7_COMP))
    cbar7_threshold = VARTHETA_C7_COMP + cbar7_required_margin
    gate_pass = v["Cbar7"] > cbar7_threshold
    excess = _frac(cbar7_threshold) - fv["Cbar7"]  # positive = deficit (bad)
    exact_pass = excess < 0
    _check(
        checks,
        "gate3.Cbar7_above_vartheta",
        gate_pass,
        {
            "value": v["Cbar7"],
            "threshold": VARTHETA_C7_COMP,
            "margin": v["Cbar7"] - VARTHETA_C7_COMP,
            "required_margin": cbar7_required_margin,
        },
        f"> vartheta(Cbar7) + relative margin {STRICT_MARGIN:g} = {cbar7_threshold:.16f}",
    )
    margins["gate3.Cbar7_above_vartheta"] = {
        "deficit_if_positive": _margin_record(excess, "deficit"),
        "float_margin": v["Cbar7"] - VARTHETA_C7_COMP,
        "required_strict_margin": cbar7_required_margin,
        "exact_verdict_matches_float": gate_pass == exact_pass,
    }

    # --- complement duality ---
    prod_float = v["C7"] * v["Cbar7"]
    gate_pass = prod_float >= 7.0 - 1e-9
    excess = Fraction(7) - fv["C7"] * fv["Cbar7"]  # positive = deficit (bad)
    exact_pass = excess <= TOL_DUALITY
    _check(
        checks,
        "complement_duality.C7_Cbar7",
        gate_pass,
        {"product": prod_float, "deficit": 7.0 - prod_float},
        ">= 7",
    )
    margins["complement_duality.C7_Cbar7"] = {
        "deficit_if_positive": _margin_record(excess, "deficit"),
        "float_deficit": 7.0 - prod_float,
        "exact_verdict_matches_float": gate_pass == exact_pass,
    }

    # --- lead rounding-loophole screen: strict target inequalities need a safe margin ---
    c7_margin = VARTHETA_C7 - v["C7"]
    c7_safe = c7_margin > SAFE_MARGIN
    _check(
        checks,
        "safe_margin.C7_strict",
        c7_safe,
        {"C7": v["C7"], "vartheta": VARTHETA_C7, "margin": c7_margin, "required_safe_margin": SAFE_MARGIN},
        "vartheta(C7) - C7 > 1e-6 (near-boundary C7 is a rounding false positive KILL)",
    )
    margins["safe_margin.C7_strict"] = {
        "float_margin_vartheta_minus_C7": c7_margin,
        "exact_rational_margin": str(_frac(VARTHETA_C7) - fv["C7"]),
        "exact_decimal_margin": _dec(_frac(VARTHETA_C7) - fv["C7"]),
        "required_safe_margin": SAFE_MARGIN,
        "is_rounding_false_positive": (abs(c7_margin) <= SAFE_MARGIN),
    }
    cbar7_margin = v["Cbar7"] - VARTHETA_C7_COMP
    cbar7_safe = cbar7_margin > SAFE_MARGIN
    _check(
        checks,
        "safe_margin.Cbar7_strict",
        cbar7_safe,
        {
            "Cbar7": v["Cbar7"],
            "threshold": VARTHETA_C7_COMP,
            "margin": cbar7_margin,
            "required_safe_margin": SAFE_MARGIN,
        },
        "Cbar7 - vartheta(Cbar7) > 1e-6 (near-boundary Cbar7 is a rounding false positive KILL)",
    )
    margins["safe_margin.Cbar7_strict"] = {
        "float_margin_Cbar7_minus_threshold": cbar7_margin,
        "exact_rational_margin": str(fv["Cbar7"] - _frac(VARTHETA_C7_COMP)),
        "exact_decimal_margin": _dec(fv["Cbar7"] - _frac(VARTHETA_C7_COMP)),
        "required_safe_margin": SAFE_MARGIN,
        "is_rounding_false_positive": (abs(cbar7_margin) <= SAFE_MARGIN),
    }


def _independent_alpha_checks(values: dict, checks: list[dict], margins: dict) -> None:
    """Extra mathematical validity screen: phi(G) >= alpha(G) on the nine gate graphs."""
    for key in SPECIES2_KEYS:
        alpha = ALPHA_EXACT[key]
        val = float(values[key])
        passed = val >= alpha - 1e-12
        _check(
            checks,
            f"independent.alpha.{key}",
            passed,
            {"value": val, "alpha": alpha, "margin": val - alpha},
            f">= alpha({key}) = {alpha}",
        )
        margins[f"independent.alpha.{key}"] = {
            "margin_value_minus_alpha": val - alpha,
            "exact_margin_rational": str(_frac(values[key]) - Fraction(alpha)),
        }
    # Asymptotic validity: any upper-bound point must exceed the certified
    # Theta(C7) lower bound (Lean 4: 3.258840066218353).
    c7 = float(values["C7"])
    margin_cert = c7 - THETA_C7_CERTIFIED_LOWER
    _check(
        checks,
        "independent.theta_lower.C7",
        margin_cert >= -1e-12,
        {
            "C7": c7,
            "certified_Theta_C7_lower": THETA_C7_CERTIFIED_LOWER,
            "margin": margin_cert,
        },
        f">= certified Theta(C7) lower bound {THETA_C7_CERTIFIED_LOWER}",
    )
    margins["independent.theta_lower.C7"] = {
        "float_margin_C7_minus_certified_lower": margin_cert,
        "exact_rational_margin": str(_frac(values["C7"]) - _frac(THETA_C7_CERTIFIED_LOWER)),
        "exact_decimal_margin": _dec(_frac(values["C7"]) - _frac(THETA_C7_CERTIFIED_LOWER)),
    }
    margin_d700 = c7 - THETA_C7_D700_CHECKPOINT
    margins["advisory.theta_lower_d700.C7"] = {
        "float_margin_C7_minus_d700_checkpoint": margin_d700,
        "d700_checkpoint": THETA_C7_D700_CHECKPOINT,
        "passes_advisory": margin_d700 >= -1e-12,
    }


def audit_candidate_dir(cand_dir: Path, pod_root: Path, scope: str, timeout: float) -> dict:
    rel = cand_dir.relative_to(pod_root).as_posix()
    record: dict = {
        "candidate_dir": rel,
        "scope": scope,
        "candidate_id": None,
        "species": None,
        "manifest_present": False,
        "manifest_path": None,
        "checks": [],
        "failed_checks": [],
        "margins": {},
        "evaluator": None,
        "raw_output": None,
        "gate_equivalent_passed": False,
        "independent_checks": [],
        "audit_passed": False,
    }
    checks: list[dict] = record["checks"]
    manifest_path = cand_dir / "manifest.json"
    if not manifest_path.is_file():
        _check(checks, "manifest.present", False, rel, "manifest.json present in candidate directory")
        record["failed_checks"] = [c["id"] for c in checks if not c["passed"]]
        return record
    record["manifest_present"] = True
    record["manifest_path"] = manifest_path.relative_to(pod_root).as_posix()
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        _check(checks, "manifest.parse", False, f"{type(exc).__name__}: {exc}", "parseable JSON object manifest")
        record["failed_checks"] = [c["id"] for c in checks if not c["passed"]]
        return record
    if not isinstance(manifest, dict):
        _check(checks, "manifest.parse", False, "top-level value not an object", "parseable JSON object manifest")
        record["failed_checks"] = [c["id"] for c in checks if not c["passed"]]
        return record
    _check(checks, "manifest.parse", True, "object", "parseable JSON object manifest")
    record["candidate_id"] = manifest.get("candidate_id")
    record["species"] = _normalise_species(manifest.get("species"))

    _metadata_checks(manifest, checks)
    _check(
        checks,
        "metadata.species",
        record["species"] in {"species1", "species2"},
        manifest.get("species"),
        "species1 or species2",
    )
    script_raw = manifest.get("script")
    if not isinstance(script_raw, str) or not script_raw.strip():
        _check(checks, "metadata.script", False, script_raw, "relative path to a runnable .py evaluator")
        record["failed_checks"] = [c["id"] for c in checks if not c["passed"]]
        return record
    script = (manifest_path.parent / script_raw).resolve()
    _check(
        checks,
        "metadata.script",
        script.is_file(),
        script_raw,
        "existing evaluator file resolved relative to the manifest",
    )
    if not script.is_file():
        record["failed_checks"] = [c["id"] for c in checks if not c["passed"]]
        return record

    out, run_meta = _run_evaluator(script, timeout)
    record["evaluator"] = run_meta
    _check(
        checks,
        "runtime.exited_zero",
        run_meta.get("exit_code") == 0 and not run_meta.get("timeout", False),
        run_meta.get("exit_code"),
        "exit code 0 before timeout",
    )
    _check(
        checks,
        "runtime.within_60_seconds",
        not run_meta.get("timeout", False),
        {"timeout": bool(run_meta.get("timeout", False))},
        "<= 60 seconds",
    )
    _check(checks, "output.json", out is not None, run_meta.get("json_error"), "one JSON object on stdout")
    if out is not None:
        record["raw_output"] = out
        sid = record["species"]
        if sid == "species2":
            _checks_species2(manifest, out, checks, record["margins"])
            # exact margin arithmetic consistency flag
            margin_flags = [
                item.get("exact_verdict_matches_float")
                for key, item in record["margins"].items()
                if isinstance(item, dict) and "exact_verdict_matches_float" in item
            ]
            consistent = all(flag is True for flag in margin_flags)
            _check(
                checks,
                "audit.exact_margin_arithmetic",
                consistent,
                {"margins_checked": len(margin_flags), "all_consistent": consistent},
                "exact rational verdict equals float gate verdict for every inequality",
            )
            values = out.get("values") if isinstance(out, dict) else None
            if isinstance(values, dict) and all(k in values and _finite_number(values[k]) for k in SPECIES2_KEYS):
                independent_checks: list[dict] = []
                _independent_alpha_checks(values, independent_checks, record["margins"])
                record["independent_checks"] = independent_checks
                checks.extend(independent_checks)
        elif sid == "species1":
            _check(
                checks,
                "audit.scope",
                False,
                manifest.get("species"),
                "Species-2 candidate (this verifier audits the multiplicative-functional gate)",
            )
        else:
            _check(checks, "audit.scope", False, manifest.get("species"), "species2 candidate")

    # Lead-flagged rounding false positives are kills regardless of gate arithmetic.
    if record["candidate_id"] in LEAD_FLAGGED_ROUNDING_KILLS:
        _check(
            checks,
            "lead.flag.rounding_false_positive",
            False,
            {
                "candidate_id": record["candidate_id"],
                "reason": LEAD_FLAGGED_ROUNDING_KILLS[record["candidate_id"]],
            },
            "not a lead-flagged rounding false positive",
        )
    record["failed_checks"] = [c["id"] for c in checks if not c["passed"]]
    # Formal-gate equivalence uses only the re-implemented verify_candidate checks.
    extra_prefixes = ("independent.", "audit.", "safe_margin.", "lead.")
    formal_failed = [cid for cid in record["failed_checks"] if not cid.startswith(extra_prefixes)]
    record["gate_equivalent_passed"] = len(formal_failed) == 0
    record["audit_passed"] = len(record["failed_checks"]) == 0
    return record


def discover_candidate_dirs(pod_root: Path) -> list[tuple[Path, str]]:
    """Fresh filesystem rescan.  Returns sorted (candidate_dir, scope) pairs."""
    found: list[tuple[Path, str]] = []
    agents = pod_root / "agents"
    if agents.is_dir():
        for worker in sorted(p for p in agents.iterdir() if p.is_dir()):
            cdir = worker / "candidates"
            if cdir.is_dir():
                for cand in sorted(p for p in cdir.iterdir() if p.is_dir()):
                    found.append((cand, "agent"))
    pod_candidates = pod_root / "candidates"
    if pod_candidates.is_dir():
        for cand in sorted(p for p in pod_candidates.iterdir() if p.is_dir()):
            found.append((cand, "pod"))
    found.sort(key=lambda item: item[0].relative_to(pod_root).as_posix())
    return found


def run_audit(pod_root: Path, timeout: float = 60.0) -> dict:
    pod_root = pod_root.resolve()
    discovered = discover_candidate_dirs(pod_root)
    candidates = [audit_candidate_dir(cand, pod_root, scope, timeout) for cand, scope in discovered]
    passed = [c for c in candidates if c["audit_passed"]]
    failed = [c for c in candidates if not c["audit_passed"]]
    gate_equiv_passed = [c for c in candidates if c["gate_equivalent_passed"]]
    unique_ids = sorted({c["candidate_id"] for c in candidates if c["candidate_id"] is not None})
    unique_passed = sorted({c["candidate_id"] for c in passed if c["candidate_id"] is not None})
    unique_failed = sorted({c["candidate_id"] for c in failed if c["candidate_id"] is not None})
    # Explicit agent-scope vs pod-mirror comparison (a stale mirror can fail
    # while the primary agent-scope candidate passes).
    by_id: dict[str, list[dict]] = {}
    for c in candidates:
        if c["candidate_id"] is not None:
            by_id.setdefault(c["candidate_id"], []).append(c)
    scope_mismatches = []
    for cid in sorted(by_id):
        recs = by_id[cid]
        statuses = {r["audit_passed"] for r in recs}
        if len(statuses) > 1:
            scope_mismatches.append(
                {
                    "candidate_id": cid,
                    "records": [
                        {
                            "scope": r["scope"],
                            "candidate_dir": r["candidate_dir"],
                            "audit_passed": r["audit_passed"],
                            "gate_equivalent_passed": r["gate_equivalent_passed"],
                            "failed_checks": r["failed_checks"],
                        }
                        for r in recs
                    ],
                }
            )
    result = {
        "audit_version": AUDIT_VERSION,
        "reference_gate_version": GATE_VERSION,
        "reference_inequalities": {
            "species2_keys": list(SPECIES2_KEYS),
            "gate0_known_lower_bounds": (
                "C5_sq>=5, C7>=3.258840066218353 (certified Lean), C7_sq>=10, C7_x_Cbar7>=7, "
                "P3>=2, C4>=2, P6>=3, C9>=4, Pet>=4 (all -1e-14, gate v7)"
            ),
            "gate0_monotonicity": "Cbar7<=C5, C5<=C7, P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7 (+1e-12; gate v7)",
            "Kbar_m": ">= m - 1e-12 for m=2,3,4",
            "C5_sq": "<= C5*C5 + 1e-12",
            "C7_sq": "<= C7*C7 + 1e-12",
            "C7_x_Cbar7": "<= C7*Cbar7 + 1e-12",
            "C5": ">= sqrt(5) - 1e-12",
            "C7": "< vartheta(C7) - 1e-9*max(1,|vartheta|) (relative strict margin, v6)",
            "Cbar7": "> 7/vartheta(C7) + 1e-9*max(1,|7/vartheta|) (relative strict margin, v6)",
            "complement_duality": "C7*Cbar7 >= 7 - 1e-9",
        },
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
            "theta_C7_certified_lower": THETA_C7_CERTIFIED_LOWER,
            "theta_C7_d700_checkpoint_advisory": THETA_C7_D700_CHECKPOINT,
            "strict_margin_shared_gate": STRICT_MARGIN,
            "lower_bound_eps_shared_gate": LOWER_BOUND_EPS,
            "alpha_exact": ALPHA_EXACT,
        },
        "rounding_policy": {
            "shared_gate_strict_margin": STRICT_MARGIN,
            "audit_safe_margin_threshold": SAFE_MARGIN,
            "applies_to": ["gate3.C7_below_vartheta", "gate3.Cbar7_above_vartheta"],
            "rule": (
                "Shared gate v6 requires a relative strict margin > 1e-9; the lead further requires a safe margin "
                "> 1e-6. A candidate whose C7 is within 1e-6 of vartheta(C7) is a rounding false positive "
                "and is reported as a KILL with its exact margin."
            ),
            "lead_flagged_rounding_kills": sorted(LEAD_FLAGGED_ROUNDING_KILLS),
        },
        "scan": {
            "patterns": ["agents/*/candidates/*", "candidates/*"],
            "candidate_dirs_found": len(candidates),
            "candidates_with_manifest": sum(1 for c in candidates if c["manifest_present"]),
            "candidates_without_manifest": sum(1 for c in candidates if not c["manifest_present"]),
            "incomplete_dirs_without_manifest": [
                c["candidate_dir"] for c in candidates if not c["manifest_present"]
            ],
            "incomplete_dirs_note": (
                "Directories without manifest.json are treated as incomplete work-in-progress, not as submitted "
                "candidates; they are not entered into the kill ledger but remain listed here."
            ),
            "audit_passed_count": len(passed),
            "audit_failed_count": len(failed),
            "gate_equivalent_passed_count": len(gate_equiv_passed),
            "unique_candidate_ids_found": unique_ids,
            "unique_candidate_id_count": len(unique_ids),
            "unique_audit_passed_count": len(unique_passed),
            "unique_audit_failed_count": len(unique_failed),
            "unique_audit_passed_ids": unique_passed,
            "unique_audit_failed_ids": unique_failed,
            "scope_mismatch_ids": [m["candidate_id"] for m in scope_mismatches],
            "scope_mismatches": scope_mismatches,
            "note": (
                "agents/*/candidates/* is the primary audit scope; pod-level candidates/* entries are lead "
                "mirrors, so the same candidate_id can appear twice (once per scope)."
            ),
            "rescan_on_every_invocation": True,
        },
        "passed_candidate_ids": [c["candidate_id"] for c in passed],
        "failed_candidate_ids": [c["candidate_id"] for c in failed],
        "candidates": candidates,
    }
    return result


def main(argv: list[str] | None = None) -> int:
    default_pod_root = Path(__file__).resolve().parent.parent.parent
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--pod-root",
        default=str(default_pod_root),
        help="Pod 2 root (contains agents/ and candidates/); default derived from this script location",
    )
    parser.add_argument("--timeout", type=float, default=60.0, help="per-evaluator timeout seconds (default 60)")
    parser.add_argument("--json-out", help="optional path to write the audit JSON")
    args = parser.parse_args(argv)
    pod_root = Path(args.pod_root).resolve()
    if not pod_root.is_dir():
        print(json.dumps({"error": f"pod root not found: {pod_root}"}), file=sys.stderr)
        return 3
    result = run_audit(pod_root, args.timeout)
    text = json.dumps(result, indent=2, sort_keys=True)
    if args.json_out:
        out_path = Path(args.json_out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0 if result["scan"]["audit_failed_count"] == 0 else 2


if __name__ == "__main__":
    raise SystemExit(main())
