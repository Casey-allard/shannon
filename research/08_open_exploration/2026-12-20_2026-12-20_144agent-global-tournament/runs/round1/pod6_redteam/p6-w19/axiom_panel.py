#!/usr/bin/env python3
"""Species-2 functional definition / axiom consistency audit panel.

Independent red-team panel for the 144-agent Theta(C7) tournament (worker p6-w19).
It does NOT import or execute candidate evaluators.  Given a species-2 values
table (nine numbers) and optionally the candidate's manifest claim/definitions
text, it checks the shared Species-2 gate inequalities plus every consistency
relation we can derive, and labels each relation by its logical status:

  GATE
      Literally checked by checks/verify_candidate.py (frozen 2026-12-20-v1).
      Failure = gate failure.

  PROVED_NECESSARY
      Necessary for any *valid* submultiplicative upper bound on Theta(G) that
      also respects the certified lower bounds (phi(G) >= Theta(G) >= alpha(G)).
      These are NOT all checked by the automated nine-number gate.  Failure
      means the table cannot be the values of a genuine bound on Theta.

  VRANA_CONDITIONAL
      Exact consequences of the full Vrana axioms (S1-S4) / convex-corner
      family, but not of the nine-number gate alone: exact normalization
      phi(Kbar_m) = m, exact strong-product multiplicativity
      phi(G boxtimes H) = phi(G) phi(H), and phi(Cbar7) <= 7/3.  These rely on
      the Vrana axioms/theorems being valid (audited at sync).

  MAP_STATED_NEEDS_VRANA_AUDIT
      The ordering/squeeze stated in MASTER_OBSTRUCTION_MAP_2026-12-20.md
      section 4 lines 80-83:
          Cbar7 <= C5 <= C7   (exact co-homomorphisms)
          7/phi(C7) <= phi(Cbar7) <= phi(C5) <= 2.5.
      We quote these as MAP-STATED; we do not re-prove the map's exp90/Vrana
      application.  The lower bound phi(Cbar7) >= 7/phi(C7) is equivalent to
      the gate's complement-duality check.

  HEURISTIC
      Non-binding sanity / slack / manifest-text lint.  Never a gate failure.

Tier vocabulary is also exported as module constants.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

# ---------------------------------------------------------------------------
# Constants.  Gate constants reproduce checks/verify_candidate.py expressions
# bit-for-bit (evaluated at runtime, not copied from printed literals).
# ---------------------------------------------------------------------------
REQUIRED_KEYS: tuple[str, ...] = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)

SQRT5: float = math.sqrt(5.0)
VARTHETA_C7: float = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7: float = 7.0 / VARTHETA_C7  # = 1 + sec(pi/7)

# Map header / master obstruction map line 4 (certified ground truth corridor).
LEAN_C7_LOWER: float = 3.258840066218353
AUDITED_D700_C7_LOWER: float = 3.2588407547461085

# Exact/reference spectral-point values used as upper/lower anchors.
CHI_F_C5: float = 2.5          # fractional clique cover C5 = 5/2
CHI_F_CBAR7: float = 7.0 / 3.0  # fractional clique cover Cbar7 = 7/3
ALPHA_C5_SQ: float = 5.0       # alpha(C5 boxtimes C5) = 5
ALPHA_C7_SQ: float = 10.0      # alpha(C7 boxtimes C7) = 10
ALPHA_C7_X_CBAR7: float = 7.0  # diagonal independent set size 7

# Tolerances.  Gate tolerances mirror checks/verify_candidate.py exactly.
GATE_TOL: float = 1e-12
GATE_PRODUCT_TOL: float = 1e-9
DIAG_EPS: float = 1e-9
REL_EPS: float = 1e-9

TIER_GATE = "GATE"
TIER_PROVED = "PROVED_NECESSARY"
TIER_VRANA = "VRANA_CONDITIONAL"
TIER_MAP = "MAP_STATED_NEEDS_VRANA_AUDIT"
TIER_HEURISTIC = "HEURISTIC"
TIER_ORDER = (TIER_GATE, TIER_PROVED, TIER_VRANA, TIER_MAP, TIER_HEURISTIC)
HARD_TIERS = (TIER_GATE, TIER_PROVED, TIER_VRANA, TIER_MAP)

MAP_LINE_80 = (
    'map section 4 line 80: "From Vrana (2019, Theorem 1.2) applied to '
    '{C_5, C_7, Cbar_7, ...} with all exact co-homomorphisms '
    '(Cbar_7 <= C_5 <= C_7, etc.) and strong-product bounds"'
)
MAP_LINE_83 = (
    'map section 4 lines 82-83: "Any phi in X(G, <=) with phi(C_7) < vartheta(C_7) '
    'must satisfy 7/phi(C_7) <= phi(Cbar_7) <= phi(C_5) <= 2.5."'
)

GATE_SOURCE = (
    "COMMON_BRIEF.md A.2 Species 2; MASTER_OBSTRUCTION_MAP section 1; "
    "checks/verify_candidate.py lines 187-272"
)


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def _finite_number(x: Any) -> bool:
    return (
        isinstance(x, (int, float))
        and not isinstance(x, bool)
        and math.isfinite(float(x))
    )


def _mk(
    check_id: str,
    tier: str,
    passed: bool | None,
    observed: Any,
    relation: str,
    basis: str,
    source: str,
    note: str = "",
) -> dict[str, Any]:
    """Create a check record.  passed None means NOT_APPLICABLE."""
    if passed is None:
        status = "NOT_APPLICABLE"
        ok: bool | None = None
    else:
        status = "PASS" if passed else "VIOLATION"
        ok = bool(passed)
    return {
        "id": check_id,
        "tier": tier,
        "binding": tier in HARD_TIERS,
        "status": status,
        "ok": ok,
        "observed": observed,
        "relation": relation,
        "basis": basis,
        "source": source,
        "note": note,
    }


def _info(
    check_id: str,
    status: str,
    observed: Any,
    relation: str,
    basis: str,
    source: str,
    note: str = "",
) -> dict[str, Any]:
    return {
        "id": check_id,
        "tier": TIER_HEURISTIC,
        "binding": False,
        "status": status,  # INFO or WARN
        "ok": True,
        "observed": observed,
        "relation": relation,
        "basis": basis,
        "source": source,
        "note": note,
    }


def numeric_values(raw_values: Any) -> dict[str, float] | None:
    """Return the nine values as floats iff all are present and finite."""
    if not isinstance(raw_values, dict):
        return None
    if not all(k in raw_values and _finite_number(raw_values[k]) for k in REQUIRED_KEYS):
        return None
    return {k: float(raw_values[k]) for k in REQUIRED_KEYS}


def unwrap_output(obj: Any) -> Any:
    """Accept a raw values dict or an output.json-like object with 'values'."""
    if isinstance(obj, dict) and isinstance(obj.get("values"), dict):
        if not all(k in obj for k in REQUIRED_KEYS):
            return obj["values"]
    return obj


def constants_bundle() -> dict[str, Any]:
    return {
        "SQRT5": SQRT5,
        "VARTHETA_C7_formula_evaluated_here": VARTHETA_C7,
        "VARTHETA_C7_map_printed_literal": 3.3176672073940954,
        "VARTHETA_CBAR7_7_over_vartheta_evaluated_here": VARTHETA_CBAR7,
        "VARTHETA_CBAR7_map_printed_literal": 2.109916264174742,
        "LEAN_C7_LOWER": LEAN_C7_LOWER,
        "AUDITED_D700_C7_LOWER": AUDITED_D700_C7_LOWER,
        "CHI_F_C5_5_over_2": CHI_F_C5,
        "CHI_F_CBAR7_7_over_3": CHI_F_CBAR7,
        "ALPHA_C5_SQ": ALPHA_C5_SQ,
        "ALPHA_C7_SQ": ALPHA_C7_SQ,
        "ALPHA_C7_X_CBAR7": ALPHA_C7_X_CBAR7,
        "gate_tolerance": GATE_TOL,
        "gate_product_tolerance": GATE_PRODUCT_TOL,
        "diagnostic_tolerance": DIAG_EPS,
        "relative_equality_tolerance": REL_EPS,
        "note": (
            "checks/verify_candidate.py evaluates vartheta(C7) from the same "
            "runtime formula (7*cos(pi/7)/(1+cos(pi/7))); on this platform it "
            "prints 3.317667207394096, ~2e-16 above the map's printed "
            "3.3176672073940954.  Gate checks here use the runtime formula."
        ),
    }


# ---------------------------------------------------------------------------
# Tier 1: independent replica of the shared Species-2 gate
# ---------------------------------------------------------------------------
def gate_checks(raw_values: Any) -> list[dict[str, Any]]:
    """Replicate checks/verify_candidate.py _checks_species2 numeric checks.

    Check IDs match the shared verifier's IDs so failed_checks can be compared
    as sets.  Written from the COMMON_BRIEF/map spec, not by importing the
    shared verifier.
    """
    checks: list[dict[str, Any]] = []
    if not isinstance(raw_values, dict):
        checks.append(
            _mk(
                "output.values",
                TIER_GATE,
                False,
                type(raw_values).__name__,
                "values is an object mapping graph keys to values",
                "shared verifier requires output.values to be a JSON object",
                GATE_SOURCE,
            )
        )
        return checks

    missing = [k for k in REQUIRED_KEYS if k not in raw_values]
    present_all = len(missing) == 0
    checks.append(
        _mk(
            "output.values_present",
            TIER_GATE,
            present_all,
            {"missing": missing},
            "all required species2 graph keys present",
            "required keys: " + ", ".join(REQUIRED_KEYS),
            GATE_SOURCE,
        )
    )
    complete_finite = all(
        k in raw_values and _finite_number(raw_values[k]) for k in REQUIRED_KEYS
    )
    if not complete_finite:
        bad = sorted(
            k
            for k in REQUIRED_KEYS
            if k not in raw_values or not _finite_number(raw_values[k])
        )
        checks.append(
            _mk(
                "output.values_finite",
                TIER_GATE,
                False,
                {"missing_or_nonfinite": bad},
                "all required species2 values finite numbers",
                "shared verifier returns early on missing/non-finite values",
                GATE_SOURCE,
            )
        )
        return checks
    checks.append(
        _mk(
            "output.values_finite",
            TIER_GATE,
            True,
            "all finite",
            "all required species2 values finite numbers",
            "shared verifier: _finite_number for all nine keys",
            GATE_SOURCE,
        )
    )

    v = {k: float(raw_values[k]) for k in REQUIRED_KEYS}

    for m in (2, 3, 4):
        key = f"Kbar_{m}"
        checks.append(
            _mk(
                f"gate1.validity.{key}",
                TIER_GATE,
                v[key] >= m - GATE_TOL,
                {"value": v[key], "margin": v[key] - m},
                f"phi({key}) >= {m}",
                "Gate 1 validity: empty graph Kbar_m contains independent set of size m",
                GATE_SOURCE,
            )
        )

    products = (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    )
    for lhs_key, a_key, b_key in products:
        rhs = v[a_key] * v[b_key]
        checks.append(
            _mk(
                f"gate1.submultiplicative.{lhs_key}",
                TIER_GATE,
                v[lhs_key] <= rhs + GATE_TOL,
                {"lhs": v[lhs_key], "rhs": rhs, "excess": v[lhs_key] - rhs},
                f"phi({lhs_key}) <= phi({a_key}) * phi({b_key})",
                "Gate 1: strong-product submultiplicativity",
                GATE_SOURCE,
            )
        )

    checks.append(
        _mk(
            "gate2.C5",
            TIER_GATE,
            v["C5"] >= SQRT5 - GATE_TOL,
            {"value": v["C5"], "sqrt5": SQRT5, "margin": v["C5"] - SQRT5},
            f"phi(C5) >= sqrt(5) = {SQRT5:.16f}",
            "Gate 2: C5 calibration (C5 is self-complementary; Theta(C5)=sqrt(5))",
            GATE_SOURCE,
        )
    )
    checks.append(
        _mk(
            "gate3.C7_below_vartheta",
            TIER_GATE,
            v["C7"] < VARTHETA_C7,
            {
                "value": v["C7"],
                "vartheta": VARTHETA_C7,
                "margin": VARTHETA_C7 - v["C7"],
            },
            f"phi(C7) < vartheta(C7) = {VARTHETA_C7:.16f}",
            "Gate 3: strict upper separation",
            GATE_SOURCE,
        )
    )
    checks.append(
        _mk(
            "gate3.Cbar7_above_vartheta",
            TIER_GATE,
            v["Cbar7"] > VARTHETA_CBAR7,
            {
                "value": v["Cbar7"],
                "threshold": VARTHETA_CBAR7,
                "margin": v["Cbar7"] - VARTHETA_CBAR7,
            },
            f"phi(Cbar7) > 1 + sec(pi/7) = {VARTHETA_CBAR7:.16f}",
            "Gate 3: complement forced above vartheta(Cbar7) when phi(C7)<vartheta(C7)",
            GATE_SOURCE,
        )
    )
    prod = v["C7"] * v["Cbar7"]
    checks.append(
        _mk(
            "complement_duality.C7_Cbar7",
            TIER_GATE,
            prod >= 7.0 - GATE_PRODUCT_TOL,
            {"product": prod, "deficit": 7.0 - prod, "excess": prod - 7.0},
            "phi(C7) * phi(Cbar7) >= 7",
            "Gate: complement duality (Vrana Prop. 4.2 at uniform u7; diagonal "
            "independent set in C7 boxtimes Cbar7 has size 7)",
            GATE_SOURCE,
        )
    )
    return checks


def gate_passed_from_checks(checks: list[dict[str, Any]]) -> bool:
    return not any(c["status"] == "VIOLATION" for c in checks)


# ---------------------------------------------------------------------------
# Tier 2: PROVED-NECESSARY relations (validity + submultiplicativity + exact
# small-graph independence numbers).  Not all checked by the shared gate.
# ---------------------------------------------------------------------------
def proved_necessary_checks(v: dict[str, float]) -> list[dict[str, Any]]:
    checks: list[dict[str, Any]] = []

    checks.append(
        _mk(
            "proved.validity.C7_ge_Lean_lower",
            TIER_PROVED,
            v["C7"] >= LEAN_C7_LOWER - DIAG_EPS,
            {
                "C7": v["C7"],
                "lower": LEAN_C7_LOWER,
                "margin": v["C7"] - LEAN_C7_LOWER,
            },
            f"phi(C7) >= {LEAN_C7_LOWER} (certified Lean lower bound on Theta(C7))",
            "Any upper bound phi on Theta satisfies phi(G) >= Theta(G); the "
            "pure-kernel Lean 4 sandwich (map header line 4) certifies "
            "Theta(C7) >= 3.258840066218353.  Not checked by the nine-number gate.",
            "map header line 4; COMMON_BRIEF/map certified ground truth",
        )
    )
    checks.append(
        _mk(
            "proved.validity.C7_ge_audited_d700_lower",
            TIER_PROVED,
            v["C7"] >= AUDITED_D700_C7_LOWER - DIAG_EPS,
            {
                "C7": v["C7"],
                "lower": AUDITED_D700_C7_LOWER,
                "margin": v["C7"] - AUDITED_D700_C7_LOWER,
            },
            f"phi(C7) >= {AUDITED_D700_C7_LOWER} (audited d=700 lower checkpoint)",
            "Any valid upper bound must dominate Theta(C7).  Map header line 4 "
            "records the independently audited d=700 code lower checkpoint "
            "3.2588407547461085 (500,650,591 pairs, 0 conflicts), slightly "
            "stronger than the Lean-certified constant.  Not checked by gate.",
            "map header line 4 (audited d=700 checkpoint); COMMON_BRIEF ground truth",
            note="Stricter than the Lean constant; if only Lean certification is "
            "accepted, use the preceding check as the hard lower bound.",
        )
    )
    checks.append(
        _mk(
            "proved.validity.C5_sq_ge_alpha_5",
            TIER_PROVED,
            v["C5_sq"] >= ALPHA_C5_SQ - DIAG_EPS,
            {"C5_sq": v["C5_sq"], "lower": ALPHA_C5_SQ, "margin": v["C5_sq"] - ALPHA_C5_SQ},
            "phi(C5_sq) >= alpha(C5 boxtimes C5) = 5",
            "Validity gives phi(G) >= Theta(G) >= alpha(G).  alpha(C5^boxtimes2)=5 "
            "(Shannon 1956).  Submultiplicativity gives only an upper bound "
            "phi(C5_sq) <= phi(C5)^2, not a lower bound; this lower bound is "
            "from validity and is NOT checked by the shared gate.",
            "Shannon 1956; map section 2 Bucket 7 (C5^2 <= 5.000); validity axiom",
        )
    )
    checks.append(
        _mk(
            "proved.validity.C7_sq_ge_alpha_10",
            TIER_PROVED,
            v["C7_sq"] >= ALPHA_C7_SQ - DIAG_EPS,
            {"C7_sq": v["C7_sq"], "lower": ALPHA_C7_SQ, "margin": v["C7_sq"] - ALPHA_C7_SQ},
            "phi(C7_sq) >= alpha(C7 boxtimes C7) = 10",
            "Validity gives phi(G) >= Theta(G) >= alpha(G).  alpha(C7^boxtimes2)=10 "
            "is proved in map section 2 Bucket 19 (2^d-cube hole count: |U|>=9 "
            "for C7^2).  Not checked by the shared gate.",
            "map section 2 Bucket 19 line 38 (alpha(C7^boxtimes2)=10)",
        )
    )
    checks.append(
        _mk(
            "proved.validity.C7_x_Cbar7_ge_diag_7",
            TIER_PROVED,
            v["C7_x_Cbar7"] >= ALPHA_C7_X_CBAR7 - DIAG_EPS,
            {
                "C7_x_Cbar7": v["C7_x_Cbar7"],
                "lower": ALPHA_C7_X_CBAR7,
                "margin": v["C7_x_Cbar7"] - ALPHA_C7_X_CBAR7,
            },
            "phi(C7_x_Cbar7) >= alpha(C7 boxtimes Cbar7) >= 7",
            "Diagonal D={(i,i): i in V(C7)} is independent in C7 boxtimes Cbar7: "
            "two distinct diagonal vertices would need to be adjacent in BOTH C7 "
            "and Cbar7, impossible.  So alpha >= 7 and validity gives phi >= 7.  "
            "This is also the n=1 complement-independent-set fact behind the "
            "gate's product >= 7 check, but applied to the tabulated product value.",
            "derived in this panel from strong-product definition; Vrana validity phi >= alpha",
        )
    )

    # Conditional tightening: if phi(C5) hits the theta calibration sqrt5,
    # then 5 <= phi(C5_sq) <= phi(C5)^2 = 5 forces equality.
    near_sqrt5 = abs(v["C5"] - SQRT5) <= REL_EPS * max(1.0, SQRT5)
    if near_sqrt5:
        c5sq = v["C5"] * v["C5"]
        checks.append(
            _mk(
                "proved.tight.C5_sq_equals_5_if_C5_equals_sqrt5",
                TIER_PROVED,
                abs(v["C5_sq"] - 5.0) <= DIAG_EPS * max(1.0, abs(v["C5_sq"])),
                {
                    "triggered": True,
                    "C5": v["C5"],
                    "C5_sq": v["C5_sq"],
                    "required_value": 5.0,
                    "C5_squared": c5sq,
                },
                "if phi(C5) = sqrt(5) then phi(C5_sq) = 5",
                "5 <= phi(C5_sq) <= phi(C5)^2 = 5 from validity (alpha=5) and "
                "submultiplicativity; both inequalities pin equality.",
                "validity (alpha(C5^2)=5) + gate submultiplicativity",
            )
        )
    else:
        checks.append(
            _mk(
                "proved.tight.C5_sq_equals_5_if_C5_equals_sqrt5",
                TIER_PROVED,
                None,
                {
                    "triggered": False,
                    "C5": v["C5"],
                    "distance_from_sqrt5": abs(v["C5"] - SQRT5),
                },
                "if phi(C5) = sqrt(5) then phi(C5_sq) = 5",
                "Conditional consequence; not triggered because phi(C5) is not "
                "within relative 1e-9 of sqrt(5).",
                "validity (alpha(C5^2)=5) + gate submultiplicativity",
            )
        )

    return checks


# ---------------------------------------------------------------------------
# Tier 3: VRANA-CONDITIONAL consequences of the full Vrana axioms
# ---------------------------------------------------------------------------
def vrana_conditional_checks(v: dict[str, float]) -> list[dict[str, Any]]:
    checks: list[dict[str, Any]] = []

    for m in (2, 3, 4):
        key = f"Kbar_{m}"
        diff = v[key] - float(m)
        checks.append(
            _mk(
                f"vrana.normalization.{key}_equals_{m}",
                TIER_VRANA,
                abs(diff) <= DIAG_EPS * max(1.0, float(m)),
                {key: v[key], "target": float(m), "excess_over_m": diff},
                f"phi({key}) = {m}",
                "Vrana (S1) additivity under disjoint union and (S4) phi(K_1)=1: "
                "Kbar_m = m copies of K_1, so phi(Kbar_m)=m.  The automated gate "
                "only requires phi(Kbar_m) >= m, so larger values are gate-allowed "
                "but are not the exact normalization of a Vrana spectral point.",
                "Vrana axioms S1/S4; theory_audit.md line 68; map section 1 Gate 1",
                note="Gate-allowed slack if excess_over_m > 0.",
            )
        )

    products = (
        ("vrana.multiplicativity.C5_sq_equals_C5_squared", "C5_sq", "C5", "C5"),
        ("vrana.multiplicativity.C7_sq_equals_C7_squared", "C7_sq", "C7", "C7"),
        (
            "vrana.multiplicativity.C7_x_Cbar7_equals_C7_times_Cbar7",
            "C7_x_Cbar7",
            "C7",
            "Cbar7",
        ),
    )
    for check_id, lhs_key, a_key, b_key in products:
        rhs = v[a_key] * v[b_key]
        diff = v[lhs_key] - rhs
        tol = REL_EPS * max(1.0, abs(rhs))
        checks.append(
            _mk(
                check_id,
                TIER_VRANA,
                abs(diff) <= tol,
                {
                    "lhs": v[lhs_key],
                    "rhs": rhs,
                    "slack_rhs_minus_lhs": diff,
                    "relative_tolerance": tol,
                },
                f"phi({lhs_key}) = phi({a_key}) * phi({b_key})",
                "Vrana (S2) exact strong-product multiplicativity "
                "phi(G boxtimes H)=phi(G)phi(H).  The automated gate requires "
                "only submultiplicativity <=; strict slack is gate-allowed but "
                "is not exact multiplicativity.",
                "Vrana axiom S2; theory_audit.md line 39; literature.md section 1.1",
                note="Gate-allowed slack if slack_rhs_minus_lhs > tolerance.",
            )
        )

    checks.append(
        _mk(
            "vrana.max_point.Cbar7_le_chi_f_Cbar7",
            TIER_VRANA,
            v["Cbar7"] <= CHI_F_CBAR7 + DIAG_EPS,
            {
                "Cbar7": v["Cbar7"],
                "upper": CHI_F_CBAR7,
                "excess": v["Cbar7"] - CHI_F_CBAR7,
            },
            "phi(Cbar7) <= bar{chi}_f(Cbar7) = 7/3",
            "For every Vrana spectral point, the fractional clique cover "
            "bar{chi}_f is the maximum spectral point, and bar{chi}_f(Cbar7)=7/3 "
            "(fractional clique cover of Cbar7 by its triangles, which are the "
            "independent 3-sets of C7 since alpha(C7)=3; the LP gives 7/3).  "
            "This is stronger than the map's "
            "squeeze-only bound phi(Cbar7)<=phi(C5)<=2.5; it needs the same Vrana "
            "validity audit.",
            "theory_audit.md lines 69-71 and section 3.4 constraint 3; "
            "literature.md line 52 (bar{chi}_f is the maximum spectral point)",
        )
    )
    return checks


# ---------------------------------------------------------------------------
# Tier 4: MAP-STATED ordering / squeeze (quote map lines 80 & 83)
# ---------------------------------------------------------------------------
def map_stated_checks(v: dict[str, float]) -> list[dict[str, Any]]:
    checks: list[dict[str, Any]] = []

    checks.append(
        _mk(
            "map.cohom_order.Cbar7_le_C5",
            TIER_MAP,
            v["Cbar7"] <= v["C5"] + DIAG_EPS,
            {"Cbar7": v["Cbar7"], "C5": v["C5"], "excess": v["Cbar7"] - v["C5"]},
            "phi(Cbar7) <= phi(C5)  [co-homomorphism Cbar7 <= C5]",
            "Map section 4 states all exact co-homomorphisms Cbar7 <= C5 <= C7.  "
            "In Vrana's co-order Cbar7 <= C5 corresponds to a homomorphism "
            "C7 -> C5 (closed walk 0,1,0,1,2,3,4 of length 7 in C5), and "
            "C5 <= C7 to a homomorphism C5 -> Cbar7 (5-cycle 0,2,5,1,4 in Cbar7).  "
            "P4/S3 contravariance then gives phi(Cbar7)<=phi(C5)<=phi(C7).  "
            "Direction matters: an ordinary homomorphism C7 -> C5 exists but "
            "must NOT be used to infer phi(C7)<=phi(C5).  Needs Vrana validity audit.",
            MAP_LINE_80 + "; prior audit theory_audit.md lines 43-48",
        )
    )
    checks.append(
        _mk(
            "map.cohom_order.C5_le_C7",
            TIER_MAP,
            v["C5"] <= v["C7"] + DIAG_EPS,
            {"C5": v["C5"], "C7": v["C7"], "excess": v["C5"] - v["C7"]},
            "phi(C5) <= phi(C7)  [co-homomorphism C5 <= C7]",
            "Same exact co-homomorphism ordering quoted at map line 80; "
            "homomorphism C5 -> Cbar7 exists.  Needs Vrana validity audit.",
            MAP_LINE_80 + "; prior audit theory_audit.md lines 43-48",
        )
    )
    checks.append(
        _mk(
            "map.squeeze.C5_le_2p5",
            TIER_MAP,
            v["C5"] <= CHI_F_C5 + DIAG_EPS,
            {"C5": v["C5"], "upper": CHI_F_C5, "excess": v["C5"] - CHI_F_C5},
            "phi(C5) <= 2.5",
            "Quoted from map line 83 squeeze "
            "7/phi(C7) <= phi(Cbar7) <= phi(C5) <= 2.5.  NOT proved from "
            "alpha(C5)=2: alpha is a lower-bound anchor (phi >= Theta >= alpha=2), "
            "and phi(C5)<=alpha(C5)=2 would contradict Gate 2 phi(C5)>=sqrt5=2.236.  "
            "The actual upper anchor is bar{chi}_f(C5)=5/2 being the maximum "
            "spectral point (prior audit theory_audit.md lines 69-71, section 3.4 "
            "constraint 3).  Marked MAP-STATED: needs Vrana validity audit.",
            MAP_LINE_83 + "; prior audit theory_audit.md lines 69-71 and section 3.4",
        )
    )
    checks.append(
        _mk(
            "map.squeeze.Cbar7_ge_7_over_C7",
            TIER_MAP,
            v["Cbar7"] >= (7.0 / v["C7"] if v["C7"] != 0.0 else float("inf")) - DIAG_EPS,
            {
                "Cbar7": v["Cbar7"],
                "7_over_C7": (7.0 / v["C7"] if v["C7"] != 0.0 else None),
                "excess": (
                    v["Cbar7"] - 7.0 / v["C7"] if v["C7"] != 0.0 else None
                ),
            },
            "phi(Cbar7) >= 7 / phi(C7)",
            "Lower half of the map line 83 squeeze.  This is exactly the "
            "automated complement-duality check phi(C7)phi(Cbar7)>=7; listed here "
            "so the squeeze chain is complete.",
            MAP_LINE_83 + "; equivalent to gate complement_duality.C7_Cbar7",
        )
    )
    return checks


# ---------------------------------------------------------------------------
# Tier 5: HEURISTIC sanity / slack / manifest text lint
# ---------------------------------------------------------------------------
def heuristic_checks(v: dict[str, float]) -> list[dict[str, Any]]:
    checks: list[dict[str, Any]] = []

    slack = {
        "C5_sq": v["C5"] * v["C5"] - v["C5_sq"],
        "C7_sq": v["C7"] * v["C7"] - v["C7_sq"],
        "C7_x_Cbar7": v["C7"] * v["Cbar7"] - v["C7_x_Cbar7"],
    }
    checks.append(
        _info(
            "heuristic.product_slack",
            "INFO",
            slack,
            "slack = RHS_product - LHS value (>= -gate_tol for a gate-passing table)",
            "Non-binding diagnostic.  Zero slack is typical of exact multiplicative "
            "functionals (theta and Vrana S2); positive slack is gate-allowed.",
            "panel heuristic",
        )
    )
    kbar_slack = {
        f"Kbar_{m}": v[f"Kbar_{m}"] - float(m) for m in (2, 3, 4)
    }
    checks.append(
        _info(
            "heuristic.Kbar_slack",
            "INFO",
            kbar_slack,
            "Kbar_m - m (>= -gate_tol for a gate-passing table)",
            "Non-binding diagnostic.  Genuine Vrana spectral points have "
            "Kbar_m = m exactly; larger values are gate-allowed slack.",
            "panel heuristic",
        )
    )
    checks.append(
        _info(
            "heuristic.C5_calibration",
            "INFO",
            {
                "C5": v["C5"],
                "sqrt5": SQRT5,
                "distance_from_sqrt5": v["C5"] - SQRT5,
                "allowed_interval_under_map_squeeze": [SQRT5, CHI_F_C5],
            },
            "sqrt(5) <= phi(C5) <= 2.5",
            "Non-binding.  theta(C5)=sqrt5 is the tight calibration; values above "
            "sqrt5 are allowed up to the Vrana squeeze 2.5.",
            "panel heuristic",
        )
    )
    checks.append(
        _info(
            "heuristic.complement_product",
            "INFO",
            {
                "product": v["C7"] * v["Cbar7"],
                "excess_over_7": v["C7"] * v["Cbar7"] - 7.0,
            },
            "phi(C7) phi(Cbar7) >= 7",
            "Non-binding.  theta saturates product=7 (self-dual at u7); the gate "
            "allows any product >=7 (e.g. bar{chi}_f gives (7/2)(7/3)=49/6>7).",
            "panel heuristic",
        )
    )
    return checks


def manifest_text_lint(manifest: Any) -> dict[str, Any]:
    """Heuristic lint of manifest claim/definitions text.  NOT a gate check.

    A nine-number table does not by itself specify a function on all graphs,
    let alone a Vrana corner family.  This lint only flags missing declarations
    so a sync auditor knows what to ask the candidate; it cannot prove semantics.
    """
    out: dict[str, Any] = {
        "tier": TIER_HEURISTIC,
        "binding": False,
        "available": isinstance(manifest, dict),
    }
    if not isinstance(manifest, dict):
        out["warnings"] = ["no manifest object supplied; claim/definitions text not audited"]
        out["note"] = "Heuristic text lint only; not a proof."
        return out

    claim = manifest.get("claim")
    definitions = manifest.get("definitions")
    claim_s = claim.strip() if isinstance(claim, str) else ""
    def_s = definitions.strip() if isinstance(definitions, str) else ""
    text = (claim_s + "\n" + def_s).lower()

    def has_any(words: tuple[str, ...]) -> bool:
        return any(w in text for w in words)

    flags = {
        "claim_present": len(claim_s) > 0,
        "definitions_present": len(def_s) > 0,
        "species_declared_species2": str(manifest.get("species", "")).strip().lower()
        in {"species2", "species_2", "2", "multiplicative_functional", "multiplicative"},
        "all_graphs": has_any(
            (
                "all finite simple graphs",
                "all graphs",
                "every graph",
                "arbitrary graph",
                "any graph",
                "isomorphism class",
                "for each graph",
                "on graphs",
            )
        ),
        "strong_product": has_any(
            (
                "strong product",
                "strong-product",
                "boxtimes",
                "⊠",
                "kronecker product",
                "kronecker",
                "tensor product",
            )
        ),
        "complement": has_any(("complement", "cbar7", "overline", "overbar", "\\bar")),
        "multiplicativity": has_any(
            (
                "multiplicative",
                "submultiplicative",
                "sub-multiplicative",
                "product law",
                "tensor law",
            )
        ),
        "normalization": has_any(
            ("normaliz", "k_1", "k1", "empty graph", "kbar_1", "phi(k_1)")
        ),
        "monotonicity_cohomorphism": has_any(
            (
                "cohomomorphism",
                "co-homomorphism",
                "cohomomorphisms",
                "co-homomorphisms",
                "monoton",
                "co-order",
                "homomorphism",
            )
        ),
        "additivity_disjoint_union": has_any(
            ("disjoint union", "additive", "sqcup", "direct sum", "disjoint unions")
        ),
        "computation_or_certificate": has_any(
            (
                "algorithm",
                "formula",
                "compute",
                "computed",
                "computation",
                "derivation",
                "derived",
                "exact",
                "certificate",
                "spectral",
                "corner",
                "entropy",
                "minimax",
                "optimization",
                "sdp",
                "linear program",
                "proof",
            )
        ),
    }
    out["claim_chars"] = len(claim_s)
    out["definitions_chars"] = len(def_s)
    out["flags"] = flags

    warnings: list[str] = []
    if not flags["all_graphs"]:
        warnings.append(
            "definitions/claim do not explicitly define the functional on all "
            "(finite simple) graphs; nine table entries alone do not define phi "
            "on other graphs or higher powers."
        )
    if not flags["strong_product"]:
        warnings.append(
            "definitions/claim do not mention the strong product / boxtimes; the "
            "product meanings of C5_sq, C7_sq, C7_x_Cbar7 are unverified."
        )
    if not flags["multiplicativity"]:
        warnings.append(
            "definitions/claim do not state multiplicativity/submultiplicativity "
            "or the strong-product law."
        )
    if not flags["complement"]:
        warnings.append(
            "definitions/claim do not mention complement / Cbar7."
        )
    if not flags["monotonicity_cohomorphism"]:
        warnings.append(
            "definitions/claim do not state co-homomorphism monotonicity "
            "(Vrana P4/S3); the co-order Cbar7 <= C5 <= C7 cannot be audited "
            "from the text."
        )
    if not flags["normalization"]:
        warnings.append(
            "definitions/claim do not state normalization phi(K_1)=1 or the "
            "Kbar_m values."
        )
    if not flags["additivity_disjoint_union"]:
        warnings.append(
            "definitions/claim do not state additivity on disjoint union (Vrana S1)."
        )
    if not flags["computation_or_certificate"]:
        warnings.append(
            "definitions/claim do not describe a computation, formula, or proof "
            "certificate for the nine values; they may be merely asserted."
        )
    if len(def_s) < 200:
        warnings.append(
            "definitions text is short (<200 chars); likely not a full definition "
            "of a functional."
        )
    out["warnings"] = warnings
    out["warning_count"] = len(warnings)
    out["note"] = (
        "HEURISTIC text lint only.  Keyword absence is a red flag for the sync "
        "auditor, not a mathematical refutation; the gate itself does not "
        "inspect claim/definitions semantics beyond length >= 20."
    )
    return out


# ---------------------------------------------------------------------------
# Window analysis for phi(C7) in [3.25884, vartheta(C7))
# ---------------------------------------------------------------------------
def window_bounds(c7: float) -> dict[str, Any]:
    """Bounds/EVIDENCE for a fixed C7 in the beating window."""
    c = float(c7)
    in_lean_window = LEAN_C7_LOWER <= c < VARTHETA_C7
    in_rounded_window = 3.25884 <= c < 3.31767
    cbar_lower = 7.0 / c if c != 0.0 else float("inf")
    cbar_hi_map = CHI_F_C5  # 2.5 from squeeze Cbar7<=C5<=2.5
    c5_lo_map = max(SQRT5, cbar_lower)
    return {
        "C7": c,
        "in_window_Lean_lower_le_C7_lt_vartheta": in_lean_window,
        "in_window_rounded_[3.25884,3.31767)": in_rounded_window,
        "complement_duality_lower_Cbar7": cbar_lower,
        "vartheta_Cbar7_threshold": VARTHETA_CBAR7,
        "map_line_83_chain": "7/phi(C7) <= phi(Cbar7) <= phi(C5) <= 2.5",
        "Cbar7_interval_under_map_squeeze": [cbar_lower, cbar_hi_map],
        "Cbar7_interval_with_Vrana_max_point_7_over_3": [
            cbar_lower,
            min(CHI_F_CBAR7, cbar_hi_map),
        ],
        "C5_interval_under_map_squeeze": [c5_lo_map, CHI_F_C5],
        "C5_must_also_satisfy_C5_ge_Cbar7": True,
        "C5_le_C7_automatic_in_window_under_C5_le_2p5": bool(
            CHI_F_C5 <= c
        ),
        "note": (
            "Gate enforces Cbar7 >= 7/C7 (complement duality) but NOT "
            "Cbar7 <= C5 <= 2.5 or Cbar7 <= 7/3.  At fixed C7, the tightest "
            "necessary chain on gate-passing tables satisfying map line 83 is "
            "7/C7 <= Cbar7 <= C5 <= 2.5 (C5>=sqrt5 from gate; C5>=Cbar7 order).  "
            "Adding Vrana's max-point bound gives Cbar7<=7/3."
        ),
    }


# ---------------------------------------------------------------------------
# Full audit
# ---------------------------------------------------------------------------
def _violations(checks: list[dict[str, Any]]) -> list[str]:
    return [c["id"] for c in checks if c["status"] == "VIOLATION"]


def _classify(
    gate_failed: list[str],
    proved_failed: list[str],
    vrana_failed: list[str],
    map_failed: list[str],
) -> str:
    if gate_failed:
        return "gate_fail"
    if proved_failed:
        return "gate_pass_but_not_a_valid_upper_bound_on_Theta"
    if map_failed:
        return "gate_pass_but_violates_map_stated_squeeze_or_ordering"
    if vrana_failed:
        return "gate_pass_but_violates_Vrana_conditional_axioms_or_max_point_bound"
    return "gate_pass_consistent_with_all_checked_relations"


def audit_values(
    raw_values: Any,
    manifest: Any | None = None,
    source: str | None = None,
) -> dict[str, Any]:
    """Audit one species-2 values table.  Returns a JSON-serialisable dict."""
    values_obj = unwrap_output(raw_values)
    gate = gate_checks(values_obj)
    v = numeric_values(values_obj)

    proved: list[dict[str, Any]] = []
    vrana: list[dict[str, Any]] = []
    mapc: list[dict[str, Any]] = []
    heur: list[dict[str, Any]] = []
    if v is not None:
        proved = proved_necessary_checks(v)
        vrana = vrana_conditional_checks(v)
        mapc = map_stated_checks(v)
        heur = heuristic_checks(v)

    all_checks = gate + proved + vrana + mapc + heur
    gate_failed = _violations(gate)
    proved_failed = _violations(proved)
    vrana_failed = _violations(vrana)
    map_failed = _violations(mapc)
    heur_warnings = [c["id"] for c in heur if c["status"] == "WARN"]

    lint = manifest_text_lint(manifest)
    manifest_warnings = lint.get("warning_count", 0) if lint.get("available") else 1

    classification = _classify(gate_failed, proved_failed, vrana_failed, map_failed)
    hard_violations = (
        [{"id": i, "tier": TIER_GATE} for i in gate_failed]
        + [{"id": i, "tier": TIER_PROVED} for i in proved_failed]
        + [{"id": i, "tier": TIER_MAP} for i in map_failed]
        + [{"id": i, "tier": TIER_VRANA} for i in vrana_failed]
    )

    result: dict[str, Any] = {
        "audit": "p6-w19 species-2 functional definition / axiom consistency panel",
        "source": source,
        "gate_passed": len(gate_failed) == 0,
        "gate_failed": gate_failed,
        "proved_necessary_failed": proved_failed,
        "vrana_conditional_failed": vrana_failed,
        "map_stated_failed": map_failed,
        "hard_violations": hard_violations,
        "heuristic_warnings": heur_warnings,
        "manifest_lint_warning_count": manifest_warnings,
        "classification": classification,
        "certification_limit": (
            "A PASS on every hard tier still does NOT certify a genuine Vrana "
            "spectral point or functional: the nine numbers do not define phi on "
            "all graphs or higher products.  Use vrana_axiom_checklist.md; all "
            "five Target-(b) axioms need all-graph/all-power proofs."
        ),
    }
    if v is not None:
        result["values_checked"] = v
        result["checked_relations"] = {
            "gate_check_count": len(gate),
            "proved_necessary_check_count": len(proved),
            "vrana_conditional_check_count": len(vrana),
            "map_stated_check_count": len(mapc),
            "heuristic_check_count": len(heur),
        }
        result["window"] = (
            window_bounds(v["C7"])
            if v["C7"] > 0.0
            else {"C7": v["C7"], "note": "non-positive C7: complement-duality lower ill-defined"}
        )
    result["checks"] = {
        "gate": gate,
        "proved_necessary": proved,
        "vrana_conditional": vrana,
        "map_stated": mapc,
        "heuristic": heur,
    }
    result["manifest_text_lint"] = lint
    return result


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _load_json(path: str | Path) -> Any:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Species-2 functional definition/axiom consistency audit panel. "
            "Prints a JSON report.  Does not execute candidate evaluators."
        )
    )
    parser.add_argument(
        "--values",
        help="JSON file with the nine values (or an output.json containing 'values')",
    )
    parser.add_argument(
        "--manifest",
        help="candidate manifest.json (claim/definitions text lint)",
    )
    parser.add_argument(
        "--output",
        help="candidate output.json containing species/values (alternative to --values)",
    )
    parser.add_argument(
        "--window-c7",
        type=float,
        action="append",
        default=None,
        help="report window bounds at this C7 (repeatable); may be used without values",
    )
    parser.add_argument(
        "--fail-on-hard-violation",
        action="store_true",
        help="exit 2 if any GATE/PROVED/Vrana/MAP-stated check is violated",
    )
    parser.add_argument(
        "--compact",
        action="store_true",
        help="single-line JSON output",
    )
    args = parser.parse_args(argv)

    manifest = _load_json(args.manifest) if args.manifest else None

    report: dict[str, Any] = {
        "panel": "p6-w19 species-2 functional definition / axiom consistency panel",
        "constants": constants_bundle(),
    }

    if args.values or args.output:
        if args.values:
            raw = _load_json(args.values)
            src = args.values
        else:
            raw = _load_json(args.output)
            src = args.output
        report["audit"] = audit_values(raw, manifest=manifest, source=src)
    elif manifest is not None and not args.window_c7:
        # Manifest-only: still provide the claim/definitions lint.
        report["manifest_text_lint"] = manifest_text_lint(manifest)
    elif args.window_c7 is None:
        parser.error("provide --values, --output, --manifest, or --window-c7")

    if args.window_c7 is not None:
        report["window_bounds"] = [window_bounds(c) for c in args.window_c7]

    text = json.dumps(report, indent=None if args.compact else 2, sort_keys=True)
    print(text)

    if args.fail_on_hard_violation:
        audit = report.get("audit")
        if isinstance(audit, dict) and audit.get("hard_violations"):
            return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
