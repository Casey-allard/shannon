#!/usr/bin/env python3
"""Named strict-margin gate test (root-requested after the p2_w12 finding).

The original v1 verifier's strict comparisons used raw float64:
    C7 < VARTHETA_C7  where VARTHETA_C7=7*cos(pi/7)/(1+cos(pi/7)) in float64
    Cbar7 > 7.0/VARTHETA_C7
so floating rounding equality (C7 equal to vartheta within ~1e-16, or Cbar7 only
nanobergs above threshold) was accepted.  This test defines a NAMED gate rule:
a strict-gate pass requires a scientifically meaningful positive margin beyond
floating error, recommended >= 1e-9 both absolute and relative, for both
strict inequalities.

Mid-flight note: the root patched checks/verify_candidate.py to GATE_VERSION
2026-12-20-v2 with an absolute STRICT_MARGIN=1e-9 on both strict inequalities
(sha 9fe528bf...; v1 was d5e87c70...), then to v3 (sha a179bd4c...) which adds
gate0 known-lower-bound checks C5_sq>=5, C7>=3.258840066218353, C7_sq>=10,
C7_x_Cbar7>=7, then to v4 (sha 18030cef...) requiring P3,C4,P6 keys with alpha anchors
P3>=2,C4>=2,P6>=3, then to v5 FINAL (sha cbd50cc9...) additionally requiring
C9,Pet with alpha>=4 (14 keys total), keeping the same absolute
STRICT_MARGIN=1e-9.  The synthetic tables carry the v5 14-key set.  This test records the current file's
sha256/version and reports both the current verifier verdict and the named
abs+rel margin verdict; it also probes the residual gap where an absolute
margin >=1e-9 but the relative margin <1e-9 (current v2 would accept).

It re-runs the frozen verifier as a black box on the same synthetic tables
and compares to the named margin rule.  No candidate evaluator is imported or
read; the root-reported p2_w12 table is reconstructed only from the numbers
in the root message (isolation respected until the hard-sync signal).
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
POD = HERE.parent
CAMPAIGN = POD.parents[2]
REPO = CAMPAIGN.parents[3]
VERIFIER = CAMPAIGN / "checks" / "verify_candidate.py"

getcontext().prec = 80
# 60-digit certified values from p6-w13 (recomputed there by Decimal Taylor series with bounds).
VART_DEC = Decimal("3.317667207394095392733208298072381371461931021996677379180551")
VCBAR_DEC = Decimal("2.109916264174742382844389742012820962134577724941820178752052")
REL_TOL = Decimal("1e-9")
ABS_TOL = Decimal("1e-9")

VARTHETA_C7_FLOAT = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VCBAR_FLOAT = 7.0 / VARTHETA_C7_FLOAT

ENV = dict(os.environ)
ENV["CUDA_VISIBLE_DEVICES"] = ""
ENV["PYTHONDONTWRITEBYTECODE"] = "1"


def strict_margin_verdict(values: dict) -> dict:
    """Named rule: both strict inequalities need abs>=1e-9 AND rel>=1e-9 margin."""
    c7 = Decimal.from_float(float(values["C7"]))
    cb = Decimal.from_float(float(values["Cbar7"]))
    m7 = VART_DEC - c7
    mc = cb - VCBAR_DEC
    r7 = m7 / VART_DEC
    rc = mc / VCBAR_DEC
    ok7 = (m7 >= ABS_TOL) and (r7 >= REL_TOL)
    okc = (mc >= ABS_TOL) and (rc >= REL_TOL)
    checks = {
        "named.strict_margin.C7": {
            "passed": bool(ok7),
            "abs_margin": float(m7),
            "rel_margin": float(r7),
            "required_abs": float(ABS_TOL),
            "required_rel": float(REL_TOL),
        },
        "named.strict_margin.Cbar7": {
            "passed": bool(okc),
            "abs_margin": float(mc),
            "rel_margin": float(rc),
            "required_abs": float(ABS_TOL),
            "required_rel": float(REL_TOL),
        },
    }
    return {
        "passed": bool(ok7 and okc),
        "checks": checks,
        "failed_checks": [k for k, v in checks.items() if not v["passed"]],
    }


def make_table(c7: float, cbar: float) -> dict:
    c5 = math.sqrt(5.0)
    return {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.0, "Pet": 4.0,
        "C5": c5, "C7": c7, "Cbar7": cbar,
        "C5_sq": c5 * c5, "C7_sq": c7 * c7, "C7_x_Cbar7": c7 * cbar,
    }


def evaluator_source(values: dict) -> str:
    payload = {"species": "species2", "values": values}
    return "import json\nPAYLOAD = " + repr(payload) + "\nprint(json.dumps(PAYLOAD))\n"


def run_frozen(root: Path, name: str, values: dict) -> dict:
    case = root / name
    case.mkdir(parents=True, exist_ok=True)
    (case / "evaluate.py").write_text(evaluator_source(values), encoding="utf-8")
    manifest = {
        "candidate_id": name,
        "species": "species2",
        "claim": "Synthetic strict-margin gate test table; not a mathematical candidate.",
        "definitions": "Synthetic species-2 values constructed only to probe strict-inequality margins at d=1.",
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam", "agent": "pod6-redteam"},
        "novelty": {
            "closest_buckets": [1],
            "why_not_any_closed_bucket": "Synthetic gate test only: this text exists to satisfy the length floor of the frozen manifest check.",
            "prior_art_queries": ["pod6 lead strict margin named gate test"],
        },
    }
    (case / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    gout = root / f"{name}.gate_result.json"
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(VERIFIER),
         "--manifest", str(case / "manifest.json"), "--json-out", str(gout)],
        cwd=str(CAMPAIGN), env=ENV, capture_output=True, text=True, timeout=120, check=False,
    )
    gate = json.loads(gout.read_text(encoding="utf-8")) if gout.is_file() else {}
    return {
        "verifier_exit_code": proc.returncode,
        "frozen_gate_passed": bool(gate.get("passed") is True),
        "frozen_failed_checks": gate.get("failed_checks"),
    }


def main() -> int:
    verifier_bytes = VERIFIER.read_bytes()
    verifier_sha = hashlib.sha256(verifier_bytes).hexdigest()
    verifier_text = verifier_bytes.decode("utf-8")
    mver = re.search(r'GATE_VERSION\s*=\s*"([^"]+)"', verifier_text)
    gate_version = mver.group(1) if mver else None
    mmar = re.search(r'STRICT_MARGIN\s*=\s*([0-9.eE+-]+)', verifier_text)
    strict_margin_text = mmar.group(1) if mmar else None
    # Identity check of the two 60-digit constants: 7/vartheta == 1+sec(pi/7).
    identity_gap = abs(Decimal(7) / VART_DEC - VCBAR_DEC)
    cases: list[tuple[str, float, float, str]] = []

    # Root-reported p2_w12 numbers, reconstructed without reading pod2 files:
    c7_root = 3.317667207394095
    cbar_root = VCBAR_FLOAT + 2.7e-9
    cases.append(("root_reported_p2_w12_case_C7_3.317667207394095_Cbar7_+2.7e-9",
                  c7_root, cbar_root,
                  "root message: C7 4.4e-16 below true vartheta (floating equality), Cbar7 +2.7e-9"))

    # Rounding-equality boundaries of the frozen float comparison.
    c7_nearest_down = 3.3176672073940954  # nearest binary64 to true vartheta, 1.83e-17 below it
    c7_nextafter_down = math.nextafter(VARTHETA_C7_FLOAT, -math.inf)
    cbar_nextafter_up = math.nextafter(VCBAR_FLOAT, math.inf)
    cases += [
        ("rounding_equality_C7_nearest_binary64_below_true",
         c7_nearest_down, 7.0 / c7_nearest_down,
         "nearest binary64 to vartheta is 1.83e-17 below true: frozen strict < passes, no meaningful margin"),
        ("rounding_equality_C7_nextafter_below_frozen_threshold",
         c7_nextafter_down, 7.0 / c7_nextafter_down,
         "largest float passing frozen C7<vartheta: margin 1.83e-17"),
        ("rounding_equality_Cbar7_nextafter_above_frozen_threshold",
         7.0 / cbar_nextafter_up, cbar_nextafter_up,
         "smallest float passing frozen Cbar7>7/vartheta: margin 6.03e-17"),
        ("equality_C7_at_frozen_threshold",
         VARTHETA_C7_FLOAT, 7.0 / VARTHETA_C7_FLOAT,
         "C7 equals the frozen float threshold: frozen strict < rejects; margin rule rejects"),
        ("equality_Cbar7_at_frozen_threshold",
         7.0 / VCBAR_FLOAT, VCBAR_FLOAT,
         "Cbar7 equals the frozen float threshold: frozen strict > rejects; margin rule rejects"),
        ("valid_with_margin_1e-8",
         c7_nearest_down - 1e-8, 7.0 / (c7_nearest_down - 1e-8),
         "both margins ~3e-9 relative: frozen passes and named margin rule passes"),
        ("too_small_margin_1e-10",
         c7_nearest_down - 1e-10, 7.0 / (c7_nearest_down - 1e-10),
         "abs margin 1e-10 <1e-9: patched v2 and named margin rule both reject"),
        ("abs_margin_2e-9_but_rel_margin_6e-10",
         c7_nearest_down - 2e-9, 7.0 / (c7_nearest_down - 2e-9),
         "abs margin 2e-9 >=1e-9 but relative margin 6.0e-10 <1e-9: v2 absolute-rule accepts, named abs+rel rule rejects"),
        ("valid_with_margin_1e-7",
         c7_nearest_down - 1e-7, 7.0 / (c7_nearest_down - 1e-7),
         "comfortable margins: both pass"),
        ("C7_above_vartheta_invalid",
         VARTHETA_C7_FLOAT + 1e-6, 7.0 / (VARTHETA_C7_FLOAT + 1e-6),
         "frozen and margin rule reject"),
        ("Cbar7_below_threshold_invalid",
         3.29, 2.10,
         "frozen and margin rule reject (Cbar7 below threshold)"),
    ]

    results = []
    with tempfile.TemporaryDirectory(prefix="pod6_strict_margin_") as td:
        root = Path(td)
        for name, c7, cb, note in cases:
            vals = make_table(c7, cb)
            fr = run_frozen(root, name, vals)
            mv = strict_margin_verdict(vals)
            c7_exact = Decimal.from_float(c7)
            cb_exact = Decimal.from_float(cb)
            prod = c7 * cb
            results.append({
                "case": name,
                "note": note,
                "values": {"C7": c7, "Cbar7": cb, "product": prod},
                "frozen_gate_passed": fr["frozen_gate_passed"],
                "frozen_failed_checks": fr["frozen_failed_checks"],
                "named_margin_gate_passed": mv["passed"],
                "named_failed_checks": mv["failed_checks"],
                "C7_true_abs_margin": float(VART_DEC - c7_exact),
                "C7_true_rel_margin": float((VART_DEC - c7_exact) / VART_DEC),
                "Cbar7_true_abs_margin": float(cb_exact - VCBAR_DEC),
                "Cbar7_true_rel_margin": float((cb_exact - VCBAR_DEC) / VCBAR_DEC),
            })

    # Named policy assertions (the test passes when the named rule behaves as intended).
    by = {r["case"]: r for r in results}
    assertions = {
        "identity_7_over_vartheta_eq_1_plus_sec_within_1e-55": bool(identity_gap < Decimal("1e-55")),
        "root_reported_case_rejected_by_verifier_and_named_rule": (
            by["root_reported_p2_w12_case_C7_3.317667207394095_Cbar7_+2.7e-9"]["frozen_gate_passed"] is False
            and by["root_reported_p2_w12_case_C7_3.317667207394095_Cbar7_+2.7e-9"]["named_margin_gate_passed"] is False
        ),
        "nearest_binary64_C7_rejected_by_both": (
            by["rounding_equality_C7_nearest_binary64_below_true"]["frozen_gate_passed"] is False
            and by["rounding_equality_C7_nearest_binary64_below_true"]["named_margin_gate_passed"] is False
        ),
        "C7_nextafter_down_rejected_by_both": (
            by["rounding_equality_C7_nextafter_below_frozen_threshold"]["frozen_gate_passed"] is False
            and by["rounding_equality_C7_nextafter_below_frozen_threshold"]["named_margin_gate_passed"] is False
        ),
        "Cbar7_nextafter_up_rejected_by_both": (
            by["rounding_equality_Cbar7_nextafter_above_frozen_threshold"]["frozen_gate_passed"] is False
            and by["rounding_equality_Cbar7_nextafter_above_frozen_threshold"]["named_margin_gate_passed"] is False
        ),
        "equality_at_frozen_thresholds_rejected_by_both": (
            by["equality_C7_at_frozen_threshold"]["frozen_gate_passed"] is False
            and by["equality_C7_at_frozen_threshold"]["named_margin_gate_passed"] is False
            and by["equality_Cbar7_at_frozen_threshold"]["frozen_gate_passed"] is False
            and by["equality_Cbar7_at_frozen_threshold"]["named_margin_gate_passed"] is False
        ),
        "valid_margin_1e-8_and_1e-7_accepted_by_both": (
            by["valid_with_margin_1e-8"]["frozen_gate_passed"] is True
            and by["valid_with_margin_1e-8"]["named_margin_gate_passed"] is True
            and by["valid_with_margin_1e-7"]["frozen_gate_passed"] is True
            and by["valid_with_margin_1e-7"]["named_margin_gate_passed"] is True
        ),
        "too_small_margin_1e-10_rejected_by_both": (
            by["too_small_margin_1e-10"]["frozen_gate_passed"] is False
            and by["too_small_margin_1e-10"]["named_margin_gate_passed"] is False
        ),
        "residual_relative_gap_abs_2e-9_rel_6e-10": (
            by["abs_margin_2e-9_but_rel_margin_6e-10"]["frozen_gate_passed"] is True
            and by["abs_margin_2e-9_but_rel_margin_6e-10"]["named_margin_gate_passed"] is False
        ),
        "invalid_above_and_below_rejected_by_both": (
            by["C7_above_vartheta_invalid"]["frozen_gate_passed"] is False
            and by["C7_above_vartheta_invalid"]["named_margin_gate_passed"] is False
            and by["Cbar7_below_threshold_invalid"]["frozen_gate_passed"] is False
            and by["Cbar7_below_threshold_invalid"]["named_margin_gate_passed"] is False
        ),
    }

    out = {
        "test": "named strict-margin gate test (root-requested after p2_w12 finding)",
        "verifier_file": str(VERIFIER.relative_to(REPO)),
        "verifier_sha256_current": verifier_sha,
        "verifier_sha256_v1_prepatch": "d5e87c70cacbdf693e937fb35678e67dfa4eaab7b8e5e4a93ccfbe953d280539",
        "verifier_sha256_v2": "9fe528bf202ba58158b5f914d065b560dbd6f5c22d287c575e637e276d1f3961",
        "verifier_sha256_v3": "a179bd4c02fb57930ba647a4b6cf6a4df850582306cbd3966ce4510acad86589",
        "verifier_sha256_v4": "18030cef1e1c5c53b0dd76c942454caad5a37f341281de13c3df25f638e78a8a",
        "verifier_changed_midflight": verifier_sha != "d5e87c70cacbdf693e937fb35678e67dfa4eaab7b8e5e4a93ccfbe953d280539",
        "gate_version_current": gate_version,
        "strict_margin_text_current": strict_margin_text,
        "rule": "strict-gate pass requires abs margin >= 1e-9 AND relative margin >= 1e-9 for both C7<vartheta(C7) and Cbar7>1+sec(pi/7); float rounding equality is rejected",
        "reference_constants_60_digits": {
            "vartheta_C7": str(VART_DEC),
            "vartheta_Cbar7_1_plus_sec": str(VCBAR_DEC),
            "identity_7_over_vartheta_minus_(1_plus_sec)": str(identity_gap),
        },
        "frozen_float_constants": {
            "VARTHETA_C7": VARTHETA_C7_FLOAT,
            "VARTHETA_C7_literal_16f": f"{VARTHETA_C7_FLOAT:.16f}",
            "VCBAR_VCBAR_FLOAT": VCBAR_FLOAT,
            "true_minus_frozen_vartheta": float(VART_DEC - Decimal.from_float(VARTHETA_C7_FLOAT)),
            "true_minus_frozen_vcbar": float(VCBAR_DEC - Decimal.from_float(VCBAR_FLOAT)),
        },
        "cases": results,
        "assertions": assertions,
        "assertions_total": len(assertions),
        "assertions_passed": sum(1 for v in assertions.values() if v),
        "all_passed": all(assertions.values()),
        "recommendation": {
            "not_applied": True,
            "patch": "PATCH STATE: the root already patched checks/verify_candidate.py to GATE_VERSION 2026-12-20-v5 FINAL (sha256 cbd50cc9...) with an ABSOLUTE STRICT_MARGIN=1e-9 on both strict inequalities, gate0 known-lower-bound checks, and required P3/C4/P6/C9/Pet alpha anchors. Residual recommendation: also enforce a RELATIVE margin >= 1e-9 (i.e. require both abs>=1e-9 and rel>=1e-9, equivalently abs >= max(1e-9, 1e-9*threshold)), because the case C7=vartheta_true-2e-9 (abs margin 2e-9, rel 6.0e-10<1e-9) is still accepted by v5 while carrying sub-1e-9 relative separation. Record abs and rel margins in check observed fields. Keep complement duality >= 7 - 1e-12 (equality is mathematically legitimate).",
            "audit_policy_before_patch": "At sync, any candidate whose shared strict-gate pass has C7 or Cbar7 margin below 1e-9 relative/absolute is labelled FLOATING_EQUALITY_NO_MARGIN and is NOT a survivor; a candidate whose own output says it fails a gate inequality is never a survivor even if the frozen verifier printed passed=true.",
        },
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0 if out["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
