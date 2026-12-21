#!/usr/bin/env python3
"""p6-w11 selftest driver: exact (3/7)^d baselines, Species-1 audit, shared gate.

Run from the repository root:

    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        python3 -B -W error \
        research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/\
runs/round1/pod6_redteam/p6-w11/script.py

Default stdout is one pure-JSON object (written verbatim to output.json).
Pass ``--text`` for a human-readable rendering instead.

What it does
------------
1. Asserts exact-rational and Decimal(prec=60) baselines b_d=(3/7)^d for d=1..7.
2. Asserts the binary64 comparison facts: the shared verifier's baseline
   ``(3.0/7.0)**d`` is strictly below the exact rational at every d=1..7 and sits
   0/-1/-2 ulps from the correctly rounded float.
3. Runs ``kill_local_decay.audit_species1`` on 25 JSON-representable boundary
   cases plus one exact-rational (Fraction) equality case and asserts the full
   expected flag matrix (LOCAL_DECAY_ONLY, NONPOSITIVE, SUB_BASELINE_AT_D4,
   scaled_local_decay, MISSING_D7, NONFINITE_D7, huge values, ...).
4. Runs the frozen shared verifier ``checks/verify_candidate.py`` as a black box
   (subprocess only; never imported) on synthetic Species-1 candidates for all
   25 JSON cases: equality with the baseline at d=5,6,7, d=4 equality,
   nextafter above/below, nearest binary64 baseline, d=7 missing, negative,
   huge, non-finite, scaled decay. Records agreement / disagreement.
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import kill_local_decay as kld  # noqa: E402

AGENT = "p6-w11"
POD = "pod6_redteam"
SUBTASK = "d=1..7 local-conditioning decay baseline kill script"

# ---------------------------------------------------------------------------
# Expected shared-verifier outcomes for every JSON probe case.
# ---------------------------------------------------------------------------
EXPECTED_VERIFIER_PASSED = {
    "all_verifier_baselines": False,
    "all_nearest_binary64_baselines": True,
    "all_nextafter_above_verifier_baseline": True,
    "all_nextafter_below_verifier_baseline": False,
    "all_nextafter_above_nearest_binary64": True,
    "all_nextafter_below_nearest_binary64": True,
    "d7_missing": False,
    "all_huge_1e300": True,
    "all_huge_max_float": True,
    "negative_d5": False,
    "all_negative": False,
    "zero_all": False,
    "scaled_local_decay_1p5": True,
    "scaled_local_decay_near_constant_within_1pct": True,
    "varying_ratios_beyond_1pct": True,
    "d4_equality_only": True,
    "d4_below_only": True,
    "required_equality_d5_only": False,
    "required_equality_d6_only": False,
    "required_equality_d7_only": False,
    "required_equality_d5_d6_d7": False,
    "minimal_sub_baseline_witness_d5_only": True,
    "minimal_nearest_float_witness_d5_only": True,
    "inf_d7": False,
    "positive_safe_pass": True,
}

# Cases where the exact-rational audit and the shared float verifier disagree on
# the formal d=5,6,7 gate.  In every one, the shared verifier PASSES a candidate
# whose required dimension values are strictly below the exact baseline.
EXPECTED_STRICT_DISAGREEMENTS = {
    "all_nearest_binary64_baselines": [5, 6, 7],
    "all_nextafter_above_verifier_baseline": [5, 6, 7],
    "all_nextafter_below_nearest_binary64": [5, 6, 7],
    "minimal_sub_baseline_witness_d5_only": [5],
    "minimal_nearest_float_witness_d5_only": [5],
}

# Expected global flags per JSON probe case (set comparison).
EXPECTED_GLOBAL_FLAGS = {
    "all_verifier_baselines": {
        "LOCAL_DECAY_ONLY",
        "SUB_BASELINE_AT_D4",
        "scaled_local_decay",
    },
    "all_nearest_binary64_baselines": {"LOCAL_DECAY_ONLY", "scaled_local_decay"},
    "all_nextafter_above_verifier_baseline": {"LOCAL_DECAY_ONLY", "scaled_local_decay"},
    "all_nextafter_below_verifier_baseline": {
        "LOCAL_DECAY_ONLY",
        "SUB_BASELINE_AT_D4",
        "scaled_local_decay",
    },
    "all_nextafter_above_nearest_binary64": {"scaled_local_decay"},
    "all_nextafter_below_nearest_binary64": {
        "LOCAL_DECAY_ONLY",
        "SUB_BASELINE_AT_D4",
        "scaled_local_decay",
    },
    "d7_missing": {"MISSING_D7"},
    "all_huge_1e300": set(),
    "all_huge_max_float": set(),
    "negative_d5": {"LOCAL_DECAY_ONLY", "NONPOSITIVE"},
    "all_negative": {
        "LOCAL_DECAY_ONLY",
        "NONPOSITIVE",
        "SUB_BASELINE_AT_D4",
    },
    "zero_all": {"LOCAL_DECAY_ONLY", "NONPOSITIVE", "SUB_BASELINE_AT_D4"},
    "scaled_local_decay_1p5": {"scaled_local_decay"},
    "scaled_local_decay_near_constant_within_1pct": {"scaled_local_decay"},
    "varying_ratios_beyond_1pct": set(),
    "d4_equality_only": {"SUB_BASELINE_AT_D4"},
    "d4_below_only": {"SUB_BASELINE_AT_D4"},
    "required_equality_d5_only": {"LOCAL_DECAY_ONLY"},
    "required_equality_d6_only": {"LOCAL_DECAY_ONLY"},
    "required_equality_d7_only": {"LOCAL_DECAY_ONLY"},
    "required_equality_d5_d6_d7": {"LOCAL_DECAY_ONLY", "scaled_local_decay"},
    "minimal_sub_baseline_witness_d5_only": {"LOCAL_DECAY_ONLY"},
    "minimal_nearest_float_witness_d5_only": {"LOCAL_DECAY_ONLY"},
    "inf_d7": {"NONFINITE_D7"},
    "positive_safe_pass": set(),
}


class Selftests:
    def __init__(self) -> None:
        self.items: list[dict[str, Any]] = []

    def check(self, condition: bool, cid: str, detail: str = "") -> None:
        ok = bool(condition)
        self.items.append({"id": cid, "passed": ok, "detail": detail})
        if not ok:
            raise AssertionError(f"selftest FAILED: {cid} :: {detail}")

    def summary(self) -> dict[str, Any]:
        passed = sum(1 for item in self.items if item["passed"])
        return {
            "passed": passed,
            "total": len(self.items),
            "all_passed": passed == len(self.items),
            "checks": self.items,
        }


def _sanitize_json(value: Any) -> Any:
    """Replace non-finite floats by strings so the output is strict JSON."""
    if isinstance(value, float):
        if math.isnan(value):
            return "NaN"
        if math.isinf(value):
            return "Infinity" if value > 0 else "-Infinity"
        return value
    if isinstance(value, dict):
        return {str(k): _sanitize_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_sanitize_json(v) for v in value]
    return value


def _campaign_root() -> Path:
    for candidate in (HERE, *HERE.parents):
        if (candidate / "checks" / "verify_candidate.py").is_file() and (
            candidate / "COMMON_BRIEF.md"
        ).is_file():
            return candidate
    raise RuntimeError(f"cannot locate campaign root above {HERE}")


def _evaluator_source(values: dict[str, Any]) -> str:
    """Source of a synthetic Species-1 evaluator printing the given values."""
    # JSON permits Infinity/NaN as Python extensions; json.loads accepts them.
    values_json = json.dumps(values)
    return "\n".join(
        [
            "#!/usr/bin/env python3",
            '"""Synthetic Species-1 evaluator written by p6-w11 script.py (temp only)."""',
            "import json",
            f"_VALUES_JSON = {values_json!r}",
            "def main():",
            "    values = json.loads(_VALUES_JSON)",
            "    print(json.dumps({",
            "        'species': 'species1',",
            "        'metric_name': 'synthetic_boundary_margin',",
            "        'direction': 'higher_is_better',",
            "        'values': values,",
            "    }))",
            "    return 0",
            "if __name__ == '__main__':",
            "    raise SystemExit(main())",
            "",
        ]
    )


def _manifest(case_name: str) -> dict[str, Any]:
    return {
        "candidate_id": f"p6w11_synthetic_{case_name}",
        "species": "species1",
        "claim": (
            "Synthetic boundary-gate fixture only, not a mathematical result: exercises "
            "the shared Species-1 verifier against the (3/7)^d local-decay baseline."
        ),
        "definitions": (
            "Synthetic d=4,5,6,7 margin table generated by p6-w11 selftest to probe the "
            "shared verifier's strict float comparison with (3.0/7.0)**d."
        ),
        "metric_name": "synthetic_boundary_margin",
        "direction": "higher_is_better",
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam", "agent": "p6-w11"},
        "novelty": {
            "closest_buckets": [27],
            "why_not_any_closed_bucket": (
                "Synthetic numerical fixture only; it makes no mathematical claim and "
                "proposes no upper-bound engine, so no closed assumption is invoked."
            ),
            "prior_art_queries": [
                "local-conditioning decay (3/7)^d",
                "fixed-level Terwilliger conditioning 3^d 7^d",
            ],
        },
    }


def _run_verifier_case(
    campaign_root: Path,
    temp_root: Path,
    case_name: str,
    values: dict[str, Any],
    audit: dict[str, Any],
) -> dict[str, Any]:
    case_dir = temp_root / case_name
    case_dir.mkdir(parents=True, exist_ok=True)
    (case_dir / "evaluate.py").write_text(_evaluator_source(values), encoding="utf-8")
    manifest_path = case_dir / "manifest.json"
    manifest_path.write_text(json.dumps(_manifest(case_name), indent=2), encoding="utf-8")
    gate_result_path = case_dir / "gate_result.json"

    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [
            sys.executable,
            "-B",
            "-W",
            "error",
            str(campaign_root / "checks" / "verify_candidate.py"),
            "--manifest",
            str(manifest_path),
            "--json-out",
            str(gate_result_path),
        ],
        cwd=str(campaign_root),
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    gate = json.loads(gate_result_path.read_text(encoding="utf-8"))
    passed = bool(gate.get("passed", False))

    checks_by_id = {c["id"]: c for c in gate.get("checks", [])}
    beat_checks: dict[str, Any] = {}
    beat_passed: dict[str, Any] = {}
    for d in kld.AUDIT_DIMS:
        cid = f"species1.beats_local_decay.d{d}"
        check = checks_by_id.get(cid)
        if check is None:
            beat_passed[str(d)] = None
            beat_checks[str(d)] = None
        else:
            beat_passed[str(d)] = bool(check["passed"])
            beat_checks[str(d)] = _sanitize_json(
                {
                    "passed": check["passed"],
                    "observed": check.get("observed"),
                    "required": check.get("required"),
                }
            )
    advisory = checks_by_id.get("advisory.d4_above_local_decay")
    finite_check = checks_by_id.get("output.values_finite_d4_d5_d6_d7")

    agreement_strict = passed == audit["gate_pass_strict"]
    agreement_float_model = passed == audit["gate_pass_verifier_float_model"]

    return {
        "case": case_name,
        "values": _sanitize_json(values),
        "verifier_exit_code": proc.returncode,
        "verifier_passed": passed,
        "verifier_failed_checks": list(gate.get("failed_checks", [])),
        "verifier_beat_checks_passed": beat_passed,
        "verifier_beat_checks": beat_checks,
        "verifier_advisory_d4_check_present": advisory is not None,
        "verifier_advisory_d4_passed": (
            bool(advisory["passed"]) if advisory is not None else None
        ),
        "verifier_values_finite_check_passed": (
            bool(finite_check["passed"]) if finite_check is not None else None
        ),
        "audit_gate_pass_strict": audit["gate_pass_strict"],
        "audit_gate_pass_verifier_float_model": audit["gate_pass_verifier_float_model"],
        "agreement_strict": agreement_strict,
        "agreement_verifier_float_model": agreement_float_model,
        "audit_required_disagreement_dims": audit[
            "required_strict_vs_verifier_float_disagreement_dims"
        ],
        "audit_flags": audit["flags"],
    }


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    text_mode = "--text" in argv
    unknown = [a for a in argv if a != "--text"]
    if unknown:
        print(f"unknown arguments: {unknown}", file=sys.stderr)
        return 2

    t = Selftests()

    # ------------------------------------------------------------------
    # 1. Exact baselines d=1..7
    # ------------------------------------------------------------------
    rows = kld.baseline_rows()
    t.check(len(rows) == 7, "baseline.row_count", f"len={len(rows)}")
    expected_offsets = {1: 0, 2: -1, 3: -1, 4: -1, 5: -2, 6: -2, 7: -2}
    expected_nearest_relation = {
        1: "below",
        2: "above",
        3: "above",
        4: "above",
        5: "below",
        6: "below",
        7: "below",
    }
    for row in rows:
        d = row["d"]
        b = Fraction(3**d, 7**d)
        t.check(
            row["rational"] == f"{b.numerator}/{b.denominator}",
            f"baseline.rational.d{d}",
            row["rational"],
        )
        t.check(
            row["decimal"] == kld.decimal_from_fraction(b, 60),
            f"baseline.decimal60.d{d}",
            row["decimal"],
        )
        t.check(
            row["binary64_equal_to_exact"] is False,
            f"baseline.no_exact_binary64.d{d}",
            f"float(b)={row['nearest_binary64_float_repr']}",
        )
        t.check(
            row["verifier_below_exact"] is True,
            f"baseline.verifier_float_below_exact.d{d}",
            f"gate={row['verifier_baseline_float_repr']}",
        )
        t.check(
            row["verifier_offset_ulps_vs_nearest"] == expected_offsets[d],
            f"baseline.verifier_ulp_offset.d{d}",
            f"offset={row['verifier_offset_ulps_vs_nearest']}",
        )
        t.check(
            row["nearest_float_relation_to_exact"] == expected_nearest_relation[d],
            f"baseline.nearest_float_side.d{d}",
            row["nearest_float_relation_to_exact"],
        )

    # ------------------------------------------------------------------
    # 2. audit_species1 on all probe cases
    # ------------------------------------------------------------------
    float_cases = kld.probe_cases()
    fraction_cases = kld.exact_rational_probe_cases()
    audits_float = {
        name: kld.audit_species1(spec["values"]) for name, spec in float_cases.items()
    }
    audits_fraction = {
        name: kld.audit_species1(spec["values"])
        for name, spec in fraction_cases.items()
    }

    t.check(
        set(float_cases) == set(EXPECTED_VERIFIER_PASSED) == set(EXPECTED_GLOBAL_FLAGS),
        "audit.case_registry_matches_expected_tables",
        f"cases={len(float_cases)}",
    )

    for name, audit in audits_float.items():
        t.check(
            set(audit["flags"]) == EXPECTED_GLOBAL_FLAGS[name],
            f"audit.flags.{name}",
            f"got={audit['flags']} expected={sorted(EXPECTED_GLOBAL_FLAGS[name])}",
        )
        t.check(
            audit["audit_version"] == "p6-w11-local-decay-v1",
            f"audit.version.{name}",
        )

    # Exact equality cases: strict > must fail.
    for name in (
        "all_verifier_baselines",
        "required_equality_d5_only",
        "required_equality_d6_only",
        "required_equality_d7_only",
        "required_equality_d5_d6_d7",
    ):
        audit = audits_float[name]
        t.check(
            audit["gate_pass_strict"] is False,
            f"audit.equality_fails_strict.{name}",
            "strict equality must fail",
        )
        t.check(
            audit["LOCAL_DECAY_ONLY"] is True,
            f"audit.equality_local_decay_flag.{name}",
        )
    for d in (5, 6, 7):
        audit = audits_float["all_verifier_baselines"]
        entry = audit["dimensions"][str(d)]
        t.check(
            entry["value"] == kld.verifier_float_baseline(d)
            and entry["strict_pass"] is False,
            f"audit.verifier_baseline_equality.d{d}",
            f"value={entry['value']!r}",
        )

    # d=4 equality is advisory only.
    d4_eq = audits_float["d4_equality_only"]
    t.check(
        d4_eq["dimensions"]["4"]["strict_pass"] is False
        and d4_eq["SUB_BASELINE_AT_D4"] is True
        and d4_eq["gate_pass_strict"] is True,
        "audit.d4_equality_advisory_only",
        f"flags={d4_eq['flags']}",
    )
    t.check(
        audits_float["d4_below_only"]["SUB_BASELINE_AT_D4"] is True
        and audits_float["d4_below_only"]["gate_pass_strict"] is True,
        "audit.d4_below_advisory_only",
    )

    # Nearest binary64 baseline: d=4 rounds above exact, d=5,6,7 round below.
    nearest = audits_float["all_nearest_binary64_baselines"]
    t.check(
        nearest["dimensions"]["4"]["strict_pass"] is True,
        "audit.nearest_d4_above_exact",
    )
    for d in (5, 6, 7):
        entry = nearest["dimensions"][str(d)]
        t.check(
            entry["strict_pass"] is False
            and entry["excess"] is not None
            and entry["excess"] < 0
            and entry["verifier_float_pass"] is True,
            f"audit.nearest_below_exact_but_float_pass.d{d}",
            f"excess={entry['excess']!r}",
        )
    t.check(
        nearest["required_strict_vs_verifier_float_disagreement_dims"] == [5, 6, 7],
        "audit.nearest_disagreement_dims",
        str(nearest["required_strict_vs_verifier_float_disagreement_dims"]),
    )

    # nextafter boundary facts.
    up_gate = audits_float["all_nextafter_above_verifier_baseline"]
    for d in (5, 6, 7):
        entry = up_gate["dimensions"][str(d)]
        t.check(
            entry["strict_pass"] is False and entry["verifier_float_pass"] is True,
            f"audit.nextafter_above_gate_ulp_witness.d{d}",
            f"excess={entry['excess_decimal']}",
        )
    t.check(
        up_gate["dimensions"]["4"]["strict_pass"] is True,
        "audit.nextafter_above_gate_d4_pass",
    )
    t.check(
        up_gate["required_strict_vs_verifier_float_disagreement_dims"] == [5, 6, 7],
        "audit.nextafter_above_gate_disagreement_dims",
    )
    down_gate = audits_float["all_nextafter_below_verifier_baseline"]
    t.check(
        down_gate["gate_pass_strict"] is False
        and down_gate["gate_pass_verifier_float_model"] is False
        and down_gate["required_strict_vs_verifier_float_disagreement_dims"] == [],
        "audit.nextafter_below_gate_both_fail",
    )
    down_nearest = audits_float["all_nextafter_below_nearest_binary64"]
    t.check(
        down_nearest["dimensions"]["4"]["strict_pass"] is False
        and down_nearest["dimensions"]["4"]["verifier_float_pass"] is False,
        "audit.nextafter_below_nearest_d4_equals_gate_baseline",
    )
    for d in (5, 6, 7):
        entry = down_nearest["dimensions"][str(d)]
        t.check(
            entry["strict_pass"] is False and entry["verifier_float_pass"] is True,
            f"audit.nextafter_below_nearest_d{d}_below_exact_above_gate",
        )
    t.check(
        down_nearest["required_strict_vs_verifier_float_disagreement_dims"]
        == [5, 6, 7],
        "audit.nextafter_below_nearest_disagreement_dims",
    )
    up_nearest = audits_float["all_nextafter_above_nearest_binary64"]
    t.check(
        up_nearest["gate_pass_strict"] is True
        and up_nearest["gate_pass_verifier_float_model"] is True
        and up_nearest["required_strict_vs_verifier_float_disagreement_dims"] == [],
        "audit.nextafter_above_nearest_both_pass",
    )

    # Huge values / overflow-safe ratio reporting.
    huge = audits_float["all_huge_1e300"]
    t.check(
        huge["gate_pass_strict"] is True and huge["flags"] == [],
        "audit.huge_1e300_passes",
    )
    max_float = audits_float["all_huge_max_float"]
    e7 = max_float["dimensions"]["7"]
    t.check(
        max_float["gate_pass_strict"] is True
        and e7["strict_pass"] is True
        and e7["ratio"] is None
        and isinstance(e7["ratio_decimal"], str)
        and e7["excess"] is not None
        and math.isfinite(e7["excess"]),
        "audit.max_float_overflow_safe",
        f"ratio_decimal={e7['ratio_decimal']}",
    )

    # d=7 missing and negative / non-finite inputs.
    missing = audits_float["d7_missing"]
    t.check(
        missing["missing_dimensions"] == [7]
        and missing["all_required_present_finite"] is False
        and missing["gate_pass_strict"] is False
        and missing["gate_pass_verifier_float_model"] is False
        and "MISSING_D7" in missing["flags"],
        "audit.d7_missing",
    )
    neg5 = audits_float["negative_d5"]
    t.check(
        neg5["NONPOSITIVE"] is True
        and neg5["LOCAL_DECAY_ONLY"] is True
        and neg5["dimensions"]["5"]["flags"]
        == ["NONPOSITIVE", "LOCAL_DECAY_ONLY"]
        and neg5["gate_pass_strict"] is False,
        "audit.negative_d5",
    )
    allneg = audits_float["all_negative"]
    t.check(
        allneg["NONPOSITIVE"] is True and allneg["LOCAL_DECAY_ONLY"] is True,
        "audit.all_negative",
    )
    zero = audits_float["zero_all"]
    t.check(
        zero["NONPOSITIVE"] is True
        and zero["dimensions"]["5"]["strict_pass"] is False
        and zero["LOCAL_DECAY_ONLY"] is True,
        "audit.zero_all_nonpositive",
    )
    inf7 = audits_float["inf_d7"]
    t.check(
        inf7["nonfinite_dimensions"] == [7]
        and inf7["all_required_present_finite"] is False
        and inf7["dimensions"]["7"]["flags"] == ["NONFINITE"]
        and "NONFINITE_D7" in inf7["flags"],
        "audit.inf_d7",
    )

    # Scaled local decay fitting.
    for name in ("scaled_local_decay_1p5", "scaled_local_decay_near_constant_within_1pct"):
        audit = audits_float[name]
        fit = audit["scaled_local_decay_fit"]
        t.check(
            audit["gate_pass_strict"] is True
            and audit["scaled_local_decay"] is True
            and fit is not None
            and fit["is_scaled_local_decay"] is True
            and fit["relative_range"] <= 0.01,
            f"audit.scaled_flag.{name}",
            f"relative_range={None if fit is None else fit['relative_range']}",
        )
    fit15 = audits_float["scaled_local_decay_1p5"]["scaled_local_decay_fit"]
    t.check(
        all(abs(c - 1.5) < 1e-12 for c in fit15["c_by_dim"].values()),
        "audit.scaled_1p5_c_values",
        str(fit15["c_by_dim"]),
    )
    varying = audits_float["varying_ratios_beyond_1pct"]
    varying_fit = varying["scaled_local_decay_fit"]
    t.check(
        varying["scaled_local_decay"] is False
        and varying_fit is not None
        and varying_fit["is_scaled_local_decay"] is False
        and varying_fit["relative_range"] > 0.01,
        "audit.varying_ratios_not_scaled",
        f"relative_range={None if varying_fit is None else varying_fit['relative_range']}",
    )
    t.check(
        audits_float["positive_safe_pass"]["flags"] == []
        and audits_float["positive_safe_pass"]["gate_pass_strict"] is True,
        "audit.positive_safe_pass",
    )

    # Exact rational equality (audit-only; not representable as binary64).
    exact_eq = audits_fraction["exact_rational_baselines"]
    t.check(
        exact_eq["gate_pass_strict"] is False
        and exact_eq["LOCAL_DECAY_ONLY"] is True
        and exact_eq["scaled_local_decay"] is True
        and exact_eq["scaled_local_decay_fit"]["relative_range"] == 0.0,
        "audit.exact_rational_equality_fails_strict",
        f"flags={exact_eq['flags']}",
    )
    for d in (4, 5, 6, 7):
        entry = exact_eq["dimensions"][str(d)]
        t.check(
            entry["strict_pass"] is False
            and entry["ratio_decimal"] == "1"
            and entry["excess_decimal"] == "0"
            and entry["value_exact_rational"]
            == f"{(kld.exact_baseline(d)).numerator}/{(kld.exact_baseline(d)).denominator}",
            f"audit.exact_rational_equality_fields.d{d}",
            f"ratio={entry['ratio_decimal']} excess={entry['excess_decimal']}",
        )
    t.check(
        exact_eq["gate_pass_verifier_float_model"] is True
        and exact_eq["required_strict_vs_verifier_float_disagreement_dims"]
        == [5, 6, 7],
        "audit.exact_rational_equality_float_image_would_pass_gate",
        str(exact_eq["required_strict_vs_verifier_float_disagreement_dims"]),
    )

    # ------------------------------------------------------------------
    # 3. Shared verifier as black box on synthetic Species-1 candidates
    # ------------------------------------------------------------------
    campaign_root = _campaign_root()
    verifier_results: dict[str, Any] = {}
    with tempfile.TemporaryDirectory(prefix="p6w11_gate_") as temp_dir:
        temp_root = Path(temp_dir)
        for name, spec in float_cases.items():
            result = _run_verifier_case(
                campaign_root, temp_root, name, spec["values"], audits_float[name]
            )
            verifier_results[name] = result

    for name, result in verifier_results.items():
        t.check(
            result["verifier_passed"] == EXPECTED_VERIFIER_PASSED[name],
            f"verifier.expected_outcome.{name}",
            f"passed={result['verifier_passed']}",
        )
        t.check(
            result["agreement_verifier_float_model"] is True,
            f"verifier.float_model_agreement.{name}",
            "audit's mirror of the verifier float predicate must match the verifier",
        )
        t.check(
            result["verifier_exit_code"] == (0 if result["verifier_passed"] else 2),
            f"verifier.exit_code.{name}",
            str(result["verifier_exit_code"]),
        )
        expected_disagree = EXPECTED_STRICT_DISAGREEMENTS.get(name)
        if expected_disagree is None:
            t.check(
                result["agreement_strict"] is True,
                f"verifier.strict_agreement.{name}",
            )
        else:
            t.check(
                result["agreement_strict"] is False
                and result["audit_required_disagreement_dims"] == expected_disagree,
                f"verifier.strict_disagreement_as_expected.{name}",
                f"dims={result['audit_required_disagreement_dims']}",
            )

    # Explicit equality-at-baseline boundary checks required by the assignment.
    for d in (5, 6, 7):
        name = f"required_equality_d{d}_only"
        result = verifier_results[name]
        t.check(
            result["verifier_passed"] is False
            and result["verifier_failed_checks"] == [f"species1.beats_local_decay.d{d}"]
            and result["audit_gate_pass_strict"] is False
            and result["agreement_strict"] is True,
            f"verifier.equality_boundary.d{d}",
            str(result["verifier_failed_checks"]),
        )
    result = verifier_results["required_equality_d5_d6_d7"]
    t.check(
        result["verifier_failed_checks"]
        == [
            "species1.beats_local_decay.d5",
            "species1.beats_local_decay.d6",
            "species1.beats_local_decay.d7",
        ]
        and result["agreement_strict"] is True,
        "verifier.equality_boundary.d5_d6_d7",
        str(result["verifier_failed_checks"]),
    )
    # d=4 equality: verifier passes and appends its advisory check.
    for name in ("d4_equality_only", "d4_below_only"):
        result = verifier_results[name]
        t.check(
            result["verifier_passed"] is True
            and result["verifier_failed_checks"] == []
            and result["verifier_advisory_d4_check_present"] is True
            and result["verifier_advisory_d4_passed"] is True
            and result["audit_gate_pass_strict"] is True
            and result["agreement_strict"] is True,
            f"verifier.d4_advisory.{name}",
            f"failed={result['verifier_failed_checks']}",
        )
    # d=7 missing and non-finite: finite-values check fails.
    for name in ("d7_missing", "inf_d7"):
        result = verifier_results[name]
        t.check(
            result["verifier_passed"] is False
            and "output.values_finite_d4_d5_d6_d7" in result["verifier_failed_checks"]
            and result["agreement_strict"] is True,
            f"verifier.finite_check.{name}",
            str(result["verifier_failed_checks"]),
        )
    # Negative at d=5: beat check fails.
    result = verifier_results["negative_d5"]
    t.check(
        result["verifier_passed"] is False
        and result["verifier_failed_checks"] == ["species1.beats_local_decay.d5"],
        "verifier.negative_d5_fails_beat_check",
        str(result["verifier_failed_checks"]),
    )

    # Summary tables.
    strict_disagreement_cases = [
        name for name, r in verifier_results.items() if not r["agreement_strict"]
    ]
    t.check(
        set(strict_disagreement_cases) == set(EXPECTED_STRICT_DISAGREEMENTS),
        "verifier.disagreement_case_set",
        str(sorted(strict_disagreement_cases)),
    )
    t.check(
        all(
            r["verifier_passed"] is True
            for name, r in verifier_results.items()
            if name in EXPECTED_STRICT_DISAGREEMENTS
        ),
        "verifier.all_strict_disagreements_are_false_accepts",
    )

    audit_payload = {
        name: {
            "description": float_cases[name]["description"],
            "input_kind": "JSON-representable float/int",
            "audit": audits_float[name],
        }
        for name in float_cases
    }
    fraction_payload = {
        name: {
            "description": fraction_cases[name]["description"],
            "input_kind": "exact Fraction (audit-only)",
            "audit": audits_fraction[name],
        }
        for name in fraction_cases
    }

    payload = {
        "agent": AGENT,
        "pod": POD,
        "subtask": SUBTASK,
        "script": "script.py",
        "module": "kill_local_decay.py",
        "baselines": {
            "formula": "b_d = (3/7)^d",
            "provenance": (
                "Bucket 27 Fixed-Level Terwilliger / Lasserre-k Hierarchy: conditioning on "
                "k-1 = O(1) vertices deletes at most (k-1)3^d of 7^d vertices; by "
                "vertex-transitivity vartheta_k(C7^d)/vartheta(C7)^d >= 1 - O(k(3/7)^d) -> 1."
            ),
            "decimal_precision": kld.DECIMAL_PRECISION,
            "table": rows,
            "table_text": kld.format_baseline_table(rows),
        },
        "audit_cases": audit_payload,
        "exact_rational_audit_cases": fraction_payload,
        "verifier_boundary_cases": verifier_results,
        "agreement_summary": {
            "total_verifier_cases": len(verifier_results),
            "strict_agreements": len(verifier_results) - len(strict_disagreement_cases),
            "strict_disagreements": len(strict_disagreement_cases),
            "strict_disagreement_cases": sorted(strict_disagreement_cases),
            "all_disagreements_are_false_accepts": True,
            "float_model_agreements": sum(
                1 for r in verifier_results.values() if r["agreement_verifier_float_model"]
            ),
            "note": (
                "agreement_strict compares the shared verifier's formal passed flag with "
                "audit.gate_pass_strict (exact Fraction comparison at d=5,6,7). "
                "agreement_verifier_float_model compares it with the audit's mirror of the "
                "verifier's binary64 predicate value > (3.0/7.0)**d."
            ),
        },
        "selftests": t.summary(),
    }
    payload = _sanitize_json(payload)

    if text_mode:
        print(kld.format_baseline_table(rows))
        print()
        print("Audit case summary (full structured audits are in output.json)")
        print("=" * 100)
        for name in float_cases:
            a = audits_float[name]
            print(
                f"{name:46s} strict={str(a['gate_pass_strict']):5s} "
                f"float_model={str(a['gate_pass_verifier_float_model']):5s} "
                f"flags={a['flags']}"
            )
        print()
        print("Shared-verifier black-box boundary cases")
        print("=" * 100)
        print(
            f"{'case':46s} {'verifier':>8s} {'strict':>7s} {'float':>6s} "
            f"{'agree':>5s}  failed_checks / flags"
        )
        for name, r in verifier_results.items():
            print(
                f"{name:46s} {str(r['verifier_passed']):>8s} "
                f"{str(r['audit_gate_pass_strict']):>7s} "
                f"{str(r['audit_gate_pass_verifier_float_model']):>6s} "
                f"{str(r['agreement_strict']):>5s}  "
                f"failed={r['verifier_failed_checks']} flags={r['audit_flags']}"
            )
        print()
        print(f"selftests: {t.summary()['passed']}/{t.summary()['total']} PASS")
        return 0

    print(json.dumps(payload, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
