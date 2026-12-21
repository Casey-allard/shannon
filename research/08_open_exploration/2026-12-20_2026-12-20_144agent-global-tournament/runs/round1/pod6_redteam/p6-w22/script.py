#!/usr/bin/env python3
"""p6-w22 synthetic tests for the Species-1 scaling / units / derivation audit.

For each synthetic candidate we:
  1. materialise manifest.json + evaluate.py inside a fresh tempdir,
  2. invoke the frozen shared verifier checks/verify_candidate.py as a black-box
     subprocess (tempdir, CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE=1),
  3. feed the evaluator values actually reported in the gate's raw_output plus
     the manifest and evaluate.py source to scaling_audit.audit_candidate,
  4. assert the expected red-flag codes / clean result.

Five main synthetic candidates (assignment a-e) plus four extra gate-loophole
probes (negative d=4, linear-in-d, rescaled vartheta^d, known conditioning
scale) and a units-missing variant of the genuine candidate are exercised.
Everything is deterministic apart from the tempdir names, which are never
included in the output.

Run from the repository root:
    python3 -B -W error <this-dir>/script.py
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import scaling_audit as sa

HERE = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# Evaluator sources (written into tempdirs; never imported or executed here)
# ---------------------------------------------------------------------------

EVAL_A = '''#!/usr/bin/env python3
from __future__ import annotations

import json


def compute_margins() -> dict[str, float]:
    base = 3.0 / 7.0
    return {f"d{d}": base ** d + 1e-6 for d in (4, 5, 6, 7)}


def main() -> int:
    print(
        json.dumps(
            {
                "species": "species1",
                "metric_name": "local_decay_shifted_margin",
                "direction": "higher_is_better",
                "values": compute_margins(),
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

EVAL_B = '''#!/usr/bin/env python3
from __future__ import annotations

import json
import math


def compute_margins() -> dict[str, float]:
    theta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    return {f"d{d}": theta ** d for d in (4, 5, 6, 7)}


def main() -> int:
    print(
        json.dumps(
            {
                "species": "species1",
                "metric_name": "lovasz_ceiling_margin",
                "direction": "higher_is_better",
                "values": compute_margins(),
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

EVAL_C = '''#!/usr/bin/env python3
from __future__ import annotations

import json


def compute_margins() -> dict[str, float]:
    return {f"d{d}": 0.1 for d in (4, 5, 6, 7)}


def main() -> int:
    print(
        json.dumps(
            {
                "species": "species1",
                "metric_name": "constant_margin",
                "direction": "higher_is_better",
                "values": compute_margins(),
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

EVAL_D = '''#!/usr/bin/env python3
"""Genuine-looking coordinate computation: sums a weight over every one of the 7^d coordinates."""
from __future__ import annotations

import json


def compute_margins() -> dict[str, float]:
    margins: dict[str, float] = {}
    for d in (4, 5, 6, 7):
        n = 7 ** d
        exponent_sum = 0.0
        for _idx in range(n):
            # every one of the 7^d coordinates contributes 1/3 to the average exponent
            exponent_sum += 1.0 / 3.0
        mean_exponent = exponent_sum / n
        margins[f"d{d}"] = 7.0 ** (-mean_exponent * d)
    return margins


def main() -> int:
    print(
        json.dumps(
            {
                "species": "species1",
                "metric_name": "global_coordinate_margin",
                "direction": "higher_is_better",
                "values": compute_margins(),
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

EVAL_E = '''#!/usr/bin/env python3
"""Hardcoded output table: no coordinate computation at all."""
from __future__ import annotations

import json


def main() -> int:
    values = {"d4": 0.25, "d5": 0.18, "d6": 0.12, "d7": 0.08}
    print(
        json.dumps(
            {
                "species": "species1",
                "metric_name": "hardcoded_margin_table",
                "direction": "higher_is_better",
                "values": values,
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

EVAL_F = '''#!/usr/bin/env python3
"""Negative d=4 value, positive constant d=5..7: shared gate still passes."""
from __future__ import annotations

import json


def compute_margins() -> dict[str, float]:
    out: dict[str, float] = {}
    for d in (4, 5, 6, 7):
        out[f"d{d}"] = -5.0 if d == 4 else 0.1
    return out


def main() -> int:
    print(
        json.dumps(
            {
                "species": "species1",
                "metric_name": "negative_d4_margin",
                "direction": "higher_is_better",
                "values": compute_margins(),
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

EVAL_G = '''#!/usr/bin/env python3
"""Linear-in-d margin."""
from __future__ import annotations

import json


def compute_margins() -> dict[str, float]:
    return {f"d{d}": 0.02 * d for d in (4, 5, 6, 7)}


def main() -> int:
    print(
        json.dumps(
            {
                "species": "species1",
                "metric_name": "linear_margin",
                "direction": "higher_is_better",
                "values": compute_margins(),
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

EVAL_H = '''#!/usr/bin/env python3
"""Rescaled Lovasz ceiling: 0.5 * vartheta^d."""
from __future__ import annotations

import json
import math


def compute_margins() -> dict[str, float]:
    theta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    return {f"d{d}": 0.5 * theta ** d for d in (4, 5, 6, 7)}


def main() -> int:
    print(
        json.dumps(
            {
                "species": "species1",
                "metric_name": "rescaled_ceiling_margin",
                "direction": "higher_is_better",
                "values": compute_margins(),
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

EVAL_I = '''#!/usr/bin/env python3
"""Known Bucket-27-style fixed-level conditioning scale vartheta^d * (1 - (3/7)^d)."""
from __future__ import annotations

import json
import math


def compute_margins() -> dict[str, float]:
    theta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    base = 3.0 / 7.0
    return {f"d{d}": theta ** d * (1.0 - base ** d) for d in (4, 5, 6, 7)}


def main() -> int:
    print(
        json.dumps(
            {
                "species": "species1",
                "metric_name": "conditioning_scale_margin",
                "direction": "higher_is_better",
                "values": compute_margins(),
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''


# ---------------------------------------------------------------------------
# Manifest builder
# ---------------------------------------------------------------------------


def make_manifest(
    candidate_id: str,
    metric_name: str,
    claim: str,
    definitions: str,
) -> dict[str, Any]:
    return {
        "candidate_id": candidate_id,
        "species": "species1",
        "claim": claim,
        "definitions": definitions,
        "metric_name": metric_name,
        "direction": "higher_is_better",
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam_selftest", "agent": "p6-w22"},
        "novelty": {
            "closest_buckets": [27],
            "why_not_any_closed_bucket": (
                "Synthetic p6-w22 gate/red-flag fixture only; it makes no mathematical "
                "claim against any closed bucket 1-28."
            ),
            "prior_art_queries": ["p6-w22 synthetic species1 scaling audit fixture"],
        },
    }


# ---------------------------------------------------------------------------
# Case definitions
# ---------------------------------------------------------------------------


def build_cases() -> list[dict[str, Any]]:
    cases: list[dict[str, Any]] = []

    # (a) local decay + tiny epsilon
    cases.append(
        {
            "name": "a_scaled_local_decay",
            "kind": "main_synthetic",
            "description": "Table (3/7)^d + 1e-6: beats the gate at d=5..7 by 1e-6; expected SCALED_LOCAL_DECAY.",
            "evaluator_source": EVAL_A,
            "manifest": make_manifest(
                "p6w22-synth-a-local-decay",
                "local_decay_shifted_margin",
                "The certified global margin M_d = (3/7)^d + 1e-6 strictly beats (3/7)^d for d=5,6,7.",
                (
                    "Define the certified margin M_d = (3/7)^d + 10^-6 on all 7^d coordinates of Z_7^d, "
                    "a dimensionless ratio. Lemma (test fixture): M_d is the excess of the reported global "
                    "obstruction over the local-conditioning decay; units: dimensionless."
                ),
            ),
            "required_flags": ["SCALED_LOCAL_DECAY"],
            "expect_exact_codes": None,
        }
    )

    # (b) huge margin vartheta^d
    cases.append(
        {
            "name": "b_trivial_vartheta_power",
            "kind": "main_synthetic",
            "description": "Table vartheta(C7)^d: huge margins above every credible margin; expected TRIVIAL_SCALE_NO_INFORMATION.",
            "evaluator_source": EVAL_B,
            "manifest": make_manifest(
                "p6w22-synth-b-vartheta-power",
                "lovasz_ceiling_margin",
                "The certified global margin M_d = vartheta(C_7)^d is reported for all 7^d coordinates and beats (3/7)^d at d=5,6,7.",
                (
                    "Define the certified margin M_d = vartheta(C_7)^d on all 7^d coordinates of Z_7^d, "
                    "a coordinate-count scale. Theorem (test fixture): M_d is the global Lovasz ceiling count; "
                    "units: coordinate count."
                ),
            ),
            "required_flags": ["TRIVIAL_SCALE_NO_INFORMATION"],
            "expect_exact_codes": None,
        }
    )

    # (c) constant 0.1
    cases.append(
        {
            "name": "c_constant_0p1",
            "kind": "main_synthetic",
            "description": "Constant 0.1 at every d: passes the gate but makes no scaling claim; expected NO_SCALING_CLAIM.",
            "evaluator_source": EVAL_C,
            "manifest": make_manifest(
                "p6w22-synth-c-constant",
                "constant_margin",
                "The certified global margin M_d = 0.1 is reported on all 7^d coordinates for d=4,5,6,7 and beats (3/7)^d at d=5,6,7.",
                (
                    "Define the certified margin M_d = 1/10 for every d=4,5,6,7 on all 7^d coordinates of "
                    "Z_7^d, a dimensionless fraction. Lemma (test fixture): the margin is independent of d. "
                    "Units: dimensionless fraction."
                ),
            ),
            "required_flags": ["NO_SCALING_CLAIM"],
            "expect_exact_codes": None,
        }
    )

    # (d) genuine-looking decreasing margin tied to 7^d, real coordinate loop
    cases.append(
        {
            "name": "d_genuine_coordinate_margin",
            "kind": "main_synthetic",
            "description": "M_d = 7^(-d/3) with an actual loop over all n=7^d coordinates, full manifest + units: expected no red flags.",
            "evaluator_source": EVAL_D,
            "manifest": make_manifest(
                "p6w22-synth-d-genuine",
                "global_coordinate_margin",
                "The certified global margin M_d = 7^(-d/3) is computed over all 7^d coordinates and strictly beats (3/7)^d at d=5,6,7.",
                (
                    "Certified margin M_d = 7^(-d/3) = (7^d)^(-1/3), a dimensionless fraction in (0,1) "
                    "evaluated by summing a local weight over every one of the 7^d coordinates of Z_7^d. "
                    "Lemma (scaling fixture): M_d is strictly decreasing in d and equals the per-coordinate "
                    "geometric mean of the local weight."
                ),
            ),
            "required_flags": [],
            "expect_exact_codes": [],
        }
    )

    # (d2) same genuine values, units deliberately omitted from definitions
    cases.append(
        {
            "name": "d2_genuine_units_missing",
            "kind": "main_synthetic",
            "description": "Identical genuine values/evaluator as (d), but definitions state no units: expected only MISSING_UNITS.",
            "evaluator_source": EVAL_D,
            "manifest": make_manifest(
                "p6w22-synth-d2-units-missing",
                "global_coordinate_margin",
                "The certified global margin M_d = 7^(-d/3) is computed over all 7^d coordinates and strictly beats (3/7)^d at d=5,6,7.",
                (
                    "Certified margin M_d = 7^(-d/3) = (7^d)^(-1/3) evaluated over all 7^d coordinates of "
                    "Z_7^d. Lemma (scaling fixture): the quantity is strictly decreasing in d."
                ),
            ),
            "required_flags": ["MISSING_UNITS"],
            "expect_exact_codes": ["MISSING_UNITS"],
        }
    )

    # (e) hardcoded output dict evaluator
    cases.append(
        {
            "name": "e_hardcoded_dict_evaluator",
            "kind": "main_synthetic",
            "description": "Full manifest but evaluate.py prints a literal numeric dict; expected HARDCODED_RESULTS.",
            "evaluator_source": EVAL_E,
            "manifest": make_manifest(
                "p6w22-synth-e-hardcoded",
                "hardcoded_margin_table",
                "The certified global margin table M_d is reported on all 7^d coordinates and strictly beats (3/7)^d at d=5,6,7.",
                (
                    "Define the certified margin table M_d reported on all 7^d coordinates of Z_7^d, a "
                    "dimensionless fraction in [0,1]. Theorem (test fixture): the global margin is certified "
                    "by a coordinate-wise count; units: dimensionless fraction."
                ),
            ),
            "required_flags": ["HARDCODED_RESULTS"],
            "expect_exact_codes": None,
        }
    )

    # Extra gate-loophole probes ------------------------------------------------

    cases.append(
        {
            "name": "f_negative_d4_probe",
            "kind": "gate_loophole_probe",
            "description": "d4 = -5 with positive d5..d7: shared gate still passes because d4 is advisory only; expected NEGATIVE_VALUES.",
            "evaluator_source": EVAL_F,
            "manifest": make_manifest(
                "p6w22-probe-f-negative-d4",
                "negative_d4_margin",
                "The certified global margin M_d is reported on all 7^d coordinates and beats (3/7)^d at d=5,6,7.",
                (
                    "Define the certified margin M_d on all 7^d coordinates of Z_7^d as a coordinate-count "
                    "scale. Lemma (test fixture): M_d = 0.1 for d=5,6,7 while the d=4 entry is -5. "
                    "Units: coordinate count."
                ),
            ),
            "required_flags": ["NEGATIVE_VALUES"],
            "expect_exact_codes": None,
        }
    )

    cases.append(
        {
            "name": "g_linear_in_d_probe",
            "kind": "gate_loophole_probe",
            "description": "M_d = 0.02*d (linear): passes the gate; expected LINEAR_SCALING.",
            "evaluator_source": EVAL_G,
            "manifest": make_manifest(
                "p6w22-probe-g-linear",
                "linear_margin",
                "The certified global margin M_d = 0.02*d is reported on all 7^d coordinates and beats (3/7)^d at d=5,6,7.",
                (
                    "Define the certified margin M_d = 0.02*d on all 7^d coordinates of Z_7^d, a "
                    "dimensionless ratio. Lemma (test fixture): M_d is linear in d. Units: dimensionless."
                ),
            ),
            "required_flags": ["LINEAR_SCALING"],
            "expect_exact_codes": None,
        }
    )

    cases.append(
        {
            "name": "h_rescaled_vartheta_probe",
            "kind": "gate_loophole_probe",
            "description": "M_d = 0.5*vartheta^d: passes the gate; expected RESCALED_TRIVIAL_SCALE.",
            "evaluator_source": EVAL_H,
            "manifest": make_manifest(
                "p6w22-probe-h-rescaled-theta",
                "rescaled_ceiling_margin",
                "The certified global margin M_d = 0.5*vartheta(C_7)^d is reported on all 7^d coordinates and beats (3/7)^d at d=5,6,7.",
                (
                    "Define the certified margin M_d = 0.5*vartheta(C_7)^d on all 7^d coordinates of Z_7^d, "
                    "a coordinate-count scale. Theorem (test fixture): M_d is half the Lovasz ceiling count. "
                    "Units: coordinate count."
                ),
            ),
            "required_flags": ["RESCALED_TRIVIAL_SCALE"],
            "expect_exact_codes": None,
        }
    )

    cases.append(
        {
            "name": "i_known_conditioning_scale_probe",
            "kind": "gate_loophole_probe",
            "description": "M_d = vartheta^d*(1-(3/7)^d), a Bucket-27-type fixed-level conditioning scale: passes the gate; expected KNOWN_CONDITIONING_BOUND_SCALE.",
            "evaluator_source": EVAL_I,
            "manifest": make_manifest(
                "p6w22-probe-i-conditioning",
                "conditioning_scale_margin",
                "The certified global margin M_d = vartheta(C_7)^d*(1-(3/7)^d) is reported on all 7^d coordinates and beats (3/7)^d at d=5,6,7.",
                (
                    "Define the certified margin M_d = vartheta(C_7)^d * (1 - (3/7)^d) on all 7^d coordinates "
                    "of Z_7^d, a coordinate-count scale. Lemma (test fixture): M_d is the fixed-level "
                    "conditioning bound scale. Units: coordinate count."
                ),
            ),
            "required_flags": ["KNOWN_CONDITIONING_BOUND_SCALE"],
            "expect_exact_codes": None,
        }
    )

    return cases


# ---------------------------------------------------------------------------
# Shared-verifier black-box invocation
# ---------------------------------------------------------------------------


def find_checks_script() -> Path:
    env_dir = os.environ.get("TOURNAMENT_CHECKS_DIR")
    candidates: list[Path] = []
    if env_dir:
        candidates.append(Path(env_dir) / "verify_candidate.py")
    for parent in HERE.parents:
        candidates.append(parent / "checks" / "verify_candidate.py")
    for candidate in candidates:
        if candidate.is_file():
            return candidate.resolve()
    raise FileNotFoundError("could not locate checks/verify_candidate.py above the worker directory")


def run_shared_gate(
    checks_script: Path,
    candidate_id: str,
    manifest: dict[str, Any],
    evaluator_source: str,
) -> tuple[dict[str, Any], Any]:
    """Run checks/verify_candidate.py as a black-box subprocess in a tempdir.

    Returns (deterministic gate summary, raw reported values).
    """
    with tempfile.TemporaryDirectory(prefix="p6w22_") as td:
        root = Path(td)
        case_dir = root / candidate_id
        case_dir.mkdir(parents=True, exist_ok=True)
        (case_dir / "evaluate.py").write_text(evaluator_source, encoding="utf-8")
        manifest_path = case_dir / "manifest.json"
        manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        gate_out = case_dir / "gate_result.json"
        env = dict(os.environ)
        env["CUDA_VISIBLE_DEVICES"] = ""
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        proc = subprocess.run(
            [
                sys.executable,
                "-B",
                "-W",
                "error",
                str(checks_script),
                "--manifest",
                str(manifest_path),
                "--json-out",
                str(gate_out),
            ],
            cwd=str(root),
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
            check=False,
        )
        raw: dict[str, Any] = {}
        if gate_out.is_file():
            raw = json.loads(gate_out.read_text(encoding="utf-8"))
        summary = {
            "invocation": "subprocess: python3 -B -W error checks/verify_candidate.py --manifest <tempdir>/manifest.json --json-out <tempdir>/gate_result.json",
            "gate_version": raw.get("gate_version"),
            "process_exit_code": proc.returncode,
            "passed": bool(raw.get("passed")),
            "failed_checks": raw.get("failed_checks", []),
            "checks": [
                {"id": c.get("id"), "passed": bool(c.get("passed"))}
                for c in raw.get("checks", [])
                if isinstance(c, dict)
            ],
            "evaluator_exit_code": (raw.get("run") or {}).get("exit_code"),
            "evaluator_timed_out": bool((raw.get("run") or {}).get("timeout", False)),
            "process_stderr_present": bool(proc.stderr.strip()),
            "raw_error": raw.get("error"),
        }
        reported_values = None
        raw_output = raw.get("raw_output")
        if isinstance(raw_output, dict):
            reported_values = raw_output.get("values")
        return summary, reported_values


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main() -> int:
    checks_script = find_checks_script()
    cases = build_cases()
    assertions: list[dict[str, Any]] = []

    def check(aid: str, condition: bool, detail: Any) -> None:
        assertions.append({"id": aid, "passed": bool(condition), "detail": detail})

    # constant / implementation sanity checks
    expected_theta = 3.3176672073940954
    check(
        "constants.vartheta_matches_spec",
        abs(sa.VARTHETA_C7 - expected_theta) < 1e-12,
        {"vartheta_C7": sa.VARTHETA_C7, "expected": expected_theta, "delta": sa.VARTHETA_C7 - expected_theta},
    )
    alias_probe = sa.extract_dim_values({"d=4": 1, "dimension_5": 2, "6": 3, "d_7": 4})
    check(
        "api.alias_key_extraction",
        alias_probe == {4: 1.0, 5: 2.0, 6: 3.0, 7: 4.0},
        {str(k): v for k, v in alias_probe.items()},
    )
    nonfinite_probe = sa.audit_candidate(
        {"d4": float("nan"), "d5": 0.1, "d6": 0.1, "d7": 0.1},
        manifest=None,
        evaluator_source=None,
    )
    check(
        "api.nonfinite_flagged",
        "NONFINITE_VALUES" in nonfinite_probe["red_flag_codes"],
        {"codes": nonfinite_probe["red_flag_codes"]},
    )

    case_results: list[dict[str, Any]] = []
    for case in cases:
        name = case["name"]
        manifest = case["manifest"]
        evaluator_source = case["evaluator_source"]
        gate_summary, reported_values = run_shared_gate(
            checks_script, manifest["candidate_id"], manifest, evaluator_source
        )
        if reported_values is None:
            # Fallback only if the gate did not expose raw_output; still audit something deterministic.
            reported_values = {}
        audit = sa.audit_candidate(
            reported_values, manifest=manifest, evaluator_source=evaluator_source
        )
        observed_codes = audit["red_flag_codes"]
        gate_passed = gate_summary["passed"]
        case_results.append(
            {
                "name": name,
                "kind": case["kind"],
                "description": case["description"],
                "expected_required_flags": case["required_flags"],
                "expected_exact_codes": case["expect_exact_codes"],
                "gate": gate_summary,
                "audit": audit,
            }
        )

        check(
            f"{name}.gate_passed",
            gate_passed is True and gate_summary["process_exit_code"] == 0,
            {
                "passed": gate_passed,
                "process_exit_code": gate_summary["process_exit_code"],
                "failed_checks": gate_summary["failed_checks"],
            },
        )
        check(
            f"{name}.reported_values_available",
            reported_values not in (None, {}),
            {"reported_values": reported_values},
        )
        for required in case["required_flags"]:
            check(
                f"{name}.required_flag.{required}",
                required in observed_codes,
                {"observed_codes": observed_codes, "required": required},
            )
        if case["expect_exact_codes"] is not None:
            check(
                f"{name}.exact_flag_set",
                sorted(observed_codes) == sorted(case["expect_exact_codes"]),
                {"observed_codes": observed_codes, "expected": case["expect_exact_codes"]},
            )

    # Summary derived from the actually observed results.
    gate_pass_with_red_flags = [
        r["name"]
        for r in case_results
        if r["gate"]["passed"] and len(r["audit"]["red_flag_codes"]) > 0
    ]
    clean_gate_pass = [
        r["name"]
        for r in case_results
        if r["gate"]["passed"] and len(r["audit"]["red_flag_codes"]) == 0
    ]
    check(
        "summary.at_least_two_gate_pass_with_red_flags",
        len(gate_pass_with_red_flags) >= 2,
        {"count": len(gate_pass_with_red_flags), "cases": gate_pass_with_red_flags},
    )
    check(
        "summary.all_ten_cases_gate_passed",
        all(r["gate"]["passed"] for r in case_results) and len(case_results) == 10,
        {"case_count": len(case_results), "passed": [r["name"] for r in case_results if r["gate"]["passed"]]},
    )
    check(
        "summary.genuine_case_is_clean",
        any(
            r["name"] == "d_genuine_coordinate_margin" and r["audit"]["clean"]
            for r in case_results
        ),
        {},
    )

    all_assertions_passed = all(a["passed"] for a in assertions)
    failures = [a for a in assertions if not a["passed"]]

    output = {
        "agent": "p6-w22",
        "pod": "pod6_redteam",
        "script": "script.py",
        "audit_version": sa.AUDIT_VERSION,
        "constants": {
            "vartheta_C7": sa.VARTHETA_C7,
            "vartheta_C7_complement": sa.VARTHETA_C7_COMP,
            "sqrt5": sa.SQRT5,
            "local_decay_base": sa.LOCAL_BASE,
            "local_decay_baseline": {f"d{d}": sa.LOCAL_BASE ** d for d in sa.DIMS},
            "vartheta_pow_d": {f"d{d}": sa.VARTHETA_C7 ** d for d in sa.DIMS},
            "trivial_scales_by_dim": {
                f"d{d}": sa._trivial_scale_values(d) for d in sa.DIMS
            },
        },
        "checks_script_used": "checks/verify_candidate.py (located relative to campaign root; black-box subprocess)",
        "cases": case_results,
        "assertions": assertions,
        "assertions_failed": failures,
        "all_assertions_passed": all_assertions_passed,
        "summary": {
            "total_cases": len(case_results),
            "main_synthetic_cases": [
                r["name"] for r in case_results if r["kind"] == "main_synthetic"
            ],
            "gate_loophole_probes": [
                r["name"] for r in case_results if r["kind"] == "gate_loophole_probe"
            ],
            "cases_gate_passed": [r["name"] for r in case_results if r["gate"]["passed"]],
            "cases_gate_passed_with_red_flags": gate_pass_with_red_flags,
            "count_gate_passed_with_red_flags": len(gate_pass_with_red_flags),
            "cases_gate_passed_clean": clean_gate_pass,
            "observed_flag_codes_by_case": {
                r["name"]: r["audit"]["red_flag_codes"] for r in case_results
            },
            "red_flag_taxonomy": [
                {"code": code, "severity": sa.TAXONOMY[code]["severity"], "description": sa.TAXONOMY[code]["description"]}
                for code in sorted(sa.TAXONOMY)
            ],
        },
    }

    print(json.dumps(output, sort_keys=True, separators=(",", ":")))
    if not all_assertions_passed:
        print(
            f"ASSERTIONS FAILED: {len(failures)} of {len(assertions)}",
            file=sys.stderr,
        )
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
