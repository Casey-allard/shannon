#!/usr/bin/env python3
"""Self-tests for the tournament Species 1/2 gate. No network, no GPU."""
from __future__ import annotations

import json
import math
import tempfile
from pathlib import Path

from verify_candidate import VARTHETA_C7, evaluate


def _base_manifest(cid: str, species: str, script_name: str = "evaluate.py") -> dict:
    return {
        "candidate_id": cid,
        "species": species,
        "claim": "Synthetic gate-test claim, not a mathematical result; only exercises the verifier.",
        "definitions": "Synthetic numerical table used only by the gate self-test; no research claim is made.",
        "script": script_name,
        "source": {"pod": "gate_selftest", "agent": "test_verify_candidate"},
        "novelty": {
            "closest_buckets": [1],
            "why_not_any_closed_bucket": "Synthetic test object; this sentence exists only to exercise metadata validation.",
            "prior_art_queries": ["gate self-test fixture"],
        },
    }


def _write_case(root: Path, cid: str, manifest: dict, script: str) -> Path:
    case = root / cid
    case.mkdir(parents=True, exist_ok=True)
    (case / manifest["script"]).write_text(script, encoding="utf-8")
    (case / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return case / "manifest.json"


def _species2_script(values: dict) -> str:
    return (
        "import json\n"
        f"values = {json.dumps(values)!r}\n"
        "print(json.dumps({'species': 'species2', 'values': json.loads(values)}))\n"
    )


def _species1_script(values: dict) -> str:
    return (
        "import json\n"
        f"values = {json.dumps(values)!r}\n"
        "print(json.dumps({'species': 'species1', 'metric_name': 'synthetic_margin', "
        "'direction': 'higher_is_better', 'values': json.loads(values)}))\n"
    )


def main() -> int:
    passed = 0
    total = 0

    def expect(condition: bool, message: str) -> None:
        nonlocal passed, total
        total += 1
        if condition:
            passed += 1
            print(f"PASS {message}")
        else:
            raise AssertionError(message)

    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        c7 = 3.29
        c7c = 7.0 / c7
        good2 = {
            "Kbar_2": 2.0,
            "Kbar_3": 3.0,
            "Kbar_4": 4.0,
            "P3": 2.0,
            "C4": 2.0,
            "P6": 3.0,
            "C9": 4.0,
            "Pet": 4.0,
            "C5": math.sqrt(5.0),
            "C7": c7,
            "Cbar7": c7c,
            "C5_sq": 5.0,
            "C7_sq": c7 * c7,
            "C7_x_Cbar7": c7 * c7c,
        }
        m = _base_manifest("pass_species2", "species2")
        res = evaluate(_write_case(root, "pass_species2", m, _species2_script(good2)), 10)
        expect(res["passed"] is True, "species2 fully valid synthetic table passes")

        bad = dict(good2, C5=2.2, C5_sq=2.2 * 2.2)
        m = _base_manifest("fail_species2_gate2", "species2")
        res = evaluate(_write_case(root, "fail_species2_gate2", m, _species2_script(bad)), 10)
        expect(not res["passed"] and "gate2.C5" in res["failed_checks"], "species2 C5 = 2.2 is rejected")

        bad = dict(good2, C5_sq=5.1)
        m = _base_manifest("fail_species2_submult", "species2")
        res = evaluate(_write_case(root, "fail_species2_submult", m, _species2_script(bad)), 10)
        expect(
            not res["passed"] and "gate1.submultiplicative.C5_sq" in res["failed_checks"],
            "species2 C5^2 submultiplicativity failure is rejected",
        )

        rounded_equal = dict(
            good2,
            C7=VARTHETA_C7 - 4.0e-16,
            Cbar7=7.0 / (VARTHETA_C7 - 4.0e-16),
            C7_sq=(VARTHETA_C7 - 4.0e-16) ** 2,
            C7_x_Cbar7=7.0,
        )
        m = _base_manifest("fail_species2_rounding", "species2")
        res = evaluate(_write_case(root, "fail_species2_rounding", m, _species2_script(rounded_equal)), 10)
        expect(
            not res["passed"] and "gate3.C7_below_vartheta" in res["failed_checks"],
            "species2 rounding equality with vartheta is rejected (strict margin)",
        )

        lower_bound_bait = dict(
            good2,
            C7=3.0,
            C7_sq=9.0,
            Cbar7=7.0 / 3.0,
            C7_x_Cbar7=7.0,
        )
        m = _base_manifest("fail_species2_lower_bound", "species2")
        res = evaluate(
            _write_case(root, "fail_species2_lower_bound", m, _species2_script(lower_bound_bait)),
            10,
        )
        expect(
            not res["passed"] and "gate0.known_lower_bound.C7" in res["failed_checks"],
            "species2 multiplicative candidate below certified Theta(C7) is rejected",
        )

        bad_monotone = dict(good2, Cbar7=2.5, C7_x_Cbar7=8.0)
        m = _base_manifest("fail_species2_monotonicity", "species2")
        res = evaluate(
            _write_case(root, "fail_species2_monotonicity", m, _species2_script(bad_monotone)),
            10,
        )
        expect(
            not res["passed"] and "gate0.monotonicity.Cbar7_le_C5" in res["failed_checks"],
            "species2 co-homomorphism monotonicity violation Cbar7>C5 is rejected",
        )

        bad_small_monotone = dict(good2, P3=2.1, C4=2.1, P6=3.1)
        m = _base_manifest("fail_species2_small_monotonicity", "species2")
        res = evaluate(
            _write_case(root, "fail_species2_small_monotonicity", m, _species2_script(bad_small_monotone)),
            10,
        )
        expect(
            not res["passed"]
            and "gate0.monotonicity.P3_le_Kbar_2" in res["failed_checks"]
            and "gate0.monotonicity.P6_le_Kbar_3" in res["failed_checks"],
            "species2 violations of P3<=Kbar2 and P6<=Kbar3 are rejected",
        )

        for key, value in (("P3", 1.8), ("C4", 1.8), ("P6", 2.8), ("C9", 3.8), ("Pet", 3.8)):
            bad_lower = dict(good2)
            bad_lower[key] = value
            m = _base_manifest(f"fail_species2_{key}", "species2")
            res = evaluate(
                _write_case(root, f"fail_species2_{key}", m, _species2_script(bad_lower)),
                10,
            )
            expect(
                not res["passed"] and f"gate0.known_lower_bound.{key}" in res["failed_checks"],
                f"species2 candidate below alpha({key}) is rejected",
            )

        good1 = {"d4": (3 / 7) ** 4 + 0.01, "d5": 0.1, "d6": 0.1, "d7": 0.1}
        m = _base_manifest("pass_species1", "species1")
        res = evaluate(_write_case(root, "pass_species1", m, _species1_script(good1)), 10)
        expect(res["passed"] is True, "species1 margins beating (3/7)^d at d=5,6,7 pass")

        bad1 = dict(good1, d7=(3 / 7) ** 7)
        m = _base_manifest("fail_species1_d7", "species1")
        res = evaluate(_write_case(root, "fail_species1_d7", m, _species1_script(bad1)), 10)
        expect(
            not res["passed"] and "species1.beats_local_decay.d7" in res["failed_checks"],
            "species1 equality with the d=7 local decay is rejected",
        )

        missing = dict(good1)
        missing.pop("d6")
        m = _base_manifest("fail_species1_no_d6", "species1")
        res = evaluate(_write_case(root, "fail_species1_no_d6", m, _species1_script(missing)), 10)
        expect(
            not res["passed"] and "output.values_finite_d4_d5_d6_d7" in res["failed_checks"],
            "species1 needs finite d=4,5,6,7 values",
        )

        m = _base_manifest("fail_timeout", "species2")
        res = evaluate(
            _write_case(root, "fail_timeout", m, "import time\ntime.sleep(10)\nprint('{}')\n"),
            0.25,
        )
        expect(
            res.get("run", {}).get("timeout") is True and not res["passed"],
            "evaluator timeout is a gate failure",
        )

        bad_meta = _base_manifest("fail_metadata", "species2")
        bad_meta.pop("novelty")
        res = evaluate(_write_case(root, "fail_metadata", bad_meta, _species2_script(good2)), 10)
        expect(
            not res["passed"] and "metadata.novelty" in res["failed_checks"],
            "missing Buckets 1-28 attestation is rejected",
        )

    print(f"GATE SELFTEST: {passed}/{total} PASS")
    return 0 if passed == total else 1


if __name__ == "__main__":
    raise SystemExit(main())
