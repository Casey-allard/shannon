#!/opt/homebrew/opt/python@3.15/bin/python3
"""Self-tests for the tournament Species 1/2 gate (v8). No network, no GPU."""
from __future__ import annotations

import json
import math
import tempfile
from pathlib import Path

from verify_candidate import GATE_VERSION, PINNED_PYTHON, VARTHETA_C7, evaluate


def _base_manifest(cid: str, species: str, script_name: str = "evaluate.py", extra: dict | None = None) -> dict:
    m = {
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
    if extra:
        m.update(extra)
    return m


def _write_case(root: Path, cid: str, manifest: dict, script: str) -> Path:
    case = root / cid
    case.mkdir(parents=True, exist_ok=True)
    (case / manifest["script"]).write_text(script, encoding="utf-8")
    (case / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return case / "manifest.json"


def _species2_script(values: dict, extra_out: dict | None = None) -> str:
    payload = {"species": "species2", "values": values}
    if extra_out:
        payload.update(extra_out)
    return (
        "import json\n"
        f"payload = {json.dumps(payload)!r}\n"
        "print(json.dumps(json.loads(payload)))\n"
    )


def _species2_computed_script(values: dict, extra_out: dict | None = None) -> str:
    """Computed evaluator that passes AST anti-hardcoding screen (no literal keys dict)."""
    pairs = list(values.items())
    extra = extra_out or {}
    return (
        "import json\n"
        f"PAIRS = {pairs!r}\n"
        f"EXTRA = {json.dumps(extra)!r}\n"
        "def build():\n"
        "    out = {}\n"
        "    for k, v in PAIRS:\n"
        "        out[k] = float(v)\n"
        "    res = {'species': 'species2', 'values': out}\n"
        "    res.update(json.loads(EXTRA))\n"
        "    return res\n"
        "print(json.dumps(build()))\n"
    )


def _species1_script(values: dict, extra_out: dict | None = None) -> str:
    payload = {
        "species": "species1",
        "metric_name": "synthetic_margin",
        "direction": "higher_is_better",
        "values": values,
        "c5_control": {"d4": 0.0, "d5": 0.0, "d6": 0.0, "d7": 0.0},
        "is_certified_all_coords": True,
        "assumes_irrational_integer_size": False,
    }
    if extra_out:
        payload.update(extra_out)
    return (
        "import json\n"
        f"payload = {json.dumps(payload)!r}\n"
        "print(json.dumps(json.loads(payload)))\n"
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
        c9 = 4.25
        cbar9 = 9.0 / c9
        pet = 4.0
        petbar = 10.0 / pet
        good2 = {
            "K_2": 1.0,
            "Kbar_2": 2.0,
            "Kbar_3": 3.0,
            "Kbar_4": 4.0,
            "P3": 2.0,
            "C4": 2.0,
            "P6": 3.0,
            "C9": c9,
            "Cbar9": cbar9,
            "C13": math.sqrt(39.0),
            "Pet": pet,
            "Petbar": petbar,
            "C5": math.sqrt(5.0),
            "C7": c7,
            "Cbar7": c7c,
            "C5_sq": 5.0,
            "C7_sq": c7 * c7,
            "C9_sq": c9 * c9,
            "C7_x_Cbar7": c7 * c7c,
        }

        expect(GATE_VERSION == "2026-12-20-v8", "gate version is 2026-12-20-v8")

        m = _base_manifest("pass_species2", "species2")
        res = evaluate(_write_case(root, "pass_species2", m, _species2_computed_script(good2)), 10)
        expect(res["passed"] is True, "species2 computed valid table passes AST + v8")
        if PINNED_PYTHON.is_file():
            expect(res["run"]["python_executable"] == str(PINNED_PYTHON), "evaluator pinned to Python 3.15")

        # Hardcoded literal dict must FAIL AST screen when skip_ast_check=False.
        hardcoded_src = (
            "import json\n"
            "print(json.dumps({'species': 'species2', 'values': {\n"
            + ",\n".join(f"  {k!r}: {v!r}" for k, v in good2.items())
            + "}}))\n"
        )
        m = _base_manifest("fail_ast_hardcoded", "species2")
        res = evaluate(_write_case(root, "fail_ast_hardcoded", m, hardcoded_src), 10)
        expect(
            not res["passed"] and "code_audit.not_hardcoded_table" in res["failed_checks"],
            "hardcoded literal table fails AST anti-hardcoding screen",
        )

        # v7 regressions (skip_ast_check=True only for synthetic fixture payloads).
        bad = dict(good2, C5=2.2, C5_sq=2.2 * 2.2)
        res = evaluate(_write_case(root, "fail_c5", _base_manifest("fail_c5", "species2"), _species2_script(bad)), 10, skip_ast_check=True)
        expect(not res["passed"] and "gate2.C5" in res["failed_checks"], "species2 C5 = 2.2 is rejected")

        bad = dict(good2, C5_sq=5.1)
        res = evaluate(_write_case(root, "fail_submult", _base_manifest("fail_submult", "species2"), _species2_script(bad)), 10, skip_ast_check=True)
        expect(not res["passed"] and "gate1.submultiplicative.C5_sq" in res["failed_checks"], "species2 C5^2 submult failure is rejected")

        rounded_equal = dict(good2, C7=VARTHETA_C7 - 4.0e-16, Cbar7=7.0 / (VARTHETA_C7 - 4.0e-16), C7_sq=(VARTHETA_C7 - 4.0e-16) ** 2, C7_x_Cbar7=7.0)
        res = evaluate(_write_case(root, "fail_round", _base_manifest("fail_round", "species2"), _species2_script(rounded_equal)), 10, skip_ast_check=True)
        expect(not res["passed"] and "gate3.C7_below_vartheta" in res["failed_checks"], "species2 rounding equality with vartheta is rejected")

        lower_bait = dict(good2, C7=3.0, C7_sq=9.0, Cbar7=7.0 / 3.0, C7_x_Cbar7=7.0)
        res = evaluate(_write_case(root, "fail_lb", _base_manifest("fail_lb", "species2"), _species2_script(lower_bait)), 10, skip_ast_check=True)
        expect(not res["passed"] and "gate0.known_lower_bound.C7" in res["failed_checks"], "species2 C7 < Theta lower is rejected")

        # v8 new graph lower bounds & dualities.
        for key, val, expected_check in (
            ("K_2", 0.9, "gate0.known_lower_bound.K_2"),
            ("Cbar9", 1.9, "gate0.known_lower_bound.Cbar9"),
            ("C9", 4.2408, "gate0.known_lower_bound.C9"),
            ("C9_sq", 17.9, "gate0.known_lower_bound.C9_sq"),
            ("C13", 6.187, "gate0.known_lower_bound.C13"),
            ("Petbar", 1.9, "gate0.known_lower_bound.Petbar"),
        ):
            bad_v = dict(good2)
            bad_v[key] = val
            res = evaluate(_write_case(root, f"fail_v8_{key}", _base_manifest(f"fail_v8_{key}", "species2"), _species2_script(bad_v)), 10, skip_ast_check=True)
            expect(not res["passed"] and expected_check in res["failed_checks"], f"v8 {key}={val} rejected ({expected_check})")

        bad_mono = dict(good2, Cbar9=2.14, C9=9.0 / 2.14, C9_sq=(9.0 / 2.14) ** 2)
        res = evaluate(_write_case(root, "fail_cbar9_le_cbar7", _base_manifest("fail_cbar9_le_cbar7", "species2"), _species2_script(bad_mono)), 10, skip_ast_check=True)
        expect(not res["passed"] and "gate0.monotonicity.Cbar9_le_Cbar7" in res["failed_checks"], "v8 Cbar9 > Cbar7 rejected")

        bad_dual9 = dict(good2, C9=4.25, Cbar9=2.0, C9_sq=4.25 ** 2)
        res = evaluate(_write_case(root, "fail_c9_dual", _base_manifest("fail_c9_dual", "species2"), _species2_script(bad_dual9)), 10, skip_ast_check=True)
        expect(not res["passed"] and "complement_duality.C9_Cbar9" in res["failed_checks"], "v8 C9*Cbar9 < 9 rejected")

        bad_dual_pet = dict(good2, Pet=4.0, Petbar=2.1)
        res = evaluate(_write_case(root, "fail_pet_dual", _base_manifest("fail_pet_dual", "species2"), _species2_script(bad_dual_pet)), 10, skip_ast_check=True)
        expect(not res["passed"] and "complement_duality.Pet_Petbar" in res["failed_checks"], "v8 Pet*Petbar < 10 rejected")

        # Bucket 29..37 allowed in v8 metadata.
        m37 = _base_manifest("pass_bucket37", "species2")
        m37["novelty"]["closest_buckets"] = [29, 37]
        res = evaluate(_write_case(root, "pass_bucket37", m37, _species2_computed_script(good2)), 10)
        expect(res["passed"] is True, "v8 accepts Buckets 1..37 attestation")

        # CLARABEL receipt checks.
        bad_scs = {"solver_receipt": {"solver": "SCS", "status": "optimal", "min_dual_eig": -1e-12, "max_eq_residual": 1e-12, "duality_gap": 1e-12}}
        res = evaluate(_write_case(root, "fail_scs", _base_manifest("fail_scs", "species2"), _species2_script(good2, bad_scs)), 10, skip_ast_check=True)
        expect(not res["passed"] and "solver.clarabel_certified_receipt" in res["failed_checks"], "v8 rejects SCS solver_receipt")

        good_cl = {"solver_receipt": {"solver": "CLARABEL", "status": "optimal", "min_dual_eig": -1e-12, "max_eq_residual": 1e-12, "duality_gap": 1e-10}}
        res = evaluate(_write_case(root, "pass_clarabel", _base_manifest("pass_clarabel", "species2", extra={"uses_sdp": True}), _species2_computed_script(good2, good_cl)), 10)
        expect(res["passed"] is True, "v8 accepts certified CLARABEL solver_receipt")

        res = evaluate(_write_case(root, "fail_sdp_noreceipt", _base_manifest("fail_sdp_noreceipt", "species2", extra={"uses_sdp": True}), _species2_computed_script(good2)), 10)
        expect(not res["passed"] and "solver.clarabel_certified_receipt" in res["failed_checks"], "v8 rejects SDP candidate missing solver_receipt")

        # Species 1 tests (incl. C5 null-separation and certification flags).
        good1 = {"d4": (3 / 7) ** 4 + 0.01, "d5": 0.1, "d6": 0.1, "d7": 0.1}
        res = evaluate(_write_case(root, "pass_s1", _base_manifest("pass_s1", "species1"), _species1_script(good1)), 10, skip_ast_check=True)
        expect(res["passed"] is True, "v8 species1 passing C5 null + certified flags passes")

        bad_c5_pos = {"c5_control": {"d4": 0.015, "d5": 0.012, "d6": 0.008, "d7": 0.005}}
        res = evaluate(_write_case(root, "fail_s1_c5pos", _base_manifest("fail_s1_c5pos", "species1"), _species1_script(good1, bad_c5_pos)), 10, skip_ast_check=True)
        expect(not res["passed"] and "species1.c5_null_separation" in res["failed_checks"], "v8 species1 positive C5@sqrt(5) control rejected")

        bad_irr = {"assumes_irrational_integer_size": True}
        res = evaluate(_write_case(root, "fail_s1_irr", _base_manifest("fail_s1_irr", "species1"), _species1_script(good1, bad_irr)), 10, skip_ast_check=True)
        expect(not res["passed"] and "species1.no_irrational_size_assumption" in res["failed_checks"], "v8 species1 irrational |I| assumption rejected")

        bad1 = dict(good1, d7=(3 / 7) ** 7)
        res = evaluate(_write_case(root, "fail_s1_d7", _base_manifest("fail_s1_d7", "species1"), _species1_script(bad1)), 10, skip_ast_check=True)
        expect(not res["passed"] and "species1.beats_local_decay.d7" in res["failed_checks"], "species1 equality with d=7 local decay rejected")

        m = _base_manifest("fail_timeout", "species2")
        res = evaluate(_write_case(root, "fail_timeout", m, "import time\nfor _ in range(100):\n    time.sleep(0.1)\nprint('{}')\n"), 0.25)
        expect(res.get("run", {}).get("timeout") is True and not res["passed"], "evaluator timeout is a gate failure")

        bad_meta = _base_manifest("fail_metadata", "species2")
        bad_meta.pop("novelty")
        res = evaluate(_write_case(root, "fail_metadata", bad_meta, _species2_computed_script(good2)), 10)
        expect(not res["passed"] and "metadata.novelty" in res["failed_checks"], "missing Buckets 1-37 attestation rejected")

    print(f"GATE SELFTEST: {passed}/{total} PASS")
    return 0 if passed == total else 1


if __name__ == "__main__":
    raise SystemExit(main())
