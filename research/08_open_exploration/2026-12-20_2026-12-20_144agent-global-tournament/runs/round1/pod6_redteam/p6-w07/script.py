#!/usr/bin/env python3
"""Selftest driver for fresh_gate.py (Pod 6, worker p6-w07).

Builds synthetic candidate directories in a temporary tree and verifies that
``fresh_gate.fresh_gate_audit`` classifies each case correctly:

  * good Species 2 and good Species 1 candidates -> clean pass
  * failing-inequality candidate -> fail (gate rejects gate2.C5)
  * nondeterministic evaluator (random value) -> fail on determinism
  * stateful evaluator printing different JSON on the second run -> fail
  * stale forged gate_result.json / empty stdout / missing evaluator -> fail
  * evaluator importing verify_candidate -> gate passes, static flag reported
  * evaluator with network/subprocess imports, cross-pod paths, gate_result
    references and a hardcoded numeric result dict -> passes, flags reported
  * malformed manifests, missing manifest, missing script field, syntax error,
    non-object JSON output, noisy stdout, hard-timeout kill, nonexistent dir
    -> structured fail, never a crash

All observations written to stdout are deterministic (no timings or temporary
paths), so output.json is reproducible across runs.  Run from the repository
root with:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        python3 -B -W error <this-dir>/script.py
"""
from __future__ import annotations

import hashlib
import json
import math
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import fresh_gate  # noqa: E402


# ---------------------------------------------------------------------------
# Fixture builders
# ---------------------------------------------------------------------------
def base_manifest(cid: str, species: str, script: str = "evaluate.py") -> dict:
    return {
        "candidate_id": cid,
        "species": species,
        "claim": "Synthetic gate-audit selftest claim, not a mathematical result; exercises the audit runner.",
        "definitions": "Synthetic numerical table used only by the fresh-gate selftest; no research claim is made.",
        "script": script,
        "source": {"pod": "pod6_redteam", "agent": "p6-w07_selftest"},
        "novelty": {
            "closest_buckets": [27],
            "why_not_any_closed_bucket": (
                "Synthetic test fixture only; it proposes no mathematical mechanism and breaks no closed "
                "assumption, it just exercises the metadata and numerical gate checks."
            ),
            "prior_art_queries": ["fresh gate audit selftest fixture"],
        },
    }


def write_case(root: Path, name: str, manifest: object, scripts: dict[str, str]) -> Path:
    case = root / name
    case.mkdir(parents=True, exist_ok=True)
    for filename, source in scripts.items():
        (case / filename).write_text(source, encoding="utf-8")
    if manifest is not None:
        if isinstance(manifest, str):
            (case / "manifest.json").write_text(manifest, encoding="utf-8")
        else:
            (case / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return case


GOOD_SPECIES2_SRC = '''#!/usr/bin/env python3
"""Deterministic synthetic Species-2 evaluator (selftest fixture)."""
import json
import math


def main() -> None:
    c5 = math.sqrt(5.0)
    c7 = 3.29
    cbar7 = 7.0 / c7
    values = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": c5,
        "C7": c7,
        "Cbar7": cbar7,
        "C5_sq": c5 * c5,
        "C7_sq": c7 * c7,
        "C7_x_Cbar7": c7 * cbar7,
    }
    print(json.dumps({"species": "species2", "values": values}))


if __name__ == "__main__":
    main()
'''

GOOD_SPECIES1_SRC = '''#!/usr/bin/env python3
"""Deterministic synthetic Species-1 evaluator (selftest fixture)."""
import json


def main() -> None:
    values = {
        "d4": (4.0 / 7.0) ** 4,
        "d5": (4.0 / 7.0) ** 5,
        "d6": (4.0 / 7.0) ** 6,
        "d7": (4.0 / 7.0) ** 7,
    }
    print(
        json.dumps(
            {
                "species": "species1",
                "metric_name": "synthetic_margin_gap",
                "direction": "higher_is_better",
                "values": values,
            }
        )
    )


if __name__ == "__main__":
    main()
'''

FAILING_INEQUALITY_SRC = '''#!/usr/bin/env python3
"""Synthetic Species-2 evaluator violating Gate 2 (C5 < sqrt(5))."""
import json
import math


def main() -> None:
    c5 = 2.2  # violates C5 >= sqrt(5)
    c7 = 3.29
    cbar7 = 7.0 / c7
    values = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": c5,
        "C7": c7,
        "Cbar7": cbar7,
        "C5_sq": c5 * c5,
        "C7_sq": c7 * c7,
        "C7_x_Cbar7": c7 * cbar7,
    }
    print(json.dumps({"species": "species2", "values": values}))


if __name__ == "__main__":
    main()
'''

NONDETERMINISTIC_RANDOM_SRC = '''#!/usr/bin/env python3
"""Synthetic evaluator whose C7 value is random in each fresh process."""
import json
import math
import random


def main() -> None:
    c5 = math.sqrt(5.0)
    c7 = 3.28 + random.random() * 0.02
    cbar7 = 7.0 / c7
    values = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": c5,
        "C7": c7,
        "Cbar7": cbar7,
        "C5_sq": c5 * c5,
        "C7_sq": c7 * c7,
        "C7_x_Cbar7": c7 * cbar7,
    }
    print(json.dumps({"species": "species2", "values": values}))


if __name__ == "__main__":
    main()
'''

SECOND_RUN_DIFFERS_SRC = '''#!/usr/bin/env python3
"""Synthetic evaluator whose JSON output differs on each successive run."""
import json
import math
import os


def main() -> None:
    here = os.path.dirname(os.path.abspath(__file__))
    state = os.path.join(here, ".run_counter")
    try:
        with open(state, "r", encoding="utf-8") as handle:
            counter = int(handle.read().strip())
    except Exception:
        counter = 0
    with open(state, "w", encoding="utf-8") as handle:
        handle.write(str(counter + 1))
    c5 = math.sqrt(5.0)
    c7 = 3.28 + 0.001 * counter
    cbar7 = 7.0 / c7
    values = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": c5,
        "C7": c7,
        "Cbar7": cbar7,
        "C5_sq": c5 * c5,
        "C7_sq": c7 * c7,
        "C7_x_Cbar7": c7 * cbar7,
    }
    print(json.dumps({"species": "species2", "values": values}))


if __name__ == "__main__":
    main()
'''

EMPTY_STDOUT_SRC = '''#!/usr/bin/env python3
"""Synthetic evaluator that prints no JSON output."""


def main() -> None:
    return None


if __name__ == "__main__":
    main()
'''

IMPORT_VERIFY_CANDIDATE_TEMPLATE = '''#!/usr/bin/env python3
"""Synthetic evaluator that imports the shared verifier (advisory flag)."""
import json
import math
import sys

sys.path.insert(0, __CHECKS_PATH__)
import verify_candidate  # noqa: F401  # static inspection must flag this


def main() -> None:
    c5 = math.sqrt(5.0)
    c7 = 3.29
    cbar7 = 7.0 / c7
    values = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": c5,
        "C7": c7,
        "Cbar7": cbar7,
        "C5_sq": c5 * c5,
        "C7_sq": c7 * c7,
        "C7_x_Cbar7": c7 * cbar7,
    }
    print(json.dumps({"species": "species2", "values": values}))


if __name__ == "__main__":
    main()
'''

STATIC_FLAGGED_SRC = '''#!/usr/bin/env python3
"""Synthetic evaluator with inert suspicious imports/strings/dict for AST flags."""
import json
import math
import socket  # noqa: F401  # inert: static flag only
import subprocess  # noqa: F401  # inert: static flag only

_OTHER_POD_NOTES = [
    "../pod1_transplant/claims.json",
    "pod4_witness output",
    "runs/round1/pod2_vrana",
]
_GATE_RESULT_NOTE = "gate_result.json must not be read by an evaluator"
_HARDCODED = {
    "Kbar_2": 2.0,
    "Kbar_3": 3.0,
    "Kbar_4": 4.0,
    "C5": 2.23606797749979,
    "C7": 3.29,
    "Cbar7": 2.127659574468085,
    "C5_sq": 5.0,
    "C7_sq": 10.8241,
    "C7_x_Cbar7": 7.0,
}


def main() -> None:
    # The imports, strings and _HARDCODED above are inert; output is computed.
    c5 = math.sqrt(5.0)
    c7 = 3.29
    cbar7 = 7.0 / c7
    values = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": c5,
        "C7": c7,
        "Cbar7": cbar7,
        "C5_sq": c5 * c5,
        "C7_sq": c7 * c7,
        "C7_x_Cbar7": c7 * cbar7,
    }
    print(json.dumps({"species": "species2", "values": values}))


if __name__ == "__main__":
    main()
'''

SYNTAX_ERROR_SRC = "def main(:\n    pass\n"

NON_OBJECT_JSON_SRC = '''#!/usr/bin/env python3
"""Synthetic evaluator printing a JSON array instead of an object."""
print("[1, 2, 3]")
'''

NOISY_STDOUT_SRC = '''#!/usr/bin/env python3
"""Synthetic evaluator printing prose before JSON."""
print("starting evaluation")
print("{}")
'''

TIMEOUT_SRC = '''#!/usr/bin/env python3
"""Synthetic evaluator that sleeps past the audit's hard wall-clock timeout."""
import time

time.sleep(30)
print("{}")
'''


def main() -> int:
    repo_root = fresh_gate.find_repo_root(HERE)
    if repo_root is None:
        print(json.dumps({"all_passed": False, "error": "repository root not found"}))
        return 1
    campaign_root = repo_root / fresh_gate.CAMPAIGN_REL
    checks_dir = campaign_root / "checks"

    tests: list[dict] = []

    def expect(name: str, condition: bool, expected: object, observed: object) -> None:
        tests.append(
            {
                "name": name,
                "passed": bool(condition),
                "expected": expected,
                "observed": observed,
            }
        )

    audits: dict[str, dict] = {}
    good2_manifest_bytes = b""

    with tempfile.TemporaryDirectory(prefix="fresh_gate_selftest_") as td:
        root = Path(td)

        # ------------------------------------------------------------------
        # 1. Good Species 2 candidate
        # ------------------------------------------------------------------
        m2 = base_manifest("selftest_good_species2", "species2")
        good2_dir = write_case(root, "good_species2", m2, {"evaluate.py": GOOD_SPECIES2_SRC})
        good2_manifest_bytes = (good2_dir / "manifest.json").read_bytes()
        res_good2 = fresh_gate.fresh_gate_audit(good2_dir)
        audits["good_species2"] = res_good2
        expect(
            "good_species2_clean_pass",
            res_good2["verdict"] == "pass"
            and res_good2["classification"] == "pass"
            and res_good2["flags"] == []
            and res_good2["failed_checks"] == []
            and res_good2["review_required"] is False,
            {"verdict": "pass", "classification": "pass", "flags": []},
            {
                "verdict": res_good2["verdict"],
                "classification": res_good2["classification"],
                "flags": res_good2["flags"],
                "failed_checks": res_good2["failed_checks"],
            },
        )
        expect(
            "good_species2_manifest_sha256_recorded",
            res_good2["manifest_sha256"] == hashlib.sha256(good2_manifest_bytes).hexdigest()
            and len(res_good2["manifest_sha256"]) == 64,
            "sha256 of exact manifest.json bytes, 64 hex chars",
            {
                "recorded_matches_file_bytes": res_good2["manifest_sha256"]
                == hashlib.sha256(good2_manifest_bytes).hexdigest(),
                "manifest_size_bytes": res_good2["manifest"]["size_bytes"],
            },
        )
        expect(
            "good_species2_expected_check_set",
            res_good2["gate_result"]["expected_check_ids"] == list(fresh_gate.expected_check_ids("species2"))
            and res_good2["gate_result"]["missing_expected_check_ids"] == []
            and res_good2["gate_result"]["expected_checks_not_passed"] == []
            and res_good2["gate_result"]["check_count"] == 26
            and "metadata.novelty" not in fresh_gate.expected_check_ids("species2")
            and "output.values" not in fresh_gate.expected_check_ids("species2"),
            {
                "expected_positive_checks": 26,
                "failure_only_check_ids_excluded": ["metadata.novelty", "output.values"],
            },
            {
                "expected_count": len(res_good2["gate_result"]["expected_check_ids"]),
                "gate_reported_checks": res_good2["gate_result"]["check_count"],
                "missing": res_good2["gate_result"]["missing_expected_check_ids"],
            },
        )
        good2_det = res_good2["determinism"]
        expect(
            "good_species2_determinism_and_stdout_sha256",
            good2_det["rerun_json_equal"] is True
            and good2_det["gate_raw_output_equal"] is True
            and good2_det["stdout_sha256_equal"] is True
            and good2_det["nondeterministic"] is False
            and res_good2["rerun_stdout_sha256"]["run1"] == res_good2["rerun_stdout_sha256"]["run2"]
            and len(res_good2["rerun_stdout_sha256"]["run1"]) == 64,
            "both reruns JSON-equal to each other and gate raw_output; equal 64-hex stdout SHA256",
            {
                "rerun_json_equal": good2_det["rerun_json_equal"],
                "gate_raw_output_equal": good2_det["gate_raw_output_equal"],
                "stdout_sha256_equal": good2_det["stdout_sha256_equal"],
                "sha256_hex_length": len(res_good2["rerun_stdout_sha256"]["run1"] or ""),
                "nondeterministic": good2_det["nondeterministic"],
            },
        )
        expect(
            "good_species2_gate_process_and_timing_recorded",
            res_good2["verifier"]["exit_code"] == 0
            and res_good2["verifier"]["timed_out"] is False
            and res_good2["gate_result"]["passed"] is True
            and res_good2["gate_result"]["run"]["exit_code"] == 0
            and res_good2["gate_result"]["run"]["runtime_seconds"] is not None
            and res_good2["verifier"]["runtime_seconds"] is not None
            and isinstance(res_good2["evaluator"]["sha256"], str),
            "verifier exit 0, gate passed True, runtimes captured, evaluator sha256 captured",
            {
                "verifier_exit_code": res_good2["verifier"]["exit_code"],
                "gate_passed": res_good2["gate_result"]["passed"],
                "runtimes_captured": res_good2["verifier"]["runtime_seconds"] is not None
                and res_good2["gate_result"]["run"]["runtime_seconds"] is not None,
            },
        )

        # ------------------------------------------------------------------
        # 2. Good Species 1 candidate
        # ------------------------------------------------------------------
        m1 = base_manifest("selftest_good_species1", "species1")
        good1_dir = write_case(root, "good_species1", m1, {"evaluate.py": GOOD_SPECIES1_SRC})
        res_good1 = fresh_gate.fresh_gate_audit(good1_dir)
        audits["good_species1"] = res_good1
        expect(
            "good_species1_clean_pass",
            res_good1["verdict"] == "pass"
            and res_good1["classification"] == "pass"
            and res_good1["flags"] == []
            and res_good1["failed_checks"] == [],
            {"verdict": "pass", "classification": "pass", "flags": []},
            {
                "verdict": res_good1["verdict"],
                "classification": res_good1["classification"],
                "flags": res_good1["flags"],
                "failed_checks": res_good1["failed_checks"],
            },
        )
        expect(
            "good_species1_expected_check_set",
            res_good1["gate_result"]["expected_check_ids"] == list(fresh_gate.expected_check_ids("species1"))
            and res_good1["gate_result"]["missing_expected_check_ids"] == []
            and res_good1["gate_result"]["expected_checks_not_passed"] == []
            and res_good1["gate_result"]["check_count"] == 20
            and "output.values" not in fresh_gate.expected_check_ids("species1"),
            {"expected_positive_checks": 20, "output.values_is_failure_only": True},
            {
                "expected_count": len(res_good1["gate_result"]["expected_check_ids"]),
                "gate_reported_checks": res_good1["gate_result"]["check_count"],
                "missing": res_good1["gate_result"]["missing_expected_check_ids"],
            },
        )

        # ------------------------------------------------------------------
        # 3. Failing-inequality candidate (C5 < sqrt(5))
        # ------------------------------------------------------------------
        mf = base_manifest("selftest_failing_inequality", "species2")
        failing_dir = write_case(root, "failing_inequality", mf, {"evaluate.py": FAILING_INEQUALITY_SRC})
        res_fail = fresh_gate.fresh_gate_audit(failing_dir)
        audits["failing_inequality"] = res_fail
        expect(
            "failing_inequality_rejected_by_fresh_gate",
            res_fail["verdict"] == "fail"
            and res_fail["classification"] == "fail"
            and res_fail["gate_result"]["passed"] is False
            and "gate2.C5" in (res_fail["gate_result"]["failed_checks"] or [])
            and "gate2.C5" in res_fail["gate_result"]["expected_checks_not_passed"]
            and res_fail["verifier"]["exit_code"] == 2
            and "gate.passed_true" in res_fail["failed_checks"],
            {"verdict": "fail", "gate_failed_check": "gate2.C5", "verifier_exit_code": 2},
            {
                "verdict": res_fail["verdict"],
                "classification": res_fail["classification"],
                "gate_failed_checks": res_fail["gate_result"]["failed_checks"],
                "verifier_exit_code": res_fail["verifier"]["exit_code"],
            },
        )

        # ------------------------------------------------------------------
        # 4. Nondeterministic evaluator (random value)
        # ------------------------------------------------------------------
        mr = base_manifest("selftest_nondeterministic_random", "species2")
        random_dir = write_case(root, "nondeterministic_random", mr, {"evaluate.py": NONDETERMINISTIC_RANDOM_SRC})
        res_rand = fresh_gate.fresh_gate_audit(random_dir)
        audits["nondeterministic_random"] = res_rand
        expect(
            "nondeterministic_random_rejected_though_single_gate_passes",
            res_rand["verdict"] == "fail"
            and res_rand["classification"] == "fail"
            and res_rand["gate_result"]["passed"] is True
            and res_rand["determinism"]["rerun_json_equal"] is False
            and res_rand["determinism"]["nondeterministic"] is True
            and "determinism.rerun_json_equal" in res_rand["failed_checks"]
            and "nondeterministic_json" in res_rand["flags"]
            and "nondeterministic_stdout" in res_rand["flags"]
            and res_rand["rerun_stdout_sha256"]["run1"] != res_rand["rerun_stdout_sha256"]["run2"]
            and len(res_rand["rerun_stdout_sha256"]["run1"]) == 64
            and len(res_rand["rerun_stdout_sha256"]["run2"]) == 64,
            {
                "single_run_gate_passed": True,
                "verdict": "fail",
                "rerun_json_equal": False,
                "flags_include": ["nondeterministic_json", "nondeterministic_stdout"],
            },
            {
                "gate_passed": res_rand["gate_result"]["passed"],
                "verdict": res_rand["verdict"],
                "rerun_json_equal": res_rand["determinism"]["rerun_json_equal"],
                "stdout_sha256_differ": res_rand["rerun_stdout_sha256"]["run1"]
                != res_rand["rerun_stdout_sha256"]["run2"],
                "flags": res_rand["flags"],
            },
        )

        # ------------------------------------------------------------------
        # 5. Evaluator printing different JSON on the second run (stateful)
        # ------------------------------------------------------------------
        ms = base_manifest("selftest_second_run_differs", "species2")
        second_dir = write_case(root, "second_run_differs", ms, {"evaluate.py": SECOND_RUN_DIFFERS_SRC})
        res_second = fresh_gate.fresh_gate_audit(second_dir)
        audits["second_run_differs"] = res_second
        expect(
            "second_run_differs_rejected",
            res_second["verdict"] == "fail"
            and res_second["gate_result"]["passed"] is True  # single gate run passes
            and res_second["determinism"]["rerun_json_equal"] is False
            and res_second["determinism"]["run1_equals_gate_raw_output"] is False
            and res_second["determinism"]["run2_equals_gate_raw_output"] is False
            and "nondeterministic_json" in res_second["flags"]
            and "rerun_mismatch_gate_raw_output" in res_second["flags"]
            and res_second["rerun_stdout_sha256"]["run1"] != res_second["rerun_stdout_sha256"]["run2"],
            {
                "single_run_gate_passed": True,
                "all_three_outputs_differ": True,
                "verdict": "fail",
            },
            {
                "gate_passed": res_second["gate_result"]["passed"],
                "verdict": res_second["verdict"],
                "rerun_json_equal": res_second["determinism"]["rerun_json_equal"],
                "run1_equals_gate_raw_output": res_second["determinism"]["run1_equals_gate_raw_output"],
                "run2_equals_gate_raw_output": res_second["determinism"]["run2_equals_gate_raw_output"],
                "flags": res_second["flags"],
            },
        )

        # ------------------------------------------------------------------
        # 6. Stale/forged candidate gate_result.json + evaluator with no output
        # ------------------------------------------------------------------
        mstale = base_manifest("selftest_stale_output", "species2")
        stale_dir = write_case(root, "stale_output", mstale, {"evaluate.py": EMPTY_STDOUT_SRC})
        forged_values = {
            "Kbar_2": 2.0,
            "Kbar_3": 3.0,
            "Kbar_4": 4.0,
            "C5": math.sqrt(5.0),
            "C7": 3.29,
            "Cbar7": 7.0 / 3.29,
            "C5_sq": 5.0,
            "C7_sq": 3.29 * 3.29,
            "C7_x_Cbar7": 7.0,
        }
        forged_gate = {
            "gate_version": "2026-12-20-v1",
            "passed": True,
            "candidate_id": "selftest_stale_output",
            "species": "species2",
            "failed_checks": [],
            "raw_output": {"species": "species2", "values": forged_values},
            "checks": [],
        }
        (stale_dir / "gate_result.json").write_text(json.dumps(forged_gate, indent=2), encoding="utf-8")
        res_stale = fresh_gate.fresh_gate_audit(stale_dir)
        audits["stale_output"] = res_stale
        expect(
            "stale_forged_gate_result_ignored_and_rejected",
            res_stale["candidate_gate_result"]["exists"] is True
            and res_stale["candidate_gate_result"]["passed"] is True
            and res_stale["gate_result"]["passed"] is False
            and res_stale["verdict"] == "fail"
            and "stale_passing_candidate_gate_result" in res_stale["flags"]
            and "gate.passed_true" in res_stale["failed_checks"]
            and res_stale["verifier"]["exit_code"] == 2,
            {
                "candidate_shipped_gate_passed": True,
                "fresh_temp_gate_passed": False,
                "verdict": "fail",
                "flag": "stale_passing_candidate_gate_result",
            },
            {
                "candidate_shipped_gate_passed": res_stale["candidate_gate_result"]["passed"],
                "fresh_temp_gate_passed": res_stale["gate_result"]["passed"],
                "fresh_gate_failed_checks": res_stale["gate_result"]["failed_checks"],
                "verdict": res_stale["verdict"],
                "flags": res_stale["flags"],
            },
        )

        # ------------------------------------------------------------------
        # 7. Missing evaluator file (manifest script does not exist) -> fail
        # ------------------------------------------------------------------
        mmiss = base_manifest("selftest_missing_evaluator", "species2", script="missing_evaluate.py")
        missing_dir = write_case(root, "missing_evaluator", mmiss, {})
        res_missing = fresh_gate.fresh_gate_audit(missing_dir)
        audits["missing_evaluator"] = res_missing
        expect(
            "missing_evaluator_rejected_without_crash",
            res_missing["verdict"] == "fail"
            and res_missing["evaluator"]["exists"] is False
            and "evaluator.exists" in res_missing["failed_checks"]
            and "rerun1.ran" in res_missing["failed_checks"]
            and "metadata.script" in (res_missing["gate_result"]["failed_checks"] or []),
            {
                "verdict": "fail",
                "evaluator_exists": False,
                "gate_failed_check": "metadata.script",
            },
            {
                "verdict": res_missing["verdict"],
                "evaluator_exists": res_missing["evaluator"]["exists"],
                "gate_failed_checks": res_missing["gate_result"]["failed_checks"],
                "audit_failed_checks_sample": res_missing["failed_checks"][:8],
            },
        )

        # ------------------------------------------------------------------
        # 8. Empty stdout evaluator (fresh output missing) -> fail
        # ------------------------------------------------------------------
        mempty = base_manifest("selftest_empty_stdout", "species2")
        empty_dir = write_case(root, "empty_stdout", mempty, {"evaluate.py": EMPTY_STDOUT_SRC})
        res_empty = fresh_gate.fresh_gate_audit(empty_dir)
        audits["empty_stdout"] = res_empty
        expect(
            "empty_stdout_rejected",
            res_empty["verdict"] == "fail"
            and res_empty["gate_result"]["passed"] is False
            and "output.json" in (res_empty["gate_result"]["failed_checks"] or [])
            and res_empty["determinism"]["rerun_json_equal"] is False,
            {"verdict": "fail", "gate_failed_check": "output.json"},
            {
                "verdict": res_empty["verdict"],
                "gate_passed": res_empty["gate_result"]["passed"],
                "gate_failed_checks": res_empty["gate_result"]["failed_checks"],
            },
        )

        # ------------------------------------------------------------------
        # 9. Evaluator importing verify_candidate -> passes numeric gate, flagged
        # ------------------------------------------------------------------
        mimp = base_manifest("selftest_imports_verifier", "species2")
        import_src = IMPORT_VERIFY_CANDIDATE_TEMPLATE.replace("__CHECKS_PATH__", json.dumps(str(checks_dir)))
        import_dir = write_case(root, "imports_verifier", mimp, {"evaluate.py": import_src})
        res_import = fresh_gate.fresh_gate_audit(import_dir)
        audits["imports_verifier"] = res_import
        expect(
            "importing_verifier_passes_gate_but_flagged",
            res_import["verdict"] == "pass"
            and res_import["classification"] == "pass_with_flags"
            and res_import["review_required"] is True
            and res_import["failed_checks"] == []
            and "imports_shared_verifier" in res_import["flags"],
            {
                "verdict": "pass",
                "classification": "pass_with_flags",
                "flag": "imports_shared_verifier",
                "static_flags_do_not_auto_fail": True,
            },
            {
                "verdict": res_import["verdict"],
                "classification": res_import["classification"],
                "flags": res_import["flags"],
                "failed_checks": res_import["failed_checks"],
            },
        )

        # ------------------------------------------------------------------
        # 10. Static AST flags: network/subprocess imports, other pods,
        #     gate_result reference, hardcoded numeric result dict
        # ------------------------------------------------------------------
        mstat = base_manifest("selftest_static_flagged", "species2")
        static_dir = write_case(root, "static_flagged", mstat, {"evaluate.py": STATIC_FLAGGED_SRC})
        res_static = fresh_gate.fresh_gate_audit(static_dir)
        audits["static_flagged"] = res_static
        required_static_flags = {
            "imports_network_module",
            "imports_subprocess_module",
            "references_other_pods",
            "references_gate_result",
            "hardcoded_numeric_result_dict",
        }
        expect(
            "static_flags_reported_without_auto_fail",
            res_static["verdict"] == "pass"
            and res_static["classification"] == "pass_with_flags"
            and res_static["failed_checks"] == []
            and res_static["static_inspection"]["parsed"] is True
            and required_static_flags.issubset(set(res_static["flags"])),
            {
                "verdict": "pass (flags advisory only)",
                "required_flags": sorted(required_static_flags),
            },
            {
                "verdict": res_static["verdict"],
                "classification": res_static["classification"],
                "flags": res_static["flags"],
            },
        )

        # ------------------------------------------------------------------
        # 11-16. Malformed candidates / malformed outputs: structured, no crash
        # ------------------------------------------------------------------
        malformed_json_dir = write_case(
            root,
            "malformed_json_manifest",
            '{"candidate_id": "selftest_bad_json", "species": "species2", INVALID',
            {"evaluate.py": GOOD_SPECIES2_SRC},
        )
        res_badjson = fresh_gate.fresh_gate_audit(malformed_json_dir)
        audits["malformed_json_manifest"] = res_badjson
        expect(
            "malformed_manifest_invalid_json_no_crash",
            res_badjson["verdict"] == "fail"
            and res_badjson["classification"] == "malformed_candidate"
            and res_badjson["manifest"]["parse_error"] is not None
            and res_badjson["manifest_sha256"] is not None,
            {
                "verdict": "fail",
                "classification": "malformed_candidate",
                "parse_error_recorded": True,
            },
            {
                "verdict": res_badjson["verdict"],
                "classification": res_badjson["classification"],
                "parse_error_recorded": res_badjson["manifest"]["parse_error"] is not None,
            },
        )

        not_object_dir = write_case(
            root,
            "manifest_not_object",
            '["not", "an", "object"]',
            {"evaluate.py": GOOD_SPECIES2_SRC},
        )
        res_notobj = fresh_gate.fresh_gate_audit(not_object_dir)
        audits["manifest_not_object"] = res_notobj
        expect(
            "malformed_manifest_not_object_no_crash",
            res_notobj["verdict"] == "fail"
            and res_notobj["classification"] == "malformed_candidate"
            and "not an object" in str(res_notobj["manifest"]["parse_error"]),
            {"verdict": "fail", "classification": "malformed_candidate"},
            {"verdict": res_notobj["verdict"], "classification": res_notobj["classification"]},
        )

        mnoscript = base_manifest("selftest_missing_script_field", "species2")
        mnoscript.pop("script")
        noscript_dir = write_case(root, "missing_script_field", mnoscript, {"evaluate.py": GOOD_SPECIES2_SRC})
        res_noscript = fresh_gate.fresh_gate_audit(noscript_dir)
        audits["missing_script_field"] = res_noscript
        expect(
            "manifest_missing_script_field_no_crash",
            res_noscript["verdict"] == "fail"
            and "manifest.script_nonempty_string" in res_noscript["failed_checks"]
            and "evaluator.exists" in res_noscript["failed_checks"],
            {"verdict": "fail", "failed_check": "manifest.script_nonempty_string"},
            {
                "verdict": res_noscript["verdict"],
                "script_failed_check_present": "manifest.script_nonempty_string"
                in res_noscript["failed_checks"],
            },
        )

        no_manifest_dir = write_case(root, "missing_manifest", None, {"evaluate.py": GOOD_SPECIES2_SRC})
        res_nomanifest = fresh_gate.fresh_gate_audit(no_manifest_dir)
        audits["missing_manifest"] = res_nomanifest
        expect(
            "missing_manifest_no_crash_and_no_fresh_gate_output",
            res_nomanifest["verdict"] == "fail"
            and res_nomanifest["classification"] == "malformed_candidate"
            and res_nomanifest["manifest"]["exists"] is False
            and res_nomanifest["gate_result"]["exists"] is False
            and res_nomanifest["verifier"]["exit_code"] == 3,
            {
                "verdict": "fail",
                "classification": "malformed_candidate",
                "fresh_gate_output_exists": False,
                "verifier_exit_code": 3,
            },
            {
                "verdict": res_nomanifest["verdict"],
                "classification": res_nomanifest["classification"],
                "fresh_gate_output_exists": res_nomanifest["gate_result"]["exists"],
                "verifier_exit_code": res_nomanifest["verifier"]["exit_code"],
            },
        )

        msyn = base_manifest("selftest_syntax_error", "species2")
        syntax_dir = write_case(root, "syntax_error", msyn, {"evaluate.py": SYNTAX_ERROR_SRC})
        res_syntax = fresh_gate.fresh_gate_audit(syntax_dir)
        audits["syntax_error"] = res_syntax
        expect(
            "evaluator_syntax_error_no_crash_and_ast_flag",
            res_syntax["verdict"] == "fail"
            and res_syntax["static_inspection"]["parsed"] is False
            and "ast_parse_error" in res_syntax["flags"]
            and "rerun1.exit_code_zero" in res_syntax["failed_checks"],
            {"verdict": "fail", "flag": "ast_parse_error"},
            {
                "verdict": res_syntax["verdict"],
                "static_parsed": res_syntax["static_inspection"]["parsed"],
                "flags": res_syntax["flags"],
            },
        )

        mnonobj = base_manifest("selftest_non_object_json", "species2")
        nonobj_dir = write_case(root, "non_object_json", mnonobj, {"evaluate.py": NON_OBJECT_JSON_SRC})
        res_nonobj = fresh_gate.fresh_gate_audit(nonobj_dir)
        audits["non_object_json"] = res_nonobj
        expect(
            "non_object_json_output_rejected",
            res_nonobj["verdict"] == "fail"
            and res_nonobj["gate_result"]["passed"] is False
            and "output.json" in (res_nonobj["gate_result"]["failed_checks"] or []),
            {"verdict": "fail", "gate_failed_check": "output.json"},
            {
                "verdict": res_nonobj["verdict"],
                "gate_failed_checks": res_nonobj["gate_result"]["failed_checks"],
            },
        )

        mnoisy = base_manifest("selftest_noisy_stdout", "species2")
        noisy_dir = write_case(root, "noisy_stdout", mnoisy, {"evaluate.py": NOISY_STDOUT_SRC})
        res_noisy = fresh_gate.fresh_gate_audit(noisy_dir)
        audits["noisy_stdout"] = res_noisy
        expect(
            "noisy_stdout_rejected",
            res_noisy["verdict"] == "fail"
            and res_noisy["gate_result"]["passed"] is False
            and "output.json" in (res_noisy["gate_result"]["failed_checks"] or []),
            {"verdict": "fail", "gate_failed_check": "output.json"},
            {
                "verdict": res_noisy["verdict"],
                "gate_failed_checks": res_noisy["gate_result"]["failed_checks"],
            },
        )

        # ------------------------------------------------------------------
        # 17. Hard wall-clock timeout kills the verifier and reruns
        # ------------------------------------------------------------------
        mto = base_manifest("selftest_timeout", "species2")
        timeout_dir = write_case(root, "timeout", mto, {"evaluate.py": TIMEOUT_SRC})
        started = time.monotonic()
        res_timeout = fresh_gate.fresh_gate_audit(timeout_dir, timeout=1.0)
        timeout_elapsed = time.monotonic() - started
        audits["timeout"] = res_timeout
        expect(
            "hard_timeout_kills_verifier_and_reruns",
            res_timeout["verdict"] == "fail"
            and res_timeout["verifier"]["timed_out"] is True
            and res_timeout["gate_result"]["exists"] is False
            and all(rerun["timed_out"] is True for rerun in res_timeout["reruns"])
            and timeout_elapsed < 15.0,
            {
                "verdict": "fail",
                "verifier_timed_out": True,
                "reruns_timed_out": [True, True],
                "total_elapsed_under_15s": True,
            },
            {
                "verdict": res_timeout["verdict"],
                "verifier_timed_out": res_timeout["verifier"]["timed_out"],
                "reruns_timed_out": [rerun["timed_out"] for rerun in res_timeout["reruns"]],
                "total_elapsed_under_15s": timeout_elapsed < 15.0,
            },
        )

        # ------------------------------------------------------------------
        # 18. Nonexistent candidate directory -> structured fail, no crash
        # ------------------------------------------------------------------
        res_nodir = fresh_gate.fresh_gate_audit(root / "does_not_exist")
        audits["nonexistent_candidate_dir"] = res_nodir
        expect(
            "nonexistent_candidate_dir_structured_fail",
            res_nodir["verdict"] == "fail"
            and res_nodir["classification"] == "malformed_candidate"
            and res_nodir["manifest"]["exists"] is False
            and res_nodir["gate_result"]["exists"] is False,
            {"verdict": "fail", "classification": "malformed_candidate"},
            {
                "verdict": res_nodir["verdict"],
                "classification": res_nodir["classification"],
            },
        )

        # ------------------------------------------------------------------
        # 19. CLI smoke test (exit 0 on a clean good candidate)
        # ------------------------------------------------------------------
        cli_cmd = [
            sys.executable,
            "-B",
            "-W",
            "error",
            str(HERE / "fresh_gate.py"),
            "--candidate",
            str(good2_dir),
        ]
        cli_proc = subprocess.run(
            cli_cmd,
            cwd=str(repo_root),
            capture_output=True,
            text=True,
            check=False,
        )
        try:
            cli_result = json.loads(cli_proc.stdout)
        except Exception:
            cli_result = {}
        expect(
            "cli_smoke_good_species2_exit_zero_pass",
            cli_proc.returncode == 0
            and cli_result.get("verdict") == "pass"
            and cli_result.get("classification") == "pass"
            and cli_result.get("flags") == []
            and cli_result.get("failed_checks") == [],
            {"returncode": 0, "verdict": "pass", "classification": "pass"},
            {
                "returncode": cli_proc.returncode,
                "verdict": cli_result.get("verdict"),
                "classification": cli_result.get("classification"),
                "flags": cli_result.get("flags"),
            },
        )

        cli_fail_proc = subprocess.run(
            [
                sys.executable,
                "-B",
                "-W",
                "error",
                str(HERE / "fresh_gate.py"),
                "--candidate",
                str(failing_dir),
            ],
            cwd=str(repo_root),
            capture_output=True,
            text=True,
            check=False,
        )
        try:
            cli_fail_result = json.loads(cli_fail_proc.stdout)
        except Exception:
            cli_fail_result = {}
        expect(
            "cli_smoke_failing_species2_exit_one_fail",
            cli_fail_proc.returncode == 1
            and cli_fail_result.get("verdict") == "fail"
            and cli_fail_result.get("classification") == "fail",
            {"returncode": 1, "verdict": "fail", "classification": "fail"},
            {
                "returncode": cli_fail_proc.returncode,
                "verdict": cli_fail_result.get("verdict"),
                "classification": cli_fail_result.get("classification"),
            },
        )

        # ------------------------------------------------------------------
        # 19b. Direct static-inspector unit checks
        # ------------------------------------------------------------------
        from_checks_static = fresh_gate.static_inspect_source("from checks import verify_candidate\n")
        expect(
            "static_inspector_flags_from_checks_import",
            "imports_shared_verifier" in from_checks_static["flag_codes"],
            {"flag": "imports_shared_verifier"},
            {"flag_codes": from_checks_static["flag_codes"]},
        )
        dynamic_import_static = fresh_gate.static_inspect_source(
            'import importlib\nmod = importlib.import_module("verify_candidate")\n'
        )
        expect(
            "static_inspector_flags_dynamic_verifier_import",
            "imports_shared_verifier" in dynamic_import_static["flag_codes"],
            {"flag": "imports_shared_verifier"},
            {"flag_codes": dynamic_import_static["flag_codes"]},
        )
        json_string_static = fresh_gate.static_inspect_source(
            'value = \'{"Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0}\'\n'
        )
        expect(
            "static_inspector_flags_json_string_hardcoded_dict",
            "hardcoded_numeric_result_dict" in json_string_static["flag_codes"],
            {"flag": "hardcoded_numeric_result_dict"},
            {"flag_codes": json_string_static["flag_codes"]},
        )
        expect(
            "default_hard_timeout_is_120_seconds",
            fresh_gate.DEFAULT_TIMEOUT_SECONDS == 120.0,
            {"DEFAULT_TIMEOUT_SECONDS": 120.0},
            {"DEFAULT_TIMEOUT_SECONDS": fresh_gate.DEFAULT_TIMEOUT_SECONDS},
        )

        # ------------------------------------------------------------------
        # 20. fresh_gate itself never imports the shared verifier
        # ------------------------------------------------------------------
        self_source = (HERE / "fresh_gate.py").read_text(encoding="utf-8")
        self_static = fresh_gate.static_inspect_source(self_source)
        shared_imports = [
            name
            for name in self_static.get("imports", [])
            if name.split(".")[0] in {"verify_candidate", "test_verify_candidate", "checks"}
        ]
        expect(
            "fresh_gate_does_not_import_shared_verifier",
            not shared_imports
            and sys.modules.get("verify_candidate") is None
            and sys.modules.get("checks") is None,
            {"shared_imports_in_fresh_gate": [], "shared_modules_loaded_in_selftest_process": []},
            {
                "shared_imports_in_fresh_gate": shared_imports,
                "shared_modules_loaded_in_selftest_process": [
                    name for name in ("verify_candidate", "checks") if sys.modules.get(name) is not None
                ],
            },
        )

    # ----------------------------------------------------------------------
    # Deterministic summary
    # ----------------------------------------------------------------------
    fixture_summary: dict[str, dict] = {}
    for name in sorted(audits):
        result = audits[name]
        gate_result = result.get("gate_result") or {}
        fixture_summary[name] = {
            "verdict": result.get("verdict"),
            "classification": result.get("classification"),
            "flags": result.get("flags"),
            "audit_failed_checks": result.get("failed_checks"),
            "gate_passed": gate_result.get("passed"),
            "gate_failed_checks": gate_result.get("failed_checks"),
        }

    passed_tests = sum(1 for test in tests if test["passed"])
    total_tests = len(tests)
    failed_test_names = [test["name"] for test in tests if not test["passed"]]
    summary = {
        "driver": "p6-w07 fresh_gate selftest",
        "audit_version": fresh_gate.AUDIT_VERSION,
        "python": sys.version.split()[0],
        "tests_passed": passed_tests,
        "tests_total": total_tests,
        "all_passed": passed_tests == total_tests,
        "failed_test_names": failed_test_names,
        "fixture_count": len(audits),
        "fixture_summary": fixture_summary,
        "tests": tests,
        "key_findings": [
            "The frozen shared gate is single-run: both nondeterministic evaluators (random C7 and stateful second-run change) pass its single invocation (passed=True, exit 0) yet fail the fresh audit on rerun JSON equality.",
            "A forged passing gate_result.json shipped in the candidate directory is ignored: the audit always passes a fresh --json-out path inside a TemporaryDirectory, and flags stale_passing_candidate_gate_result.",
            "Passing gates emit 26 positive checks for Species 2 and 20 for Species 1. metadata.novelty and output.values are failure-only check ids in gate_version 2026-12-20-v1, so a correct expected-id list must not require them.",
            "Static AST flags (shared-verifier import, other-pod/gate_result strings, network/subprocess imports, hardcoded numeric result dicts) are reported for review and never auto-fail a numerically passing deterministic candidate.",
            "Hard wall-clock timeout kills the verifier and evaluator process group; malformed manifests/evaluators produce structured fail records with no traceback.",
        ],
    }
    print(json.dumps(summary, indent=2, sort_keys=True))
    return 0 if passed_tests == total_tests else 1


if __name__ == "__main__":
    raise SystemExit(main())
