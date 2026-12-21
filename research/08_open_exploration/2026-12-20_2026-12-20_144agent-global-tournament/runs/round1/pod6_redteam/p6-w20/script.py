#!/usr/bin/env python3
"""Mutation-testing audit of the shared gate selftest (p6-w20).

Reads checks/verify_candidate.py and checks/test_verify_candidate.py as TEXT,
copies them into a fresh temporary directory, applies one single-point textual
mutant at a time to the copied gate, and runs
    python3 -B -W error test_verify_candidate.py
with cwd = the mutant directory so that the selftest's
    from verify_candidate import evaluate
imports the mutant copy.  The repository originals are never modified.

Output: one deterministic JSON document on stdout.
"""
from __future__ import annotations

import ast
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN_ROOT = HERE.parents[3]  # .../runs/round1/pod6_redteam/p6-w20 -> campaign root

EXPECTED_ASSERTIONS = [
    "species2 fully valid synthetic table passes",
    "species2 C5 = 2.2 is rejected",
    "species2 C5^2 submultiplicativity failure is rejected",
    "species1 margins beating (3/7)^d at d=5,6,7 pass",
    "species1 equality with the d=7 local decay is rejected",
    "species1 needs finite d=4,5,6,7 values",
    "evaluator timeout is a gate failure",
    "missing Buckets 1-28 attestation is rejected",
]

# Each mutant is a SINGLE exact substring replacement on the gate source.
# `old` must occur exactly once in the unmutated verify_candidate.py.
MUTANTS = [
    {
        "id": "M01",
        "target": "metadata.claim length",
        "old": "len(claim.strip()) >= 20",
        "new": "len(claim.strip()) >= 0",
        "coverage_gap": (
            "No selftest supplies a claim shorter than 20 characters, a blank claim, or a "
            "non-string claim; relaxing the minimum to 0 leaves all 8 tests green."
        ),
        "recommended_test": (
            "Add species2 cases with claim='too short' and claim='   ' and require "
            "'metadata.claim' in failed_checks."
        ),
    },
    {
        "id": "M02",
        "target": "metadata.definitions length",
        "old": "len(definitions.strip()) >= 20",
        "new": "len(definitions.strip()) >= 0",
        "coverage_gap": (
            "No selftest supplies short or missing definitions; relaxing the minimum to 0 "
            "leaves all 8 tests green."
        ),
        "recommended_test": (
            "Add cases with definitions='x' and with definitions removed from the manifest; "
            "require 'metadata.definitions' in failed_checks."
        ),
    },
    {
        "id": "M03",
        "target": "metadata.source pod/agent",
        "old": 'and bool(source.get("agent", "").strip())',
        "new": "and True",
        "coverage_gap": (
            "No selftest omits source.agent or source.pod, or supplies blank/non-string "
            "values; removing the source.agent non-empty requirement leaves all 8 tests green."
        ),
        "recommended_test": (
            "Add cases removing source.agent, removing source.pod, and setting each to "
            "'   '; require 'metadata.source' in failed_checks."
        ),
    },
    {
        "id": "M04",
        "target": "metadata.closest_buckets range",
        "old": "1 <= x <= 28 for x in closest",
        "new": "1 <= x <= 999 for x in closest",
        "coverage_gap": (
            "No selftest tests closest_buckets outside 1..28, empty lists, bools, or "
            "non-integers; allowing up to 999 leaves all 8 tests green."
        ),
        "recommended_test": (
            "Add cases with closest_buckets=[0], [29], [], and [True]; require "
            "'metadata.closest_buckets' in failed_checks for each."
        ),
    },
    {
        "id": "M05",
        "target": "metadata.why_not length",
        "old": "len(why.strip()) >= 40",
        "new": "len(why.strip()) >= 0",
        "coverage_gap": (
            "No selftest uses a short or blank why_not_any_closed_bucket; relaxing the "
            "minimum to 0 leaves all 8 tests green."
        ),
        "recommended_test": (
            "Add a case with why_not_any_closed_bucket='x' and require "
            "'metadata.why_not_closed' in failed_checks."
        ),
    },
    {
        "id": "M06",
        "target": "metadata.prior_art_queries",
        "old": "len(queries) > 0",
        "new": "len(queries) >= 0",
        "coverage_gap": (
            "No selftest uses an empty prior_art_queries list or a blank/non-string query; "
            "accepting [] leaves all 8 tests green."
        ),
        "recommended_test": (
            "Add cases with prior_art_queries=[] and [''] and require "
            "'metadata.prior_art_queries' in failed_checks."
        ),
    },
    {
        "id": "M07",
        "target": "species normalisation (case folding)",
        "old": 'text = str(raw).strip().lower().replace("-", "_").replace(" ", "_")',
        "new": 'text = str(raw).strip().replace("-", "_").replace(" ", "_")',
        "coverage_gap": (
            "All selftest outputs spell species exactly as lowercase 'species1'/'species2'; "
            "removing .lower() still normalises them, so uppercase variants are untested."
        ),
        "recommended_test": (
            "Add species2/species1 outputs with species='SPECIES_2' and ' Species-1 ' that "
            "must pass, and with species='species3' that must fail metadata.species."
        ),
    },
    {
        "id": "M08",
        "target": "species normalisation (species2 alias)",
        "old": 'if text in {"species2", "species_2", "2", "multiplicative_functional", "multiplicative"}:',
        "new": 'if text in {"species_two", "species_2", "2", "multiplicative_functional", "multiplicative"}:',
        "coverage_gap": None,
        "recommended_test": None,
    },
    {
        "id": "M09",
        "target": "script existence check",
        "old": '"metadata.script",\n        script.is_file(),',
        "new": '"metadata.script",\n        True,',
        "coverage_gap": (
            "No selftest references a missing script path, an empty script string, or a "
            "non-string script; marking the existence check always true leaves all 8 tests green."
        ),
        "recommended_test": (
            "Add cases with script='missing.py', script='', and script=123; require "
            "'metadata.script' in failed_checks and that no evaluator is run."
        ),
    },
    {
        "id": "M10",
        "target": "runtime exit code",
        "old": 'run_meta.get("exit_code") == 0 and not run_meta.get("timeout", False),',
        "new": "True,",
        "coverage_gap": (
            "No selftest evaluator exits nonzero: every fixture exits 0 and the timeout "
            "fixture still fails via output.json. Removing the exit_code==0 requirement "
            "leaves all 8 tests green."
        ),
        "recommended_test": (
            "Add an evaluator that prints a valid species2 JSON object and then calls "
            "sys.exit(1); require 'runtime.exited_zero' in failed_checks."
        ),
    },
    {
        "id": "M11",
        "target": "runtime within 60 seconds",
        "old": 'run_meta.get("runtime_seconds", timeout + 1) <= 60.0,',
        "new": 'run_meta.get("runtime_seconds", timeout + 1) <= 600.0,',
        "coverage_gap": (
            "No selftest measures the 60-second wall-clock cap; the timeout test passes "
            "timeout=0.25 and only asserts run.timeout. Relaxing <=60 to <=600 leaves all "
            "8 tests green."
        ),
        "recommended_test": (
            "Monkeypatch verify_candidate.time.monotonic to report start t and t+61 for an "
            "instant evaluator, then require 'runtime.within_60_seconds' in failed_checks; "
            "also pin that exactly 60.0 passes and 60.0+epsilon fails."
        ),
    },
    {
        "id": "M12",
        "target": "output JSON parsing (top-level object)",
        "old": "if not isinstance(parsed, dict):",
        "new": "if False:",
        "coverage_gap": (
            "No selftest emits malformed JSON, empty stdout, or a non-object JSON value "
            "(list/string/number); dropping the top-level-dict rejection leaves all 8 tests "
            "green (a non-dict output can then raise AttributeError inside _checks_species2)."
        ),
        "recommended_test": (
            "Add evaluators printing 'not json', '', and '[1,2]'; require evaluate not to "
            "raise and to put 'output.json' in failed_checks."
        ),
    },
    {
        "id": "M13",
        "target": "species2 key presence",
        "old": "all(k in values for k in SPECIES2_KEYS),",
        "new": "all(k in values for k in SPECIES2_KEYS[:4]),",
        "coverage_gap": (
            "No selftest omits a required species2 graph key; weakening output.values_present "
            "to only the first four keys leaves all 8 tests green (output.values_finite still "
            "rejects missing keys, but the presence check id itself is untested)."
        ),
        "recommended_test": (
            "For each key in SPECIES2_KEYS, drop that key and require "
            "'output.values_present' in failed_checks, separately from non-numeric values."
        ),
    },
    {
        "id": "M14",
        "target": "finite-number check",
        "old": "return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))",
        "new": "return isinstance(x, (int, float)) and not isinstance(x, bool)",
        "coverage_gap": (
            "No selftest supplies NaN, Infinity, -Infinity, bool, or string values; removing "
            "math.isfinite accepts NaN/Infinity (Python json accepts those tokens by default) "
            "and leaves all 8 tests green."
        ),
        "recommended_test": (
            "Add species2 values containing float('nan'), float('inf'), True, and '2.0' "
            "(json.dumps permits NaN/Infinity) and require 'output.values_finite' in "
            "failed_checks."
        ),
    },
    {
        "id": "M15",
        "target": "Kbar lower bound direction",
        "old": "v[key] >= m - 1e-12,",
        "new": "v[key] <= m - 1e-12,",
        "coverage_gap": None,
        "recommended_test": None,
    },
    {
        "id": "M16",
        "target": "submultiplicativity direction (<= flipped to >=)",
        "old": "v[lhs_key] <= rhs + 1e-12,",
        "new": "v[lhs_key] >= rhs + 1e-12,",
        "coverage_gap": None,
        "recommended_test": None,
    },
    {
        "id": "M17",
        "target": "C5 threshold",
        "old": 'v["C5"] >= SQRT5 - 1e-12,',
        "new": 'v["C5"] >= 0.0,',
        "coverage_gap": None,
        "recommended_test": None,
    },
    {
        "id": "M18",
        "target": "C7 strictness (< relaxed to <=)",
        "old": 'v["C7"] < VARTHETA_C7,',
        "new": 'v["C7"] <= VARTHETA_C7,',
        "coverage_gap": (
            "No selftest probes equality at C7 = vartheta(C7); all test tables are strictly "
            "below or far above the threshold, so relaxing < to <= leaves all 8 tests green."
        ),
        "recommended_test": (
            "Add a species2 table with C7=VARTHETA_C7, Cbar7=VARTHETA_C7_COMP+0.01 and "
            "consistent squares/products; require 'gate3.C7_below_vartheta' in failed_checks."
        ),
    },
    {
        "id": "M19",
        "target": "Cbar7 strictness (> relaxed to >=)",
        "old": 'v["Cbar7"] > VARTHETA_C7_COMP,',
        "new": 'v["Cbar7"] >= VARTHETA_C7_COMP,',
        "coverage_gap": (
            "No selftest probes equality at Cbar7 = vartheta(Cbar7); relaxing > to >= "
            "leaves all 8 tests green."
        ),
        "recommended_test": (
            "Add a species2 table with Cbar7=VARTHETA_C7_COMP exactly and C7=3.5 (so the "
            "product >=7 and the C7 check itself fails); require "
            "'gate3.Cbar7_above_vartheta' in failed_checks."
        ),
    },
    {
        "id": "M20",
        "target": "complement duality check removed",
        "old": "prod >= 7.0 - 1e-9,",
        "new": "True,",
        "coverage_gap": (
            "No selftest has a table with C7<vartheta(C7) and Cbar7>vartheta(Cbar7) while "
            "C7*Cbar7<7 (the passing fixture has product exactly 7); removing the "
            "complement-duality check leaves all 8 tests green."
        ),
        "recommended_test": (
            "Add a species2 table with C7=3.2, Cbar7=2.12 (product 6.784<7, both strict "
            "Gate-3 inequalities satisfied) and all other keys valid; require "
            "'complement_duality.C7_Cbar7' in failed_checks."
        ),
    },
    {
        "id": "M21",
        "target": "species1 metric_name",
        "old": "isinstance(metric_name, str) and len(metric_name.strip()) >= 5,",
        "new": "isinstance(metric_name, str) and len(metric_name.strip()) >= 0,",
        "coverage_gap": (
            "No selftest uses a missing, empty, one-character, or non-string metric_name; "
            "relaxing the >=5 check to >=0 leaves all 8 tests green."
        ),
        "recommended_test": (
            "Add species1 outputs omitting metric_name and with metric_name='x' and 123; "
            "require 'output.metric_name' in failed_checks."
        ),
    },
    {
        "id": "M22",
        "target": "species1 direction",
        "old": 'direction in {"higher_is_better", "higher", "higher_is_better_nonnegative"},',
        "new": 'direction in {"higher_is_better", "higher", "higher_is_better_nonnegative", "lower_is_better"},',
        "coverage_gap": (
            "No selftest supplies a wrong or mixed-case direction; adding 'lower_is_better' "
            "to the accepted set leaves all 8 tests green."
        ),
        "recommended_test": (
            "Add species1 outputs with direction='lower_is_better' and direction=''; require "
            "'output.direction' in failed_checks, and optionally check 'HIGHER_IS_BETTER' "
            "normalises to accepted."
        ),
    },
    {
        "id": "M23",
        "target": "d=5/6/7 strict > baseline",
        "old": "value > baseline,",
        "new": "value >= baseline,",
        "coverage_gap": None,
        "recommended_test": None,
    },
    {
        "id": "M24",
        "target": "missing-dim handling",
        "old": "        return values[key]\n    return None",
        "new": "        return values[key]\n    return 0.0",
        "coverage_gap": None,
        "recommended_test": None,
    },
    {
        "id": "M25",
        "target": "tolerance 1e-12 -> 1e-6 (submultiplicativity)",
        "old": "v[lhs_key] <= rhs + 1e-12,",
        "new": "v[lhs_key] <= rhs + 1e-6,",
        "coverage_gap": (
            "No selftest places a value inside the 1e-12..1e-6 tolerance band; relaxing the "
            "submultiplicativity tolerance to 1e-6 leaves all 8 tests green (C5_sq=5.1 has "
            "excess 0.1, far outside both bounds)."
        ),
        "recommended_test": (
            "Add species2 tables with C7_sq=C7*C7+5e-7 (must fail "
            "'gate1.submultiplicative.C7_sq') and C7_sq=C7*C7+5e-13 (must pass), pinning the "
            "1e-12 tolerance; add analogous Kbar/C5 boundary probes."
        ),
    },
    {
        "id": "M26",
        "target": "runtime timeout flag",
        "old": '"timeout": True,',
        "new": '"timeout": False,',
        "coverage_gap": None,
        "recommended_test": None,
    },
]


def _find_checks_dir() -> Path:
    """Locate the checks/ directory containing the frozen gate and its selftest."""
    for base in (HERE, *HERE.parents):
        for cand in (
            base / "checks",
            base / "research" / "08_open_exploration"
            / "2026-12-20_2026-12-20_144agent-global-tournament" / "checks",
        ):
            if (cand / "verify_candidate.py").is_file() and (
                cand / "test_verify_candidate.py"
            ).is_file():
                return cand.resolve()
    raise FileNotFoundError("cannot locate checks/verify_candidate.py and test_verify_candidate.py")


def _sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _run_suite(gate_src: str, test_src: str, env: dict[str, str]) -> dict:
    """Copy gate+test into a fresh tempdir and run the selftest there."""
    with tempfile.TemporaryDirectory(prefix="p6w20_mut_") as td:
        tmp = Path(td)
        (tmp / "verify_candidate.py").write_text(gate_src, encoding="utf-8")
        (tmp / "test_verify_candidate.py").write_text(test_src, encoding="utf-8")
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", "test_verify_candidate.py"],
            cwd=str(tmp),
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
            check=False,
        )
    stdout_lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    stderr_lines = [ln for ln in proc.stderr.splitlines() if ln.strip()]
    pass_lines = [ln for ln in stdout_lines if ln.startswith("PASS ")]
    final_line = next(
        (ln for ln in reversed(stdout_lines) if "GATE SELFTEST:" in ln), None
    )
    return {
        "returncode": proc.returncode,
        "stdout": proc.stdout,
        "stderr": proc.stderr,
        "pass_lines": pass_lines,
        "final_line": final_line,
        "stdout_tail": stdout_lines[-1] if stdout_lines else "",
        "stderr_tail": stderr_lines[-1] if stderr_lines else "",
    }


def main() -> int:
    if not EXPECTED_ASSERTIONS or len(EXPECTED_ASSERTIONS) != 8:
        raise RuntimeError("selftest assertion inventory must contain 8 entries")

    checks_dir = _find_checks_dir()
    gate_path = checks_dir / "verify_candidate.py"
    test_path = checks_dir / "test_verify_candidate.py"
    gate_src = gate_path.read_text(encoding="utf-8")
    test_src = test_path.read_text(encoding="utf-8")
    gate_sha_before = _sha256_text(gate_src)
    test_sha_before = _sha256_text(test_src)

    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    # ---- Sanity: unmutated copy must pass 8/8 -------------------------------
    sanity_run = _run_suite(gate_src, test_src, env)
    sanity_total = None
    if sanity_run["final_line"]:
        match = re.search(r"GATE SELFTEST:\s*(\d+)/(\d+)\s*PASS", sanity_run["final_line"])
        if match:
            sanity_total = {"passed": int(match.group(1)), "total": int(match.group(2))}
    sanity_ok = (
        sanity_run["returncode"] == 0
        and len(sanity_run["pass_lines"]) == 8
        and sanity_total == {"passed": 8, "total": 8}
    )
    if not sanity_ok:
        raise RuntimeError(
            "sanity failure: unmutated gate did not pass 8/8: "
            f"rc={sanity_run['returncode']} final={sanity_run['final_line']!r}"
        )

    records = []
    for mutant in MUTANTS:
        old = mutant["old"]
        new = mutant["new"]
        occurrences = gate_src.count(old)
        applied = occurrences == 1
        mutated = gate_src.replace(old, new, 1) if applied else gate_src
        try:
            ast.parse(mutated)
            syntax_ok = True
        except SyntaxError:
            syntax_ok = False

        if not applied:
            records.append(
                {
                    "id": mutant["id"],
                    "target": mutant["target"],
                    "old": old,
                    "new": new,
                    "applied": False,
                    "occurrences": occurrences,
                    "syntax_ok": syntax_ok,
                    "outcome": "NOT_APPLIED",
                    "killed": False,
                    "selftest_returncode": None,
                    "selftest_passes": 0,
                    "failed_assertion_index": None,
                    "failed_assertion_message": None,
                    "stdout_tail": None,
                    "stderr_tail": None,
                    "coverage_gap": mutant["coverage_gap"],
                    "recommended_test": mutant["recommended_test"],
                }
            )
            continue

        run = _run_suite(mutated, test_src, env)
        killed = run["returncode"] != 0
        outcome = "KILLED" if killed else "SURVIVED"
        assertion_message = None
        assertion_index = None
        for ln in reversed(run["stderr"].splitlines()):
            stripped = ln.strip()
            if stripped.startswith("AssertionError: "):
                assertion_message = stripped[len("AssertionError: "):]
                break
        if killed and assertion_message in EXPECTED_ASSERTIONS:
            assertion_index = EXPECTED_ASSERTIONS.index(assertion_message) + 1
        elif killed:
            assertion_index = len(run["pass_lines"]) + 1
        records.append(
            {
                "id": mutant["id"],
                "target": mutant["target"],
                "old": old,
                "new": new,
                "applied": True,
                "occurrences": occurrences,
                "syntax_ok": syntax_ok,
                "outcome": outcome,
                "killed": killed,
                "selftest_returncode": run["returncode"],
                "selftest_passes": len(run["pass_lines"]),
                "failed_assertion_index": assertion_index,
                "failed_assertion_message": assertion_message,
                "stdout_tail": run["stdout_tail"],
                "stderr_tail": run["stderr_tail"],
                "coverage_gap": None if killed else mutant["coverage_gap"],
                "recommended_test": None if killed else mutant["recommended_test"],
            }
        )

    # Confirm originals were not modified (we only ever read them as text).
    gate_sha_after = _sha256_text(gate_path.read_text(encoding="utf-8"))
    test_sha_after = _sha256_text(test_path.read_text(encoding="utf-8"))
    originals_unchanged = (
        gate_sha_after == gate_sha_before and test_sha_after == test_sha_before
    )

    applied_records = [r for r in records if r["applied"]]
    killed_records = [r for r in applied_records if r["killed"]]
    survived_records = [r for r in applied_records if not r["killed"]]
    total = len(applied_records)
    killed_n = len(killed_records)
    survived_n = len(survived_records)
    score = (killed_n / total) if total else 0.0

    report = {
        "audit": "p6-w20 mutation testing of the shared gate selftest (coverage-gap audit)",
        "agent": "p6-w20",
        "pod": "pod6_redteam",
        "subteam": "redteam",
        "method": {
            "description": (
                "Copy verify_candidate.py and test_verify_candidate.py into a fresh tempdir, "
                "apply exactly one substring replacement to the copied gate, run the copied "
                "selftest as a subprocess with cwd=tempdir."
            ),
            "selftest_command": [sys.executable, "-B", "-W", "error", "test_verify_candidate.py"],
            "python_executable": sys.executable,
            "environment": {"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1"},
            "mutants_designed": len(MUTANTS),
            "mutants_applied": total,
            "single_point_textual_mutants": True,
            "originals_modified": False,
        },
        "source_files": {
            "checks_dir_resolved": str(checks_dir),
            "checks_dir_relative_to_campaign_root": (
                str(checks_dir.relative_to(CAMPAIGN_ROOT))
                if checks_dir.is_relative_to(CAMPAIGN_ROOT)
                else None
            ),
            "verify_candidate_py": {
                "path": str(gate_path),
                "sha256": gate_sha_before,
                "bytes": len(gate_src.encode("utf-8")),
                "lines": len(gate_src.splitlines()),
            },
            "test_verify_candidate_py": {
                "path": str(test_path),
                "sha256": test_sha_before,
                "bytes": len(test_src.encode("utf-8")),
                "lines": len(test_src.splitlines()),
            },
            "originals_unchanged_after_run": originals_unchanged,
        },
        "sanity": {
            "unmutated_copy_returncode": sanity_run["returncode"],
            "unmutated_copy_passes": len(sanity_run["pass_lines"]),
            "selftest_declared": sanity_total,
            "selftest_expects_total_tests": 8,
            "final_line": sanity_run["final_line"],
            "pass_lines": sanity_run["pass_lines"],
            "sanity_passed_8_of_8": sanity_ok,
        },
        "selftest_assertion_order": [
            {"index": i + 1, "message": msg} for i, msg in enumerate(EXPECTED_ASSERTIONS)
        ],
        "mutants": records,
        "mutant_score": {
            "killed": killed_n,
            "survived": survived_n,
            "applied_total": total,
            "designed_total": len(MUTANTS),
            "not_applied": len(MUTANTS) - total,
            "score_killed_over_applied_total": score,
            "score_fraction": f"{killed_n}/{total}",
            "killed_ids": [r["id"] for r in killed_records],
            "survived_ids": [r["id"] for r in survived_records],
        },
        "survivors": [
            {
                "id": r["id"],
                "target": r["target"],
                "mutation": {"old": r["old"], "new": r["new"]},
                "outcome": "SURVIVED",
                "selftest_passes": r["selftest_passes"],
                "coverage_gap": r["coverage_gap"],
                "recommended_additional_test": r["recommended_test"],
            }
            for r in survived_records
        ],
        "killed": [
            {
                "id": r["id"],
                "target": r["target"],
                "mutation": {"old": r["old"], "new": r["new"]},
                "outcome": "KILLED",
                "selftest_passes_before_failure": r["selftest_passes"],
                "failed_assertion_index": r["failed_assertion_index"],
                "failed_assertion_message": r["failed_assertion_message"],
            }
            for r in killed_records
        ],
    }

    print(json.dumps(report, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
