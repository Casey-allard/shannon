# p6-w12 — fake-certificate and stale-evidence detector (`evidence_audit.py`)

Pod 6 (adversarial red-team), Round 1, worker `p6-w12`. Deliverable: an
importable + CLI auditor that implements the `COMMON_BRIEF.md` section B
Evidence Contract on a candidate directory and classifies its evidence as
`VERIFIED_FRESH` or as one of six failure classes (plus a non-admissible
`GATE_FAILED` for an honest failing gate record).

## Artifacts (this directory)

| File | Role |
| :--- | :--- |
| `evidence_audit.py` | Library + CLI: `audit_candidate()` and `run_selftest()`; stdlib only. |
| `script.py` | Deterministic selftest driver; prints the expected-vs-actual JSON report. |
| `output.json` | Exact captured stdout of `script.py` (20/20 PASS). |
| `submission.json` | Worker submission following `templates/SUBMISSION_TEMPLATE.json`. |
| `README.md` | This file. |

## Usage

```bash
# audit one real candidate directory (exit 0 iff VERIFIED_FRESH, else 2)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error \
  runs/round1/pod6_redteam/p6-w12/evidence_audit.py \
  <candidate_dir> --json-out /tmp/audit.json

# selftests
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error \
  runs/round1/pod6_redteam/p6-w12/script.py
```

Importable API:

```python
from evidence_audit import audit_candidate, run_selftest
report = audit_candidate(candidate_dir, timeout=60.0)
report["status"]          # VERIFIED_FRESH / STALE_OUTPUT / ...
report["admissible"]      # True iff VERIFIED_FRESH
report["failed_checks"]   # ids of failing checks
report["sha256"]          # manifest.json, script, output.json, gate_result.json, README.md, submission.json
```

## What is checked

Required files: `manifest.json`, evaluator (`evaluate.py`, or the path in
`manifest.script`), captured `output.json`, `gate_result.json`, `README.md`,
and `submission.json` (Evidence Contract B; can be waived with
`--allow-missing-submission` for non-candidate directories).

1. **Artifacts** — every required file exists and every JSON artifact parses as
   an object; `manifest.candidate_id` is a non-empty string and
   `manifest.species` normalises to `species1`/`species2`; `submission.json`
   carries the Evidence Contract fields (`agent`, `pod`, `subteam`, `claim`,
   `status`, `is_candidate`, `gate_passed`, `scripts`, `outputs`, `files`,
   `falsifier`, `closed_bucket_check`) with valid types.
2. **SHA-256** — hashes of `manifest.json`, the evaluator script, `output.json`,
   `gate_result.json`, `README.md`, `submission.json` and every referenced file
   are computed and recorded in the report (`sha256.script_recorded` is always
   emitted when the evaluator exists). Any `hashes` map, `script_sha256`,
   `output_sha256` or `manifest_sha256` recorded in `manifest.json` or
   `submission.json` is compared against the actual bytes.
3. **`gate_result.json` internal consistency** — `passed` is boolean `true`;
   `failed_checks` is an empty list; `checks` is non-empty and **every** entry
   has `passed` strictly `true`; `failed_checks` equals the ids of failed check
   objects; `passed` agrees with its own checks; `gate_result.candidate_id ==
   manifest.candidate_id`; `species` matches; no `error` field.
4. **Captured output identity** — `output.candidate_id` is absent (or null) or
   equals `manifest.candidate_id`; `output.species` matches `manifest.species`;
   `gate_result.raw_output` JSON-equals the captured `output.json` (strict
   JSON equality: booleans are not numbers, `1 == 1.0`, dict key order ignored).
5. **Fresh rerun** — the evaluator is launched twice with
   `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`,
   `python3 -B -W error <script>`, `cwd=script.parent`, timeout 60 s. A
   non-zero exit, timeout, non-JSON or non-object stdout is `EVALUATOR_ERROR`.
   Two JSON-different fresh runs are `NONDETERMINISTIC`. A deterministic fresh
   output that differs from the captured `output.json` is `STALE_OUTPUT`.
6. **Independent gate recheck** — the fresh (or captured, if the rerun failed)
   output is re-evaluated against the COMMON_BRIEF section A.2 Species 1/2
   inequalities: Species 2 (all nine keys finite, `Kbar_m >= m`,
   `C5_sq <= C5^2`, `C7_sq <= C7^2`, `C7_x_Cbar7 <= C7*Cbar7`,
   `C5 >= sqrt(5)`, `C7 < vartheta(C7)`,
   `Cbar7 > 1 + sec(pi/7)`, `C7*Cbar7 >= 7`); Species 1 (named margin,
   `higher_is_better`, finite `d=4,5,6,7`, and `d=5,6,7` strictly beat
   `(3/7)^d`). This catches a `gate_result` whose checks were all hand-marked
   `passed: true` on values that actually fail.
7. **README headline numbers** — README.md must contain numerals
   (`readme.has_numerals`); each captured headline value (`output.values`, or
   the four Species 1 margins) is searched for a numeral that matches it after
   rounding to the precision written in the README (tolerance = half a unit in
   the last displayed decimal, capped at 1% of the value). At least
   `ceil(n/2)` headline values must match. **No numerals => `PROSE_ONLY`;
   numerals that match none of the headline values => `STALE_OUTPUT`.**
8. **References** — files named in `manifest.json` / `submission.json` under
   `witness*`, `certificate*`, `artifacts`, `files`, `outputs`, `scripts`,
   `evidence_files`, `supporting_files` must exist (missing => `MISSING_ARTIFACT`).

## Status classification and precedence

| Status | Meaning |
| :--- | :--- |
| `VERIFIED_FRESH` | All checks pass; evidence is fresh and internally consistent. |
| `MISSING_ARTIFACT` | Required/referenced file missing or unparseable, invalid manifest, or incomplete `submission.json` fields. |
| `EVALUATOR_ERROR` | Fresh rerun exits non-zero, times out, or emits no JSON object. |
| `NONDETERMINISTIC` | Two fresh reruns emit JSON-different outputs. |
| `GATE_RESULT_FORGED` | `gate_result` fields inconsistent with each other, with `output.json`, or with the independent gate inequalities; `raw_output` edited; `candidate_id` mismatch. |
| `STALE_OUTPUT` | Captured `output.json` differs from the deterministic fresh stdout; hashes recorded in manifest/submission mismatch actual bytes; README numerals do not match the headline values. |
| `GATE_FAILED` (extra) | Internally consistent `gate_result` honestly reporting `passed: false` / failed checks; retained as a kill record, never admissible. |
| `PROSE_ONLY` | Directory contains only prose files; or `README.md` contains no numerals. |

Precedence when several fail:
`MISSING_ARTIFACT > EVALUATOR_ERROR > NONDETERMINISTIC > GATE_RESULT_FORGED >
STALE_OUTPUT > GATE_FAILED > PROSE_ONLY` (a prose-only directory with no
machine artifacts returns `PROSE_ONLY` immediately). Only `VERIFIED_FRESH` has
`admissible = true`.

## Selftest results (expected vs actual) — 20/20 PASS, exit 0

Every case builds a synthetic candidate directory in a `tempfile` temporary
directory. The valid cases and all tampered cases use the repository's real
`checks/verify_candidate.py` as a black-box subprocess to generate a genuine
`gate_result.json`; the audit never imports candidate evaluators or the shared
verifier.

| # | Case | Expected | Actual |
| :--- | :--- | :--- | :--- |
| 1 | `valid_species2_candidate` (required class) | `VERIFIED_FRESH` | `VERIFIED_FRESH` |
| 2 | `stale_output_output_json_edited` (required class) | `STALE_OUTPUT` | `STALE_OUTPUT` |
| 3 | `forged_gate_result_passed_true_with_failed_check` (required class) | `GATE_RESULT_FORGED` | `GATE_RESULT_FORGED` |
| 4 | `missing_readme` (required class) | `MISSING_ARTIFACT` | `MISSING_ARTIFACT` |
| 5 | `readme_only_prose_directory` (required class) | `PROSE_ONLY` | `PROSE_ONLY` |
| 6 | `nondeterministic_evaluator` (required class) | `NONDETERMINISTIC` | `NONDETERMINISTIC` |
| 7 | `evaluator_raising` (required class) | `EVALUATOR_ERROR` | `EVALUATOR_ERROR` |
| 8 | `valid_species1_candidate` | `VERIFIED_FRESH` | `VERIFIED_FRESH` |
| 9 | `honest_gate_failure` (C5 = 2.2) | `GATE_FAILED` | `GATE_FAILED` |
| 10 | `forged_claim_pass_on_failing_values` (C7 = 3.40, all checks hand-set true) | `GATE_RESULT_FORGED` | `GATE_RESULT_FORGED` |
| 11 | `forged_raw_output` | `GATE_RESULT_FORGED` | `GATE_RESULT_FORGED` |
| 12 | `forged_gate_candidate_id` | `GATE_RESULT_FORGED` | `GATE_RESULT_FORGED` |
| 13 | `missing_submission` | `MISSING_ARTIFACT` | `MISSING_ARTIFACT` |
| 14 | `missing_evaluator` | `MISSING_ARTIFACT` | `MISSING_ARTIFACT` |
| 15 | `missing_output_json` | `MISSING_ARTIFACT` | `MISSING_ARTIFACT` |
| 16 | `missing_gate_result` | `MISSING_ARTIFACT` | `MISSING_ARTIFACT` |
| 17 | `missing_witness` | `MISSING_ARTIFACT` | `MISSING_ARTIFACT` |
| 18 | `hash_mismatch_witness_edited` | `STALE_OUTPUT` | `STALE_OUTPUT` |
| 19 | `readme_without_numerals` | `PROSE_ONLY` | `PROSE_ONLY` |
| 20 | `readme_stale_numbers` | `STALE_OUTPUT` | `STALE_OUTPUT` |

`summary`: `{"total": 20, "passed": 20, "failed": 0, "all_passed": true}`.
`output.json` is pure JSON and two reruns are byte-identical. Required classes
1–7 above are the seven classes named in the p6-w12 assignment; cases 8–20 are
additional adversarial controls.

## Exact vs numerical

- **Exact:** existence/parseability, SHA-256 digests, strict JSON equality
  (`json_equal`), gate field consistency, subprocess exit/timeout/JSON checks,
  reference existence, and the independent gate inequality evaluation (Python
  floats with the same `1e-12` / `1e-9` tolerances as the shared verifier, plus
  strict `C7 < vartheta` / `Cbar7 > 1+sec(pi/7)`).
- **Heuristic (documented):** README numeral matching uses rounding tolerance
  tied to the number of decimals written in the README, capped at 1% of the
  value; it requires at least half of the captured headline values to appear.
  `gate_result.manifest` path agreement is recorded as an advisory flag only
  (a moved/copied candidate directory changes that absolute path and is not by
  itself proof of forgery).

## What is killed / found

- **Killed as admissible evidence:** prose-only directories, READMEs without
  numerals, edited captured outputs, `gate_result`s with a failed check while
  claiming `passed: true`, `raw_output` or `candidate_id` tampering, gate
  results claiming a pass on values that fail the gate inequalities (caught by
  the independent recheck even when every `checks[i].passed` was hand-set to
  `true`), missing required or referenced artifacts, witness hash mismatches,
  and nondeterministic or crashing evaluators.
- **Finding on the shared gate:** `checks/verify_candidate.py` records
  `raw_output` but does **not** record SHA-256 of manifest/script/output;
  `evidence_audit.py` therefore computes and records those hashes itself and
  verifies any `hashes` / `script_sha256` / `output_sha256` /`manifest_sha256`
  field a candidate supplies. A `gate_result` also cannot be trusted by itself
  even when all its `passed` flags are `true`; the fresh rerun + independent
  inequality recheck is what ties the record to actual evaluator bytes.
- **Not claimed:** this tool certifies evidence freshness/consistency only. A
  `VERIFIED_FRESH` Species 1/2 candidate is a candidate for adversarial
  verification, never a proof of any Θ(C₇) statement.
