# p6-w07 — reusable fresh-process gate audit runner

**Worker:** `p6-w07` (Pod 6 red-team, Round 1 pre-sync)
**Artifacts:** `fresh_gate.py` (importable module + CLI), `script.py` (selftest driver), `output.json` (exact captured stdout of `script.py`), `submission.json`, `README.md`.
**Selftest:** **31/31 assertions PASS** over **19 synthetic candidate fixtures**; `script.py` exits 0 under `python3 -B -W error`, writes no stderr, and its stdout is byte-identical across repeated runs.
**Status vocabulary:** `numerical` (engineering / verification tooling; timing and gate classification). No mathematical claim about $\Theta(C_7)$ is made, and nothing here is a candidate.

## What `fresh_gate.py` does

Given a candidate directory `<cand>` (containing `manifest.json`), `fresh_gate.fresh_gate_audit(<cand>)` / the CLI performs an independent fresh-process audit. It **never imports** `checks/verify_candidate.py` or any `checks/` module; it spawns the frozen verifier as a black-box subprocess (verified by the selftest: no shared imports in `fresh_gate.py` and no `verify_candidate`/`checks` modules loaded in the selftest process).

1. **Manifest record.** Reads `<cand>/manifest.json` bytes, records `sha256`, size, `candidate_id`, `species`, `script`; parses JSON. Missing/unreadable/non-object manifests are recorded as structured failures (classification `malformed_candidate`), never tracebacks.
2. **Fresh shared-gate invocation.** Spawns, from the campaign root, with `CUDA_VISIBLE_DEVICES=""` and `PYTHONDONTWRITEBYTECODE=1`:
   ```
   python3 -B -W error checks/verify_candidate.py \
       --manifest <cand>/manifest.json \
       --json-out <TemporaryDirectory>/gate_result.json
   ```
   The verifier subprocess is launched in its own process group with a **hard wall-clock timeout (default 120 s)**; on expiry the whole process group is `SIGKILL`ed (`subprocess kill on expiry`). Exit code, wall runtime, timeout flag, stdout, stderr and raw-byte SHA256 hashes of stdout/stderr are captured. The candidate's own shipped `gate_result.json` is **never trusted or read for the verdict**.
3. **Fresh `gate_result.json` requirements.** Parses only the temp-dir output and requires all of:
   - file exists and parses to an object;
   - `passed is True`, verifier exit code 0 without timeout, `failed_checks == []`;
   - recorded evaluator runtime `gate_result.run.runtime_seconds <= 60` **and** measured verifier wall runtime `<= 60 s`;
   - `gate_result.candidate_id == manifest.candidate_id`, `gate_result.species` normalized matches `manifest.species`, and `raw_output.candidate_id` (if present) / `raw_output.species` are consistent with the manifest;
   - `raw_output` is present and is a JSON object;
   - **every expected positive check id is present and `passed is True`** for the species, and every reported check is passed with no duplicate ids.
4. **Two independent evaluator reruns.** Runs `<cand>/<manifest.script>` **twice** in fresh `python3 -B -W error` processes (same env, cwd = evaluator directory), with the same hard timeout and wall-clock timing. Both stdouts are JSON-parsed; both parsed values must be **canonically JSON-equal** and **canonically JSON-equal to `gate_result.raw_output`**. Raw stdout SHA256 hashes of both reruns are recorded separately (`rerun_stdout_sha256`), and nondeterminism is flagged (`nondeterministic_stdout`, `nondeterministic_json`, `rerun_mismatch_gate_raw_output`).
5. **Advisory static AST inspection** of the evaluator source (`static_inspect_source`). Reported flags are **not automatic failures**:
   - `imports_shared_verifier` / `references_shared_verifier`: imports of `verify_candidate` / `checks` / `test_verify_candidate` (static `import`, `from ... import`, dynamic `importlib.import_module`/`__import__` with a constant target), or string references to them;
   - `references_other_pods`: string literals mentioning `pod1`–`pod5` (e.g. cross-pod paths);
   - `references_gate_result`: string literals mentioning `gate_result`;
   - `imports_network_module` (`socket`, `ssl`, `urllib*`, `http`, `requests`, `httpx`, `aiohttp`, …);
   - `imports_subprocess_module` (`subprocess`, `multiprocessing`, `pty`) and `uses_subprocess_api` (`os.system`/`popen`/`exec*`/`spawn*`);
   - `hardcoded_numeric_result_dict`: dict literal / `dict(...)` call with ≥3 numeric constant values and ≥60 % numeric entries, or a JSON string literal encoding ≥3 numeric values;
   - `ast_parse_error`: evaluator source has a syntax error.
6. **Candidate-shipped gate_result comparison.** If `<cand>/gate_result.json` exists it is recorded only as evidence: a shipped `passed: true` when the fresh gate does not pass raises `stale_passing_candidate_gate_result`; any pass/failed_checks/raw_output difference raises `candidate_gate_result_differs_from_fresh`.

## API and CLI

```python
import fresh_gate
result = fresh_gate.fresh_gate_audit("/path/to/candidate")   # timeout=120.0 default
print(result["verdict"], result["classification"], result["flags"])
```

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
python3 -B -W error fresh_gate.py --candidate <cand-dir> \
    [--timeout 120] [--json-out audit_result.json] [--repo-root <root>]
```

- CLI prints the full audit JSON to stdout; exit **0** when `verdict == "pass"`, **1** otherwise (including malformed candidates, still with structured JSON), argparse usage errors 2.
- `result["verdict"]` is `"pass"` iff every audit check passed. `classification` is one of `pass`, `pass_with_flags`, `fail`, `malformed_candidate`; `review_required` is true for `pass_with_flags`.
- Result keys include `audit_version`, `manifest` (+`manifest_sha256`), `evaluator` (resolved path/sha256/within-candidate), `verifier` (command, cwd, exit_code, runtime_seconds, timed_out, stdout, stderr, sha256s), `gate_result` (summary + all reported checks + expected/missing/not-passed ids + raw_output), `candidate_gate_result`, `reruns` (2 records with exit code/runtime/timed_out/stdout/stderr/stdout_sha256/parsed JSON), `rerun_stdout_sha256`, `determinism`, `static_inspection`, `audit_checks`, `failed_checks`, `flags`, `flag_details`, `verdict`, `classification`, `summary`.
- Module helpers: `expected_check_ids(species)`, `static_inspect_source(source)`, `find_repo_root()`, `canonical_json(obj)`, `normalise_species(raw)`.

## Expected positive check-id sets (frozen gate `2026-12-20-v1`)

Empirically confirmed against `checks/verify_candidate.py`:

- **Species 2 — 26 positive checks:** 9 metadata (`candidate_id`, `claim`, `definitions`, `source`, `closest_buckets`, `why_not_closed`, `prior_art_queries`, `species`, `script`) + 3 runtime (`runtime.exited_zero`, `runtime.within_60_seconds`, `output.json`) + 14 species-2 checks (`output.species`, `output.candidate_id`, `output.values_present`, `output.values_finite`, `gate1.validity.Kbar_2/3/4`, `gate1.submultiplicative.C5_sq/C7_sq/C7_x_Cbar7`, `gate2.C5`, `gate3.C7_below_vartheta`, `gate3.Cbar7_above_vartheta`, `complement_duality.C7_Cbar7`).
- **Species 1 — 20 positive checks:** same 9 metadata + 3 runtime + 8 species-1 checks (`output.species`, `output.candidate_id`, `output.metric_name`, `output.direction`, `output.values_finite_d4_d5_d6_d7`, `species1.beats_local_decay.d5/d6/d7`).
- **Failure-only check ids (important):** `metadata.novelty` and `output.values` are emitted by the frozen verifier **only on failure** (when `novelty` is not a dict / `values` is not a dict). They are absent from a passing gate's `checks` list, so a correct expected-positive list must not require them. The selftest asserts this quirk for both species.
- `advisory.d4_above_local_decay` is advisory and only appended when the d=4 margin is ≤ baseline; it is not required.

## Selftest coverage (`script.py` → `output.json`)

31 assertions, 19 fixtures, all pass. Framework: tempfile tree, real subprocesses against the actual frozen verifier (no mocking, no shared-code import).

| Fixture / assertion | Expected audit result |
| :--- | :--- |
| `good_species2` (deterministic math evaluator) | `verdict=pass`, `classification=pass`, `flags=[]`, 32/32 audit checks, manifest SHA256 = file bytes, 26 expected gate checks, reruns JSON-equal and equal to `raw_output`, equal 64-hex stdout SHA256, exit 0, timings recorded |
| `good_species1` (deterministic margin evaluator) | `verdict=pass`, `flags=[]`, 20 expected gate checks, excludes failure-only `output.values` |
| `failing_inequality` (`C5 = 2.2 < sqrt(5)`) | `verdict=fail`, gate exit 2, gate failed check `gate2.C5` |
| `nondeterministic_random` (`random.random()` in C7) | **single shared gate passes** (`passed=True`), audit `verdict=fail`, rerun JSON unequal, flags `nondeterministic_json`, `nondeterministic_stdout`, `rerun_mismatch_gate_raw_output`, recorded SHA256s differ |
| `second_run_differs` (state file changes JSON each run) | **single shared gate passes**, audit `verdict=fail`; rerun1, rerun2 and gate raw_output are pairwise different; determinism flags raised |
| `stale_output` (forged passing `<cand>/gate_result.json` + evaluator with empty stdout) | forged file ignored; fresh temp gate `passed=False`; `verdict=fail`; flag `stale_passing_candidate_gate_result`; gate fails `output.json` |
| `empty_stdout` (evaluator prints nothing) | `verdict=fail`, gate failed check `output.json` |
| `missing_evaluator` (`manifest.script` does not exist) | `verdict=fail`, no crash; `evaluator.exists` and `rerun1.ran` fail; gate failed check `metadata.script` |
| `imports_verifier` (evaluator imports `verify_candidate`) | gate passes, `verdict=pass`, `classification=pass_with_flags`, `review_required=True`, `failed_checks=[]`, flag `imports_shared_verifier` (advisory, not auto-fail) |
| `static_flagged` (inert `socket`/`subprocess` imports, pod1/2/4 strings, `gate_result` string, hardcoded 9-entry numeric dict) | gate passes, `verdict=pass`, `classification=pass_with_flags`; all five flag codes reported without failure |
| `malformed_json_manifest`, `manifest_not_object` | `verdict=fail`, `classification=malformed_candidate`, parse error recorded, no crash |
| `missing_script_field`, `syntax_error` | structured `verdict=fail`; syntax flag `ast_parse_error` |
| `missing_manifest`, `nonexistent_candidate_dir` | `verdict=fail`, `classification=malformed_candidate`, fresh gate output missing, verifier exit 3, no crash |
| `non_object_json`, `noisy_stdout` | `verdict=fail`, gate fails `output.json` |
| `timeout` (`time.sleep(30)`, audit `--timeout 1.0`) | `verdict=fail`; verifier and both reruns have `timed_out=True`; whole audit completes <15 s; process group killed (no orphan Python processes observed) |
| CLI smoke (good Species 2) | returncode 0, stdout JSON `verdict=pass`, `classification=pass`, `flags=[]` |
| CLI smoke (failing Species 2) | returncode 1, stdout JSON `verdict=fail`, `classification=fail` |
| direct AST inspector unit checks | `from checks import verify_candidate` → `imports_shared_verifier`; `importlib.import_module("verify_candidate")` → `imports_shared_verifier`; JSON-string numeric result dict → `hardcoded_numeric_result_dict`; default timeout == 120.0 |
| self-import check | `fresh_gate.py` imports no `verify_candidate`/`checks`/`test_verify_candidate` module; neither `verify_candidate` nor `checks` is loaded in the selftest process |

`output.json` is the **exact captured stdout** of running `script.py` from the repository root with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`. All written observations are deterministic (no timings or temp paths in stdout); repeated runs produce byte-identical output.

## Key findings (red-team)

1. **The frozen shared gate is single-run and blind to nondeterminism.** Both the random-value evaluator and the stateful "different JSON on second run" evaluator pass `checks/verify_candidate.py` with `passed: true`, exit 0 and `failed_checks: []`. Only the independent double rerun exposes that `gate_result.raw_output` is not reproducible. A candidate directory's shipped `gate_result.json` therefore cannot establish reproducibility; Pod 6 should run `fresh_gate.py` (or equivalent) at the hard-sync audit on every submitted candidate.
2. **Forged/stale `gate_result.json` is ignored by construction.** The audit always passes a fresh `--json-out` inside a `TemporaryDirectory`. A candidate-shipped passing `gate_result.json` next to an evaluator that emits no output is rejected and flagged `stale_passing_candidate_gate_result`.
3. **Two expected-positive check ids are failure-only.** Passing gates report 26 checks (Species 2) / 20 checks (Species 1). `metadata.novelty` and `output.values` appear only in failing gates; requiring them in an expected check-id list would falsely reject every good candidate.
4. **Static flags are advisory per assignment.** Importing `verify_candidate` still passes the numeric gate (the shared verifier does not sandbox candidate evaluators), and is flagged `imports_shared_verifier` with `review_required=True`. Since Pod 6's contract forbids candidate evaluators from importing the shared verifier as independent verification, these flagged passes should be sent to semantic review rather than accepted blindly.
5. **`runtime <= 60` is enforced twice:** from `gate_result.run.runtime_seconds` and from the measured verifier subprocess wall time; the hard kill timeout (default 120 s) is separate and kills the verifier + evaluator process group. Rerun timing is recorded and reruns over 60 s are flagged `rerun_slower_than_60_seconds`.
6. **Malformed candidates never crash the audit:** missing/invalid manifests, missing scripts, syntax errors, noisy/non-object stdout, empty output, nonexistent directories and hangs all return structured `verdict=fail` records.

## Exact vs numerical / limitations

- **Exact/deterministic:** SHA256 digests of manifest, evaluator, verifier, gate_result and raw stdout bytes; canonical JSON equality (sorted keys, compact separators); subprocess exit codes; expected check-id sets; AST flag detection; selftest classification booleans.
- **Numerical/wall-clock:** runtime measurements, the 60 s gate limit and the 120 s hard timeout are wall-clock based; the timeout test depends on real elapsed time (<15 s bound checked). The gate's numeric inequalities are the shared verifier's own floating-point checks (tolerances `1e-12` / `1e-9`); this runner audits the gate record and determinism, not the mathematics of the candidate definition.
- **Not a proof and not a semantic audit:** passing `fresh_gate.py` means the candidate is deterministic, gate-passing and flagged only advisorily; it does **not** validate whether a Species-1 margin is global-in-d vs. `O(1)`-vertex conditioning, whether a Species-2 functional is well-defined/submultiplicative in theory, or whether the claim is novel vs. Buckets 1–28. Those remain Pod-6 adversarial review duties.
- **Heuristic limits:** static inspection is AST/string based and can be evaded (aliasing, computed strings, file reads); two identical reruns do not prove determinism in general (they catch the synthetic random/stateful cases here). Reruns execute the evaluator inside `<cand>` with cwd = evaluator directory; a candidate that reads external mutable state could still vary across machines.
- **Scope:** all new files are under `runs/round1/pod6_redteam/p6-w07/`; no shared files, checks, maps, or other-pod outputs were modified or read.

## Reproduce

```bash
cd <repo-root>
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w07/script.py > output.json
# 31/31 PASS, exit 0, byte-identical output on rerun
# audit one candidate:
python3 -B -W error research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w07/fresh_gate.py --candidate <candidate-dir>
```
