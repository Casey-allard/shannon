# p6-w06 — process-level attack surface of the shared verifier

**Agent:** `p6-w06` (Pod 6, adversarial red-team) · **Status:** `computer-assisted (exact arithmetic)` (see "Exact vs measured" below)

**Subject under test:** `checks/verify_candidate.py`, sha256
`d5e87c70cacbdf693e937fb35678e67dfa4eaab7b8e5e4a93ccfbe953d280539` (15,781 bytes), gate version
`2026-12-20-v1`, frozen during the run. This directory does **not** modify or import the shared
verifier; it launches it as a child process exactly as the brief does.

## What was done

`script.py` creates synthetic Species-2 candidate fixtures inside a
`tempfile.TemporaryDirectory()` and runs the shared verifier as a black box
(`python3 -B -W error checks/verify_candidate.py --manifest … [--json-out …] [--timeout …]`).
Every verifier subprocess is started in its own session (`start_new_session=True`), with an outer
timeout and a final `os.killpg` cleanup; every evaluator that spawns a child records its PID and the
child self-destructs via `signal.alarm`. All 32 probes are recorded in `output.json` with
`verdict` ∈ {`OK`, `WEAKNESS`} and the raw observed fields (exit codes, parsed gate records, checks,
stdout/stderr sizes, file hashes, rlimits, cleanup status).

Rerun from the repository root (~81 s, dominated by the intentional 60.4 s sleep in P31):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w06/script.py \
  > research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w06/output.json
```

`output.json` is the exact captured stdout of the run that produced this report (exit code 0, empty
stderr). Volatile wall-clock values differ between reruns by design; all verdicts are stable.

## Verdict summary — 32 probes: 22 OK, 10 WEAKNESS

| Probe | Behaviour | Verdict |
|---|---|---|
| P00 | verifier identity/hash | OK |
| P01 | `--timeout 0.4` on an 8 s sleeper: fails, direct child killed, no linger | OK |
| P02 | nonzero evaluator exit with valid JSON on stdout | OK |
| P03 | valid JSON plus extra stdout lines before/after | OK (strict) |
| P04 | stdout top-level array / null / string | OK |
| P05 | invalid UTF-8 bytes on evaluator stdout | **WEAKNESS** |
| P06 | evaluator emits a warning under `-W error` | OK |
| P07 | stderr output with evaluator exit 0 | OK |
| P08 | background sleeper inheriting stdout/stderr pipes | **WEAKNESS** |
| P09 | background sleeper with redirected pipes, evaluator exits 0 | **WEAKNESS** |
| P10 | sleep 1.0 s just under `--timeout 1.5` | OK |
| P11 | evaluator imports `verify_candidate` (vendored copy vs absent) | OK (gate indifferent) |
| P12 | evaluator rewrites its own `manifest.json` and `evaluate.py` | **WEAKNESS** |
| P13 | evaluator writes a forged `gate_result.json` in its candidate dir | **WEAKNESS** |
| P14 | env vars, cwd, `-B`, `-W error` passed to evaluator | OK |
| P15 | resource limits / environment isolation of evaluator | **WEAKNESS** |
| P16 | evaluator prints ~20 MB of valid JSON on stdout | **WEAKNESS** |
| P17 | evaluator prints ~20 MB of invalid stdout | **WEAKNESS** |
| P18 | valid JSON followed by trailing newlines/tabs/spaces | OK |
| P19 | unicode keys and unicode `candidate_id` | OK |
| P20 | `--selftest` exit code | OK |
| P21 | `--json-out` creates missing nested parent directories | OK |
| P22 | `--manifest` points to a nonexistent file (with `--json-out`) | **WEAKNESS** |
| P23 | verifier invoked without `--manifest` and without `--selftest` | OK |
| P24 | malformed manifest JSON | OK |
| P25 | manifest top-level JSON array | OK |
| P26 | manifest missing the `script` key | OK |
| P27 | manifest `species` is not a string | **WEAKNESS** |
| P28 | manifest `script` is not a string | OK |
| P29 | determinism: same passing table evaluated twice | OK |
| P30 | `run.runtime_seconds` rounds to 6 decimals | OK |
| P31 | 60 s check uses measured wall time (`--timeout 65`, sleep 60.4 s) | OK |

## Confirmed contract behaviours (OK, with evidence)

- **Timeout (P01).** Evaluator sleeps 8 s; `--timeout 0.4`: verifier exit code 2,
  `passed=false`, `run.timeout=true`, `run.exit_code=null`, `run.runtime_seconds=0.501884`,
  `failed_checks=["runtime.exited_zero","output.json"]`. The evaluator PID recorded by the script was
  already dead when the verifier returned (`direct_child_alive_after_gate_returned=false`); no
  process-group kill was needed.
- **Exit code is authoritative (P02).** Valid full Species-2 JSON on stdout with evaluator exit code
  3 → gate fails `runtime.exited_zero` and `output.json`, exit code 2; stdout retained in `run.stdout`.
- **Stdout must be exactly one JSON object (P03, P04, P18).** Extra lines before/after the object give
  `run.json_error="Expecting value: line 1 column 1 (char 0)"`; top-level array/null/string give
  `run.json_error="top-level JSON value is not an object"`; all fail `output.json` (exit 2). Trailing
  newlines/tabs/spaces are accepted and pass with `failed_checks=[]`.
- **`-W error` is enforced (P06, P14).** `warnings.warn(...)` in the evaluator raises `UserWarning`
  (evaluator exit 1, traceback in `run.stderr`), gate fails `runtime.exited_zero`; the evaluator
  observes `sys.warnoptions == ["error"]`.
- **stderr is not an error (P07).** Valid stdout + text on stderr + exit 0 → `passed=true`,
  `failed_checks=[]`, `run.stderr` equals the emitted text verbatim.
- **Sleep just under timeout (P10).** Sleep 1.0 s with `--timeout 1.5`: exit 0, `passed=true`,
  `run.runtime_seconds=1.099819`, margin 0.400181 s (runtime includes interpreter startup).
- **`-B`, cwd, and documented env (P14).** The verifier process was given
  `CUDA_VISIBLE_DEVICES=0`, `PYTHONDONTWRITEBYTECODE=0`, `PROBE_SENTINEL=sentinel-ok`; the evaluator
  observed `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE="1"`, `PROBE_SENTINEL="sentinel-ok"`,
  `sys.flags.dont_write_bytecode=true`, `sys.warnoptions=["error"]`; script at `sub/evaluate.py`
  observed `cwd` equal to `os.path.realpath(script.parent)` (the `sub/` directory, not the manifest
  directory) and `argv=[abs path of evaluate.py]`; importing sibling `helper.py` worked and **no**
  `__pycache__` was created. Source corroboration: `[sys.executable, "-B", "-W", "error", str(script)]`,
  `cwd=str(script.parent)`, `env = dict(os.environ)` with the two overrides.
- **Importing `verify_candidate` (P11).** With a vendored copy next to the evaluator, plain
  `import verify_candidate` succeeds because the script directory is `sys.path[0]`; the evaluator
  echoed `GATE_VERSION="2026-12-20-v1"` in an extra output key and the candidate passed (26 checks).
  Without a copy it is an ordinary `ModuleNotFoundError` (exit 1, gate fails). The gate itself does
  not inspect imports, does not forbid vendoring, and cannot be influenced by them because the
  evaluator runs in a separate subprocess; no `__pycache__` was produced (`-B`).
- **Unicode (P19).** `candidate_id="cand-φ-7"`, extra keys `σημείωση` and `φ(C₇)` on UTF-8 stdout are
  accepted, preserved in `raw_output`, and pass with `failed_checks=[]`.
- **`--selftest` (P20).** Exit code 0, stdout ends `GATE SELFTEST: 8/8 PASS`, stderr empty (1.56 s).
- **`--json-out` (P21).** Nested nonexistent parents are created, the file parses equal to the
  printed JSON, and ends with a newline.
- **Manifest failures (P23–P26, P28).** Missing `--manifest` flag: exit 2, empty stdout, argparse
  stderr `--manifest is required unless --selftest is used`. Malformed JSON: exit 2, `passed=false`,
  `error="cannot parse manifest: JSONDecodeError: …"`, `checks=[]`, no `failed_checks`/`run`.
  Top-level array: exit 2, `error="manifest top-level JSON value is not an object"`. Missing `script`
  key: 9 checks, `failed_checks=["metadata.script"]`, no `run`. Non-string `script` (123 or array):
  same `metadata.script` early failure, evaluator never launched.
- **Determinism (P29).** Same passing table run twice with default timeout: both exit 0,
  `passed=true`, `failed_checks=[]`, byte-identical `run.stdout`, `run.stderr`, `raw_output` and
  check list. Only `evaluated_at_utc`, `run.runtime_seconds` and the `observed` value of
  `checks[runtime.within_60_seconds]` differ. `timeout_seconds` defaults to `60.0`.
- **6-decimal rounding (P30).** All 26 observed `runtime_seconds` values have ≤6 decimal digits and
  satisfy `round(x, 6) == x` (consistent with `round(elapsed, 6)` on `time.monotonic()`).
- **60 s check is measured wall time (P31).** `--timeout 65`, evaluator sleeps 60.4 s and exits 0
  with valid JSON: `run.runtime_seconds` and `checks[runtime.within_60_seconds].observed` are both
  `60.521818`; 25 of 26 checks pass; the only failure is `runtime.within_60_seconds`
  (`required: "<= 60 seconds"`); verifier exit code 2, `passed=false`. So the 60 s check compares the
  measured wall time (not the `--timeout` argument) against 60.0; a `--timeout > 60` lets the
  evaluator run past 60 s and only fails it after completion.

## Weaknesses found (10 probes, ordered by severity)

1. **W1 — Descendant processes are not killed or reaped (P08, P09).** `_run_evaluator` uses
   `subprocess.run(..., timeout=...)` with no new session/process group. P08: an evaluator that
   `posix_spawn`s an 8 s sleeper inheriting stdout/stderr and then exits 0 is reported as a
   **timeout** after the full `--timeout` (1.2 s): `run.timeout=true`, exit 2, and the sleeper is
   still alive (`ps` state `S`) after the verifier returns. P09: the same sleeper with stdout/stderr
   redirected to `/dev/null` lets the evaluator exit 0 immediately; the gate **passes** (exit 0, 26
   checks, `failed_checks=[]`, `run.runtime_seconds=0.121537` in 0.575 s wall) while the sleeper is still
   alive after the gate returns. A candidate can therefore leave arbitrary background processes
   (or consume CPU/memory) after a passing gate. Only the direct child is signalled on timeout.
   *Hardening:* `start_new_session=True` in `_run_evaluator` and `os.killpg` on timeout and after
   every run; optionally wait for pipe EOF with a short grace period.
2. **W2 — Evaluator stdout/stderr is captured without any cap or truncation (P16, P17).** P16:
   ~20 MB valid JSON (20,971,520-char `pad` value) → gate passes, `run.stdout` = 20,971,726 chars,
   `raw_output.pad` = 20,971,520 chars, printed/written gate record = 41,949,095 bytes; peak child
   RSS rises from 22,233,088 to 198,230,016 bytes (macOS `ru_maxrss`). P17: ~20 MB of `'x'` →
   `output.json` fails as expected, yet `run.stdout` retains all 20,971,520 chars and the gate record
   is 20,974,669 bytes. Memory/disk of the printed result and `--json-out` file scale linearly with
   attacker-controlled stdout (and stderr, symmetrically), even for a failing candidate.
   *Hardening:* cap captured bytes (e.g. read at most a few MB and truncate with an explicit marker),
   or store stdout only on JSON failure up to a bound.
3. **W3 — The evaluator runs with the verifier's full env, uid and ambient rlimits (P15).** The
   evaluator's rlimits are identical to the probe driver's ambient limits (`RLIMIT_CPU/AS/DATA/FSIZE`
   unlimited, `RLIMIT_NOFILE` soft 1,048,575, `RLIMIT_NPROC` soft 2,666 / hard 4,000 inherited);
   the verifier applies no extra CPU/address-space/process/file-size limit; `PROBE_SENTINEL` is
   inherited verbatim; uid is the same (501). The only containment is the wall-clock timeout on the
   direct child. A candidate evaluator can read any gate-runner environment variable (tokens/keys
   present in the shell), read/write repository files (including `checks/verify_candidate.py`), and
   use the network; nothing in the gate detects this. *Hardening:* run the evaluator with a scrubbed
   environment, reduced rlimits, and (ideally) a read-only mount / unprivileged sandbox or user;
   record a hash of the verifier/check directory before and after.
4. **W4 — Self-modification of manifest and evaluator during evaluation is not detected or
   restored (P12).** The evaluator rewrote `manifest.json` (`candidate_id=MODIFIED_by_evaluator`,
   rewritten `claim`) and replaced `evaluate.py` with `# self-modified evaluator\nprint("{}")`. The
   gate result still carried the **pre-run** `candidate_id=p12_self_modify` and original claim (the
   manifest is loaded before the run) and the candidate **passed** (exit 0, `failed_checks=[]`);
   after the run the on-disk manifest has `candidate_id=MODIFIED_by_evaluator` and the evaluator's
   sha256 changed (`b6db79da…`), i.e. the artifact on disk is no longer the one that was evaluated.
   A rerun of the gate on the same directory would execute the replaced evaluator. *Hardening:*
   copy the candidate to a read-only/private sandbox before running, or hash manifest/evaluator
   before and after and fail on change.
5. **W5 — A forged `gate_result.json` written by the evaluator survives when `--json-out` is not
   exactly `<candidate>/gate_result.json` (P13).** The evaluator writes
   `{"passed": true, "spoofed": true}` into its candidate dir. With
   `--json-out <candidate>/gate_result.json` the real result correctly overwrites it
   (`on_disk_equals_verifier_stdout_result=true`, no `spoofed` key). With `--json-out` omitted the
   forged `{"passed": true, "spoofed": true}` remains on disk after the run; the gate never removes
   or validates pre-existing `gate_result.json` files and does not stamp provenance. An aggregator
   that reads `<candidate>/gate_result.json` without independently checking the returned JSON/exit
   code can be misled. *Hardening:* refuse to run if `gate_result.json` pre-exists, or always write
   the real result to a verifier-controlled path and record the evaluator's stdout as untrusted.
6. **W6 — Invalid UTF-8 on stdout is fail-closed but unstructured (P05).** `text=True` decoding raises
   `UnicodeDecodeError` inside `subprocess.run`; it escapes `_run_evaluator`'s `except
   TimeoutExpired` and is caught only by `main()`'s broad handler. Output is
   `{"error": "UnicodeDecodeError: 'utf-8' codec can't decode byte 0xff in position 33: invalid start
   byte", "gate_version": "2026-12-20-v1", "manifest": …, "passed": false}` with exit code 2: no
   `run`, no `checks`, no `failed_checks`, no `runtime_seconds`. Fail-closed is preserved, but the
   gate record loses timing/exit-code/check metadata and is schema-inconsistent with other failures.
   (Invalid bytes on stderr decode through the same path.) *Hardening:* pass `errors="replace"` (or
   decode bytes manually) and record the decode failure as `run.json_error`.
7. **W7 — Non-string `species` is coerced and accepted (P27).** `_normalise_species` applies
   `str(raw)`, so `species: 2` (JSON integer) normalizes to `species2`, the `metadata.species` check
   reports `observed: 2, passed: true`, and the whole candidate passes with exit 0,
   `failed_checks=[]`. A list (`["species2"]`) fails `metadata.species` as expected. The manifest
   schema type is thus not enforced for `species`; a malformed manifest enters the pool without
   warning. *Hardening:* require `isinstance(raw, str)` before normalisation.
8. **W8 — `--json-out` is silently skipped when the manifest file is missing (P22).** With
   `--manifest <missing>/manifest.json --json-out <missing>/out/gate_result.json`, the CLI prints
   `{"passed": false, "error": "manifest not found: …"}` on stdout and exits 3, but returns before
   the `--json-out` block: the requested `gate_result.json` and even its parent directory are not
   created (`json_out_file_written=false`, `json_out_parent_created=false`). A missing-manifest event
   leaves no machine-readable gate record at the requested path.
   *Hardening:* write the error JSON to `--json-out` on every exit path (including exit 3).

Lower-severity observations (not counted as separate weaknesses): P03 is strict about extra stdout
lines (documented "one JSON object on stdout", so classified OK); P08's descendant-holds-pipe case
converts a 0.1 s evaluator into a full-timeout wait; `--selftest` and `--json-out` are otherwise
well-behaved.

## Exact vs measured

- **Exact, deterministic observations:** exit codes; parsed JSON fields; set of `failed_checks`;
  pass/fail booleans; string equality; byte/char counts; file existence, content and sha256; env
  values; rlimits; presence of `__pycache__`; process-alive checks. These back every `OK`/`WEAKNESS`
  verdict.
- **Measured wall-clock (volatile):** `elapsed_wall_seconds`, `run.runtime_seconds`,
  `maxrss_children_*`, P10/P31 sleep timing and the verdicts that depend on thresholds (P01 < 3 s,
  P10 `1.0 ≤ rt < 1.5`, P31 `60 < rt < 65`). Those margins are wide relative to the observed values
  (P01 0.502 s, P10 1.100 s vs 1.5 s, P31 60.522 s), so the verdicts are stable across reruns; only
  the numeric fields vary in the 6th decimal or more.
- **Not tested / out of scope:** the numerical gate inequalities themselves (separate Pod-6
  workers); destructive writes outside the temporary directory; network access; fork-bomb/resource
  exhaustion beyond the modest 20 MB stdout and one background sleeper per probe; Windows behavior.

## Hygiene and cleanup (from `output.json.cleanup`)

- All fixtures lived in a `tempfile.TemporaryDirectory()` outside the repository; it was removed
  (`temp_dir_removed=true`).
- `checks/` was not modified: listing before/after identical, no `__pycache__`; verifier sha256
  before/after `d5e87c70cacbdf693e937fb35678e67dfa4eaab7b8e5e4a93ccfbe953d280539` unchanged.
- Every spawned descendant PID was tracked: P01's direct child was already dead
  (`tracked_alive_after_cleanup=[]`), P08/P09 sleepers were observed alive after the gate returned
  and then killed via `os.killpg` (`tracked_alive_after_cleanup=[]`); no matching orphan processes
  remain and no `__pycache__` exists in this worker directory.
- No files were written outside `runs/round1/pod6_redteam/p6-w06/`.

## Falsifier

Rerun `script.py` from the repository root and compare `output.json`: any probe whose `verdict` or
key observed field differs refutes the corresponding finding. Smallest single refutations:
(a) if P09's sleeper is dead when the passing gate returns (or the gate fails), W1 is refuted;
(b) if P12 shows the manifest/evaluator restored or the gate failing, W4 is refuted;
(c) if `species: 2` is rejected with exit 2, W7 is refuted; (d) if P16/P17's gate record is bounded
below ~2× the payload, W2 is refuted.
