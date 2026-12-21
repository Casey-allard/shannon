# p6-w20 — Mutation-testing audit of the shared gate selftest

**Agent:** `p6-w20` (Pod 6, adversarial red-team)
**Task:** coverage-gap audit of `checks/test_verify_candidate.py` by single-point mutation of a
temporary copy of `checks/verify_candidate.py`.
**Status:** computer-assisted, exact/deterministic (textual mutation + subprocess exit codes;
no numerical approximation affects any outcome).
**Candidates proposed:** none (`is_candidate: false`, `gate_passed: false`).

## What was done

1. Read `checks/verify_candidate.py` (459 lines, SHA-256
   `d5e87c70cacbdf693e937fb35678e67dfa4eaab7b8e5e4a93ccfbe953d280539`) and
   `checks/test_verify_candidate.py` (144 lines, SHA-256
   `c09af7ada5fe8dd22fb082f8de8eb23b10077104f27ae931d203b55475d6517d`) as text.
   Both files are inside the campaign root's `checks/` directory; the originals were never
   edited and their SHA-256 hashes are verified identical after the run.
2. **Sanity check first:** copied the unmutated gate and test into a fresh temporary directory
   and ran `python3 -B -W error test_verify_candidate.py` with `cwd` = that directory. Result:
   exit 0, eight `PASS` lines, final line `GATE SELFTEST: 8/8 PASS`. The selftest has eight
   `expect()` assertions (its pass/total counters are dynamic; it prints `8/8`).
3. For each of **26 mutants**, copied the gate and test into a new temporary directory, applied
   exactly **one** exact-substring textual mutation to the copied `verify_candidate.py`
   (every `old` string occurs **exactly once** in the original; every mutant parses with
   `ast.parse`), then ran `python3 -B -W error test_verify_candidate.py` as a subprocess with
   `cwd` = the mutant directory so the test's `from verify_candidate import evaluate` imports
   the mutant. Environment: `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`.
4. Classified each run: `KILLED` = test subprocess exited nonzero; `SURVIVED` = exited 0 with
   `8/8 PASS`. For killed mutants the failing selftest assertion (message and 1-based index) was
   parsed from the `AssertionError` traceback and matched against the eight `expect()` messages.
5. Temporary directories were removed by `tempfile.TemporaryDirectory`; no files were written
   outside this directory. Re-running the script produced a byte-identical `output.json`.

Reproduce from the repository root:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w20/script.py
```

`output.json` is the exact stdout capture of that command.

## Result

- Mutants designed / applied: **26 / 26** (0 not applied; all single-point, all syntactically valid).
- **Killed: 7. Survived: 19. Mutation score = 7/26 = 0.269230769… (26.92%).**
- The selftest only covers the positive Species-2 path, one `C5=2.2` rejection, one `C5^2`
  submultiplicativity excess, the Species-1 positive path, d=7 equality rejection, a missing
  d=6 rejection, timeout flag, and removed `novelty`. Almost every metadata, boundary,
  tolerance, non-finite, malformed-output, and dual-gate check is untested.

### Mutation table

`applied` = the exact substring was found (once) and replaced. For survivors the "detail"
column names the concrete coverage gap expanded in the survivor list below.

| ID | Target | Mutation (original → mutant) | Applied | Outcome | Failing assertion / gap |
|---|---|---|---|---|---|
| M01 | metadata.claim length | `len(claim.strip()) >= 20` → `>= 0` | yes | **SURVIVED** | gap G1 |
| M02 | metadata.definitions length | `len(definitions.strip()) >= 20` → `>= 0` | yes | **SURVIVED** | gap G2 |
| M03 | metadata.source pod/agent | `and bool(source.get("agent","").strip())` → `and True` | yes | **SURVIVED** | gap G3 |
| M04 | metadata.closest_buckets range | `1 <= x <= 28` → `1 <= x <= 999` | yes | **SURVIVED** | gap G4 |
| M05 | metadata.why_not length | `len(why.strip()) >= 40` → `>= 0` | yes | **SURVIVED** | gap G5 |
| M06 | metadata.prior_art_queries | `len(queries) > 0` → `len(queries) >= 0` | yes | **SURVIVED** | gap G6 |
| M07 | species normalisation (case) | drop `.lower()` | yes | **SURVIVED** | gap G7 |
| M08 | species normalisation (alias) | `"species2"` → `"species_two"` in accepted set | yes | **KILLED** | assert #1: `species2 fully valid synthetic table passes` |
| M09 | script existence | `script.is_file()` check → `True` | yes | **SURVIVED** | gap G8 |
| M10 | runtime exit code | `exit_code == 0 and not timeout` → `True` | yes | **SURVIVED** | gap G9 |
| M11 | runtime within 60 seconds | `<= 60.0` → `<= 600.0` | yes | **SURVIVED** | gap G10 |
| M12 | output JSON top-level object | `if not isinstance(parsed, dict):` → `if False:` | yes | **SURVIVED** | gap G11 |
| M13 | species2 key presence | `SPECIES2_KEYS` → `SPECIES2_KEYS[:4]` | yes | **SURVIVED** | gap G12 |
| M14 | finite-number check | drop `and math.isfinite(float(x))` | yes | **SURVIVED** | gap G13 |
| M15 | Kbar lower bound direction | `v[key] >= m - 1e-12` → `<= m - 1e-12` | yes | **KILLED** | assert #1: `species2 fully valid synthetic table passes` |
| M16 | submultiplicativity direction | `v[lhs_key] <= rhs + 1e-12` → `>= rhs + 1e-12` | yes | **KILLED** | assert #1: `species2 fully valid synthetic table passes` |
| M17 | C5 threshold | `v["C5"] >= SQRT5 - 1e-12` → `>= 0.0` | yes | **KILLED** | assert #2: `species2 C5 = 2.2 is rejected` |
| M18 | C7 strictness | `v["C7"] < VARTHETA_C7` → `<= VARTHETA_C7` | yes | **SURVIVED** | gap G14 |
| M19 | Cbar7 strictness | `v["Cbar7"] > VARTHETA_C7_COMP` → `>=` | yes | **SURVIVED** | gap G15 |
| M20 | complement duality removal | `prod >= 7.0 - 1e-9` → `True` | yes | **SURVIVED** | gap G16 |
| M21 | species1 metric_name | `len(metric_name.strip()) >= 5` → `>= 0` | yes | **SURVIVED** | gap G17 |
| M22 | species1 direction | accept `"lower_is_better"` too | yes | **SURVIVED** | gap G18 |
| M23 | d=5/6/7 strict `>` baseline | `value > baseline` → `value >= baseline` | yes | **KILLED** | assert #5: `species1 equality with the d=7 local decay is rejected` |
| M24 | missing-dim handling | `_get_dim_value` missing → `0.0` instead of `None` | yes | **KILLED** | assert #6: `species1 needs finite d=4,5,6,7 values` |
| M25 | tolerance 1e-12 → 1e-6 | submultiplicativity `rhs + 1e-12` → `rhs + 1e-6` | yes | **SURVIVED** | gap G19 |
| M26 | runtime timeout flag | `"timeout": True` → `"timeout": False` | yes | **KILLED** | assert #7: `evaluator timeout is a gate failure` |

### Killed mutants (what the selftest does catch)

| Assertion # | Selftest assertion message | Killed mutants |
|---|---|---|
| 1 | species2 fully valid synthetic table passes | M08, M15, M16 |
| 2 | species2 C5 = 2.2 is rejected | M17 |
| 3 | species2 C5^2 submultiplicativity failure is rejected | — (not reached by any mutant here; M16 dies earlier at #1) |
| 4 | species1 margins beating (3/7)^d at d=5,6,7 pass | — |
| 5 | species1 equality with the d=7 local decay is rejected | M23 |
| 6 | species1 needs finite d=4,5,6,7 values | M24 |
| 7 | evaluator timeout is a gate failure | M26 |
| 8 | missing Buckets 1-28 attestation is rejected | — |

## Survivor list — concrete selftest coverage gaps and recommended additional tests

No test file was edited. Each recommended test is an addition for the gate owners to consider.

- **G1 / M01 — `metadata.claim` minimum length is untested.**
  No selftest supplies a claim shorter than 20 characters, a blank claim, or a non-string claim;
  relaxing the minimum to 0 leaves all 8 tests green.
  *Recommended test:* add species2 cases with `claim="too short"` and `claim="   "` and require
  `"metadata.claim"` in `failed_checks`.

- **G2 / M02 — `metadata.definitions` minimum length is untested.**
  No selftest supplies short or missing definitions; relaxing the minimum to 0 leaves all 8
  tests green.
  *Recommended test:* add cases with `definitions="x"` and with `definitions` removed; require
  `"metadata.definitions"` in `failed_checks`.

- **G3 / M03 — `metadata.source` pod/agent presence is untested.**
  No selftest omits `source.agent` or `source.pod`, or supplies blank/non-string values;
  removing the `source.agent` non-empty requirement leaves all 8 tests green.
  *Recommended test:* add cases removing `source.agent`, removing `source.pod`, and setting each
  to `"   "`; require `"metadata.source"` in `failed_checks`.

- **G4 / M04 — `metadata.closest_buckets` range is untested.**
  No selftest tests buckets outside 1..28, empty lists, bools, or non-integers; allowing up to
  999 leaves all 8 tests green.
  *Recommended test:* add cases with `closest_buckets=[0]`, `[29]`, `[]`, and `[True]`; require
  `"metadata.closest_buckets"` in `failed_checks` for each.

- **G5 / M05 — `metadata.why_not_closed` minimum length is untested.**
  No selftest uses a short or blank `why_not_any_closed_bucket`; relaxing the minimum to 0
  leaves all 8 tests green.
  *Recommended test:* add a case with `why_not_any_closed_bucket="x"` and require
  `"metadata.why_not_closed"` in `failed_checks`.

- **G6 / M06 — `metadata.prior_art_queries` non-emptiness is untested.**
  No selftest uses an empty `prior_art_queries` list or a blank/non-string query; accepting
  `[]` leaves all 8 tests green.
  *Recommended test:* add cases with `prior_art_queries=[]` and `[""]` and require
  `"metadata.prior_art_queries"` in `failed_checks`.

- **G7 / M07 — species normalisation of case/whitespace/hyphens is untested.**
  All selftest outputs spell species exactly as lowercase `"species1"` / `"species2"`; removing
  `.lower()` leaves all 8 tests green.
  *Recommended test:* add species2/species1 outputs with `species="SPECIES_2"` and
  `" Species-1 "` that must pass, and `species="species3"` that must fail
  `metadata.species`.

- **G8 / M09 — script existence / path validation is untested.**
  No selftest references a missing script path, an empty script string, or a non-string script;
  marking the existence check always true leaves all 8 tests green.
  *Recommended test:* add cases with `script="missing.py"`, `script=""`, and `script=123`;
  require `"metadata.script"` in `failed_checks` and that no evaluator is run.

- **G9 / M10 — nonzero evaluator exit code is untested.**
  No selftest evaluator exits nonzero: every fixture exits 0 and the timeout fixture still fails
  via `output.json`. Removing the `exit_code == 0` requirement leaves all 8 tests green.
  *Recommended test:* add an evaluator that prints a valid species2 JSON object and then calls
  `sys.exit(1)`; require `"runtime.exited_zero"` in `failed_checks`.

- **G10 / M11 — the 60-second wall-clock cap is untested.**
  No selftest measures the 60-second cap; the timeout test passes `timeout=0.25` and only
  asserts `run.timeout`. Relaxing `<= 60.0` to `<= 600.0` leaves all 8 tests green.
  *Recommended test:* monkeypatch `verify_candidate.time.monotonic` to report start `t` and
  `t+61` for an instant evaluator, then require `"runtime.within_60_seconds"` in
  `failed_checks`; also pin that exactly 60.0 passes and 60.0+ε fails.

- **G11 / M12 — malformed / non-object output JSON is untested.**
  No selftest emits malformed JSON, empty stdout, or a non-object JSON value (list/string/
  number); dropping the top-level-dict rejection leaves all 8 tests green. With the mutant, a
  non-dict output can then raise `AttributeError` inside `_checks_species2` instead of failing
  cleanly with `output.json`.
  *Recommended test:* add evaluators printing `"not json"`, `""`, and `"[1,2]"`; require
  `evaluate` not to raise and to put `"output.json"` in `failed_checks`.

- **G12 / M13 — required species2 key presence is untested.**
  No selftest omits a required species2 graph key; weakening `output.values_present` to only the
  first four keys leaves all 8 tests green. (`output.values_finite` still rejects missing keys,
  so this gap is about the dedicated presence check id and per-key coverage.)
  *Recommended test:* for each key in `SPECIES2_KEYS`, drop that key and require
  `"output.values_present"` in `failed_checks` (separately from non-numeric values).

- **G13 / M14 — finite-number enforcement (NaN/Inf/bool/string) is untested.**
  No selftest supplies NaN, `Infinity`, `-Infinity`, bool, or string values; removing
  `math.isfinite` accepts NaN/Infinity (Python `json` accepts those tokens by default) and
  leaves all 8 tests green.
  *Recommended test:* add species2 values containing `float("nan")`, `float("inf")`, `True`,
  and `"2.0"` (via `json.dumps`, which permits NaN/Infinity) and require
  `"output.values_finite"` in `failed_checks`.

- **G14 / M18 — C7 strict inequality boundary is untested.**
  No selftest probes equality at `C7 = vartheta(C7)`; relaxing `<` to `<=` leaves all 8 tests
  green.
  *Recommended test:* add a species2 table with `C7=VARTHETA_C7`,
  `Cbar7=VARTHETA_C7_COMP+0.01`, consistent squares/products, and require
  `"gate3.C7_below_vartheta"` in `failed_checks`.

- **G15 / M19 — Cbar7 strict inequality boundary is untested.**
  No selftest probes equality at `Cbar7 = vartheta(Cbar7)`; relaxing `>` to `>=` leaves all 8
  tests green.
  *Recommended test:* add a species2 table with `Cbar7=VARTHETA_C7_COMP` exactly and `C7=3.5`
  (so `C7*Cbar7 >= 7` and only the Cbar7 boundary check is implicated), and require
  `"gate3.Cbar7_above_vartheta"` in `failed_checks`.

- **G16 / M20 — complement duality check removal is untested (policy-critical).**
  No selftest has a table with `C7 < vartheta(C7)` and `Cbar7 > vartheta(Cbar7)` while
  `C7*Cbar7 < 7` (the passing fixture has product exactly 7); removing the complement-duality
  check leaves all 8 tests green, even though COMMON_BRIEF states a complement-duality failure
  is a gate failure.
  *Recommended test:* add a species2 table with `C7=3.2`, `Cbar7=2.12` (product 6.784 < 7,
  both strict Gate-3 inequalities satisfied) and all other keys valid; require
  `"complement_duality.C7_Cbar7"` in `failed_checks` and `passed` false.

- **G17 / M21 — species1 `metric_name` validation is untested.**
  No selftest uses a missing, empty, one-character, or non-string `metric_name`; relaxing the
  `>= 5` check to `>= 0` leaves all 8 tests green.
  *Recommended test:* add species1 outputs omitting `metric_name` and with `metric_name="x"` and
  `123`; require `"output.metric_name"` in `failed_checks`.

- **G18 / M22 — species1 `direction` validation is untested.**
  No selftest supplies a wrong or mixed-case direction; adding `"lower_is_better"` to the
  accepted set leaves all 8 tests green.
  *Recommended test:* add species1 outputs with `direction="lower_is_better"` and
  `direction=""`; require `"output.direction"` in `failed_checks`; optionally check
  `"HIGHER_IS_BETTER"` normalises to accepted.

- **G19 / M25 — the 1e-12 numerical tolerances are untested.**
  No selftest places a value inside the 1e-12..1e-6 tolerance band; relaxing the
  submultiplicativity tolerance to 1e-6 leaves all 8 tests green (`C5_sq=5.1` has excess 0.1,
  far outside both bounds). The same applies to the `1e-12` tolerances on Kbar validity and the
  C5 threshold.
  *Recommended test:* add species2 tables with `C7_sq=C7*C7+5e-7` (must fail
  `"gate1.submultiplicative.C7_sq"`) and `C7_sq=C7*C7+5e-13` (must pass), pinning the 1e-12
  tolerance; add analogous Kbar/C5 boundary probes.

## What the selftest covers well

The positive Species-2 path (all nine keys, valid Kbar values, submultiplicativity equalities,
C5=sqrt(5), C7<vartheta, Cbar7>vartheta, product=7), rejection of `C5=2.2`, rejection of a
`C5_sq` submultiplicativity excess of 0.1, the positive Species-1 path through d=4..7, rejection
of d=7 equality with `(3/7)^7`, rejection of a missing d=6, the timeout flag, and removal of the
whole `novelty` attestation. Mutating any of those directly was killed (M08, M15, M16, M17, M23,
M24, M26).

## Files

- `script.py` — deterministic mutation harness; reads originals as text, copies to tempdirs,
  applies one mutation at a time, runs the selftest in each mutant tempdir, prints JSON.
- `output.json` — exact captured stdout of `script.py` (full per-mutant records, hashes,
  sanity 8/8, mutation table data, survivor gaps/recommendations).
- `submission.json` — machine-readable submission per `templates/SUBMISSION_TEMPLATE.json`.
- `README.md` — this report.

## Falsifier

Re-run `script.py`; any mutant reported here as `SURVIVED` that makes the copied selftest exit
nonzero, or any `KILLED` mutant whose failing assertion differs from the recorded one, refutes
the corresponding row. Also check the recorded SHA-256 hashes of the originals remain
unchanged.
