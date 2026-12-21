# qd-p6-w01 — Harden/audit copied verifier v1.1.0

Pod 6 (independent adversarial auditor), worker `qd-p6-w01`.
Round-1 isolated: only files under this directory (and read-only reads of
`checks/`, `seeds/`, campaign docs) were used. **No Pod-1..5 Round-1 output was
read.** `checks/` was not modified.

## Status

**COMPLETE — audit finished; verifier is usable with important caveats; 8
demonstrated findings (1 critical false-accept bypass, 2 high-impact process
gaps, 5 medium/low robustness/trust gaps).** All 46 CLI cases in the harness
met their recorded expectations; 64/64 selftests pass; the copied hash matches.

## 1. Copy integrity and baseline runs (from the new campaign root)

| Item | Result |
|---|---|
| `checks/verify_lower_and_quantum.py` sha256 | `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d` — **matches** expected |
| Tool / version / lines / bytes | `verify_lower_and_quantum.py` / `1.1.0` / 3265 / 152308 |
| `--schema` | exit 0, 5912-byte JSON, stderr empty → `evidence/schema.json` |
| `--selftest` | exit 0, **64/64 passed**, 0 failed, stderr empty → `evidence/selftest.json` |
| `checks/test_verify_lower_and_quantum.py` | `PASS: verifier selftest 64/64 matched; schema OK; exit 0` |
| Verifier hash after all runs | unchanged |
| `__pycache__`/`.pyc`/binaries | none left under campaign root from this worker |

All commands ran with `CUDA_VISIBLE_DEVICES=""`,
`PYTHONDONTWRITEBYTECODE=1`, and
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` from the campaign root.
Host facts: Python 3.15.0, numpy 2.5.4, Lean 4.32.2 (`--githash`
`f3b06c705e6c85f5314019d5d3baab0fec5b580c`); the first pinned Lean candidate
(`~/.elan/toolchains/leanprover--lean4---v4.32.2/bin/lean`) hashes to
`1b370cfcbf44e80d1b004ab1b1ab9a4c73951f9f7c242140bcff9bc577576554`, matching
the source's `LEAN_PINNED_SHA256`.

## 2. Deliverables / reproduction

Run from the campaign root (or pass no args; scripts locate the root themselves):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_audit/agents/qd-p6-w01/scripts/run_cli_failclosed_tests.py

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_audit/agents/qd-p6-w01/scripts/run_seed_audit.py

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_audit/agents/qd-p6-w01/scripts/source_audit_static.py
```

Scripts (all in `scripts/`):

- `run_cli_failclosed_tests.py` — creates synthetic fixtures under
  `evidence/fixtures/`, runs the pinned verifier in 46 subprocess cases, saves
  exact stdout/stderr per case under `evidence/cli/`, and writes
  `evidence/cli_failclosed_report.json` + `evidence/cli_tests.log`.
- `materialize_seed_txt.py` — converts the two plain-text seeds
  (`seeds/d5_M367.txt`, `seeds/d8_M12143.txt`) into witnesses under
  `evidence/materialized_seeds/` (read-only on `seeds/`).
- `run_seed_audit.py` — runs `--scan-dir seeds` and verifies the materialized
  d5/d8 witnesses; writes `evidence/seeds_*.json`, `evidence/seed_audit.log`,
  `evidence/seeds_audit_summary.json`.
- `source_audit_static.py` — AST/regex source audit → `evidence/source_audit.json`.

Captured baseline evidence: `evidence/sha256.txt`, `evidence/schema.json`,
`evidence/selftest.json`, `evidence/source_audit.json`,
`evidence/cli_failclosed_report.json`, `evidence/cli_tests.log`,
`evidence/seeds_scan.json`, `evidence/seeds_materialized_scan.json`,
`evidence/seeds_audit_summary.json`.

## 3. Findings (adversarial audit)

Severity is my assessment for using v1.1.0 as a certificate gate in this
campaign. None of these were fixed by me: the hard rule says write only under
this worker directory; `checks/` belongs to Pod-6 lead/root.

### F4 (CRITICAL, false accept) — POVM `povm_m11_code` accepted with no `data`

Location: `verify_povm` lines 1353 and 1521-1523.

The whole matrix/array check block is behind
`if sites_ok and m_ok and is_int(rank) and rank >= 1 and isinstance(data, dict):`.
When `data` is missing, `null`, or a list, **no check is added for the missing
data**, all metadata checks pass, and line 1522 accepts when
`ok and claim_type == "povm_m11_code" and m == 11 and _is_c7_square(graph)`.
There is no unconditional `data` presence/dict check.

Evidence (cases 40/41/42, all **exit 0**, `ok=true`, `accepted=true`,
`status="verified_m11_code"`):

- `evidence/cli/40_povm_missing_data_BYPASS.stdout.json` — manifest with only
  metadata (`claim_id`, `claim_type`, `graph`, `m=11`, `rank=1`,
  `local_dimension=1`, 49 `sites`), no `data` field.
- `evidence/cli/41_povm_data_null_BYPASS.stdout.json` — `"data": null`.
- `evidence/cli/42_povm_data_empty_list_BYPASS.stdout.json` — `"data": []`.
- Control `43_povm_data_dict_missing_npz`: `data` is a dict whose `.npz` does
  not exist → exit 1 (`data.exists`), so the bypass is specifically the
  non-dict/absent `data`.

Minimal reproduction (accepted by the copied verifier):

```json
{"manifest_kind":"povm_code","claim_id":"any","claim_type":"povm_m11_code",
 "graph":"C7⊠²","m":11,"rank":1,"local_dimension":1,
 "sites":[[x,y] for x in range(7) for y in range(7)]}
```

Fix required before trusting any `accepted` POVM result: add an unconditional
`chk.add("data.dict_present", isinstance(data, dict), ...)` (and fail closed
otherwise). Until then **never treat `accepted=true` / `status=verified_m11_code`
as evidence that arrays were checked**; require the report to contain
`data.sha256`, `data.rho_present`, `effects.*`, `completeness.*`,
`orthogonality.*` checks.

### F1 (HIGH, trust boundary) — NPA "upper exclusion" accepted from self-declared floats only

Location: `verify_npa` lines 1096-1111 (float objectives), 1135-1175
(self-declared residuals/PSD), 1177-1187 (`matrices` optional), 1190-1275
(`dual_receipt` may supply only an `eigenvalues` list), 1277
(`accepted = bool(ok and claim_type == "upper")`).

A manifest with **no matrices at all** and a `dual_receipt` containing only
`"eigenvalues": [2.0, 1.0]` plus self-declared float objectives/residuals/PSD
values is accepted with exit 0 and `status="verified_upper_exclusion"` (case
30). The verifier checks internal float consistency/hashes but **not the SDP
data, the dual objective provenance, or that any declared eigenvalue belongs to
any matrix**. This is partly intended by the schema ("matrices or eigenvalues
list"), but the status string is much stronger than what is checked.

Related sub-issues:

- **F2 (MEDIUM, weak residual check)** — lines 1141-1149: a single residual
  key `"primal_dual_gap": 0.0` produces tokens containing both `primal` and
  `dual`, so both `has_primal_res` and `has_dual_res` become true and the
  manifest is accepted (case 32). Require two distinct fields or explicit
  `primal_residual`/`dual_residual` semantics.
- **F8 (LOW, status relaxation)** — line 1053 treats `solver.status ==
  "optimal_inaccurate"` as decisive; a float-only manifest with that status is
  accepted (case 36). For a certificate use only `optimal`/`solved`, or
  require stronger residuals/gap for `optimal_inaccurate`.
- **Implicit default threshold 11.0** — line 1251:
  `threshold = receipt.get("threshold", obj.get("threshold", 11.0))`. If the
  manifest omits both, the margin is computed against a hard-coded 11.0
  (accepted in case 31). Require an explicit threshold for an upper claim.
- `graph` is not checked in `verify_npa`; claimed bound is optional; solver
  identity is a string label, not a cryptographic attestation.

Evidence: `evidence/cli/30_npa_float_only_receipt.stdout.json`,
`31_npa_default_threshold_11.stdout.json`,
`32_npa_single_residual_key.stdout.json`,
`36_npa_optimal_inaccurate_status.stdout.json`;
negative controls 33/34 fail `residuals.bounded` as expected.

Recommendation: for any Pod-1 claim, require `dual_receipt.matrices` with
verified hashes, and an independent exact rational Farkas/PSD certificate
(`checks/verify_rational_farkas.py`); treat v1.1.0 `accepted=true` as
"paperwork consistent" only, never as proof.

### F6 (HIGH, fail-open in scan mode) — `--scan-dir` silently skips malformed JSON and still exits 0

Location: `verify_paths` lines 2600-2611 add parse failures only to
`discovery["parse_errors"]` and `continue`; they never become result entries;
`main` line 3246 computes `report["ok"]` only from `results`. A directory with
one valid witness plus one malformed/duplicate-key JSON exits **0** with
`ok=true` (cases 63/64; `discovery.parse_errors` has 1 entry). If the whole
directory has no candidates, it does exit 1 (`scan.candidates_found`), but a
single decoy/good file hides any number of unparseable candidate files.

Evidence: `evidence/cli/63_scan_mixed_valid_malformed.stdout.json`,
`64_scan_mixed_valid_dupkey.stdout.json`. Recommendation: surface each
parse/read failure as a failed result (or make `report.ok` include
`discovery.parse_errors`).

### F7 (HIGH for Round-1 isolation, procedural gate) — `--authorize-pod-scan` only checks the scan-dir root string

Location: `_is_other_pod_path` lines 2523-2531; `verify_paths` lines
2568-2571 (explicit paths), 2583-2591 (gate), 2592-2619 (`os.walk`).
`--authorize-pod-scan` is an unauthenticated boolean; any caller can pass it.
Even without it:

1. **Explicit `--manifest`/`--witness` paths are never gated** (case 67:
   manifest under a `.../runs/round1/pod1_gate_fixture/` path exits 0).
2. **Parent directory bypass**: gate matches a path only if the scan root
   itself matches `/runs/round[12]/pod(?!6)[0-9][^/]*`. `--scan-dir
   <campaign>/runs/round1` (or the campaign root) does not match, and
   `os.walk` descends into every Pod-1..5 subdirectory with no authorization
   (case 69 demonstrates with a synthetic `.../runs/round1/pod1_gate_fixture/`
   tree inside this worker directory; **no real Pod-1..5 file was read**).
3. **Symlinked file bypass**: `followlinks=False` stops directory symlinks,
   but a symlinked `.json` file in a non-pod scan root is read, even when its
   resolved target is under a pod1-like path (case 68, synthetic).
4. The regex is naming-convention based, not containment based; renamed or
   symlinked layouts escape it. `--resolve_existing` (lines 270-292) also
   allows absolute paths and walks up 8 ancestors, so manifest path fields are
   not confined to the manifest directory.

Evidence: `evidence/cli/65..69*.stdout.json`. Recommendation: make the gate a
containment check against the known pod directories for every path read
(including resolved symlink targets and explicit paths), require a root-issued
capability/token rather than a bare flag, and keep Round-1 scans physically
restricted to pod6/prior sources.

### F5 (MEDIUM/HIGH operational) — Lean manifests trust captured logs unless `--rerun-lean` is passed; pin constants are unused

Location: `verify_lean` lines 2227-2233 (capture parsed), 2236-2268 (replay
only under `--rerun-lean`); `_find_pinned_lean` lines 1899-1919; constants
lines 101-102.

- Without `--rerun-lean`, a manifest whose captured `#print axioms` text and
  `axioms` map both claim `[propext]` for an actually axiom-free trivial
  theorem is accepted (`exit 0`, `accepted=true`, case 52). With
  `--rerun-lean`, the same manifest is rejected (`exit 1`; failures
  `capture.parsed_matches_replay`, `axioms.claimed_matches.audit_w01_trivial`),
  and the honest trivial theorem is replayed/accepted (`exit 0`, case 51).
- `LEAN_EXPECTED_COMMIT` and `LEAN_PINNED_SHA256` are defined once and **never
  referenced** (verified by AST/regex occurrence count in
  `evidence/source_audit.json`). `_find_pinned_lean` accepts any candidate
  binary reporting version `4.32.2`; it does not check the hash/commit. The
  selected candidate on this host happens to match both.
- Capture files referenced via `lean.stdout_path`/`log_path` are hashed only
  when listed under `logs`/`capture_files` with a `sha256`; the plain path
  forms are read without hash binding. Exit code/version are manifest fields.
- `_verify_lean_legacy` (lines 2303-2463) is dead code (defined once, no call
  sites); it would execute `lean.command` with inherited environment if ever
  wired in. The reachable canonical path re-executes with pinned Lean and
  sanitized environment; keep using `--rerun-lean` at sync and never wire the
  legacy path.

Recommendation: use `--rerun-lean` for every Lean audit; verify the pinned
binary's sha256/commit in `_find_pinned_lean`.

### F3 (LOW/MEDIUM robustness) — huge JSON integer crashes NPA verification instead of structured fail

`is_finite_number` returns true for arbitrarily large Python ints; `verify_npa`
then calls `float(primal)` (line 1097, same pattern at several receipt fields
lines 1237-1271). A manifest with `"primal": 10**400` (401-digit JSON integer)
passes strict parsing and raises uncaught `OverflowError: int too large to
convert to float`; process exits 1 but **prints a traceback and no JSON report**
(case 35, `evidence/cli/35_npa_huge_int_crash.stderr.txt`), breaking the
"all modes print one deterministic JSON report" contract. Floats such as
`1e400`/`NaN`/`Infinity` are correctly rejected at parse time (exit 1,
`json.strict_parse`).

## 4. CLI fail-closed matrix (46 cases; full data in `evidence/cli_failclosed_report.json`)

Confirmed fail-closed with exit 1 and failed check:

| Input | Exit | Kind / failed check |
|---|---:|---|
| missing `--witness`/`--manifest` file | 1 | `io_error`, `io.exists` |
| malformed JSON / empty file / non-UTF-8 | 1 | `parse_error`, `json.strict_parse` |
| duplicate object key (top-level and nested) | 1 | `parse_error`, `json.strict_parse` |
| `NaN`, `Infinity`, `-Infinity`, `1e400` | 1 | `parse_error`, `json.strict_parse` |
| wrong/unknown kind, top-level array, top-level null | 1 | `schema.kind` |
| duplicate `witness_id` across two files | 1 | `global.unique_id` |
| discrete point float/bool/out-of-range, `d=0` | — | covered by selftest (`schema.points_integer_range`, `schema.d`) |
| torus float coordinate | 1 | `schema.coords_exact_rational_in_range` |
| NPA negative or >1e-6 residual | 1 | `residuals.bounded` |
| POVM `data` dict with missing `.npz` | 1 | `data.exists` |
| `--scan-dir` missing dir | 1 | `scan_error`, `scan.dir_exists` |
| scan dir with no recognized candidates | 1 | `scan_error`, `scan.candidates_found` |
| scan other-pod-like root without `--authorize-pod-scan` | 1 | `sync_gate.pod_scan_authorized` |
| no arguments | 2 | usage error on stderr |

Correctly accepted (exit 0): valid discrete d=1 M=3 witness; valid exact
rational torus witness; valid model Lean manifest replayed with pinned Lean;
scan of synthetic gate fixture with `--authorize-pod-scan`; `--json-out` file
identical to stdout. Selftest via CLI: 64/64.

Notable interface looseness: `--witness` and `--manifest` accept the same
objects (a discrete witness passed to `--manifest` exits 0, case 18); object
class is not enforced by the flag.

## 5. Static audit notes

### Float trust

- **Discrete witnesses**: integers only (`type(x) is int`, bool/float rejected);
  two exact methods (big-int bitmask; int64 numpy direct/bucketed cyclic
  Chebyshev). No floats used in the conflict verdict. `exact_bound_certificate`
  uses `Fraction(BASELINE_STR) ** d` for the baseline comparison — exact.
- **Torus witnesses**: exact `Fraction` parsing only (floats/bools rejected,
  strict `fullmatch` regex); exact Fraction pairwise for `pairs <= 120000`,
  otherwise exact integer LCM scaling with an equivalent cyclic-distance test
  and a sampled Fraction cross-check. No floats in the conflict verdict. Note
  the `pairs <= 120000` threshold compares pairs, while schema text says
  `pairs*d <= 2e6` (documentation mismatch; both remain exact).
- **NPA**: all numbers are JSON floats/ints trusted as declared; no SDP data,
  no matrix required (F1), PSD can be a self-declared eigenvalue list, margin
  default 11.0, `optimal_inaccurate` accepted. Float64 only.
- **POVM**: float64 numpy checks with tolerances: trace/Hermitian/PSD/rank
  1e-9, completeness 1e-9, Gram/orthogonality 1e-12. A passing m=11 POVM is a
  **numerical** survivor, not an exact cyclotomic/algebraic certificate;
  `accepted=true` does not satisfy the exact-lift requirement in
  `CERTIFICATE_FORMAT.md`.
- **Lean**: static scan + `#print axioms` parsing; without `--rerun-lean`
  captures are trusted (F5); replay path uses `--trust=0` and a fresh baseline
  `Init` check.

### Arbitrary / structural limits (documented, mostly deliberate)

- `d` must be an integer in `1..16` for discrete and torus witnesses (schema
  and lines 333/340/782); any valid d>16 witness is rejected. No arbitrary
  point-count cap, but big-int grid path allocates `7**d` bits for `d<=10`.
- `NPA_LEVEL == 4` exactly; `NPA_GAP_TOL = 1e-6`, `NPA_RESIDUAL_TOL = 1e-6`,
  `NPA_PSD_TOL = 1e-7`, `NPA_EIG_MATCH_TOL = 1e-6`, `NPA_MIN_MARGIN = 1e-6`;
  POVM tolerances as above; Lean version pinned to `4.32.2` (regex on
  `lean.version`).
- Torus method switch at `pairs <= 120000`; `_resolve_existing` walks at most 8
  ancestors; `--scan-dir` collects only lowercase `.json`; NPA default
  threshold 11.0; `selftest` wrapper requires total >= 60.
- No JSON/file-size or time limits inside the verifier (so no silent resource
  gates, but a very large matrix/JSON can consume memory/CPU).

### Path assumptions

- Manifest-relative paths resolve relative to the manifest's directory first,
  then up to 8 ancestors (so campaign-root-relative Pod-5 paths work at the
  expected depth); **absolute paths are accepted as-is** and path traversal is
  possible. `_resolve_existing` is not confined to the manifest/campaign tree.
- Lean pin candidates: `~/.elan/toolchains/leanprover--lean4---v4.32.2/bin/lean`
  then `/opt/homebrew/bin/lean` (HOME-dependent; `--rerun-lean` fails closed if
  absent). On this host the first exists and matches version/hash/commit.
- Report `path` fields use `os.path.relpath(path, os.getcwd())`; run from the
  campaign root for the paths recorded here.
- `--scan-dir` gate uses resolved path regex, not containment (F7).

### `--scan-dir` / `--authorize-pod-scan` / `--rerun-lean` usability

- `--scan-dir` works from the new campaign root (tested on `seeds/` and on
  synthetic dirs). Caveats: F6 fail-open parse errors, F7 gate bypasses.
- `--authorize-pod-scan` is a bare boolean flag accepted from anyone; it only
  changes behavior for a scan root that itself matches the other-pod regex.
  The gate was exercised only on synthetic fixtures inside this worker
  directory; no actual Pod-1..5 directory was scanned in Round 1.
- `--rerun-lean` works: canonical replay of a trivial Lean 4.32.2 theorem
  exited 0 and caught a fabricated capture when enabled. It is optional; use it
  for every Lean audit. It ignores manifest `lean.command` in the reachable
  canonical path.

## 6. Seeds audit (read-only; pre-existing campaign seeds)

Run with `--scan-dir seeds` (discovers the two JSON witnesses; `.txt` seeds
are not `.json` and are skipped by scan). Plain-text d5/d8 seeds were then
materialized under `evidence/materialized_seeds/` and verified. All four were
accepted by the pinned verifier (exit 0, zero failed checks):

| Seed | d | M | Exact baseline verdict | minimal M to beat baseline |
|---|---:|---:|---|---:|
| `seeds/d10_M134705.json` | 10 | 134,705 | does **not** beat `3.2588407547461085` | 135,093 |
| `seeds/d6_M1120.json` | 6 | 1,120 | does **not** beat baseline | 1,198 |
| `seeds/d5_M367.txt` (materialized) | 5 | 367 | does **not** beat baseline | 368 |
| `seeds/d8_M12143.txt` (materialized) | 8 | 12,143 | does **not** beat baseline | 12,721 |

Seed sha256s: d10 `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`,
d5 `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`,
d6 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`,
d8 `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59`.
These are seed sanity checks only, not new claims; d10 M134705's float root is
3.25790466561506 (below baseline), and the exact threshold to beat the baseline
is 135093 as stated in `TARGETS.md`. Materialized witnesses in this worker
directory are audit fixtures, not submissions for the lower-bound record.

## 7. Hygiene / isolation attestation

- Writes confined to `runs/round1/pod6_audit/agents/qd-p6-w01/`; the only
  deletion/reset was of this worker's own `evidence/fixtures/` and
  `evidence/cli/` at harness start.
- `checks/verify_lower_and_quantum.py` sha256 before and after all work:
  `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`.
- No Pod-1..5 Round-1 file was opened; gate tests used synthetic fixtures under
  this worker directory. No git commands, no installs, no CUDA.
- No `__pycache__`, `.pyc`, or compiled binaries created/left in the campaign
  root by this worker.
