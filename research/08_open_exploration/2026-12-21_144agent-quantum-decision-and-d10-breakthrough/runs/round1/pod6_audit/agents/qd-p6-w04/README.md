# qd-p6-w04 — adversarial fixture suite for the pinned `npa_degree4` path

Agent: `qd-p6-w04` (Pod 6, independent adversarial auditor), Round 1.
Write scope: this directory only. No Pod-1..5 Round-1 output was read and no
file outside this directory was modified.

Verifier under test: `checks/verify_lower_and_quantum.py` v1.1.0, sha256
`da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`
(re-hashed before and after the suite; unchanged).

## Result: PASS

- **150 manifests** (plus **12 matrix files**) exercised; **150/150 matched**
  hard-coded expected outcomes. Every fixture's exit code, `ok`, `accepted`,
  `status`, kind, id and exact `failed_checks` set matched.
- **26** fixtures end with verifier `ok=true` and CLI exit code `0`:
  - **23** are `accepted=true`, `status=verified_upper_exclusion`:
    **15 positive controls** + **8 leniency probes** (see below).
  - **3** are `ok=true` but `accepted=false`,
    `status=checks_passed_non_certificate`: `claim_type` lower, diagnostic, and
    missing claim type/claim (defaults to diagnostic).
- **124** fixtures are `status=rejected`, exit code `1`.
- Batch invocation of all 150 manifests: `checked=150`, `passed=26`,
  `failed=124`, `accepted_as_certificate=23`, exit `1`; every result matched
  its per-fixture run (correlated by manifest path).
- Verifier `--selftest`: **64/64**, exit `0`. `--schema`: exit `0`, version
  `1.1.0`, `npa_degree4` present.
- Determinism: all **163** fixture files byte-identical after regeneration;
  5 complex fixture reports repeated byte-identically; two complete suite runs
  produced the identical digest over the aggregate captured outputs
  (`summary.json`, `batch_verify.json`, `exit_codes.json`, `failed_checks.json`,
  `OUTCOMES.tsv`, `RESULTS_TABLE.md`, `schema.json`, `selftest.json`)
  `6ac8355262375fadf7a455d54141e5b2964c4cc456a340425bd72782c05d6b7a`.
- Hygiene: no `__pycache__`, no `*.pyc`, no `.tmp` leftover, no stderr from
  verifier runs. The suite sets `TMPDIR` to a directory inside this worker
  directory for the selftest and removes it.

**Important scope note.** All 23 accepted manifests are synthetic controls or
leniency probes. Acceptance means the manifest passes the pinned verifier's
format/provenance/eigenvalue checks; it is not a mathematical proof of
`alpha*(C7⊠²) <= 10`. The positive baseline is accepted even though its
objectives (`primal = dual = 10.0`) are merely self-reported numbers beside one
hashed PSD matrix. The verifier does not (and cannot) tie those numbers to a
real SDP solve. Real Pod-1 claims still require independent mathematical
certification (ideally the rational Farkas verifier).

## Files

- `scripts/generate_fixtures.py` — deterministic fixture builder; expectations
  are hard-coded in `CASES`. Re-running rewrites byte-identical files.
- `scripts/run_suite.py` — runs the pinned verifier per fixture via the CLI,
  captures stdout + exit code, asserts exact expected outcomes, runs
  `--schema`, `--selftest`, a batch invocation, determinism and hygiene checks.
- `fixtures/manifests/<fixture>.json` — 150 manifests.
- `fixtures/manifests/_matrices/` — 12 binary matrix fixtures (`.npy`, `.npz`,
  corrupt/object/unsupported-suffix cases).
- `fixtures/metadata.json` — fixture descriptions, expected outcomes, SHA-256
  of every manifest and matrix file.
- `captured/summary.json` — full machine-readable results (every case's
  expectation, observed outcome, failed checks, mismatch list; infrastructure
  checks).
- `captured/reports/<fixture>.json` — exact verifier stdout per fixture.
- `captured/exit_codes.json`, `captured/failed_checks.json`,
  `captured/OUTCOMES.tsv`, `captured/RESULTS_TABLE.md` — compact result maps.
- `captured/batch_verify.json` — one verifier invocation over all 150 manifests.
- `captured/schema.json`, `captured/selftest.json` — pinned schema and selftest
  captures.
- `captured/run_suite.console.txt` — console transcript of the final run.
- `submission.json` — machine-readable hand-off.

## Reproduce

From this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_suite.py
```

The runner regenerates fixtures first, uses the pinned interpreter for every
subprocess, writes only under this directory, and exits `0` iff all assertions
pass. To rebuild fixtures alone:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/generate_fixtures.py
```

## Coverage (150 fixtures)

Counts: positive_control=15, claim_type=5, level=10, solver=17,
dual_receipt=24, objectives=9, residuals=15, psd_min_eigenvalues=10,
matrix=24, schema_tamper=13, leniency_probe=8.

Exact per-fixture `failed_checks` are in `captured/OUTCOMES.tsv`; the main
required rejection classes behave as follows:

| Assignment requirement | Example fixtures | Observed rejection evidence (exact check names) |
| :--- | :--- | :--- |
| `claim_type` lower / diagnostic | `neg_claim_001_lower`, `neg_claim_002_diagnostic` | `ok=true`, `accepted=false`, `status=checks_passed_non_certificate`, exit `0`, **no failed checks** — see finding F1 |
| invalid `claim_type` | `neg_claim_003_invalid_string`, `neg_claim_005_empty_string` | exit `1`, `schema.claim_type` |
| level != 4 | `neg_level_001`..`neg_level_010` (3, 5, true, 4.0, "4", missing, conflicting alias/definition fields) | exit `1`, `degree.level_4` + `degree.all_level_fields_consistent_4` |
| solver SCS-only / unknown | `neg_solver_001_scs_primary`, `002_unknown_mosek`, `003_missing_solver`, `009_hidden_backend_scs`, `010_solvers_used_list`, `011_solver_list_with_scs`, `017_second_solver_name_scs` | exit `1`, `solver.clarabel_only` |
| claim of SCS-only (`scs_only`/`only_scs`/`scs_only_claim`, top-level or nested) | `neg_solver_004`..`008` | exit `1`, `solver.clarabel_only` |
| non-decisive solver status | `neg_solver_012`..`016` (missing, max_iter, feasible, nested-bad overriding top-good, top-level bad) | exit `1`, `solver.status_decisive` |
| missing dual receipt | `neg_receipt_001_null`, `002_absent_key`, `003_wrong_type_list` | exit `1`, `dual_receipt.present` |
| no verified eigenvalue data | `neg_receipt_004_empty_object`, `005_claims_without_eig_data`, `006_matrices_not_list` | exit `1`, `dual_receipt.eigenvalue_data_present` (plus list/min checks for 006) |
| threshold / margin bad | `neg_receipt_016_threshold_below_dual`, `017_margin_below_1e-6`, `018/019` non-numeric, `020/021` claimed-margin mismatch/non-numeric | exit `1`, `dual_receipt.positive_margin_to_threshold`, `.threshold_numeric`, `.claimed_margin_matches` |
| primal-dual gap too large / claimed gap too small or mismatched | `neg_obj_006_actual_gap_too_large`, `007_claimed_gap_too_small`, `008_claimed_gap_mismatch_zero_actual`, `009_gap_alias_mismatch` | exit `1`, `objectives.primal_dual_agreement`, `objectives.primal_dual_gap_consistent`, `objectives.gap_consistent` |
| objectives missing / non-numeric / mismatched with receipt | `neg_obj_001`..`005`, `neg_receipt_014/015` | exit `1`, `objectives.primal`, `objectives.dual`, `dual_receipt.claimed_dual_objective_matches` |
| residual > 1e-6 or negative | `neg_res_001`..`004`, `011_top_max_gt_tol` | exit `1`, `residuals.bounded` |
| residual missing side / non-numeric / empty | `neg_res_005`..`010`, `012` | exit `1`, `residuals.entries_numeric`, `residuals.primal_and_dual_present`, `residuals.bounded` |
| residual NaN / Infinity / 1e999 | `neg_res_014_nan_raw_json`, `015_infinity_raw_json`, `016_overflow_1e999_raw` | exit `1`, `kind=parse_error`, `json.strict_parse` (rejected before NPA checks) |
| `psd_min_eigenvalues` < -1e-7 | `neg_psd_001`, `002`, `009` (nested list) | exit `1`, `psd.min_eigenvalues_bounded` |
| `psd_min_eigenvalues` empty / missing / list-only | `neg_psd_003`, `004`, `008` | exit `1`, `psd.min_eigenvalues_bounded` |
| `psd_min_eigenvalues` non-numeric/bool | `neg_psd_005`, `006`, `007` | exit `1`, `psd.entries_numeric` (+ `psd.min_eigenvalues_bounded` when no valid numeric entry remains) |
| `psd_min_eigenvalues` NaN | `neg_psd_010_nan_raw_json` | exit `1`, `json.strict_parse` |
| matrix missing path / file absent | `neg_mat_001`, `002` | exit `1`, `dual_receipt.matrix[0].path` / `.exists` + downstream `eigenvalue_data_present`, `claimed_min_eigenvalue_matches` |
| matrix wrong SHA-256 (zeros, uppercase) | `neg_mat_003`, `004` | exit `1`, `dual_receipt.matrix[0].sha256` |
| matrix wrong/malformed declared shape | `neg_mat_005`, `006` | exit `1`, `dual_receipt.matrix[0].shape` |
| matrix wrong declared dtype / non-numeric array / ndim / empty | `neg_mat_007`, `009`, `010`, `011`, `020` | exit `1`, `.dtype` / `.numeric_dtype` / `.ndim` (empty 0x2 only triggers downstream missing-data failures; see F9) |
| matrix non-Hermitian / NaN / non-PSD / corrupt / object pickled | `neg_mat_012`, `013`, `014`, `021`, `022` | exit `1`, `.hermitian`, `.finite`, `.psd`, `.load` (with downstream checks where no matrix loads) |
| matrix claimed min eigenvalue mismatch/non-numeric | `neg_mat_015`, `016` | exit `1`, `dual_receipt.matrix[0].min_eigenvalue_match` |
| matrix unsupported suffix / bad or ambiguous `.npz` key | `neg_mat_017`, `018`, `019` | exit `1`, `.format` / `.npz_key` + downstream |
| extra top-level `matrices` blocks treated as PSD | `neg_tmat_001_nonpsd`, `002_bad_hash`, `003_matrices_not_list` | exit `1`, `matrix[0].psd`, `matrix[0].sha256`, `matrices.list` |
| schema / strict JSON tamper | `neg_schema_001`..`008`, `neg_json_001`..`005` (wrong/missing kind, claim id, definition; duplicate key, trailing garbage, invalid UTF-8, empty file, non-object) | exit `1`, `schema.kind` / `schema.claim_id` / `schema.definition` / `json.strict_parse` |

### Positive controls and boundary behavior

`pos_001_baseline_upper` is accepted (`accepted=true`,
`status=verified_upper_exclusion`, exit `0`). Other accepted synthetic
controls: eigenvalue-list-only receipt; keyed `.npz` PSD matrix; lowercase
solver name; `npa_level=4` alias; top-level
`primal_objective`/`dual_objective`/`solver_name`/`solver_status`; exact
boundary tolerances (gap `9e-6`, residuals exactly `1e-6`, PSD minimum exactly
`-1e-7`, receipt eigenvalue minimum exactly `-1e-7`); consistent
`claimed_bound`; top-level `moment_basis`+`localizers` alternate definition;
case/whitespace-normalized `claim_type`; nested-list PSD minima; `optimal_inaccurate`
status; mixed matrix+eigenvalue receipt; consistent nonzero tiny gap.

These prove only that the pinned manifest schema accepts well-formed synthetic
receipts; they are **not** evidence for any quantum bound.

## Findings / leniency probes (for Pod-6 audit use)

The 8 `leniency_probe` fixtures are accepted by the pinned verifier. None
invalidates the rejection behavior above; they are format-strictness gaps an
auditor should account for when scanning real Pod-1 artifacts:

- **F1 (audit-critical): exit code / `ok` is not certificate acceptance.**
  `claim_type: lower` or `diagnostic` (and missing `claim_type`+`claim`)
  yields verifier `ok=true`, `status=checks_passed_non_certificate`,
  `accepted=false`, **CLI exit code 0**. Callers must require
  `accepted == true` (equivalently `status == "verified_upper_exclusion"`),
  not merely exit 0 or `report.ok`.
- **F2 (medium): `claim_type` prose fallback accepts non-string/missing types.**
  With no string `claim_type`, the verifier infers `upper` from `claim` prose
  containing `<=`, `upper`, or `exclude`. `claim_type: 7` with a `<=`
  claim is accepted (`len_claim_006`); missing `claim_type` with a `<=` claim
  is accepted (`len_claim_007`). Recommendation: audit should explicitly
  require `isinstance(claim_type, str)` and normalized value `upper`.
- **F3 (low): omitted receipt `threshold` defaults to `11.0`.** With no
  receipt/top-level threshold, margin is computed against 11.0 and the
  manifest is accepted (`len_receipt_025`). Audit should require an explicit
  numeric `dual_receipt.threshold == 11.0`.
- **F4 (low): receipt matrix `dtype` is optional.** If omitted, only the
  actual array's numeric dtype is checked; no declared dtype match is
  required (`len_mat_008`). Audit should require explicit `dtype`.
- **F5 (low): missing `residuals` object accepted via top-level aliases.**
  `primal_residual`/`dual_residual` at top level without a `residuals` object
  pass (`len_res_013`), despite the schema requiring `residuals`.
- **F6 (low): malformed non-numeric optional gap fields are ignored.**
  `objectives.primal_dual_gap: "tiny"` or `gap: "tiny"` is skipped because the
  consistency check only runs for finite numbers (`len_obj_010`). Audit should
  reject non-numeric claimed gaps if present.
- **F7 (informational): prose "SCS-only" is not inspected.** A manifest with
  `claim: "SCS-only certificate: ... <= 10"` but structured solver CLARABEL is
  accepted (`len_solver_018`). Structured solver fields govern; prose claims
  can contradict them silently.
- **F8 (policy): `solver.status = "optimal_inaccurate"` counts as decisive.**
  Pinned list is `optimal`, `optimal_inaccurate`, `solved` (`pos_013`). If
  Pod-1 high-precision requirements are enforced operationally, require
  `status == "optimal"` in audit scripts.
- **F9 (informational): empty 0x2 matrix has no specific matrix-size check.**
  It is still rejected, but only via `dual_receipt.eigenvalue_data_present`
  and `claimed_min_eigenvalue_matches` (`neg_mat_011`).
- **F10 (informational): documented alternative aliases are accepted.**
  `npa_level`, top-level primal/dual objectives and solver fields, top-level
  `moment_basis`+`localizers`, case-insensitive solver/`claim_type` values,
  nested numeric PSD lists, and `solved` status. Audit should normalize these
  or require the canonical shape. Also `_resolve_existing` searches ancestor
  directories for relative matrix paths; audit may want to enforce path
  containment and hash bindings explicitly.

## Limitations

- Tests the pinned verifier's `npa_degree4` manifest path only; no SDP solve
  is run and no real pod output is audited here (Round-1 isolation).
- Raw-JSON `NaN`/`Infinity`/overflow is rejected by the strict JSON parser
  before entering NPA checks; a separate `.npy` containing `NaN` reaches
  `dual_receipt.matrix[0].finite`.
- Positive results are synthetic schema controls, not mathematical claims.
