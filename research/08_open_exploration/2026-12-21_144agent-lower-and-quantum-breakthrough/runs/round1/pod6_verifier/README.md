# Pod 6 — standalone exact verifier and red-team (Round 1)

Authoritative shared verifier: `checks/verify_lower_and_quantum.py` (developed and
tested from `runs/round1/pod6_verifier/verify_lower_and_quantum.py`; the two files
are identical at publication).

Run everything CPU-only with the locked interpreter:

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    checks/verify_lower_and_quantum.py --selftest
```

`--selftest` currently runs **64** deterministic fixtures (positive and
intentional-failure) and exits 0. Every invocation prints one deterministic JSON
report (sorted keys) to stdout; exit code 0 iff everything checked passes, 1 if
any check fails, 2 on CLI/usage error.

## CLI contract (v1.1.0)

```
checks/verify_lower_and_quantum.py --selftest
checks/verify_lower_and_quantum.py --witness PATH [--witness PATH ...]
checks/verify_lower_and_quantum.py --manifest PATH [--manifest PATH ...]
checks/verify_lower_and_quantum.py --scan-dir POD_DIR [--scan-dir ...]
checks/verify_lower_and_quantum.py ... [--json-out PATH] [--rerun-lean] [--authorize-pod-scan]
checks/verify_lower_and_quantum.py --schema
```

- `--witness` accepts any `discrete_z7` or `continuous_torus` JSON object.
- `--manifest` accepts `npa_degree4`, `povm_code`, or `lean_module` manifests.
- `--scan-dir` walks directories deterministically, strict-parses `*.json`, and
  verifies only objects tagged with a recognized `kind`/`manifest_kind`. Other
  JSON (submissions, rosters, numeric logs) is skipped and counted in
  `report.discovery`. A missing scan dir or a scan dir with zero recognized
  candidates fails (`scan.dir_exists` / `scan.candidates_found`), never a
  silent clean exit. Scanning any `runs/round{1,2}/pod{1..5}*` directory
  requires `--authorize-pod-scan` (root hard-sync only); without it the scan
  returns a `sync_gate.pod_scan_authorized` failure. Scanning the Pod-6 dir is
  unrestricted.
- `--rerun-lean` re-executes `lean.command` from each `lean_module` manifest
  (cwd = manifest directory, `CUDA_VISIBLE_DEVICES=""`) and parses fresh
  `#print axioms` output in addition to the saved capture.
- `--json-out PATH` writes the same report to a file. `--schema` prints the
  machine-readable interface/schema document and exits 0.
- Report fields: `ok`, `mode`, `summary`, `results[]` (each with `kind`, `id`,
  `path`, `ok`, `accepted`, `status`, `checks[]`, `details`), `discovery`,
  and `selftest` (when requested). `accepted` is the certificate flag; a valid
  control witness may have `ok=true, accepted=false`.

## Witness format (WITNESS_FORMAT.md) — enforced rules

Both witness kinds require top-level `witness_id` (non-empty string, globally
unique across verified objects), `kind`, `d` (JSON int 1..16), `claimed_M`
(JSON int >=1, equal to `len(points)`), `points`, and
`source` with non-empty strings `source.pod`, `source.agent`, and
`source.method` (optional `notes`, if present, must be a string). Strict JSON
only: UTF-8, no duplicate keys, no NaN/Infinity, finite numbers only.

### `discrete_z7`

- `points`: `claimed_M` lists of `d` JSON **integers** (not bools, floats, or
  strings) each in `[0,6]`.
- Duplicates are detected exactly on integer tuples.
- Two independent conflict methods must both report zero conflicts and agree:
  1. **big-int bitmask**: for `d <= 10` a Python-int bitmask over the `7^d`
     cells; cyclic digit shifts build the union `S` of all nonzero
     `{-1,0,1}^d` shifts and a conflict exists iff `(S & B) != 0` (O(d) big-int
     ops, exact). For `d > 10` the verifier falls back to coordinate-value
     big-int bitsets over point indices (intersection over coordinates of
     `B[i][v-1]|B[i][v]|B[i][v+1]` must be the own singleton bit).
  2. **direct cyclic Chebyshev check**: base-7 bucketed exact integer search
     on the first `k = min(d,6)` coordinates followed by the direct
     `min(|dx|,7-|dx|) <= 1` test on the remaining coordinates (numpy int64;
     pure-Python pairwise fallback if numpy is unavailable). No bitmask used.
- `details.bound_certificate` reports the exact `Fraction(M) > Fraction(baseline)**d`
  verdict and the minimal integer target. A valid witness below the baseline is
  `ok=true, accepted=true` but `beats_certified_baseline=false`; it is not a
  corpus improvement.

### `continuous_torus`

- `points`: `claimed_M` lists of `d` coordinates, each either a JSON integer or
  a string matching `^[+-]?[0-9]+(?:/[0-9]+)?$`. Floats, bools, decimals,
  exponents, whitespace, and zero denominators are rejected.
- Exact `fractions.Fraction` parsing. Every coordinate must satisfy
  `0 <= x < 7/2` exactly (`7/2`, negatives, out-of-range rejected).
- Duplicate rational vectors are detected after normalisation (`"1/2"` and
  `"2/4"` are duplicates).
- For every pair, `max_i min(|x_i-y_i|, 7/2-|x_i-y_i|) >= 1` exactly. Distance
  exactly 1 passes; any value below 1 fails. No float is used for certification.
- Small/medium sets use direct exact `Fraction` pairwise checks
  (`pairs*d <= 2,000,000`). Larger sets use the mathematically equivalent exact
  integer LCM scaling (no floats) plus a deterministic `Fraction` sampled
  cross-check; `details.method` records which route was used.
- `details.exact_bound_certificate` states
  `Fraction(M) > Fraction("3.2588407547461085") ** d` exactly.

## Pod-4 quantum manifest formats

Templates: `examples/npa_degree4_manifest.template.json` and
`examples/povm_code_manifest.template.json`. Paths inside manifests are resolved
relative to the manifest file. Large arrays go in `.npy`/`.npz` with
`sha256`, `shape` and `dtype` recorded; the verifier recomputes hashes,
eigenvalues and residuals independently.

### `npa_degree4` (CLARABEL-only degree-4 NPA)

Required top-level fields (canonical names):

```json
{
  "manifest_kind": "npa_degree4",
  "claim_id": "unique-id",
  "claim": "alpha*(C7⊠²) <= 10",
  "claim_type": "upper",
  "graph": "C7⊠²",
  "level": 4,
  "definition": {"moment_basis": "...", "localizers": ["..."]},
  "solver": {"name": "CLARABEL", "version": "0.11.1", "status": "optimal"},
  "objectives": {"primal": 10.0001, "dual": 10.0001},
  "residuals": {"primal": 1e-9, "dual": 1e-9},
  "psd_min_eigenvalues": {"moment": -1e-9, "localizer_0": -1e-9},
  "dual_receipt": {
    "threshold": 11.0,
    "margin": 0.9999,
    "claimed_dual_objective": 10.0001,
    "claimed_min_eigenvalue": -1e-9,
    "matrices": [
      {"name": "dual_block_0", "path": "dual/block0.npy",
       "sha256": "<sha256 of raw file>", "shape": [24, 24],
       "dtype": "float64", "key": "optional_npz_key",
       "min_eigenvalue": -1e-9}
    ]
  }
}
```

Acceptance rules implemented:

- `manifest_kind == "npa_degree4"`, non-empty `claim_id`, `claim_type` in
  `upper | lower | diagnostic` (missing value is inferred: `<=`/`upper` ->
  `upper`, else `diagnostic`).
- Solver names extracted from `solver`/`solver_name`/`solvers` etc. must be
  exactly `["CLARABEL"]`; any SCS-only manifest (name `SCS`, `scs_only=true`,
  `only_scs=true`) is rejected. `solver` may be a string or object; canonical
  is the object above.
- Solver status (`solver.status` or top-level `solver_status`) must be one of
  `optimal`, `optimal_inaccurate`, `solved`; missing/other status is rejected.
  (Residuals, PSD margins and the positive threshold margin are still checked
  independently; `optimal_inaccurate` is not accepted on label alone.)
- `level` (alias `npa_level`/`degree`/`moment_degree`) must equal 4, and all
  present degree-bearing fields (`level`, `npa_level`, `degree`,
  `moment_degree`, `definition.{moment_degree,degree,npa_degree,level}`) must
  consistently equal 4; a level=4/degree=3 mismatch fails
  `degree.all_level_fields_consistent_4`.
- `definition` must be a non-empty string/object/list, or top-level
  `moment_basis` and `localizers` must both be present. State the exact moment
  basis, localizer definitions and claim there.
- `objectives.primal` and `objectives.dual` finite numbers; recomputed
  `|primal-dual| <= 1e-6 * max(1,|primal|,|dual|)`. Any declared
  `primal_dual_gap`/`gap` must match the recomputed gap.
- Every value in `residuals` must be finite, numeric, non-negative and
  `<= 1e-6` (null/non-numeric entries fail `residuals.entries_numeric`;
  top-level `primal_residual`/`dual_residual`/`max_residual` are merged).
  At least one primal residual key and one dual/duality residual key are
  required (token-based classification; `residual` is not misread as `dual`).
  Missing either side fails `residuals.primal_and_dual_present` and
  `residuals.bounded`.
- Every numeric value in `psd_min_eigenvalues` (or `psd`) must be `>= -1e-7`. At
  least one declared value is required. These are cross-checked against any
  declared matrix blocks, whose eigenvalues are recomputed.
- Every entry in `matrices` is loaded as a 2-D finite Hermitian numeric array,
  with declared `sha256` matching raw bytes, declared `shape` matching, declared
  `dtype` matching when present, Hermitian deviation `<= 1e-9`, and recomputed
  minimum eigenvalue `>= -1e-7`; a declared entry `min_eigenvalue` must match
  recomputation within `1e-6*max(1,|eig|)`.
- `dual_receipt` is required for `claim_type=="upper"`. It must provide either
  non-empty `matrices` (same verification as above, relative to manifest dir)
  or a non-empty numeric `eigenvalues`/`dual_eigenvalues` list whose minimum is
  `>= -1e-7`. Any `claimed_min_eigenvalue` must match recomputation; any
  `claimed_dual_objective` must match `objectives.dual` within the gap
  tolerance; optional `claimed_margin` must match `threshold - dual_objective`.
- For `upper`: `threshold` (default `11.0`) and `margin = threshold - dual`
  must satisfy `margin >= 1e-6` (strict positive margin excludes the threshold
  value, e.g. `alpha*(C7⊠²) <= 10` from a bound below 11). Optional
  `claimed_bound`/`claimed_upper_bound` must not be below the dual objective
  beyond tolerance.
- `accepted=true` only if all checks pass and `claim_type=="upper"`. `lower`
  and `diagnostic` manifests may verify structurally (`ok=true`) but are
  **not** certificates (`accepted=false`, status
  `checks_passed_non_certificate`). NPA feasibility alone is a relaxation
  control, never an m=11 zero-error code proof.

#### What Pod-4 may also want to store

Store full moment/localizer/dual arrays in `.npy`/`.npz` next to the manifest
and list them in `matrices` (or `dual_receipt.matrices`). Report exact values of
`primal`, `dual`, residuals and minimum eigenvalues in the manifest; do not rely
on SCS outputs. If your dual differs from CLARABEL's solver-returned dual, make
sure the listed matrices are the actual verified receipt and that the stated
objective/margin values match them.

### `povm_code` (C7⊠² m=11 entanglement-assisted zero-error POVM code)

Required fields:

```json
{
  "manifest_kind": "povm_code",
  "claim_id": "unique-id",
  "claim": "m=11 zero-error POVM code on C7⊠²",
  "claim_type": "povm_m11_code",
  "graph": "C7⊠²",
  "m": 11,
  "rank": 11,
  "local_dimension": 11,
  "sites": [[0,0], [0,1], "... all 49 vertices ..."],
  "data": {"path": "povm_arrays.npz", "sha256": "<sha256>",
           "rho_key": "rho", "effects_key": "effects", "vectors_key": "vectors"}
}
```

- `claim_type` must be `povm_m11_code` (certificate; requires `m==11`) or
  `povm_control` (checked but never accepted as certificate).
- `sites` must be a permutation of all 49 `[x,y]` vertices of `C7⊠C7`
  (`x,y in 0..6`), in effect-axis order.
- `data.path` points to `.npz` (allow_pickle=False) with `sha256` matching raw
  bytes. `rho`: `(r,r)` Hermitian PSD, trace 1 within `1e-9`, numeric rank
  equal to manifest `rank` and `r == rank`; `local_dimension >= r`.
- `effects`: `(m,49,r,r)` Hermitian PSD arrays (each of 11×49 matrices checked),
  maximum Hermitian deviation `<=1e-9`, minimum eigenvalue `>= -1e-9`.
  **Convention:** `effects` are the CLMW operators `beta_i^u` on the support of
  `rho` (so `sum_u beta_i^u = rho` and `beta_i^u beta_j^v = 0` on confusable
  pairs). They are not Alice POVM effects `A_i^u`; if a producer stores
  `(rho, A_i^u)` with `sum_u A_i^u = I`, convert via
  `beta_i^u = rho^{1/2} (A_i^u)^T rho^{1/2}` (or supply the equivalent
  `vectors`/frame form) before building the manifest.
- Optional `vectors`: `(m,49,r)` rank-one amplitudes. If `effects` is omitted,
  effects are built as `w w†`; if both are present, max absolute difference
  `<=1e-12` is required (Gram verification).
- Completeness: for every message `i`, `||sum_u effects[i,u] - rho||_F <= 1e-9`.
- Orthogonality: for every distinct message pair `i<j` and every confusable
  ordered site pair `(u,v)` (cyclic L∞ distance `<=1` in both coordinates,
  including `u=v`), `||effects[i,u] @ effects[j,v]||_F < 1e-12`. Max absolute
  entry and Frobenius residuals are both reported.
- `accepted=true` only for `claim_type=="povm_m11_code"`, `m==11`, graph
  `C7⊠²`, and all checks passing. Synthetic/control fixtures are labelled as
  such and never accepted as an `alpha*(C7⊠²)` lower-bound certificate.

## Pod-5 Lean manifest format

Template: `examples/lean_module_manifest.template.json`.

```json
{
  "manifest_kind": "lean_module",
  "claim_id": "unique-id",
  "files": [
    {"path": "Foo.lean", "sha256": "<sha256>", "declarations": ["thm1"]}
  ],
  "lean": {
    "version": "4.32.2",
    "exit_code": 0,
    "stdout_path": "compile.stdout.log",
    "stderr_path": "compile.stderr.log",
    "command": ["/opt/homebrew/bin/lean", "Foo.lean"]
  },
  "axioms": {"thm1": ["propext", "Classical.choice", "Quot.sound"]}
}
```

Checks implemented:

- `files` non-empty; each source exists, raw file `sha256` matches, UTF-8
  decodes. Static scan rejects the campaign-mandated forbidden tokens
  (`sorry`, `admit`, `axiom`, `native_decide`) plus an expanded pure-kernel
  blocklist: `sorryAx`, `unsafe`, `partial`, `implemented_by`, `extern`,
  `csimp`, `bv_decide`, `ofReduceBool`/`ofReduceNat`, `trustCompiler`,
  `skipKernelTC`, `run_cmd`/`run_elab`/`run_meta`/`run_tac`/`run_io`,
  `initialize`/`builtin_initialize`, `macro`/`macro_rules`/`syntax`/`elab`/
  `elab_rules`/`declare_syntax_cat`, `simproc`, `addDecl*`, `mkSorry`,
  `evalExpr`/`evalConst`, `dbg_trace`, `prelude`, parser tools, `#eval`,
  `#exit`, `#guard_msgs`, `#guard_panic`, `#info_trees`, and dangerous
  `set_option` namespaces (`debug.*`, `compiler.*`, `sat.*`, ...). The lexer
  blanks `--` line comments, nested `/- ... -/` comments, `"..."` and raw
  strings, and char literals before token scanning; identifier substrings such
  as `sorry_free` are not flagged. Imports must be only `Init`/`Init.*`
  (`static_imports_init_only`). Put declarations in each file entry (or keys
  of `axioms`).
- Declaration names must match `^[\w][\w'.]*$` and every declaration must be
  introduced in the submitted source (namespace-aware static scan) — built-in
  constants such as `Nat.add` or `Classical.choice` cannot be claimed as new
  theorems.
- `lean.exit_code == 0`; `lean.version` contains `4.32.2`.
- Capture text is assembled from inline `print_axioms_output`/`capture`/`stdout`
  strings and from `lean.stdout_path`/`stderr_path`/`log_path` and top-level
  `logs`/`capture_files` path entries (resolved relative to manifest dir, then
  ancestor campaign roots). Plain Lean stdout and `lean --json` JSONL both
  parse; JSON `severity=="error"` and sorry warnings/duplicates are fail-closed.
- `#print axioms` grammar is strict and line-anchored: greedy quoted names
  support primed names (`'foo'' ...` → `foo'`), wrapped multi-line axiom lists
  are split after JSON decoding, empty `[]` from the `depends` form and
  malformed tokens are rejected, and conflicting duplicate results for the
  same declaration fail rather than overwrite.
- `--rerun-lean` is safe independent kernel replay: it does **not** execute a
  manifest-supplied command. It finds the pinned Lean 4.32.2 binary (explicit
  elan toolchain path; version/sha256/commit reported), copies each source to
  a fresh temp dir with appended `#print axioms <decl>` commands, runs
  `lean --json --trust=0 <basename>` with a sanitized environment (no
  `LEAN_PATH`/`ELAN_TOOLCHAIN`), maps messages by `pos.line` to declarations,
  rejects errors/sorry warnings/conflicts, runs a baseline `import Init` +
  `#print axioms` check so names already defined in Init fail
  (`replay.*.not_predefined_in_Init`), and compares replay results against the
  captured output and manifest `axioms` claims.
- Every declared declaration must have a parsed axiom result; its parsed axiom
  set must be a subset of exactly `{propext, Classical.choice, Quot.sound}`.
  Any other token (`sorryAx`, `Lean.ofReduceBool`, native-decide generated
  names, etc.) fails `axioms.allowed.<name>`. If `axioms` claims are supplied,
  they must equal the parsed set exactly.
- `accepted=true` iff all checks pass.

Compatibility extension (added before hard sync): the `pod5-lean-evidence/1`
layout (`schema`, `lean`, `modules[]` with `source_path`, `sha256`,
`declarations`, `axioms`, `stdout.path`, `stderr.path`, `exit_status`) is
adapted internally. Lean `--json` JSONL captures are unwrapped from each
message's `data` field before parsing, so both plain `#print axioms` stdout and
JSONL logs are accepted. Relative paths are resolved against the manifest
directory first and then ancestor campaign roots (bounded walk), covering
paths recorded relative to the campaign root.

## Selftest coverage (64 cases, all expected outcomes matched)

- Discrete: d=1 and d=2 positive fixtures; duplicate, near-conflict (both
  methods), cyclic wrap conflict, out-of-range, float, bool, claimed_M
  mismatch, coordinate length, d=0, bad kind, missing source; exact d5/d6
  threshold boundary checks (368 beats, 367 does not; 1198 beats, 1186 does
  not).
- Torus: d=1/d=2 positives, rational/integer equivalence, exact distance-1
  boundary pass, near-conflict below 1, `7/2` endpoint, negative, float, zero
  denominator, whitespace, trailing-LF strings (`"1/2\n"`, `"1\n"`) rejected,
  equivalent fraction duplicate, claimed_M mismatch, d5 M=368 exact bound check.
- NPA: positive CLARABEL upper receipt (matrix and eigenvalue-list forms);
  SCS-only, SCS flag, level 3, non-PSD dual matrix, primal/dual gap mismatch,
  residual too large, zero margin, matrix hash mismatch, missing dual receipt.
- POVM: rank-1 10-message classical control, rank-2 m=2 control, invalid m=11
  rank-1 claim (orthogonality), non-PSD effect, unequal completeness,
  confusable overlap.
- Lean: positive allowed/no-axiom capture, comment/string false-positive
  immunity, positive `pod5-lean-evidence/1` JSONL-capture manifest, each of the
  four forbidden static tokens, bad axiom tokens
  `sorryAx` and `Lean.ofReduceBool`, nonzero exit, wrong version, claimed vs
  parsed axiom mismatch.
- Strict JSON: duplicate key, NaN, `1e999` rejected.

## Evidence / files in this pod directory

- `verify_lower_and_quantum.py` — draft identical to the shared verifier.
- `selftest_report.json`, `selftest_report_checks_copy.json` — deterministic
  selftest outputs (64/64 pass, exit 0) for draft and `checks/` copy.
- `schema.json` — output of `--schema`.
- `test_seed_d5_report.json`, `test_seed_d8_report.json` — seed smoke tests
  (d5 M=367 and d8 M=12143 verify with zero conflicts; below baseline).
- `agents/lq-p6-w01/` … `agents/lq-p6-w23/` — independent worker deliverables
  (verifier references, adversarial fixtures, red-team notes, submission JSON).
- `ROSTER.json`, `POD_REPORT.md/json` — 24-member roster and Round-1 pod report
  (written at freeze).

## Change control

Pods 1–5 must not edit `checks/verify_lower_and_quantum.py` or Pod-6 files. If
a candidate fails for a format reason, report the exact manifest/path and
failing check to the Pod-6 lead/root; Pod 6 integrates fixes. Do not submit
prose-only or unverified records; every candidate should be accompanied by
explicit data, hashes, and any runnable producer script.
