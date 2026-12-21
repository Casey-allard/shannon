# qd-p6-w20 — deterministic exact rational toy certificates for `verify_rational_farkas.py`

**Scope.** 43 deterministic toy fixtures (all `scope: "toy_selftest_fixture_not_a_C7_claim"`)
that exercise the Pod-6 exact rational PSD/Farkas verifier
`checks/verify_rational_farkas.py`. They are **self-test fixtures only** — no
fixture is a claim about `Theta(C7)`, `alpha*(C7^2)`, or any campaign target.
No Pod-1..5 output was read; only the shared verifier, campaign briefs, and my
own directory were touched.

## Result (actual verifier run)

| item | value |
|---|---|
| target verifier | `checks/verify_rational_farkas.py` v1.0.1, sha256 `37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232` (PSD pivot-row fix; sparse symmetric encoding; selftest 47/47) |
| verifier selftest | 47/47 passed, exit 0 |
| fixtures | 43 total: 5 accepted certificates, 1 diagnostic (`ok=true`, `accepted=false`), 37 rejected (`ok=false`, `accepted=false`) |
| fixture verdicts | **43/43 matched** `expected_ok` / `expected_accepted` (0 mismatches) |
| expected failed-check substrings | **43/43 matched** the failed checks reported by the verifier |
| independent oracle | `scripts/independent_oracle.py` re-derives all 43 verdicts exactly (43/43, agrees with verifier) |
| determinism | two generator runs give byte-identical fixture + expected hashes; two runner/oracle runs give byte-identical reports |

Evidence: `outputs/runner_report.json` (raw per-fixture `ok`, `accepted`,
`failed_checks`, hashes), `outputs/oracle_report.json`,
`outputs/determinism_fixtures.sha256`.

**No mismatches to report.** First inspection showed docstring v1.0.0 while
`VERSION` was already 1.0.1 (sha256 `177c5d69...`, selftest 41/41); all 43
fixtures matched that build too. Pod 6 then shipped the PSD pivot-row fix and
sparse symmetric coefficient encoding (still v1.0.1, sha256 `37bf62ac...`,
selftest 47/47); I re-ran everything on a fresh `run_fixtures.py` invocation and
all 43 fixtures again matched actual `ok`/`accepted` and failed-check substrings
(evidence in `outputs/runner_report.json` is from this final build).

## Manifest shape used (the actual v1.0.x schema, not an invented one)

A lead message confirmed `checks/verify_rational_farkas.py` exists; I then read
its `--schema` and source and generated against that exact schema. No
`qd-p6-w07/SPEC.md` was present at start or finish, so nothing contradicted
this. All manifests are `manifest_kind: "rational_farkas"` with:

```json
{
  "manifest_kind": "rational_farkas",
  "claim_id": "...", "claim_type": "exclusion_certificate | feasibility_certificate | diagnostic",
  "system": {
    "psd_blocks": [{"name": "...", "size": n,
                    "constraint_coeffs": [C_0, ..., C_{L-1}]}],
    "rhs": [b_0, ..., b_{L-1}],
    "free_variables": [{"name": "...", "coeffs": [F_0, ..., F_{L-1}]}]
  },
  "certificate": {"kind": "infeasibility_farkas" | "feasibility_primal", "...": "..."},
  "reconstruction": {"map": "L x R", "reduced_y": "length R",
                     "system_sha256": "...", "blocks_sha256": "...", "equations_sha256": "...",
                     "reduced_system_sha256": "... (iff reduced_system present)"},
  "reduced_system": {"psd_blocks": "...", "rhs": "...", "free_variables": "..."}
}
```

Equations are `sum_b <C_{b,k}, X_b> + sum_v F_{v,k} z_v = rhs_k` with
`<C,X> = sum_{i,j} C_ij X_ij`; `X_b` are symmetric PSD block variables and
`z_v` are free scalars. All rationals are canonical strings (`"p"` or `"p/q"`),
never floats. `reconstruction.map` maps a reduced multiplier vector to the full
`y = map @ reduced_y`.

A moment/localizer toy `M(x) ⪰ 0, L(x) ⪰ 0, A x = b` is encoded by taking
`X_moment`, `X_localizer` as the PSD block variables, free scalars `z_i = x_i`,
and one equation per distinct matrix entry (`e_ij(X) - z_i = 0` with the
normalized functional `e_ij = E_ii` or `(E_ij + E_ji)/2`, so
`<e_ij, X> = X_ij`) plus the original equalities on `z`. In the Farkas dual
this yields `S_b = sum_k y_k C_{b,k}` equal to the chosen PSD dual blocks.

## Fixtures by requirement

### (a) Infeasible moment/localizer toys with rational PSD dual `Y ≽ 0`

- `accept_dual_minimal_2x2` — `M(x) = [[1,x],[x,x]] ⪰ 0` forced with `x = -1/3`.
  Dual `Y_M = diag(0,1)` with exact factor `L=I2, D=(0,1)`; `obj = -1/3`,
  `margin = 1/3`; free-variable stationarity `-y_2 - y_3 + y_4 = 0`; exact
  identity `0 ≤ <Y_M,M(x)> = x = -1/3 < 0`.
- `accept_dual_moment_localizer_3x3_2x2` — 3×3 moment block
  `[[1,x1,x2],[x1,x1,x3],[x2,x3,x2]]` + 2×2 localizer `[[x2,x3],[x3,x1]]`,
  free `x1,x2,x3`, equalities `x1 = 1/2`, `x2 + 2 x3 = -6`.
  `Y_M = [[2,1,0],[1,2,1],[0,1,1]] = L diag(2, 3/2, 1/3) L^T` with lower-unit
  `L = [[1,0,0],[1/2,1,0],[0,2/3,1]]`; `Y_L = diag(0,2) = 2 [0,1]^T[0,1]`.
  `y = (2,2,0,2,2,1,0,0,2,6,1)`, exact Farkas identity, `obj = -1`, `margin = 1`.
- `accept_dual_doubled_block_reduced_map` — larger block-structured example:
  4×4 moment block + two 2×2 localizer orbit blocks (`localizer_x`,
  `localizer_y`), 32 equations, 10 free variables, non-identity 32×16
  reconstruction map (`1/2` on each of the paired copies), inline
  `reduced_system` (16 equations, 2 blocks, 5 free variables) with hash.
  Slacks: `S_M = [[2,0,0,1/2],[0,2,0,0],[0,0,2,0],[1/2,0,0,1]] = L diag(2,2,2,7/8) L^T`
  with `L = [[1,0,0,0],[0,1,0,0],[0,0,1,0],[1/4,0,0,1]]`;
  `S_Lx = S_Ly = (1/2) I2` (one given as `L,D`, one as `weights,vectors`).
  `obj = -5/2`, `margin = 5/2`, explicit `certificate.y` equals `map @ reduced_y`.
  The lift is algebraically valid for any `y_red`: each reduced multiplier
  splits as `(y_r/2, y_r/2)` across the x- and y-copy equations; the shared
  moment block receives both halves and recovers `S_M`, each localizer copy
  receives half of the reduced localizer slack (PSD).
- `reconstruction.map` is shape-checked and `y = map @ reduced_y` is enforced by
  the verifier; the verifier does not semantically compare `map` with
  `reduced_system` (only its hash/structure), so the lift correctness above was
  derived by hand and the oracle re-checks the full-system algebra.

### (b) Feasible primals with rational witness `x`

- `accept_primal_moment_localizer_3x3_2x2` — same 3×3 + 2×2 layout, 12 equations;
  `x = (1/2, 1/2, 1/4)`; `M = [[1,1/2,1/2],[1/2,1/2,1/4],[1/2,1/4,1/2]]` and
  `L = [[1/2,1/4],[1/4,1/2]]`, both PD (exact LDL^T factors recorded in the
  top-level `annotation`, which the verifier ignores).
- `accept_primal_doubled_block_reduced_map` — larger 4×4 + 2×2 + 2×2 doubled
  system (32 equations, 10 free variables), `z_red = (1/2,1/2,1/4,1/4,1/4)`
  duplicated on x/y copies; moment block
  `[[1,1/2,1/2,1/4],[1/2,1/2,1/4,1/4],[1/2,1/4,1/2,1/4],[1/4,1/4,1/4,1/4]]` PD
  and both localizer blocks `[[1/2,1/4],[1/4,1/4]]` PD; non-identity 32×16
  reconstruction map, inline `reduced_system` and hashes.

### (c) Block-structured larger example + reconstruction-map / hashes

Both `accept_dual_doubled_block_reduced_map` and
`accept_primal_doubled_block_reduced_map` are the larger block-structured
examples. Each carries:

- a 4×4 moment block approximating the moment-matrix layout plus 2×2 localizer
  blocks (two symmetry copies in the full system);
- `reconstruction.map`, `reconstruction.reduced_y`, all three canonical hashes
  (`system_sha256`, `blocks_sha256`, `equations_sha256`) plus
  `reduced_system_sha256` for the inline `reduced_system`;
- canonical JSON hashes matching the verifier's `--hash-system` definition
  `sha256(json.dumps(obj, sort_keys=True, separators=(',', ':'), ensure_ascii=True, allow_nan=False))`.

## Negative variants (must reject)

37 deliberately broken fixtures cover: claimed objective/margin mismatch;
sign-flipped multiplier (positive objective, non-PSD slack); zero margin on a
feasible system (`y.rhs = 0`); non-PSD slack with valid stationarity/objective;
explicit `y` disagreement with `map @ reduced_y`; negative weight; wrong
`L D L^T`; negative `D`; missing/incomplete/comma-unknown `psd_factors`;
non-symmetric coefficient matrix; float in system or certificate; negative
denominator rational; duplicate block names; missing system field; stale
`system_sha256` / `blocks_sha256` / `equations_sha256` /
`reduced_system_sha256`; tampered rhs with stale hashes; missing
`reconstruction`; wrong map row count; free-variable non-stationarity; missing
`reconstruction.map`; claim-type/certificate-kind mismatch; primal non-PSD
blocks; equation mismatch; missing/extra primal blocks; asymmetric primal
block; float in primal block or free values; wrong map row count and stale
hash on the doubled feasible system.

For negative fixtures that isolate a math/format failure, the reconstruction
hashes were recomputed after the edit (so hash checks pass and the intended
check fails); for hash-tamper fixtures the hashes are deliberately stale. Every
`expected_results.json` entry records `expected_ok`, `expected_accepted`,
`expected_verdict`, and `expected_failed_check_contains`, and
`run_fixtures.py` verifies those substrings against the verifier's
`failed_checks` list.

## Files

| path | purpose |
|---|---|
| `scripts/generate_fixtures.py` | deterministic generator (stdlib `fractions`/`hashlib`/`json` only); writes `fixtures/*.json` and `expected/expected_results.json` |
| `scripts/run_fixtures.py` | invokes `checks/verify_rational_farkas.py --manifest` on all 43 fixtures, runs its `--selftest`, compares expected labels + failed-check substrings, runs the oracle, writes `outputs/runner_report.json`; exit 0 iff all match |
| `scripts/independent_oracle.py` | independent exact-rational oracle (no shared code with the shared verifier) re-deriving all labels; writes `outputs/oracle_report.json` |
| `fixtures/*.json` | 43 fixture manifests |
| `expected/expected_results.json` | expected verdicts, failed-check substrings, descriptions, fixture sha256s |
| `outputs/runner_report.json` | actual verifier outputs: per-fixture `ok`/`accepted`/`failed_checks`, selftest 47/47, summary |
| `outputs/oracle_report.json` | independent oracle per-fixture verdicts (43/43) |
| `outputs/determinism_fixtures.sha256` | sha256 of fixtures + expected after regeneration; diff clean across runs |
| `submission.json` | machine-readable summary for the pod lead |

## Reproduce

From this directory (`runs/round1/pod6_audit/agents/qd-p6-w20/`):

```bash
CR=/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3

$PY -B -W error scripts/generate_fixtures.py
$PY -B -W error scripts/independent_oracle.py --json-out outputs/oracle_report.json
$PY -B -W error scripts/run_fixtures.py          # invokes $CR/checks/verify_rational_farkas.py
# optional direct verifier calls:
$PY -B -W error "$CR/checks/verify_rational_farkas.py" --selftest
$PY -B -W error "$CR/checks/verify_rational_farkas.py" --manifest fixtures/accept_dual_moment_localizer_3x3_2x2.json
```

`run_fixtures.py` also accepts `--verifier PATH`, `--expected PATH`,
`--out PATH`, `--no-oracle`, `--skip-selftest`, and `--require-verifier`
(exit 3 if `checks/verify_rational_farkas.py` is absent; default exits 0 with
`status: "pending_verifier"`). No `__pycache__`, `.pyc`, or binaries are produced
or left behind.

## Full fixture verdict table (actual final v1.0.1 build, sha256 `37bf62ac...`)

| fixture | category | expected ok/accepted | actual ok/accepted | failed checks (actual) |
|---|---|---|---|---|
| `accept_dual_minimal_2x2` | dual_infeasible | True/True | True/True | - |
| `accept_dual_moment_localizer_3x3_2x2` | dual_infeasible | True/True | True/True | - |
| `accept_primal_moment_localizer_3x3_2x2` | primal_feasible | True/True | True/True | - |
| `accept_dual_doubled_block_reduced_map` | dual_infeasible_block_reconstruction | True/True | True/True | - |
| `accept_primal_doubled_block_reduced_map` | primal_feasible_block_reconstruction | True/True | True/True | - |
| `diagnostic_minimal_algebra_valid_not_accepted` | diagnostic | True/False | True/False | - |
| `reject_dual_claimed_margin_wrong` | dual_reject | False/False | False/False | `farkas.claimed_margin` |
| `reject_dual_claimed_objective_wrong` | dual_reject | False/False | False/False | `farkas.claimed_dual_objective` |
| `reject_dual_y_sign_flipped` | dual_reject | False/False | False/False | `farkas.dual_objective_negative`, `psd.block:moment` |
| `reject_dual_explicit_y_mismatch` | dual_reject | False/False | False/False | `certificate.y_equals_map_reduced_y` |
| `reject_dual_zero_objective_feasible` | dual_reject | False/False | False/False | `farkas.dual_objective_negative`, `farkas.claimed_margin` |
| `reject_dual_nonpsd_slack` | dual_reject | False/False | False/False | `psd.block:moment` |
| `reject_dual_negative_weight_factor` | dual_reject | False/False | False/False | `psd.factor:moment` |
| `reject_dual_wrong_psd_factor` | dual_reject | False/False | False/False | `psd.factor:moment` |
| `reject_dual_incomplete_psd_factors` | dual_reject | False/False | False/False | `psd_factors.complete` |
| `reject_dual_nonsymmetric_coeff` | dual_reject | False/False | False/False | `system.structure` |
| `reject_dual_float_in_system` | dual_reject | False/False | False/False | `system.structure` |
| `reject_dual_stale_system_hash` | dual_reject | False/False | False/False | `reconstruction.system_sha256` |
| `reject_dual_stale_blocks_hash` | dual_reject | False/False | False/False | `reconstruction.blocks_sha256` |
| `reject_dual_stale_equations_hash` | dual_reject | False/False | False/False | `reconstruction.equations_sha256` |
| `reject_dual_tampered_rhs_stale_hash` | dual_reject | False/False | False/False | `reconstruction.system_sha256`, `reconstruction.equations_sha256` |
| `reject_dual_missing_reconstruction` | dual_reject | False/False | False/False | `reconstruction.present` |
| `reject_dual_map_row_mismatch` | dual_reject | False/False | False/False | `reconstruction.map` |
| `reject_dual_free_variable_nonstationary` | dual_reject | False/False | False/False | `farkas.free_variable_zero:x` |
| `reject_dual_claim_type_mismatch` | dual_reject | False/False | False/False | `claim_type_matches_certificate` |
| `reject_dual_negative_denominator` | dual_reject | False/False | False/False | `system.structure` |
| `reject_dual_duplicate_block_name` | dual_reject | False/False | False/False | `system.structure` |
| `reject_dual_missing_system_field` | dual_reject | False/False | False/False | `system.hashable` |
| `reject_dual_doubled_negative_D_factor` | dual_reject | False/False | False/False | `psd.factor:localizer_x` |
| `reject_dual_doubled_missing_factor_block` | dual_reject | False/False | False/False | `psd_factors.complete` |
| `reject_dual_doubled_reduced_system_hash` | dual_reject | False/False | False/False | `reconstruction.reduced_system_sha256` |
| `reject_primal_nonpsd_blocks` | primal_reject | False/False | False/False | `primal.psd:moment`, `primal.psd:localizer` |
| `reject_primal_equation_mismatch` | primal_reject | False/False | False/False | `primal.equation:1`, `primal.equation:3`, `primal.equation:8`, `primal.equation:9` |
| `reject_primal_missing_block` | primal_reject | False/False | False/False | `primal.block_keys` |
| `reject_primal_float_entry` | primal_reject | False/False | False/False | `primal.psd:moment` |
| `reject_primal_asymmetric_block` | primal_reject | False/False | False/False | `primal.psd:localizer` |
| `reject_primal_claim_type_mismatch` | primal_reject | False/False | False/False | `claim_type_matches_certificate` |
| `reject_primal_stale_system_hash` | primal_reject | False/False | False/False | `reconstruction.system_sha256` |
| `reject_primal_doubled_stale_blocks_hash` | primal_reject | False/False | False/False | `reconstruction.blocks_sha256` |
| `reject_primal_doubled_map_row_mismatch` | primal_reject | False/False | False/False | `reconstruction.map` |
| `reject_primal_doubled_missing_block` | primal_reject | False/False | False/False | `primal.block_keys` |
| `reject_primal_doubled_float_free_value` | primal_reject | False/False | False/False | `primal.free_values` |
| `reject_primal_doubled_nonpsd_block` | primal_reject | False/False | False/False | `primal.psd:localizer_y`, `primal.equation:26`, `primal.equation:27` |
