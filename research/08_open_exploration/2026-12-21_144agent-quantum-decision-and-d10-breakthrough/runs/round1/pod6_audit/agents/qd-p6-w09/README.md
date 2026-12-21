# qd-p6-w09 — adversarial fixture suite for the exact rational Farkas verifier

**Pod 6 (independent adversarial auditor), Round 1. Status: complete.**

This directory contains a deterministic, self-contained adversarial fixture
suite and runner for `checks/verify_rational_farkas.py`. All fixtures target
the **real final schema, v1.0.1**:

- Verifier: `checks/verify_rational_farkas.py` v1.0.1
- SHA-256: `37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232`
- Verifier selftest: **47/47 passed** (captured in `logs/verifier_selftest.json`)
- Schema snapshot: `logs/verifier_schema.json`

Only this agent directory was written. `checks/` and all other pod paths were
read-only.

## Result summary (v1.0.1, rerun at end of session)

| Target | Fixtures | Pass | Fail | accepted-tampered | rejected-valid |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `checks/verify_rational_farkas.py` v1.0.1 CLI | 221 | **221** | 0 | **0** | **0** |
| independent exact reference semantics | 221 | **221** | 0 | 0 | 0 |

- **34 must-accept** fixtures: all 34 accepted by the CLI (exit 0, `ok=true`,
  `accepted=true`).
- **187 must-reject** fixtures: all 187 rejected by the CLI (exit 1,
  `ok=false`, `accepted=false`).
- **Anomalies on v1.0.1: none.** Zero accepted-tampered, zero rejected-valid,
  zero inconsistent ok/accepted/exit-code cases.
- Every rejection was confirmed to have `ok=false` and non-zero exit code; the
  first failing check for each fixture is recorded in `actual_cli_results.json`.
- Additional post-fix PSD fuzz (not part of the 221 fixtures): 27,000 random
  symmetric rational matrices of sizes 2–5, comparing
  `symmetric_psd_evidence` against the independent exact reference
  (principal-minors cross-checked for n<=4): **0 mismatches**.

### Historical finding (already fixed by lead in v1.0.1)

While building these fixtures we fuzzed the PSD routine of the initial v1.0.0
verifier. `symmetric_psd_evidence` zeroed entries of the pivot row in place
(`row_i[r] = 0`) while later trailing rows still needed the original pivot-row
entries, corrupting the Schur complement. That produced **both** soundness and
completeness failures, e.g.

- false accept (indefinite accepted as PSD):
  `S=[[2,-1,2],[-1,2,0],[2,0,2]]` (diag all 2, det `-2`);
- false reject (PSD rejected):
  `M=[[2,1,1],[1,2,2],[1,2,2]]` (PSD rank 2, exact LDL `d=(2,3/2,0)`).

These were reported to lead qd-pod6; v1.0.1 fixed the pivot-row snapshot and
the verifier was re-run against the full suite. Nine fixtures tagged
`regression_v101_psd_fix` (valid 3x3/4x4 PSD Farkas and feasibility cases,
plus hidden-indefinite 3x3/4x4 rejection cases, with and without explicit PSD
factors) remain as permanent regression tests. All pass on v1.0.1.

## What the suite covers

Fixtures are JSON manifests (plus two `support/` payload files for external
system references) generated from scratch by `scripts/make_fixtures.py` using
exact `fractions.Fraction` arithmetic. Expected verdicts in
`expected_results.json` are **mathematical ground truth**; generation fails if
the independent exact reference in `scripts/rf_fixture_lib.py` disagrees with
any expectation.

Schema / semantics tested (manifest_kind `rational_farkas`):
system `psd_blocks` (`name`, `size`, `constraint_coeffs` dense or
`{"sparse": [[i,j,rational],...]}`), `rhs`, `free_variables`; reconstruction
`map`, `reduced_y`, canonical hashes; certificates `infeasibility_farkas`
(`y = map @ reduced_y`, `S_b = sum_k y_k C_{b,k} >= 0`, free-variable
stationarity, `y.rhs < 0` strict, optional `claimed_*`, optional
`psd_factors`) and `feasibility_primal`.

| Requirement | Representative fixtures |
| :--- | :--- |
| float strings / JSON floats where exact rationals required | `reject_float_string_rhs`, `reject_float_string_coefficient`, `reject_float_string_scientific`, `reject_json_float_number_rhs`, `reject_json_float_number_coefficient`, `reject_raw_scientific_literal_1e0`, claimed/y/map/reduced_y/factor float variants |
| zero / negative denominators, malformed rational grammar | `reject_zero_denominator_coefficient`, `reject_zero_over_zero_rhs`, `reject_negative_denominator_coefficient`, spaces/hex/underscore/unicode/NaN-string/Infinity-string variants |
| non-symmetric matrices | `reject_nonsymmetric_constraint_coefficient`, `reject_nonsymmetric_feasibility_block` |
| non-PSD S_b (negative diagonal, negative pivot, zero-diagonal indefinite, hidden block, tiny negative) | `reject_slack_negative_diagonal`, `reject_slack_indefinite_negative_pivot_3x3`, `reject_slack_zero_diagonal_nonzero_offdiag_2x2`, `reject_slack_hidden_indefinite_3x3`, `reject_slack_hidden_indefinite_4x4`, `reject_slack_tiny_negative_eigenvalue_2x2`, `reject_farkas_multiblock_one_indefinite` |
| wrong / malformed PSD factorization | `reject_factor_weights_wrong_vectors`, `reject_factor_weights_matches_other_psd`, `reject_factor_negative_weight`, `reject_factor_ldl_wrong_D`, `reject_factor_ldl_wrong_L_sign`, shape/length/unknown-shape/missing-block/extra-key variants |
| non-matching Farkas identity, free-variable stationarity | `reject_explicit_y_mismatch`, `reject_free_variable_not_stationary`, `reject_factor_weights_matches_other_psd` (factor != computed S_b) |
| zero or negative margin, tiny positive objective | `reject_margin_zero_multiplier`, `reject_margin_zero_objective_nonzero_y`, `reject_margin_negative_objective_psd`, `reject_margin_tiny_positive_objective` |
| claimed objective / margin mismatch | `reject_claimed_dual_objective_mismatch`, `reject_claimed_margin_mismatch`, tiny 10^-30 mismatch variants |
| missing hash / reconstruction map / tampered hashes | missing each of 5 reconstruction fields, each hash mismatch, short/uppercase/non-hex, stale hash after algebra-preserving system edits, external system-ref bad sha/missing file/tampered payload, reduced-system hash binding |
| duplicate JSON keys, NaN/Inf, malformed JSON | top-level/system/certificate/reconstruction/block duplicate keys; raw NaN/Infinity/-Infinity; `1e309` overflow; truncated JSON; top-level array/string |
| dimension / structure mismatches | rhs/coeff lengths, matrix shapes, flat matrices, block size 0/negative/float/bool/string, empty/duplicate blocks and free variables, missing fields, map/reduced_y/y lengths |
| sparse symmetric coefficient encoding (v1.0.1) | accept `accept_farkas_sparse_coefficients`, `accept_farkas_sparse_offdiagonal`, `accept_feasibility_sparse_block`; reject duplicate/lower-triangle/negative/out-of-range/non-integer index, wrong entry shape, float/bool/zero-denom values, missing `sparse` key, sparse used for non-symmetric factor `L` |
| singular / semidefinite edges, exactness | accept singular rank-1 S_b, leading/trailing zero pivots, zero slack S=0, empty factor sum, huge 10^30 integers, tiny 10^-30 margin; reject tiny 10^-30 negative eigenvalue and 10^-30 equation residuals |
| must-accept exact toy SDPs | `accept_farkas_2x2_pd` (`<I,X>=1,<sx,X>=2`, y=(3,-2)), scalar 1x1, 3x3 PD chain, two-block, weights/LDL factors, free-variable stationarity, reduced map R=1<L=3, coherent reduced_system + map, huge ints, rational string grammar |
| `min c^T x s.t. x>=1` with rational dual | encoded as `X=diag(x,s)>=0`, `<diag(1,-1),X>=1`: primal feasible optimum `X*=diag(1,0)` value 3 (`accept_feasibility_toy_x_ge_1`), plus dual lower-bound Farkas certificates for sublevel `<C,X>=3-delta`, `C=diag(3,0)`, delta=10^-6 and 10^-30, y=(y1,y2)=(-3,1), `S=diag(0,3)>=0` (`accept_farkas_toy_optimum_sublevel_*`). Primal 3 and dual 3-delta squeeze the optimum to exactly 3; the dual certificate is exact rational. |
| small PSD block example | `accept_feasibility_psd_block_2x2` (`X=[[1,1/2],[1/2,1]]` PD, `tr X=2`, `2 X12=1`), rank-1 variant, and feasibility rejects (non-PSD, non-symmetric, equation mismatch, free-value errors) |

## Files

- `fixtures/` — 221 fixture JSONs (`accept_*.json` / `reject_*.json`) plus
  `INDEX.txt` and `support/` payloads for external-system-reference fixtures.
- `expected_results.json` — mathematical ground truth for every fixture
  (`expected`, category tags, rationale, raw-file sha256); 34 accept, 187 reject.
- `scripts/rf_fixture_lib.py` — independent exact rational helpers: strict
  JSON loader, canonical hashing, exact rational parser, exact symmetric PSD
  decision, and the full reference semantics for v1.0.1 schema (correct
  pivoted Schur elimination, no shared code with the verifier).
- `scripts/make_fixtures.py` — deterministic fixture + expectation generator;
  regenerates `fixtures/`, `expected_results.json` and `INDEX.txt` and asserts
  every expectation against the exact reference.
- `scripts/run_fixtures.py` — runner with `--target {cli,reference,auto}`,
  `--verifier PATH`, `--only`, `--json-out`. One fresh pinned-Python
  subprocess per fixture for CLI mode; compares `accepted`/`ok`/exit code with
  expectations and classifies anomalies (`accepted_tampered`,
  `rejected_valid`, `other`).
- `actual_cli_results.json` — full v1.0.1 CLI run (221/221 passed, 0 anomalies),
  including verifier version/sha and per-fixture failed checks.
- `actual_reference_results.json` — independent reference run (221/221 passed).
- `logs/` — captured `cli_run.txt`, `reference_run.txt`,
  `verifier_selftest.json` (47/47), `verifier_schema.json` (v1.0.1).
- `submission.json` — machine-readable completion record with hashes/counts.

## Reproduce

Run from the campaign root (or anywhere; paths are resolved absolutely):

```bash
W="runs/round1/pod6_audit/agents/qd-p6-w09"
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3

# 1. (optional) regenerate all fixtures deterministically and cross-check
(cd "$W/scripts" && "$PY" -B -W error make_fixtures.py)

# 2. run the full suite against the real verifier CLI
(cd "$W/scripts" && "$PY" -B -W error run_fixtures.py --target cli)

# 3. run against the independent exact reference semantics
(cd "$W/scripts" && "$PY" -B -W error run_fixtures.py --target reference)
```

Exit codes: runner 0 = all match, 1 = any anomaly/mismatch, 2 = missing target.

## Scope notes / honest limitations

- Fixtures certify toy exact SDPs and malformed/tampered variants; they are
  not Pod-1's full m=11 quantum certificate. Hash checks bind a certificate to
  its frozen system data and detect un-rehashed tampering; an adversary who
  recomputes canonical hashes is caught by the exact algebra, not by the hash.
- Optional `reduced_system` is metadata in v1.0.1: the verifier checks its
  structure and hash binding but does not mathematically relate it to the full
  system or the reconstruction map beyond `y_full = map @ reduced_y`; our
  accept fixture uses a coherent aggregation (`<3I-2*sx,X>=-1`) but the suite
  does not demand semantic equality checks not present in the schema.
- No `__pycache__`, `.pyc`, compiled binaries or temporary files were left
  behind.
