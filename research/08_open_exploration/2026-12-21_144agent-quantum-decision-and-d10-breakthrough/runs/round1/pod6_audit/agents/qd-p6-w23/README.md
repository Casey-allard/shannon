# qd-p6-w23 — red-team tamper suite for `checks/verify_rational_farkas.py`

**Status: COMPLETE — core suite 100% matched against verifier v1.0.1.**
Verifier under test: `checks/verify_rational_farkas.py`
version **1.0.1**, sha256 `37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232`
(74,265 bytes). Run finished 2026-12-21T14:53:11Z.

| Suite | Total | Core | Core matched | Advisory | Advisory matched |
|---|---:|---:|---:|---:|---:|
| Manifest fixtures (`--manifest`) | 355 | 352 | **352/352** | 3 | 0/3 |
| CLI misuse/behavior cases | 41 | 39 | **39/39** | 2 | 0/2 |
| Positive controls (accept as certificate) | 39 | 39 | **39/39** | — | — |

Runner exit code **0**; `core_mismatch_ids = []`. 314 negative manifest cases
all rejected fail-closed (311 core + 3 advisory mismatches listed below), plus
2 valid diagnostic manifests verified `ok=true, accepted=false`.

The five unmatched *advisory* cases are non-soundness hardening gaps documented
in [FINDINGS.md](FINDINGS.md): malformed `.json` files silently skipped by
`--scan-dir`, `psd_factors: null` treated as absent, and external system
references not confined to the manifest directory.

## Deliverables (all under this directory)

| Path | Purpose |
|---|---|
| `generate_fixtures.py` | deterministic fixture generator (writes `fixtures/` + `expected.json`) |
| `fixtures/` | 378 files: manifests (valid + tampered), raw malformed JSON, external system refs, CLI scan dirs/systems |
| `expected.json` | 355 manifest + 41 CLI cases with documented expected verdicts (`expect_ok`, `expect_accepted`, `expect_exit`, tier, target check) |
| `runner.py` | executes the real verifier CLI per case, records exit code/stdout/stderr, grades against `expected.json` |
| `results/results.json` | full machine-readable evidence for every case (command, exit, ok/accepted, checks, timings, truncated stdout/stderr, raw-file paths) |
| `results/raw/*.stdout`, `*.stderr` | complete captured stdout/stderr for all 396 cases |
| `results/RESULTS.md` | auto-generated summary + mismatch tables |
| `results/schema_verifier.json` | `--schema` output of the tested verifier |
| `FINDINGS.md` | resolved v1.0.0 findings and remaining advisory gaps |
| `submission.json` | structured completion record |

No files outside this agent directory were modified. No git, no installs,
no `__pycache__`/`.pyc` left. Pinned Python `/opt/homebrew/opt/python@3.15/bin/python3`
with `-B -W error`, `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`.

## Reproduce

From this directory:

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error generate_fixtures.py     # regenerates fixtures/ + expected.json deterministically
$PY -B -W error runner.py                # runs all 396 cases (~2 min); exit 0 iff all core match
```

`runner.py` exits 0 when every core manifest + CLI expectation matches, 1 on any
core mismatch, 3 if the verifier file is absent (fixtures/expected still usable).

## Expected-verdict policy

- `expect_ok` = verifier per-result `ok` (all algebra/hash/structure checks pass).
- `expect_accepted` = verifier per-result `accepted` (only a valid
  `exclusion_certificate`/`feasibility_certificate`; `diagnostic` is `ok=true,
  accepted=false`).
- `expect_exit` = CLI exit for one `--manifest`: `0` iff `report.ok` else `1`;
  usage errors (`no args`, bad flag, missing flag value) expect `2`.
- `tier=core`: required by the published schema/math; mismatch is a finding.
- `tier=advisory`: fail-closed hardening expectation beyond the literal schema;
  mismatch is reported as an observation, not a core failure.

## Coverage (manifest categories)

`schema_violation` 90, `reconstruction_hash` 42, `rational_representation` 39,
`positive_control` 32, `feasibility_tamper` 26, `sparse_encoding` 18,
`malformed_json` 17, `external_reference` 17, `factorization_mismatch` 16,
`type_confusion` 14, `psd_indefinite` 9, `duplicate_json_keys` 8,
`non_finite_json` 8, `deep_oversized` 7, `farkas_identity_epsilon` 5,
`margin_boundary` 5, `oversized_input` 2. Total 355.

Mapped to the assignment's tamper classes:

- **Schema violations / missing fields**: manifest_kind, claim_id, claim_type,
  system/certificate/reconstruction, psd_blocks/rhs/free_variables, block
  name/size/coeffs, certificate.kind, claim_type↔kind mismatch, unknown claim
  type, extras.
- **Type confusion**: bool-as-int in size/rhs/coefficients/map/reduced_y/y/
  weights/D/free_values, floats (0.0, 1.0, 1.5) everywhere, nulls, lists/dicts,
  rational strings vs integers; integers, rational strings (`+`, leading zeros,
  unreduced `p/q`, `p/1`) accepted in positive controls.
- **Duplicate JSON keys**: top-level and nested (manifest_kind, claim_id same
  and conflicting, claim_type valid-then-invalid, nested `rhs`, `size`,
  `certificate`, in external system files) — all rejected by strict parser.
- **NaN/Infinity**: `NaN`, `Infinity`, `-Infinity`, `1e999`, `1e-999`, `0.0`,
  `1.0`, `NaN` in unknown metadata field — all rejected.
- **Rational denominator abuse**: `1/0`, `-1/-2`, `1/-2`, `1/+2`, `1//2`, `/`,
  `1/`, whitespace, newline, unicode digit, leading zeros; huge odd
  numerator/denominator (~10^60) valid certificate accepted; 5000-digit literal
  and 5000-digit rational string rejected cleanly.
- **Deep nesting / oversized**: 50,000-deep unknown top-level field, 5,000-deep
  field inside hashed system, 5,000-deep value in rhs/claimed_margin, 2 MB
  whitespace prefix, 4 MB unknown padding, 20,000-column zero map — all handled
  cleanly without traceback/hang.
- **Path/hash mismatch / missing files**: external system ref valid path+hash
  accepted; one-hex-digit mismatch, uppercase, short, non-hex, missing file,
  directory, empty/non-string path, missing sha, tampered file, invalid-JSON
  file with matching hash, duplicate-key file with matching hash, non-object
  file, wrong-structure file all rejected. All three reconstruction hashes
  tested for missing/type/null/uppercase/short/non-hex/zero/tiny tweak/mismatch
  plus `reduced_system_sha256`.
- **Non-symmetric matrices**: coefficient matrices asymmetric by 1 and by
  exactly 1/Q; feasibility blocks asymmetric by 1 and 1/Q; ragged/wrong-shape
  matrices; non-symmetric L in L D L^T accepted (L need not be symmetric).
- **PSD claims with indefinite matrices**: 1x1 negative, 2x2 det<0, 2x2
  zero-diag/nonzero-offdiag, 3x3 negative diagonal, 3x3 indefinite
  `A_IND3=[[1,1,-1],[1,2,0],[-1,0,1]]` (regression), all-`-1` 3x3,
  feasibility block negatives (2x2/3x3 indefinite, zero-diag).
- **Factorization mismatch**: tiny 1/Q mismatch in weights, L, D; basic sum
  mismatch; negative weight; negative D; length/shape errors; incomplete block
  coverage; extra unknown block; non-dict/null/list factors; zero-weight terms
  and non-symmetric L accepted.
- **Farkas identity tiny epsilon**: claimed margin ±1/Q, claimed objective
  ±1/Q, explicit `certificate.y` off by 1/Q, reconstruction hash single hex
  digit, `psd_factors` off by 1/Q, free-variable stationarity residual ±1/Q,
  feasibility equation off by 1/Q.
- **Margin exactly zero vs positive**: margin = +1/Q accepted; margin = 0
  rejected; objective = +1/Q (tiny negative margin) rejected; rhs=1-1/Q with
  margin 1-1/Q>0 accepted; claimed margin zero/negative/wrong-sign rejected.
- **Integer-vs-rational representation**: all-int, all-string, mixed, `p/1`,
  unreduced, negative numerators, `+` signs, leading zeros, huge odd
  denominators.
- **CLI misuse**: no args (exit 2 stderr error, empty stdout), `--help` (0),
  unknown flag (2), `--manifest` missing value (2), positional path (2),
  nonexistent file/dir/empty path/unreadable chmod-000 file (1, clean JSON
  load failure), multiple manifests all valid (0) vs valid+tampered / valid+
  missing / valid+malformed (aggregate 1 with per-result status), `--json-out`
  written and equal to stdout on success and failure, `--selftest` (ok),
  `--schema` (cli keys), `--authorize-pod-scan` parity, `--hash-system`
  valid/invalid JSON/missing/non-object/duplicate keys/huge digit/huge literal/
  missing structure/empty/deep, `--scan-dir` valid/tampered/missing/not-dir/
  non-rational/malformed, `--selftest` combined with valid and tampered.
- **Sparse symmetric coefficient encoding (v1.0.1)**: valid diagonal/off-diagonal/
  empty-zero/rational-string sparse coefficients accepted; duplicate entry,
  lower-triangle `i>j`, out-of-range/negative/float/bool/string index, wrong
  entry length/not-list, bool/float/negative-denominator value, non-list/null
  entries rejected.

## Fixture math

Base Farkas instance: block `x` (1x1 PSD ⇒ x≥0), equation `-x = 1`, multiplier
y=−1 ⇒ S=1≽0, y·rhs=−1<0 (margin 1). The 2x2 instance has C0=diag(1,0),
C1=diag(0,−1), rhs=(1,1), y=(1,−2) ⇒ S=diag(1,2), margin 1. The 3x3 regression
uses `A_PSD3=[[1,1,1],[1,2,2],[1,2,2]]=vv^T+ww^T` (v=(1,1,1), w=(0,1,1),
trace 5) and indefinite `A_IND3=[[1,1,-1],[1,2,0],[-1,0,1]]` (det −1). Tiny
epsilon tests use Q=10^80+7 (odd), so 1/Q, 1±1/Q remain exact rationals well
below float64 resolution.

## Notes / limitations

- `target_check_hit` is informational: 305/311 target-labelled negative core
  cases failed at the intended check name; the other 6 are raw JSON non-objects
  rejected at `manifest.object` rather than `load` (correct rejection, label
  only).
- Advisory expectations reflect fail-closed hardening beyond the literal
  schema; see FINDINGS.md for the exact current behavior and suggested fixes.
- Round-1 isolation respected: no Pod 1–5 Round-1 outputs were read; only
  shared verifier infrastructure, campaign briefs/protocol, and this agent's
  own files were used.
