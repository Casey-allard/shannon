# qd-p6-w05 — deterministic adversarial fixture suite for the `povm_code` manifest path

**Agent:** `qd-p6-w05` (Pod 6, independent adversarial auditor)
**Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
**Assignment:** build deterministic manifests/arrays that exercise every acceptance and
rejection branch of the pinned verifier's `povm_code` path (m=11 C7⊠² POVM / `povm_control`),
run the pinned verifier on each, capture exit codes and exact `failed_checks`, and assert
the intended accept/reject outcome.
**Status:** completed; **57/57 required fixtures conform to the documented contract**, and
**5/5 contract-gap probes expose one critical verifier defect** (an m=11 `povm_m11_code`
manifest with no `data` object is accepted as `verified_m11_code`, exit 0).

---

## 1. Critical finding (must be fixed before any Pod-2 manifest is trusted)

**W05-F1 — missing/non-object `data` bypasses every array check and yields a false
`verified_m11_code` certificate.**

- **Verifier:** `checks/verify_lower_and_quantum.py` v1.1.0, sha256
  `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d` (pinned match
  re-checked at run time).
- **Location:** `verify_povm()` — line 1343 reads `data = obj.get("data")`; line 1353 gates
  the entire data block on
  `if sites_ok and m_ok and is_int(rank) and rank >= 1 and isinstance(data, dict):`
  and there is **no unconditional schema check for `data`**. Line 1521 computes
  `ok = chk.ok()` from the nine schema checks plus `claim.m_equals_11`; line 1522 then sets
  `accepted = True` whenever `ok and claim_type == "povm_m11_code" and m == 11 and graph is C7⊠²`.
- **Minimal repro fixture:** `fixtures/holes/hole_missing_data_m11_claim.json` (no arrays at all).
  Captured raw output: `outputs/raw/hole_missing_data_m11_claim.json`.
- **Captured outcome:** `returncode = 0`, `ok = true`, `accepted = true`,
  `status = "verified_m11_code"`, `failed_checks = []`; the report's own note is
  *"Synthetic/schema-complete m=11 code certificate."*
  All nine checks pass: `schema.manifest_kind`, `schema.claim_id`, `schema.claim_type`,
  `schema.graph_c7_square`, `schema.m`, `schema.rank`, `schema.local_dimension`,
  `schema.sites_all_49_vertices`, `claim.m_equals_11`. No `data.*`, `rho.*`, `effects.*`,
  `vectors.*`, `gram.*`, `completeness.*`, or `orthogonality.*` check is emitted.
- **Variants that are all accepted the same way:** `data` omitted, `data: null`,
  `data: []`, `data: "not-an-object"` (four separate hole fixtures). With `povm_control`
  and `data` omitted the verifier returns `ok = true`, `status = checked_noncertificate`,
  exit 0 (`fixtures/holes/hole_missing_data_control.json`) — also schema-invalid because
  the schema lists `data` among the required fields.
- **Impact:** a malformed or hand-edited manifest with zero arrays is reported as an
  accepted alpha*(C7⊠²) ≤ 11 certificate. This is a false-accept path in the certificate
  gate, independent of whether any genuine m=11 POVM exists.
- **Suggested fix (not applied — `checks/` is read-only for this worker):** add an
  unconditional check immediately after the other schema checks, e.g.
  `chk.add("schema.data_object", isinstance(data, dict), type(data).__name__)`, and keep
  the existing array block gated on that same predicate. Also consider requiring
  `data.path`/`data.sha256` keys unconditionally before accepting. Re-run this suite:
  the five `hole_*` cases should flip to `rejected`/exit 1 and `outputs/results.json`
  should report `contract_ok = true` in full mode.

The defect is deterministic and reproducible: `scripts/run_adversarial_suite.py` (full
mode) exits 1 solely because of these five nonconforming probes; `--only-required` exits 0.
Reported to lead `qd-pod6` in the final answer.

---

## 2. What was built

All artifacts live under this directory only:
`runs/round1/pod6_audit/agents/qd-p6-w05/`.

| Path | Contents |
|---|---|
| `scripts/build_fixtures.py` | Deterministic fixture builder (wipes and rewrites only its own `fixtures/{arrays,cases,holes}`; writes `fixtures/spec.json`). |
| `scripts/run_adversarial_suite.py` | Runs the pinned verifier subprocess-by-subprocess with `-B -W error` and the required env; validates verifier/fixture hashes; captures stdout/stderr; compares actual vs expected; writes `outputs/results*.json` + `SUMMARY*.md`. |
| `scripts/make_submission.py` | Derives `submission.json` from `spec.json` + captured `results*.json` + artifact hashes. |
| `fixtures/arrays/*.npz` | 33 files: 32 small deterministic npz archives plus one non-zip corrupt sentinel (also named `.npz`), max 12 messages / 2×2 matrices. |
| `fixtures/cases/*.json` | 57 required contract fixtures: 6 honest positive controls + 51 must-reject manifests. |
| `fixtures/holes/*.json` | 5 contract-gap probes (4 m=11 claims + 1 control) that the contract requires to be rejected. |
| `fixtures/spec.json` | Suite index: case ids, categories, descriptions, requirement text, expected verdicts and **exact expected `failed_checks`**, plus sha256 of every manifest and array. |
| `outputs/raw/<case>.json` / `.stderr.txt` | Exact verifier stdout and stderr for every case (124 files; all stderr files are 0 bytes). |
| `outputs/results.json` / `SUMMARY.md` | Full 62-case run: 57 conforming, 5 defects, `contract_ok=false` (exit 1 by design). |
| `outputs/results_required_only.json` / `SUMMARY_required_only.md` | 57 required fixtures only: 57/57 conforming, `contract_ok=true` (exit 0). |
| `outputs/full_run.stdout.txt`, `outputs/required_only.stdout.txt` | Human-readable run logs. |
| `outputs/fixtures_hashes_run{1,2}.txt`, `outputs/full_run_hashes_run{1,2}.txt` | Determinism evidence (rebuild and re-run byte-identical). |
| `submission.json` | Machine-readable summary, findings, per-case outcomes and artifact hashes. |

### Determinism and integrity

- Every `.npz` is written by hand with `zipfile.ZipInfo(date_time=(1980,1,1,0,0,0))` and
  `ZIP_STORED` over numpy `.npy` payloads, so the bytes — and therefore the manifest
  `data.sha256` values — do not depend on time or zip metadata.
- `fixtures/spec.json` records sha256 for all 62 manifests and all referenced arrays; the
  runner re-hashes them before verifying and reports `fixtures_integrity.ok`.
- Rebuilding twice produced **byte-identical fixture trees** (97 files; diff of
  `fixtures_hashes_run1.txt` vs `fixtures_hashes_run2.txt` empty).
- Two consecutive full runs produced **byte-identical** `results.json`
  (`84c78d887bb3e4db2e3c77cd8fedab7540d103bb039bcc843cad970bff288890`), `SUMMARY.md`,
  and human stdout.
- All 62 verifier invocations emitted **0 bytes of stderr**.
- Runner records the pinned verifier sha and fails closed if it does not equal
  `da0a578a…a2764d`; this run saw `pinned_match=true`.

---

## 3. Required fixtures — category coverage and asserted outcomes

Expected `failed_checks` lists were derived from the pinned v1.1.0 `verify_povm()` check
order (including its short-circuits, the duplicated vectors check name, and NaN
fall-through); the full per-case expected-vs-actual table is in
`outputs/SUMMARY.md` / `outputs/results.json`.

| Category | Count | Examples / asserted exact failures |
|---|---:|---|
| `positive_control` | 6 | Classical rank-1 m=10 independent set, rank-2 m=2 swap control, reversed-site permutation, consistent vectors, `claim_type` case/whitespace normalization, `C7^2` graph alias. All: `rc=0`, `ok=true`, `accepted=false`, `status=checked_noncertificate`, `failed_checks=[]`. |
| `schema_claim_type` | 6 | `claim_type` = `upper` / `classical_m10_code` / missing → `schema.claim_type`; missing `claim_id` → `schema.claim_id`; `manifest_kind` unknown (`povm`) or missing → `schema.kind`. |
| `schema_graph_m` | 12 | Wrong graphs `C5⊠C5`, `C7`, non-string → `schema.graph_c7_square`; `m=0` → `schema.m`; `rank=0` → `schema.rank`; `local_dimension` 0/missing → `schema.local_dimension` + `rho.local_dimension_ge_rank`; `povm_m11_code` with m=10 → `claim.m_equals_11`; with m=12 underfilled → `claim.m_equals_11` + `completeness.equal_sum_to_rho`; rank declared 2 for 1×1 rho → `rho.dim_equals_rank` + `rho.numeric_rank_equals_rank`; numeric rank mismatch → `rho.numeric_rank_equals_rank`; `local_dimension < rho_dim` → `rho.local_dimension_ge_rank`. |
| `sites` | 3 | 48 sites (missing one), duplicate vertex, out-of-range coordinate `[0,7]` → `schema.sites_all_49_vertices` only. |
| `data_integrity` | 7 | sha256 mismatch → `data.sha256`; missing `data.path` → `data.path`; nonexistent arrays → `data.exists`; corrupt non-zip sentinel → `data.load_npz`; object-dtype rho with `allow_pickle=False` → `data.load_npz`; missing rho key → `data.rho_present` + `effects.shape_m_49_r_r`; missing effects key → `data.effects_present`. |
| `shapes_vectors` | 9 | rho non-square / 3-D → `rho.square` + `effects.shape_m_49_r_r`; effects wrong site/m/rank axis → `effects.shape_m_49_r_r`; malformed vectors shape → `vectors.shape_m_49_r` **emitted twice**; unicode vectors dtype → `vectors.shape_m_49_r`; vectors inconsistent (w w^H=4 vs effect 1) or NaN → `gram.effects_equal_vectors_outer`. |
| `hermitian_psd_trace` | 7 | Non-Hermitian rho+effects → both `rho.hermitian` + `effects.hermitian`; non-Hermitian rho only → `rho.hermitian` + `completeness.equal_sum_to_rho`; tiny (1e-5) anti-Hermitian effects with canceling sum → only `effects.hermitian`; negative effect → `effects.psd` + completeness; rho diag(1.5,−0.5) → `rho.psd` + `rho.numeric_rank_equals_rank` + completeness; trace 2 and trace 0.5 (scaled effects, completeness passes) → `rho.trace_one` only. |
| `nonfinite` | 6 | rho NaN / +Inf → `rho.finite` + `rho.trace_one` + `rho.numeric_rank_equals_rank` + completeness (after `nan_to_num`); effects +Inf / NaN → `effects.finite` + completeness; manifest JSON literal `NaN` and duplicate object key → `json.strict_parse` (parse_error, rc 1). |
| `orthogonality` | 1 | `povm_m11_code` rank-1 with ten classical messages plus an 11th duplicating site (0,0): all checks pass except `orthogonality.confusable_pairs_zero` (residual 1.0). |
| **required total** | **57** | **57 conforming, 0 nonconforming** (`--only-required` exit 0). |
| `verifier_hole` | 5 | Contract requires rejection; pinned verifier accepts all 5 (4 as `verified_m11_code`, 1 as `checked_noncertificate`). See §1. |

Honest scope note: there is **no** positive `povm_m11_code` fixture. A passing m=11
manifest would constitute the open quantum lower-bound construction itself; the suite's
positive controls are therefore honest partial `povm_control` manifests (rank-1 classical
m=10 and rank-2 m=2), which the schema allows and which the verifier correctly marks
`accepted=false` / `checked_noncertificate`. The only exercise of the m=11 accept branch
here is the false-accept defect above.

---

## 4. Secondary verifier observations (not acceptance bypasses)

1. **Duplicate check name for malformed vectors** — when `vectors` has the wrong shape,
   `vectors.shape_m_49_r` is appended twice (line 1468 initial check and line 1477 `else`
   branch); for non-numeric dtype with correct shape only the second emission fails.
   Captured in `reject_vectors_wrong_shape` (`failed_checks` has the name twice) and
   `reject_vectors_wrong_dtype`.
2. **No `vectors.finite` check** — NaN vectors are rejected only because the Gram residual
   becomes NaN and `nan <= tolerance` is false (`reject_vectors_nan` reports
   `gram.effects_equal_vectors_outer`, not a finiteness check). If the Gram comparison is
   ever skipped/restructured this needs an explicit finite check.
3. **Shape/dtype short-circuit** — if `effects` fails its shape or numeric-dtype check,
   PSD, Gram, completeness, and orthogonality checks are all skipped (`e_ok=False`).
   Likewise, when `rho` is missing or non-square, `completeness.equal_sum_to_rho` is never
   emitted (`reject_rho_key_missing`, `reject_rho_nonsquare_shape`, `reject_rho_wrong_ndim`
   fail only on the schema/rho.square/effects.shape checks). Rejection is still correct,
   but diagnostics are incomplete.
4. **`nan_to_num` fall-through** — non-finite rho/effects are zero-filled and further
   checks run on the zeroed arrays, producing secondary failures (`rho.trace_one`,
   `rho.numeric_rank_equals_rank`, completeness) in addition to `*.finite`. The `*.finite`
   failure already guarantees rejection.
5. **Normalization is real** — `claim_type` is `strip().lower()`-ed and `graph` accepts
   aliases such as `C7⊠C7`, `C7⊠2`, `C7^2`, `C7×C7`, `C7xc7`, `C7 strong C7`
   (`control_claim_type_case_whitespace`, `control_graph_alias_c7_caret_2` are accepted
   controls). Not a defect, but consumers must not treat the raw string as exact.
6. **Hash check is not a short-circuit** — on `data.sha256` mismatch the arrays are still
   loaded and evaluated, but the overall result is correctly rejected (exit 1).
   `reject_data_sha256_mismatch` fails only `data.sha256`.
7. **Path resolution** — array paths are resolved relative to the manifest directory and
   then up to 8 ancestors (`_resolve_existing`); our manifests use
   `"../arrays/<name>.npz"` and never rely on absolute paths.

---

## 5. Reproduction

Run from this agent directory with the pinned interpreter and environment:

```bash
cd "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod6_audit/agents/qd-p6-w05"

# 1) rebuild all fixtures (byte-deterministic)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_fixtures.py

# 2) full suite: 57 required conform + 5 defect probes -> exit 1, contract_ok=false
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_adversarial_suite.py \
  > outputs/full_run.stdout.txt 2> outputs/full_run.stderr.txt

# 3) required suite only: 57/57 conform -> exit 0, contract_ok=true
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_adversarial_suite.py --only-required \
  > outputs/required_only.stdout.txt 2> outputs/required_only.stderr.txt

# 4) regenerate submission.json from the captured outputs
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/make_submission.py
```

Expected exit codes on the pinned verifier: full run **1** (five `verifier_hole`
nonconformances), `--only-required` **0** (57/57). No `__pycache__`, `.pyc`, or compiled
binaries are produced (`-B`, `PYTHONDONTWRITEBYTECODE=1`). No files outside this agent
directory were written. Round-1 isolation was respected: no Pod-1..5 output files were
read; only the campaign briefs, `CERTIFICATE_FORMAT.md`, `checks/README.md`, the legacy
self-test wrapper and the shared verifier were used.
