# Pod 6 sync-audit ledger schema (v1, `pod6.audit_ledger/1`)

Machine-readable schema: [`../schemas/audit_ledger.schema.json`](../schemas/audit_ledger.schema.json)
(JSON Schema 2020-12; `jsonschema` is not installed in the pinned environment,
so the same invariants are checked by an in-repo validator in
[`../scripts/selftest_audit_tooling.py`](../scripts/selftest_audit_tooling.py) —
`validate_ledger`).

Two ledger kinds share one schema:

| `ledger_kind` | Emitter | Meaning |
| :--- | :--- | :--- |
| `discovery` | `discover_candidates.py` | Files classified and hashed; every candidate has `verdict: "pending"`, `verified: false`, `accepted: false`; `verifier_runs: []`. |
| `verification` | `audit_runner.py` | Discovery plus fresh pinned-verifier runs; candidates carry verdicts, failed checks and baseline-beat status. |

All paths are POSIX paths **relative to the campaign root** (the same display
path the pinned verifier prints when run with cwd = campaign root), so ledger
paths match `results[].path` without translation. All `sha256` values are
lowercase hex (or `null` only for an unreadable/symlinked file, which is
flagged in `notes`/`anomalies`).

## Top-level object

| Field | Type | Notes |
| :--- | :--- | :--- |
| `schema` | `"pod6.audit_ledger/1"` | version constant |
| `ledger_kind` | `"discovery" \| "verification"` | see table above |
| `generated_at_utc`, `completed_at_utc` | UTC `YYYY-MM-DDTHH:MM:SSZ`; `completed_at_utc` null for discovery | timestamps |
| `tool` | `{name, version}` | emitting script |
| `campaign_root` | absolute path string | campaign root used |
| `mode` | `"live" \| "test"` | live = Pods 1–5 under `runs/round1`, `runs/round2`; test = `--test-dir` only |
| `root_sync_signal` | bool | true only when live scan was explicitly authorized with `--root-sync-signal` |
| `scope` | `{rounds: [...], pods: ["pod1".."pod5"], test_dir: str\|null, excluded: ["pod6_audit"]}` | what was in scope |
| `verifier` | see below | pinned verifier identity |
| `pod_roots` | array of pod-root records | per `(round, pod_dir)` present/absent + counts |
| `summary` | see below | all required counts |
| `candidates` | array of candidate records | witnesses/manifests only |
| `evidence_files` | array of evidence records | submission/README/POD_REPORT/ROSTER only |
| `verifier_runs` | array of run records | empty for discovery |
| `scan_events` | array of non-candidate verifier results | e.g. `scan_error: no recognized candidates` per empty pod; not counted as candidate rejections |
| `anomalies` | array of strings | non-fatal observations (ignored non-candidate JSON parse errors, skipped symlinks, verifier parse warnings) |
| `infra_errors` | array of strings | fatal audit problems (verifier identity drift, run crash, missing result, classifier mismatch). Non-empty ⇒ runner exit 1 |
| `notes` | string | human note |

`verifier`:
`{path: "checks/verify_lower_and_quantum.py", sha256, expected_sha256:
"da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d",
pinned_sha256_match: bool, version, expected_version: "1.1.0",
version_match: bool, schema_error: str|null}`.
The runner refuses to execute any verification when either match is false.

## Candidate record (per witness/manifest JSON)

Required fields (the per-candidate contract requested by the assignment):

| Field | Type | Meaning |
| :--- | :--- | :--- |
| `path` | string | campaign-root-relative path |
| `sha256` | 64-hex string (or null) | hash of the exact file bytes read by discovery |
| `kind` | enum | `discrete_z7`, `continuous_torus`, `npa_degree4`, `povm_code`, `lean_module`, `pod5_lean_evidence` |
| `verdict` | enum | discovery: `pending`; verification: raw verifier status — `verified`, `verified_upper_exclusion`, `verified_m11_code`, `checks_passed_non_certificate`, `checked_noncertificate`, `rejected` — or `not_checked` if the runner refused/crashed before a result |
| `failed_checks` | array of strings | names of verifier checks with `ok == false`; empty when `verified == true` |
| `claimed` | object | claimed M / record / claim metadata, see below (claims only, never evidence) |
| `verified` | bool | `true` iff the fresh pinned verifier returned `ok == true` (all checks passed) |
| `notes` | string | discovery note + verification outcome / failed-check summary |

Additional fields always present:
`size_bytes` (int|null), `round` (`round1`/`round2`/null), `pod`
(`pod1`..`pod5`/null), `pod_dir`, `agent` (name under `agents/`, null for
pod-level files), `id` (`witness_id` or `claim_id`), `role`
(`witness`|`manifest`), `verifier_target` (`true`), `verifier_status` (raw
status or null), `accepted` (bool: verifier `accepted`), and
`verified_beats_baseline` (`bool|null`; for witness kinds `true` iff
`verified == true` and the exact Fraction comparison
`M > Fraction("3.2588407547461085")**d` holds; `false` otherwise; `null` for
non-witness kinds).

### `claimed` sub-object

| Field | Type | Meaning |
| :--- | :--- | :--- |
| `M` | int/null | `claimed_M` from a witness JSON |
| `d` | int/null | `d` from a witness JSON |
| `record` | string/null | claimed record from artifact (`claimed_record`/`record`/`claimed_bound`/`bound`/`claimed_value`, `claimed_bound` for NPA) if present, else the 20-digit Decimal root of claimed `(M, d)` |
| `record_source` | string/null | `field:<key>` or `computed_from_claimed_M_and_d` |
| `root` | string/null | 20-digit Decimal root of claimed `(M, d)` (display only) |
| `beats_certified_baseline` | bool/null | exact integer/Fraction comparison of **claimed** `(M, d)` against the baseline; a claim, not evidence |
| `minimal_M_to_beat_baseline` | int/null | least integer `M` with `M > baseline**d` (matches [`TARGETS.md`](../../../../../../TARGETS.md): d7 3904, d8 12721, d9 41455, d10 135093, d11 440246, d12 1434689) |
| `claim_type`, `claim_id`, `witness_id`, `m`, `level` | string/int/null | extracted from the relevant manifest/witness |
| `threshold`, `claimed_bound` | number/null | NPA dual threshold / claimed upper bound |

`claimed.record` and `claimed.root` are **display strings only**; the only
arithmetic behind `beats_certified_baseline` and
`minimal_M_to_beat_baseline` is exact `fractions.Fraction`/integer
arithmetic. The final baseline-beat verdict is never taken from a float or
from the claim: `verified_beats_baseline` requires the pinned verifier's
`ok == true`, and its witness `details` baseline flag is cross-checked
against the auditor's own exact comparison (a mismatch is an `infra_errors`
entry).

## Evidence record (per submission.json / README.md / POD_REPORT* / ROSTER*)

Fields: `path`, `sha256`, `size_bytes`, `round`, `pod`, `pod_dir`, `agent`,
`owner` (agent name when under `agents/<agent>/`, else the pod), `kind` ∈
`submission|readme|pod_report|roster`, `role: "evidence"`,
`verifier_target: false`, `json_parse_ok` (bool for `.json` docs, null for
Markdown), `notes`.

Evidence files are **not** sent to the witness/manifest verifier and do not
receive a certificate verdict; presence + hash + parse status is their audit
record. Roster-count/claim consistency is a separate Pod-6 check.

## Summary object (what counts mean)

| Field | Definition |
| :--- | :--- |
| `total_files` | `candidate_count + evidence_count` |
| `candidate_count`, `evidence_count`, `other_json_count` | discovered recognized candidates; evidence docs; non-candidate JSON files ignored (e.g. raw outputs) |
| `candidates_by_kind`, `evidence_by_kind` | count maps |
| `pending_verification` | candidates with `verdict == "pending"` (discovery: = candidate_count) |
| `verified_survivors` (= `verified_ok`) | candidates with `verified == true` (all pinned-verifier checks passed) |
| `accepted_certificates` | candidates with `accepted == true` (the verified object counts as a certificate / exclusion: zero-conflict witness, accepted NPA upper exclusion, accepted m=11 POVM code, verified Lean module) |
| `rejected` | candidates with `verdict == "rejected"` |
| `not_checked` | candidates with no fresh verifier result (runner refused/failed) |
| `claimed_baseline_beats` | candidates whose **claimed** `(M, d)` beats baseline (claims only) |
| `verified_baseline_beats` | **the only count that may be reported as verified lower-bound beats**: candidates with `verified == true` and `verified_beats_baseline == true` |
| `by_kind[kind]` | `{candidates, verified_survivors, accepted, rejected, verified_baseline_beats}` |
| `baseline_beats` | list of verified baseline-beating witnesses `{path,id,kind,M,d,root,verified,accepted,status}` |
| `claimed_baseline_beats_list` | same shape for claims that beat baseline (may include rejected ones — never report these as verified) |

`verified` is intentionally **not** identical to `accepted`: an
`npa_degree4` diagnostic or `povm_code` control can pass checks
(`verified: true`) without being accepted as a certificate
(`accepted: false`, status `checks_passed_non_certificate` /
`checked_noncertificate`). For `discrete_z7` / `continuous_torus`, `verified`
implies `accepted`.

## `verifier_runs[]`

`slug`, `round`, `pod`, `pod_dir`, `scan_dir`, `command` (full argv:
`<pinned python> -B -W error checks/verify_lower_and_quantum.py --scan-dir
<pod_root> --authorize-pod-scan --rerun-lean --json-out <report>`), `cwd`,
`env_overrides` (`CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE="1"`),
`exit_code`, `report_path` (raw verifier JSON kept under the out dir),
`stderr_path`, `completed_ok`, `tool`, `version`, `report_ok`,
`summary` (raw verifier summary or null), `discovery` (raw verifier discovery
block or null), `candidate_results`, `scan_event_count`,
`duration_seconds`, `error`.

`exit_code` 1 from the verifier is normal when some candidate fails; the
runner exit code is 0 iff the audit completed (no `infra_errors`).
`completed_ok` is true iff the run produced a valid pinned-verifier report
with exit code 0/1 and no `sync_gate`.

## `scan_events[]`

`{run_slug, kind, path, ok, failed_checks, notes}` — non-candidate verifier
results. A `scan_error` because a pod has zero recognized candidates is an
expected finding (the runner does not treat it as a failure). A missing scan
directory or a `sync_gate` becomes `infra_errors`.

## Discovery ledger vs verification ledger

Discovery performs no verification and makes no truth claims. Verification
fills every candidate's `verdict`, `failed_checks`, `verified`, `accepted`,
`verified_beats_baseline` and `notes` from the fresh raw verifier report;
candidates with no matching verifier result become `not_checked` and add an
`infra_errors` entry (never silently dropped). A verifier result whose path
was not independently discovered is still added to `candidates` (flagged
`discovery/verifier classifier mismatch` in `infra_errors`), so the ledger is
complete either way.
