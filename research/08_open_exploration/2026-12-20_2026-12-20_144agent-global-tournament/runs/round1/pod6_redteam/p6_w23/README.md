# `p6_w23` — Unified Sync-Audit Aggregator (`pod6_redteam`)

## Scope
Standalone Python standard-library aggregator for `p6_lead` at the Hard Sync Barrier:
- `aggregate_round1.py` (primary runnable CLI)
- `script.py` (thin wrapper delegating to `aggregate_round1.main()`)
- `submission.json` (contract metadata matching `SUBMISSION_TEMPLATE.json`)
- `output.json` (captured deterministic dry-run JSON summary of current `runs/round1/`)

## What Is Verified (Deterministic Audit Tooling)
- **Built-in `--selftest`**: passes 11 assertions covering Python and Lean artifact pairs, missing `README.md`, valid/invalid Bucket IDs (`1..28`), killed vs active auto-rejected family flags, `gate_result_sync.json` vs `gate_result.json` agreement/mismatch, duplicate `candidate_id` detection, `pod1_transplant` subteam tracking, and determinism.
- **Byte-for-byte determinism**: two consecutive `--no-timestamp` runs over the live `runs/round1/` tree produce identical bytes (`content_sha256`: `49adcd93b8a9d0383f65105498e2e84e03d8dd5e5ce1d342a3e061255b14b04c`, `1,281,770` bytes).
- **Live dry-run snapshot (`output.json`)**:
  - `total_submissions`: `259` (`259` unique agents; `artifact_mode_counts`: `python=214`, `lean=29`, `both=16`; `artifacts_complete=233`, `artifacts_incomplete=26`)
  - `manifest_count`: `254` (`159` unique `candidate_id`s, `94` duplicate `candidate_id`s)
  - `gate_result_self_count`: `256` (all stale vs `2026-12-20-v7`: `v1=15, v2=7, v3=1, v5=88, v6=145`), `gate_result_sync_count`: `0`, `sync_passing_candidate_count`: `0`
  - `hard_error_count`: `157` (`duplicate_candidate_id=94`, `invalid_bucket_check=35`, `missing_required_artifacts=18`, `missing_referenced_files=8`, `missing_required_fields=1`, `path_traversal_ref=1`)
  - `warning_count`: `53` (`manifest_in_subdirectory=18`, `internal_parent_ref=17`, `candidate_matches_auto_reject_family=10`, `unexpected_pod_submission_count=6`, `missing_template_extra_fields=1`, `pod_field_path_mismatch=1`)
  - `auto_reject_family_alert_count`: `40`, `duplicate_exact_claim_count`: `0`, `near_duplicate_candidate_pair_count`: `0`
  - `p6_w23` self-record: `complete=true`, `bucket_valid=true`, `disposition=clear`, `0` errors, `0` warnings.
- **Read-only hygiene**: never modifies files in `runs/round1/` or imports candidate evaluators.

## Usage
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w23/aggregate_round1.py \
  --no-timestamp --quiet --json-out <out.json>
```
Additional flags: `--round-dir`, `--buckets`, `--redact-claims`, `--strict`, `--selftest`.

## What Is Numerical / Heuristic / Not Proved
- **Not a mathematical theorem or candidate**: `is_candidate = false`, `gate_passed = false`. No $\Theta(C_7)$ upper or lower bound is claimed.
- Auto-rejected family regexes and candidate claim Jaccard clustering (`>= 0.70`) are screening flags for `p6_lead` review, not automated proof refutations.
- What was killed: nothing new; Buckets 1–28 from `checks/exclusion_buckets.json` are enforced as read-only inputs.
