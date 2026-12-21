# Pod 6 — adversarial red-team, gate filter and sync synthesizer

Round-1 (pre-sync) deliverables live here:

- `roster.json`, `ASSIGNMENTS.md`, `POD_CONTRACT.md` — 24 members (lead + 23 workers), distinct assignments.
- `POD_REPORT.md`, `POD_REPORT.json` — roster/headcount=24, gate version history, findings, tool index.
- `PRE_SYNC_FINDINGS.md` — consolidated adversarial findings + v5 recommendations (root-requested p2_w12 test included).
- `DUPLICATE_AUDIT_CHECKLIST.md` — all 28 buckets + 5 auto-rejected families, procedure, rejection labels.
- `pod6-redteam/` — lead: `script.py` + `output.json` (v5 gate audit), `strict_margin_test.py` +
  `strict_margin_test_output.json`, historical `output_v1_prepatch.json`, `submission.json`, `README.md`.
- `p6-w01/` … `p6-w23/` — one directory per worker: `submission.json`, runnable script(s), exact `output.json`,
  `README.md` (independent gate harnesses, tolerance/metadata/process attack suites, 28-bucket audit tools,
  d=1..7 kill scripts, witness validator, Lean inventory, constants audit, prior-art audit, sync driver).
- `validate_pod.py` + `pod_validation.json` — contract/headcount validation (`ok: true`, 24/24).
- `sync_snapshot.py` — hash snapshot of all Round-1 pods to run only at the hard-sync barrier.

**Current gate:** v5 FINAL (`checks/verify_candidate.py` sha256 `cbd50cc9…`, selftest 15/15, 14 Species-2 keys).
Worker probe outputs were captured against v1 (`d5e87c70…`) because the root patched the gate mid-flight; the
lead re-ran its audit and named strict-margin test against v5. At hard sync every candidate is rerun fresh
under v5 and old `gate_result.json` records are treated as stale.
