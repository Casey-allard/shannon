# w19 — verifier CLI contract proposal + mock prototype (Pod 6)

Scope: `runs/round1/pod6_verifier/agents/lq-p6-w19/` only. No subagents, no
git, no edits to `checks/` or any other pod. Python always run with
`CUDA_VISIBLE_DEVICES=""` and exactly
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no `__pycache__` or
stray binaries left.

## Deliverables

| File | What it is |
|---|---|
| `CLI_CONTRACT.md` | Proposed argparse surface, exit codes 0–5, deterministic JSON rules, sync-gated Pod-1..5 discovery, baseline rule, and the measured review of the published shared verifier CLI (6 findings). |
| `MANIFEST_SCHEMAS.md` | Pod-4 upper/lower and Pod-5 Lean manifest envelopes: mock prototype fields and mapping to the published `manifest_kind` values (`npa_degree4`, `povm_code`, `lean_module`). |
| `schema/result.schema.json` | JSON Schema (draft 2020-12) for the canonical result document `lq-breakthrough.verifier.result.v1`. |
| `mock_verifier_cli.py` | Tiny dependency-free mock CLI: `--selftest`, `--discrete`, `--torus`, `--pod4-manifest [--half]`, `--pod5-manifest`, `--walk [--pod-dir ...] [--sync]`, `--root`, `--json-out`, `--max-report`. Exact discrete/torus checks on fixtures; Pod-4/Pod-5 envelope-only checks. Not the shared verifier. |
| `test_mock_verifier_cli.py` | 13 black-box subprocess tests (exit codes, determinism across `PYTHONHASHSEED`, `--json-out` byte-identity, sync gate/allow-list, invalid fixtures, schema consistency, no bytecode). |
| `submission.json` | Agent evidence-contract record. |
| `evidence/` | Captured stdout/stderr/exit codes: mock selftest + repeat, mock tests, shared verifier selftest + repeat, shared CLI probes (witness/scan-dir/usage/schema). |

## Commands run (all pass)

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_verifier/agents/lq-p6-w19/mock_verifier_cli.py --selftest
# exit 0; 15/15 cases pass; stdout = evidence/mock_selftest_stdout.json (repeat run byte-identical)

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_verifier/agents/lq-p6-w19/test_mock_verifier_cli.py
# exit 0; RESULT tests=13 passed=13 failed=0; stderr empty

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --selftest
# exit 0; 60/60 pass; two runs byte-identical (16,542 bytes)

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --schema     # exit 0, JSON interface (4,846 bytes)
```

## Pass/fail evidence

- Mock selftest: `status=pass`, `selftest.total=15`, `failed=0`, exit 0;
  second run with `PYTHONHASHSEED=424242` byte-identical.
- Mock external tests: `13/13` PASS. Covers valid/invalid discrete & torus,
  Pod-4 upper/lower (CLARABEL-required, dual receipt, half mismatch, m=10,
  sha256 mismatch), Pod-5 (sorry, sorryAx, hash mismatch), usage exit 2,
  input exit 3, empty walk exit 4, `--max-report` truncation with exact
  summary counts, `--json-out` == stdout, walk determinism across hash seeds,
  discovery excludes `pod6_verifier`, `round2`, `scratch`, symlink, and
  non-artifact JSON.
- Shared verifier (published v1.0.0): `--selftest` 60/60, exit 0, repeat
  byte-identical; `--json-out` equals stdout; valid `--witness` exit 0, bad
  witness exit 1, deterministic JSON, stderr empty.

## Findings against the published CLI (details in CLI_CONTRACT.md §8)

1. **Major — no sync gate / allow-list on `--scan-dir`.** It scanned a
   temporary `pod6_verifier` path (`evidence/shared_scan_pre_sync_pod6.stdout`).
   Discovery must be restricted to Pod-1..5 Round-1 dirs only at sync.
2. **Major — empty or missing `--scan-dir` reports success.** `--scan-dir EMPTY`
   → exit 0, `ok: true`, `checked: 0`; nonexistent dir → exit 0, `ok: true`,
   with only a `discovery.parse_errors` entry. Silent clean audit with zero
   artifacts (`evidence/shared_scan_empty.stdout`,
   `evidence/shared_scan_missing_dir.stdout`).
3. **Exit-code taxonomy narrower than proposed.** Missing `--witness` file is an
   `io_error` result with exit 1 (not a distinct input-error code); CLI usage
   errors print to stderr with empty stdout (no JSON error doc).
4. **Manifest envelope names differ from WITNESS_FORMAT/mock.** Published
   expects `manifest_kind` ∈ `{npa_degree4, povm_code, lean_module}` with
   fields defined only by `--schema`; `WITNESS_FORMAT.md`/`checks/README.md`
   should point producers at that schema.
5. **Minor — unparseable JSON under `--scan-dir` is skipped** (only recorded in
   `discovery.parse_errors`), so a broken candidate manifest can vanish from
   `results` while `ok` stays true.
6. **Minor — non-atomic `--json-out` write; pretty-printed stdout** (still
   deterministic, sorted keys).

No mathematical lower-bound/quantum claim is made here; this is verification
infrastructure only, outside closed Buckets 1–37.
