# qd-p6-w21 — SYNC audit tooling skeleton (Pod 6, independent adversarial auditor)

**Status:** pre-sync skeleton delivered and tested **only** on the campaign
`seeds/` directory and synthetic fixtures under this agent's own directory.
**No Pod 1–5 Round-1 or Round-2 output has been read or scanned.** Live
discovery/audit is hard-gated on an explicit `--root-sync-signal` flag and
must be run only after the root announces the hard sync.

## Deliverables (all under this directory)

| Path | Purpose |
| :--- | :--- |
| [`scripts/discover_candidates.py`](scripts/discover_candidates.py) | Enumerate witness/manifest JSON candidates + per-agent/pod `submission.json`, `README.md`, `POD_REPORT*`, `ROSTER*` under `runs/round1` & `runs/round2` for Pods 1–5; classify kinds; exact sha256; emit audit ledger JSON. Gated on `--root-sync-signal` in live mode (exit 3 otherwise). |
| [`scripts/audit_runner.py`](scripts/audit_runner.py) | Discovery + fresh pinned `checks/verify_lower_and_quantum.py` subprocess per pod root with `--scan-dir <pod_root> --authorize-pod-scan --rerun-lean --json-out ...`; parses results; fills per-candidate verdict/failed_checks/verified; counts verified survivors, accepted certificates and verified baseline beats; keeps raw reports/stderr. |
| [`scripts/selftest_audit_tooling.py`](scripts/selftest_audit_tooling.py) | Deterministic self-tests + independent ledger validator (`validate_ledger`). 26/26 pass. `--include-seeds` optionally re-audits seeds (~72 s). |
| [`schemas/audit_ledger.schema.json`](schemas/audit_ledger.schema.json) | JSON Schema 2020-12 for `pod6.audit_ledger/1` (discovery and verification ledgers). |
| [`docs/AUDIT_LEDGER_SCHEMA.md`](docs/AUDIT_LEDGER_SCHEMA.md) | Field-by-field schema definition: per-candidate `path/sha256/kind/verdict/failed_checks/claimed(M,record)/verified/notes`, summary count semantics, run/scan-event records. |
| [`tests/fixtures/synthetic_pods/`](tests/fixtures/synthetic_pods) | Small synthetic pod tree (clearly demo-only, not claims) for offline tests: valid witness, conflicting witness with claimed baseline beat, malformed POVM, 9 evidence docs, 1 ignored non-candidate JSON. |
| [`out/selftest_fixtures/`](out/selftest_fixtures) | Captured discovery + verification ledgers and raw verifier report for the synthetic fixtures. |
| [`out/selftest_seeds/`](out/selftest_seeds) | Captured discovery + verification ledgers and raw verifier report for `campaign/seeds/` (read-only inputs). |
| [`submission.json`](submission.json) | Machine-readable hand-off: deliverables, sha256s, test results, live-gate evidence. |

## Live usage (ONLY after root hard-sync signal)

Run from the campaign root with the pinned environment; outputs go to this
agent's `out/` (`--out-dir` can redirect):

```bash
CR="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
A="$CR/runs/round1/pod6_audit/agents/qd-p6-w21"
cd "$CR"
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3

# 1) discovery ledger (no verification yet; all verdicts "pending")
"$PY" -B -W error "$A/scripts/discover_candidates.py" --root-sync-signal
# -> out/audit_ledger.discovery.json

# 2) fresh pinned verification of every candidate + final ledger
"$PY" -B -W error "$A/scripts/audit_runner.py" --root-sync-signal
# -> out/audit_ledger.json, out/verify_<round>__<pod_dir>.json, out/verify_*.stderr.txt
```

Scope of the live scan is fixed by code: only immediate child directories of
`runs/round1` and `runs/round2` whose names start `pod1`..`pod5` (e.g.
`pod3_lower_bound`); `pod6_audit` is never scanned. Expected `(round, pod)`
slots with no directory are recorded in `pod_roots` with `present: false` and
zero counts (Round 2 is currently empty). Round-2 directories are picked up
automatically at SYNC_02. Every candidate is verified by a fresh verifier
process invoked with all three required flags: `--scan-dir`,
`--authorize-pod-scan`, `--rerun-lean` (cwd = campaign root,
`CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`). No timeouts or
resource caps are imposed.

**Runner exit codes:** `0` audit completed (candidate rejections are findings,
not errors); `1` infrastructure/identity/mismatch error (`infra_errors`
non-empty); `2` usage/IO; `3` root hard-sync signal missing. The pinned
verifier identity is checked first (sha256
`da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`, version
`1.1.0`); on drift the runner refuses to execute any verification and exits 1.

### Test mode (pre-signal; seeds/ or own dir only)

```bash
"$PY" -B -W error "$A/scripts/discover_candidates.py" --test-dir "$A/tests/fixtures/synthetic_pods" --out "$A/out/selftest_fixtures/audit_ledger.discovery.json"
"$PY" -B -W error "$A/scripts/audit_runner.py" --test-dir "$A/tests/fixtures/synthetic_pods" --out-dir "$A/out/selftest_fixtures"
"$PY" -B -W error "$A/scripts/audit_runner.py" --test-dir "$CR/seeds" --out-dir "$A/out/selftest_seeds"
"$PY" -B -W error "$A/scripts/selftest_audit_tooling.py"
```

## Pre-sync test evidence (captured under `out/`)

1. **Self-tests:** `selftest_audit_tooling.py` → **26/26 passed** (exact
   Fraction baseline thresholds d7–d12 = 3904/12721/41455/135093/440246/1434689
   and d5 368 / d6 1198 / d10 135093; classifier; agent inference; both
   isolation guards; schema shape; fixture discovery/verification invariants;
   runner flag/env assertions; claimed≠verified discrimination).
2. **Synthetic fixtures** (`out/selftest_fixtures/`; verifier exit 1 because
   two fixtures are intentionally invalid; runner exit 0):
   - discovery: candidates **3** (2 `discrete_z7`, 1 `povm_code`), evidence
     **9** (2 submission, 2 readme, 2 pod_report, 3 roster), other JSON
     ignored **1**, pending **3**; claimed baseline beats **1**; verified
     survivors **0**.
   - verification: `verified_survivors=1`, `accepted_certificates=1`,
     `rejected=2`, `not_checked=0`, `verified_baseline_beats=0`,
     `claimed_baseline_beats=1`, anomalies 0, infra_errors 0.
   - `valid_d2_M9.json` → `verified`, accepted, no failed checks;
     `invalid_claimed_baseline_d1_M4.json` → `rejected`
     (`conflict_bigint_bitmask`, `conflict_direct_cyclic`) and **not** counted
     as a verified beat even though its claimed M=4/d=1 root exceeds the
     baseline; `invalid_povm.json` → `rejected` (missing schema fields).
3. **Campaign seeds** (`out/selftest_seeds/`; inputs read-only):
   - discovery: candidates **2** (`discrete_z7`): `seeds/d6_M1120.json`
     (M=1120, d=6, root 3.2225747786051773871, minimal beat target 1198) and
     `seeds/d10_M134705.json` (M=134705, d=10, root 3.2579046656150562720,
     minimal beat target 135093); evidence 0; claimed baseline beats 0.
   - verification: **2 verified / 2 accepted / 0 rejected / 0 baseline
     beats**, verifier exit 0, duration 71.801 s (fresh d10 M=134705 run),
     anomalies 0, infra_errors 0. Both seeds are sub-baseline as expected.
4. **Isolation guard:** live `discover_candidates.py` and `audit_runner.py`
   without `--root-sync-signal` both exit **3** and write nothing. The guard
   was exercised before any live scan was ever attempted.
5. **Ledger validation:** the four captured ledgers (fixture discovery/
   verification, seeds discovery/verification) pass the independent
   `validate_ledger` structural + semantic + on-disk-sha256 checks.

## Notes for the pod lead / SYNC_01

- Report `verified_baseline_beats` (and `summary.baseline_beats`) as the only
  verified lower-bound beats; `claimed_baseline_beats` is claims-only.
- `verified_survivors` = candidates with all pinned-verifier checks passing;
  `accepted_certificates` = those accepted as certificates/exclusions. NPA
  diagnostics / POVM controls may be verified but not accepted.
- Raw verifier reports are preserved next to the ledger so every verdict,
  failed check and count can be re-derived. `scan_events` records expected
  "no recognized candidates" outcomes for empty pod roots without treating
  them as candidate failures.
- `--rerun-lean` re-executes `lean.command` recorded in lean manifests, as
  required by the brief; it runs under the sanitized env above and without a
  timeout (campaign no-arbitrary-limits rule).
- Discovery classifies candidates with its own strict JSON reader and its own
  re-implementation of the verifier's kind-tagged content contract (it does
  not import the verifier). Any discovery/verifier disagreement is surfaced as
  an `infra_errors` entry and the verifier-reported candidate is still added
  to the ledger.
- `jsonschema` is not installed in the pinned environment; the schema file is
  JSON-Schema 2020-12 for external tooling and its shape is checked by the
  self-test; the full invariant set is enforced by `validate_ledger`.

## Hygiene / isolation compliance

- Wrote only under
  `runs/round1/pod6_audit/agents/qd-p6-w21/`; `checks/`, `seeds/`, other pods
  and all protected paths untouched (seeds read-only inputs).
- No git commands, no package installs, no Pod 1–5 Round-1 outputs read
  before the root signal.
- All Python runs used
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` with
  `CUDA_VISIBLE_DEVICES=""` and `PYTHONDONTWRITEBYTECODE=1`; no
  `__pycache__`, `.pyc` or binary artifacts are left.
