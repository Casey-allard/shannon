# p6-w23 — hard-sync audit driver + reallocation-order logic

**Pod 6 (adversarial red-team), worker p6-w23.** No SYNC files are written here; the
lead runs this tool at the hard-sync barrier and owns `SYNC_01.md` / `SYNC_01.json`.

## Files

- `sync_audit.py` — importable module + CLI (2,256 lines, no third-party deps).
  - `audit(pod_dirs, ...)` -> full audit JSON.
  - `reallocation_orders(pods_summary, surviving_partials, ...)` -> deterministic orders.
  - `independent_gate(manifest, out)` -> independent Species 1/2 inequality re-check.
  - `run_selftest(...)` -> the synthetic-fixture selftest.
- `script.py` — runnable deterministic selftest driver (prints `output.json`).
- `output.json` — exact captured stdout of `script.py` (619 lines).
- `submission.json` — worker submission (this directory's contract record).
- `README.md` — this file.

Rerun the selftest from the repository root:

```bash
R=research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error "$R/runs/round1/pod6_redteam/p6-w23/script.py"   # exit 0, JSON on stdout
```

`sync_audit.py` is silent about the filesystem until invoked: with **no** pod directory
arguments it audits nothing, reads no other pod, and emits an empty audit
(`roots: []`, `candidates: 0`, `pods_summary: {}`, `reallocation.orders: []`, exit 0).
It never imports `checks/verify_candidate.py`; the shared verifier is only ever run as a
fresh subprocess.

## How the lead invokes it at sync

After the root announces the barrier:

```bash
R=research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1

# either pass the round-1 directory once (discovers all pod*/ subtrees) ...
python3 -B -W error "$R/runs/round1/pod6_redteam/p6-w23/sync_audit.py" \
    "$R/runs/round1" --json-out /tmp/sync_audit_round1.json > /tmp/sync_audit_stdout.json

# ... or pass individual pod directories explicitly:
python3 -B -W error "$R/runs/round1/pod6_redteam/p6-w23/sync_audit.py" \
    "$R/runs/round1/pod1_transplant" "$R/runs/round1/pod2_vrana" \
    "$R/runs/round1/pod3_globald" "$R/runs/round1/pod4_witness" \
    "$R/runs/round1/pod5_lean" "$R/runs/round1/pod6_redteam" \
    --json-out /tmp/sync_audit_round1.json > /tmp/sync_audit_stdout.json
```

Optional flags: `--partials partials.json` (a JSON list of surviving partials for
`reallocation_orders`; default = one replication slot per surviving candidate),
`--duplicate-policy advisory` (only flag duplicate signatures, never auto-reject),
`--verifier PATH`, `--verifier-timeout N` (default 75 s, i.e. 60 s gate + overhead),
`--evaluator-timeout N` (default 60 s), `--json-out PATH`, `--selftest`.
The audit run itself exits 0 whenever it completes; per-candidate outcomes are in the
JSON, not the exit code.

Output keys for the lead:

- `surviving_candidates` — **only** candidates with verdict `SURVIVOR_CANDIDATE`
  (passing shared gate, independent gate, no shared/independent mismatch, deterministic,
  evidence complete, AST-clean, not duplicate-flagged). Each entry carries
  `candidate_id`, `pod`, `species`, `claim`, `manifest_path`, `evaluator_path`,
  `submission_path`, `readme_path`, and the exact fresh `evaluated_output` (the gate
  graph values / d=4..7 margins). This is the list for `SYNC_01.md` §1.
- `candidate_records` — full per-candidate audit trail and all four verdict classes;
  failures are retained as kill records.
- `pods_summary` — per pod: `candidates_total`, `candidates_passed` (= survivors),
  `candidates_gate_passed`, `verdict_counts`, `submissions_count`,
  `submissions_valid_contract`, `agents_seen`, `worker_dirs_seen`, `expected_workers`,
  `missing_expected_workers` (from `roster.json` / `expected_workers.json` /
  `workers.json`, with zero-padding normalisation `p6-w01` ↔ `p6-w1`, so the live
  `p6-wN` directory names match the roster's `p6-w0N` names), `subteams` (per-subteam
  counts when a `subteams/<name>/...` layout is present, e.g. Pod 1), and pod `flags`.
- `non_candidate_submissions` — prose-only / non-candidate worker submissions (kept as
  kill records; discarded from the candidate pool).
- `reallocation` — deterministic orders from `reallocation_orders`, computed on
  `pods_summary` and (by default) the surviving candidates as partials needing one
  replica each.

## What each candidate record checks

Per candidate (`manifest.json` directory), in order:

1. **Fresh shared gate.** Runs
   `python3 -B -W error <checks/verify_candidate.py> --manifest <manifest> --json-out <tmp>`
   in a subprocess with `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`,
   cwd = `checks/`, timeout 75 s. `gate_passed` requires exit 0 AND gate `passed: true`
   AND no timeout. Records exit code, timeout, `failed_checks`, gate error/version,
   and flags `shared_gate_failed` / `shared_gate_timeout` /
   `shared_gate_exit_code_passed_disagreement` / `shared_gate_candidate_id_mismatch`.
2. **Independent gate re-implementation** (`independent_gate`, no import of the shared
   verifier). Re-derives every Species-2 check (`output.species`, `output.candidate_id`,
   `output.values*`, `gate1.validity.Kbar_2/3/4`, `gate1.submultiplicative.*`,
   `gate2.C5`, `gate3.C7_below_vartheta`, `gate3.Cbar7_above_vartheta`,
   `complement_duality.C7_Cbar7`) and every Species-1 check (`output.metric_name`,
   `output.direction`, `output.values_finite_d4_d5_d6_d7`,
   `species1.beats_local_decay.d5/d6/d7`), with the same tolerances as the spec.
   The failed-check sets are compared on shared coverage:
   `independent_shared_consistent` / `independent_shared_mismatch_checks`; a mismatch
   is flagged and can only reject. Shared failures outside independent coverage
   (metadata/runtime) are listed in `shared_failed_not_independently_covered`.
   Uses the shared gate's `raw_output` when present, else the first direct rerun.
3. **Determinism.** Runs the evaluator itself twice directly with `-B -W error`,
   cwd = evaluator dir, `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, 60 s
   timeout. `determinism` = both runs exit 0, parse as JSON objects, and are
   canonical-JSON equal to each other and to the shared gate's `raw_output` when
   present. Flags: `evaluator_json_nondeterministic`,
   `evaluator_stdout_formatting_nondeterministic` (advisory; JSON still equal),
   `shared_vs_direct_output_mismatch`, `evaluator_rerun_failed`.
4. **Captured evidence.** `captured_output_matches` compares `output.json` in the
   candidate directory to the fresh evaluator JSON. `captured_gate_result_matches`
   compares captured `gate_result.json` to the fresh shared gate on
   `passed`, `candidate_id`, `failed_checks`, and checks its `manifest` path resolves
   to this manifest. `evidence_complete` requires: parseable manifest, existing
   evaluator, matching captured `output.json`, matching captured `gate_result.json`,
   a `submission.json` at the candidate dir or nearest ancestor inside the pod
   (10 required fields, allowed status vocabulary, all `scripts`/`outputs`/`files`
   refs exist), and a `README.md` in that chain. Missing items are in
   `evidence_missing` and `flags`.
5. **AST scan** (`ast_scan`): every `*.py` in the candidate directory plus the
   manifest evaluator. Forbidden imports: `verify_candidate`, `collect_artifacts`,
   `test_verify_candidate`, `checks`, and network modules (`socket`, `urllib`, `http`,
   `requests`, `ftplib`, `smtplib`, `telnetlib`, `xmlrpc`). Suspicious imports
   (`subprocess`, `ctypes`, `importlib`, `runpy`, `pickle`, `marshal`, `pty`),
   dynamic calls (`__import__`, `eval`, `exec`, `compile`, `os.system`,
   `importlib.import_module`), and string constants containing harness/cross-pod
   paths (`pod1_`..`pod5_`, `runs/round1/`, `checks/`, `verify_candidate`, ...) are
   flagged and make `integrity_ok` false. Syntax errors are flagged too.
6. **Duplicate risk** (`duplicate_scan`): built-in compact 28-bucket signature table
   (names mirror `checks/exclusion_buckets.json`; the master map is authoritative),
   with the five auto-rejected family tags: fixed-level Lasserre/Terwilliger SDP
   (buckets 27), l2/Hilbert/PSD (3, 10, 13), field/submodular/fractional Haemers rank
   (2, 8, 16, 23, 28), degree-2 RLT/Shor LP (20, 25), scalar 3-tensor functor (14, 24).
   Keyword hits are scored over `claim` + `definitions` + candidate Python source
   (not the novelty attestation, to avoid penalising honest "breaks assumption X"
   language); declared `novelty.closest_buckets` is recorded separately.
   `duplicate_risk_buckets` lists scored/declared buckets sorted by
   `(-score, bucket)` with `{bucket, name, score, hits, declared_closest_bucket,
   auto_rejected_family}`; `top_duplicate_bucket`, `top_duplicate_score` summarise.
   Standard policy flags a duplicate when an auto-rejected bucket has score >= 6
   (very strong, even if declared) or score >= 3 and is **not** declared in
   `closest_buckets`; `--duplicate-policy advisory` downgrades rejection to flags.
   This is a triage heuristic, explicitly not a proof of duplication — the lead makes
   the final duplicate call from `hits` + the map.
7. **Verdict precedence** (first match wins):
   `REJECTED_GATE` (shared or independent gate fails, or mismatch) →
   `REJECTED_DUPLICATE` (gate passed, duplicate_flagged) →
   `REJECTED_EVIDENCE` (gate passed, but non-deterministic / evidence incomplete /
   AST integrity false) → `SURVIVOR_CANDIDATE` (passes all).

Record fields include the exact required set: `candidate_id`, `pod`,
`gate_passed`, `independent_gate_pass`, `determinism`, `evidence_complete`,
`duplicate_risk_buckets`, `flags`, `verdict`, plus `subteam`, `species`, `claim`,
paths, `independent_shared_consistent`, `integrity_ok`, `duplicate_flagged`,
`shared_gate`, `independent_checks` (all checks with observed values), `ast_scan`,
`evidence_missing`, `evaluator_reruns`, and fresh `evaluated_output`.

## Reallocation orders — generic input contract and rules

`reallocation_orders(pods_summary, surviving_partials, pod1_subteams=None)` is
deterministic (no randomness, no wall clock). `pods_summary` may be the dict from
`audit()["pods_summary"]` (or the full audit dict, auto-unwrapped) or a list of
summary dicts. Each pod summary may carry a `subteams` mapping; then each subteam
`(pod, subteam)` is a separate **unit**, otherwise the pod is one unit. A unit is
**dead** when `candidates_passed == 0`; its idle agents are its sorted `agents_seen`.
Dead units are processed in sorted `(pod, subteam)` order.

`surviving_partials` is a list of dicts; recognised keys: `partial_id` (or
`candidate_id` / `id`), `priority` (higher first, default 0), `replication_needed`
(or `replicas_required`; default 1 iff `needs_replication` is true or `"replication"`
is in `needs`, else 0), `replicas_done` (or `replicas`, default 0), and
`augment_tasks` (list of task-name strings, or `{task, slots}` dicts).
Open replication slots = `max(0, replication_needed - replicas_done)`.

Rules, applied to each idle agent in sorted agent order, globally across dead units:

- **R1 `replicate_surviving_partial`** — fill open replication slots of surviving
  partials, partials ordered by `(-priority, partial_id)` (all slots of one partial
  before the next). Assignment carries `partial_id`, `role: independent_replication`,
  `replica_index = replicas_done + k`.
- **R2 `augment_surviving_partial_task`** — after R1 slots are exhausted, fill
  non-replication augmentation tasks (`augment_tasks`), ordered by
  `(-priority, partial_id, task)`; assignment carries `partial_id`, `task`,
  `task_index`, `role: augment_task`.
- **R3 `fresh_pod1_transplant`** — remaining idle agents go to a fresh Pod-1
  transplant, round-robin over the six canonical subteams
  (`additive_combinatorics`, `algebraic_geometry`, `operator_spaces`,
  `statistical_mechanics`, `quantum_information`, `spectral_graph_limits`;
  override with `pod1_subteams`), continuing the cycle across dead units.
  Assignment carries `pod1_subteam`, `target: pod1_transplant/<subteam>`,
  `role: transplant_worker`.

Return value: `{rules, pod1_subteams, orders, units_with_survivors,
replication_slots, augmentation_slots, rule_totals, unassigned_agents, partials}`.
Each order: `{unit, pod, subteam, candidates_total, survivors, idle_agents,
assignments, rule_counts}`. Agents are never left unassigned (R3 is the sink);
dead units with no agents seen get an empty order with a `note`.

## Selftest — synthetic fixtures in a tempfile

`run_selftest()` builds all fixtures under `tempfile.TemporaryDirectory()`, runs the
real audit against the frozen shared verifier, sanitises the temp path to
`$FIXTURE_ROOT`, removes the directory, and prints deterministic JSON. Nothing outside
the tempfile is written. `all_passed: true`, 8/8 fixture checks, 5/5 verdicts matched:

| Fixture candidate | Tree | Expected | Observed evidence |
|---|---|---|---|
| `SYN-S2-GOOD` | `pod2_vrana/w-good-s2` | `SURVIVOR_CANDIDATE` | gate ✓, independent ✓ consistent, deterministic, evidence complete |
| `SYN-S1-GOOD` | `pod3_globald/w-good-s1` | `SURVIVOR_CANDIDATE` | species-1 d=4..7 margins pass; gate ✓, independent ✓ |
| `SYN-S2-GATEFAIL` | `pod2_vrana/w-gatefail-s2` | `REJECTED_GATE` | C5=2.2, C5_sq=4.84; shared failed `["gate2.C5"]`, independent agrees |
| `SYN-S2-DUPLICATE` | `pod2_vrana/w-dup-s2` | `REJECTED_DUPLICATE` | gate ✓ but bucket 27 score 11 ≥ 6 (Terwilliger/Lasserre text) |
| `SYN-S2-STALE-OUTPUT` | `pod2_vrana/w-stale-s2` | `REJECTED_EVIDENCE` | gate ✓ but `output.json` tampered (C7 3.29→3.30) |

Additional fixture checks (all true): `pod4_witness` is a dead pod with two
valid-looking **prose-only** submissions (`p4-w1`, `p4-w2`: valid contract, no
candidate, agents seen `["p4-w1","p4-w2"]`, 0 candidates), a `roster.json` whose
zero-padded expected workers `p4-w01, p4-w02, p4-w03, p4-w04` match the live
`p4-w1`/`p4-w2` dirs and report `missing_expected_workers == ["p4-w03","p4-w4"]`;
`non_candidate_agents == ["p4-w1","p4-w2"]`; fixture reallocation routes both dead-pod
agents to R1 replication of the two survivors; the standalone reallocation demo
(`pod1_transplant` subteams + dead `pod4_witness`, 2 replication slots, 1 augmentation
slot, 7 idle agents) yields `rule_totals == {"R1": 2, "R2": 1, "R3": 4}` and
`ok: true`; the empty invocation returns an empty audit (no implicit reads).
Two consecutive runs of `script.py` are byte-identical.

## Exact vs numerical / killed / found

- **Exact/deterministic:** all verdicts, check comparisons, counts, signature scores,
  reallocation assignments and slot accounting are exact boolean/integer/string logic;
  no floating-point optimisation, no randomness, no network, no GPU, no third-party
  packages. The only floating-point work is mirroring the shared gate's threshold
  comparisons (same constants and tolerances from `COMMON_BRIEF.md` / the map).
- **Numerical/heuristic:** the duplicate-risk signature table is keyword-based
  triage, not a semantic proof; the reallocation priorities are a deterministic
  default policy, overridable via explicit `surviving_partials` (`priority`,
  `replication_needed`, `augment_tasks`).
- **Found:** shared gate and independent reimplementation agree on every synthetic
  fixture (including the failing `gate2.C5` case); the zero-padding roster
  normalisation is required because live pod6 dirs are `p6-wN` while `roster.json`
  lists `p6-w0N`; prose-only workers are counted in `pods_summary` but never as
  candidates; the audit driver is passive with no CLI roots.
- **Killed:** none mathematically (this is tooling). No SYNC files written here.

## Notes / lead checklist at sync

- Run the tool only after the root's hard-sync signal (it reads whatever pod dirs
  are passed to it, by design).
- Candidate dirs are whatever contains `manifest.json`; worker submissions are
  `submission.json` anywhere under the roots excluding `templates/`, `checks/`,
  `__pycache__`.
- Pod 1 subteams are detected from path component `subteams/<name>/...`; its
  `pods_summary.<pod>.subteams` block gives per-subteam candidates/passed/agents for
  dead-subteam reallocation.
- If a pod has no `roster.json`/`expected_workers.json`/`workers.json`, the summary
  sets `missing_expected_workers: []` and flags `roster_missing` (unknown, not zero).
- Any candidate verdict flagged `duplicate_review_declared_auto_rejected_bucket` or
  `duplicate_advisory_bucket*` deserves a manual map check; `--duplicate-policy
  advisory` records the signals without auto-rejecting.
