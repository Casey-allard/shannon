# p3-w23 — Pod-3 artifact/schema validator

**Status:** `computer-assisted (exact arithmetic)` — schema/finite numerical validation only. This worker makes **no** $\Theta(C_7)$ bound, no candidate, and no mathematical claim.

**Location and root resolution (final validation pass, 2026-12-20):** all writes are in
`runs/round1/pod3_globald/workers_lead/p3-w23/`. The **OFFICIAL primary roots** are
`workers_lead/p3-w01..p3-w23` and `candidates_lead/`; these populate the required top-level report
keys. The old `workers/` and `candidates/` directories are quarantined backup / pre-redirect
leftovers: reported only as information under `supplementary.quarantined_legacy` and **never**
counted as errors in `issues`, `workers_complete`, `missing_items` or `candidates`.

## Files

| File | Role |
| :--- | :--- |
| `script.py` | Self-contained validator (v1.1). Read-only over the pod; prints one JSON object to stdout; optional `--json-out`, `--pod-root`. No imports from pod `lib/`, no evaluator execution, no `__pycache__`. |
| `output.json` | Exact JSON output of the fresh official run at `2026-12-20T23:44:13Z` (18:44 EST). |
| `submission.json` | This worker's evidence-contract record. |
| `README.md` | This note. |

Run/capture (recommended form reads the prior valid `output.json`, then overwrites it atomically at
the end of the run):

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/workers_lead/p3-w23
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --json-out output.json
```

Classic redirection (`... script.py > output.json`) is also safe: the shell truncates the
validator's own `output.json` to zero bytes before the process reads it, and that one case is
classified as the warning `validator_self_output_pending` (never an error) rather than
`output_parse_error`, because the complete valid report replaces the file when the run ends.

## What `script.py` validates

Primary contract — **official roots only** — top-level keys `headcount_expected`,
`workers_complete`, `issues`, `candidates`:

- **(a) Worker artifacts** — each `workers_lead/p3-w01..p3-w23` must contain `submission.json`, at
  least one direct `.py` script, `output.json` (valid JSON), and a non-empty `README.md`. Absent
  dirs/files and unparseable JSON are reported in `issues`, never raised.
- **(b) `submission.json`** — parses as an object; `agent` equals the directory name; `pod` is
  `"pod3_globald"`; non-empty `claim`; `status` in the campaign vocabulary
  (`proved (Lean)`, `proved (written proof)`, `proved (written proof, independently reviewed)`,
  `computer-assisted (exact arithmetic)`, `numerical`, `refuted`, `conjecture`, `killed`);
  `scripts`/`outputs`/`files` are non-empty lists of non-empty strings;
  `closed_bucket_check.closest_buckets` is a non-empty list of ints in 1..28 and
  `closed_bucket_check.why_not_closed` has ≥ 40 stripped characters. Template-advisory gaps
  (`subteam`, `is_candidate`, `falsifier`, missing referenced files) are warnings only and never
  reduce `workers_complete`.
- **(c) Candidates** — every directory under `candidates_lead/` must contain `manifest.json`,
  `evaluate.py`, `output.json`, `gate_result.json`. Manifest metadata mirrors
  `checks/verify_candidate.py`: `candidate_id` non-empty; `species` normalises to `species1`;
  `claim` ≥ 20; `definitions` ≥ 20; `metric_name` ≥ 5; `direction` is `higher_is_better`;
  `script` resolves to an existing file inside the pod; `source.pod`/`source.agent` non-empty;
  `novelty.closest_buckets` non-empty ints 1..28; `novelty.why_not_any_closed_bucket` ≥ 40;
  `novelty.prior_art_queries` non-empty list of non-empty strings.
  `output.json` must be an object with `species` → `species1`, `metric_name` ≥ 5, `direction`
  `higher_is_better`, and **finite non-boolean numeric** `values` under the exact keys
  `d4,d5,d6,d7`; optional `candidate_id` must equal the manifest id. `gate_result.json` must be an
  object with a strict JSON-boolean `passed`. The validator independently recomputes
  `d5,d6,d7 > (3/7)^d` from captured `output.json` and reports `expected_pass`
  (`d4..d7` all finite and `d5,d6,d7` strictly beat their baselines). It also cross-checks the
  gate's own `species1.beats_local_decay.d5..d7` check flags and `raw_output.values` against
  `output.json`.
- **(d) Output** — `headcount_expected: 24` (23 direct workers + pod lead); `workers_complete` counts
  the 23 official `workers_lead/p3-wNN` dirs with zero errors; `issues` is a machine-readable list
  of error objects `{severity, code, path, detail}`; `candidates` maps each candidate id to exactly
  `{gate_passed, values, expected_pass}`. Extras: `summary`, `warnings`, `missing_items`,
  `worker_details`, `supplementary`.

### Mismatch policy

`gate_result.passed` vs. recomputed `expected_pass` is an **error** (`gate_mismatch`) unless
`passed=false` while `expected_pass=true` and the gate's `failed_checks` contain only non-inequality
checks (metadata/runtime/output), in which case it is the warning `gate_mismatch_explained`. Any
disagreement between a stored `species1.beats_local_decay.d*` check flag and the recomputation, or
between `raw_output.values` and `output.json`, is an error. Warnings (template-advisory fields,
non-canonical direction aliases, cross-directory referenced paths) never change `workers_complete`.

### Deliberate strictness vs. `checks/verify_candidate.py`

- Exact `d4,d5,d6,d7` keys are required (the shared verifier also accepts aliases such as `d=4`); an
  alias-only output is an error per the Pod-3 assignment.
- `direction` must canonicalise to `higher_is_better`; verifier-accepted aliases (`higher`,
  `higher_is_better_nonnegative`) produce a warning.
- `evaluate.py` must exist even if `manifest.script` points at another existing file (warning only
  for the non-standard script name).

### Out of scope

The validator does not execute evaluators, does not rerun the frozen gate, does not judge whether a
margin is tautological or global-in-$d$, and does not audit mathematics — that is Pod 6. It checks
artifact/schema conformance and the finite numerical gate inequalities only. No mathematical claim
was killed here; there is no candidate in this submission.

## Fresh official snapshot (2026-12-20T23:44:13Z, 18:44 EST)

Official roots `workers_lead/` + `candidates_lead/`:

- `headcount_expected = 24`; **`workers_complete = 23` of 23**; all 23 worker dirs present and
  schema-clean, including `p3-w20` (it finished its `submission.json` and `README.md` between the
  23:42 and 23:44 runs) and `p3-w23` itself.
- **Real errors: 0**; `missing_items = 0`. `warnings = 27`, none of which reduce completeness:
  - `submission_referenced_file_missing` × 20 and `submission_referenced_path_nonlocal` × 6 —
    `p3-w07` (5), `p3-w10` (12), `p3-w15` (6, `../candidates_lead/...` paths) and `p3-w21` (3)
    list candidate/cross-directory paths in `scripts`/`outputs`/`files` relative to the pod root
    rather than the worker dir; advisory only.
  - `unexpected_worker_entry` × 1 — `workers_lead/pod3-lead` is the pod-lead aggregate, not a
    worker (informational).
- **Candidates: 17 of 17 schema-clean**, `candidates_gate_expected_mismatch = []` (no stored
  check-flag or `raw_output` inconsistencies either):
  - `gate_passed = true`, recomputed `expected_pass = true` (**13**): `P3-B0-LEAK`,
    `P3-BOHR-LINF`, `P3-BOHR-RANK`, `P3-COLLISION`, `P3-FOURIER-L1L2`, `P3-HEAVY-MASS`, `P3-IPR`,
    `P3-L4-ENERGY`, `P3-PHASE-KILL` (now complete), `P3-SIXTH-MOMENT`, `P3-SIZE-ENTROPY`,
    `P3-SLAB3`, `P3-SPEC-ENTROPY`.
  - `gate_passed = false`, recomputed `expected_pass = false` (**4**): `P3-B1-SURPLUS`,
    `P3-CLIQUE-BALANCE`, `P3-LOCAL-DECAY-KILL`, `P3-PAIRMI-KILL`.
  - Note: a passing gate means "candidate for adversarial verification", not proof; this validator
    audits schema and the numerical inequalities only.
- Quarantined legacy `workers/` + `candidates/` (informational only, **not** in the counts above):
  `workers/` has 10 dirs present, 0 complete, 37 informational issues; `candidates/` has 5 dirs,
  20 informational issues. Stray pod-root dirs `p3_w01..p3_w16` (underscore) are also informational.

The lead may re-run the same command at freeze time: the script re-reads the live tree and is
deterministic apart from `generated_at_utc`.

## Self-test evidence

A synthetic pod under this directory (since deleted) exercised: 23 valid workers → `workers_complete=23`;
candidate `C-PASS` (passed/expected true), `C-FAIL` (`d5=0.001` → both false), `C-MISMATCH`
(stored inequality check contradicting the value → `gate_result.inequality_mismatch`),
`C-EXPLAINED` (`passed=false` only on `metadata.claim` → `gate_mismatch_explained` warning),
`C-BROKEN` (missing files, malformed output → errors, no crash). An absent `--pod-root` also produced a
well-formed report (exit 0, 23 `worker_dir_missing` errors) with no traceback. Run under
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`; exit 0, empty stderr.

## Prior art / closed buckets

This is validation infrastructure, not a mathematical mechanism, so no archive mechanism search
applies; the authoritative references consulted are `checks/verify_candidate.py`,
`checks/README.md`, `templates/SUBMISSION_TEMPLATE.json`, `templates/candidate_species1_manifest.json`
and `COMMON_BRIEF.md`. The closest bucket id (27) is recorded in `submission.json` only to satisfy the
schema; no bound or closed-bucket assumption is re-proposed.
