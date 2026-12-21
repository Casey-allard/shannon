# p3-w14 — P3-LOCAL-DECAY-KILL (negative-control kill record)

**Status:** `killed` · **Species:** 1 · **Class:** finite/numerical negative control, not a
candidate for the pool, not a proof, and not a Θ(C₇) bound.

## What this is

This worker was assigned to build an explicit **negative-control kill record** for the
closed Bucket-27 O(1)-vertex conditioning scale. The evaluator re-proposes

$$m_d := (3/7)^d = 3^d/7^d, \qquad d \in \{4,5,6,7\},$$

as a Species-1 "certified margin" with `metric_name = local_vertex_conditioning_decay`.
It is deliberately **not novel**: it is the exact relative-loss scale of conditioning on
`k-1 = O(1)` vertices in `C_7^{\boxtimes d}`. Each conditioned vertex deletes at most the
`3^d`-point neighborhood (up to boundary overlap), so `k-1` vertices delete at most
`(k-1)3^d` of the `7^d` vertices, i.e. relative loss `O((3/7)^d)`, and the fixed-level
sequence converges back to `vartheta(C_7)` asymptotically. The frozen gate requires a
**strict** beat `m_d > (3/7)^d` at `d=5,6,7`, so exact equality must be killed.

This is the intended kill, not a failed attempt to find a new mechanism. No closed
assumption is broken and no new global-in-d construction is claimed.

## Values (exact and double)

The exact rational margins are `3^d/7^d`. The evaluator reports the IEEE-754 double
`(3.0/7.0)**d`, the identical expression used by `checks/verify_candidate.py` for its
baseline, so the gate sees exact equality and `excess == 0.0`.

| d | exact fraction | reported value = gate baseline | excess (float) | excess (exact) | required strict beat at d=5,6,7 |
|---|---|---|---|---|---|
| 4 | `81/2401` | `0.033735943356934604` | `0.0` | `0` | advisory only (equals baseline) |
| 5 | `243/16807` | `0.014458261438686257` | `0.0` | `0` | **FAIL** (`equality, not >`) |
| 6 | `729/117649` | `0.0061963977594369675` | `0.0` | `0` | **FAIL** (`equality, not >`) |
| 7 | `2187/823543` | `0.0026555990397587` | `0.0` | `0` | **FAIL** (`equality, not >`) |

Rounding note: the nearest double to the exact rational `3^d/7^d` is 1 ulp *above* the
gate's evaluated baseline `(3.0/7.0)**d` (e.g. `6.94e-18` at `d=4`). That is a
floating-point artifact, not a strict mathematical beat; the exact excess is identically
zero. The evaluator therefore uses the gate's own baseline expression rather than
`float(Fraction(3,7)**d)`. `script.py` records both quantities in every row.

## Gate outcome (frozen verifier)

Command (run from `runs/round1/pod3_globald/`):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error lib/gate_harness.py candidates_lead/P3-LOCAL-DECAY-KILL
```

Result captured in
`candidates_lead/P3-LOCAL-DECAY-KILL/gate_result.json` and
`gate_harness_result.json`:

- `passed: false` (gate exit code `2`, evaluator exit code `0`, runtime `0.13 s`)
- `failed_checks` (exactly three):
  - `species1.beats_local_decay.d5` — observed `margin=0.014458261438686257`,
    `baseline_(3/7)^d=0.014458261438686257`, `excess=0.0`; required `> (3/7)^5`
  - `species1.beats_local_decay.d6` — observed `margin=0.0061963977594369675`,
    `baseline_(3/7)^d=0.0061963977594369675`, `excess=0.0`; required `> (3/7)^6`
  - `species1.beats_local_decay.d7` — observed `margin=0.0026555990397587`,
    `baseline_(3/7)^d=0.0026555990397587`, `excess=0.0`; required `> (3/7)^7`
- All 18 non-beat checks pass: all 7 metadata checks, species/script/runtime/output
  checks, `output.values_finite_d4_d5_d6_d7`, and the advisory `d4` entry
  (`advisory.d4_above_local_decay` is recorded `passed: true` by the verifier precisely
  because the d=4 value is `<=` the baseline, i.e. it is **not** a beat).
- Total checks: 21; passed: 18; failed: 3.

The gate result is a formal finite-level failure only. The `d=4` row is advisory and
equals the baseline; the strict kill requirement is met at `d=5,6,7`.

## Bucket duplication

- **Primary duplicate: Bucket 27 — Fixed-Level Terwilliger / Lasserre-k Hierarchy**
  (`exp129`–`exp130`). Master map line 46 states: conditioning on `k-1 = O(1)` vertices
  deletes at most `(k-1)3^d` of `7^d` vertices, so the relative loss is `O((3/7)^d)` and
  for every fixed level `k`, `vartheta_k(C_7^{\boxtimes d})/\vartheta(C_7)^d >=
  1 - O(k(3/7)^d) -> 1`, locking the fixed-level limit at `vartheta(C_7)`.
- **Adjacent closed walls:** Bucket 25 (complete degree-2 RLT-2 + Shor/PSD + edge-zero,
  saturating at `1.000000` for `d >= 4`) and Bucket 20 (`l_infinity` / degree-2 / Shor
  optimal-face Booleanity, which fails by `d=3`). These are listed only as nearest
  closed neighbours; the candidate is an exact duplicate of Bucket 27 and is killed.

Honest novelty statement: **not novel, breaks no closed assumption, intentionally killed
as a duplicate of Bucket 27 / the O(1)-vertex conditioning obstruction.**

## Prior-art search record

`prior_art_search.py` ran seven read-only FTS5 queries against
`memory/ARCHIVE_INDEX.sqlite` in `mode=ro&immutable=1`; the full hit record is
`prior_art_search.json` (queries also listed in `manifest.json`). In this iCloud
checkout `scripts/archive_search.py` hard-codes `REPO_ROOT=/home/callard/shannon` and
tried to create a lock directory outside the workspace, so equivalent FTS5 queries were
run directly against the existing index read-only; no index writes were made. Hits
under `runs/round1/pod*` were filtered out to respect pod isolation.

Key recorded prior-art locations:

- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` L46
  (Bucket 27, exact `(3/7)^d` conditioning bound).
- `research/02_discovery_stages/stage23/cycle2/wedge_d_c2.md` L154–160
  (`Las_{1.5}` = 1-vertex conditioning exhausted asymptotically with `O((3/7)^d)` loss;
  escaping requires non-localized global coupling).
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/spectrum/gen8_proposal.md`
  L188–198 (on `C_7^{\boxtimes n}`, `(d+1)/N = (3/7)^n`; fixed-`k` Lasserre localization
  cannot give extensive decay).
- Additional stage-26 note: `research/05_exact_theta_stages/stage26_theta_c7/integration/RESEARCH_DECISION.md`
  L27–28 ("Even subexponential levels of local conditioning ... allow the fractional rate").

## Files and paths (redirected lead locations)

The initial brief referenced `workers/p3-w14/` and `candidates/P3-LOCAL-DECAY-KILL/`;
the pod lead's roster update redirected all writes to `workers_lead/p3-w14/` and
`candidates_lead/P3-LOCAL-DECAY-KILL/`. No files were written to the old directories.

Worker directory (`runs/round1/pod3_globald/workers_lead/p3-w14/`):

- `script.py` — stdlib-only exact/float computation, prints `output.json`.
- `output.json` — captured output with rows, exact fractions, `excess_values` all `0.0`,
  `exact_excess_by_dim` all `"0"`, and predicted failed checks.
- `prior_art_search.py` / `prior_art_search.json` / `prior_art_search_run.json` —
  read-only prior-art query script, full hit record, and run summary.
- `gate_harness_result.json` — captured Pod-3 gate harness output.
- `submission.json` — evidence-contract record (`is_candidate: true`,
  `gate_passed: false`, `status: "killed"`).
- `README.md` — this file.

Candidate directory (`runs/round1/pod3_globald/candidates_lead/P3-LOCAL-DECAY-KILL/`):

- `manifest.json` — Species 1 manifest, `candidate_id: "P3-LOCAL-DECAY-KILL"`,
  `metric_name: "local_vertex_conditioning_decay"`, `direction: "higher_is_better"`.
- `evaluate.py` — standalone Species-1 evaluator emitting `(3/7)^d`.
- `output.json` — captured evaluator stdout.
- `gate_result.json` — frozen verifier result (`passed: false`).
- `submission.json` and `README.md` — candidate-level copies of the kill record.

## Exact falsifier

The kill record is falsified iff running the frozen gate on
`candidates_lead/P3-LOCAL-DECAY-KILL/manifest.json` yields `passed: true` or any of
`species1.beats_local_decay.d5`, `.d6`, `.d7` passes (equivalently, any reported margin
is strictly greater than `(3.0/7.0)**d` / the exact rational excess is nonzero). Expected
and observed: `passed: false`, exactly those three checks fail, each with `excess: 0.0`.
