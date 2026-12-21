# P3-LOCAL-DECAY-KILL — negative-control kill record (Species 1)

**Status:** `killed` · **Class:** finite/numerical negative control, duplicate of closed
Bucket 27, not a proof and not a Θ(C₇) bound. **Intended gate result: fail.**

## Claim

This candidate is a deliberate negative control, not a new mechanism. It re-proposes the
closed Bucket-27 O(1)-vertex conditioning scale

$$m_d := (3/7)^d = 3^d/7^d, \qquad d \in \{4,5,6,7\},$$

as the Species-1 margin `local_vertex_conditioning_decay`. Conditioning on `k-1 = O(1)`
vertices of `C_7^{\boxtimes d}` deletes at most `(k-1)3^d` of the `7^d` vertices, so the
relative loss is `O((3/7)^d)`. The frozen gate requires a **strict** beat
`m_d > (3/7)^d` at `d=5,6,7`; exact equality has excess `0.0` and must fail.

## Values

Evaluator values are the IEEE-754 double `(3.0/7.0)**d`, matching the frozen gate's
baseline expression exactly. Exact rationals are `3^d/7^d`.

| d | exact fraction | value in `output.json` / gate baseline | excess (float) | excess (exact) | gate outcome at d=5,6,7 |
|---|---|---|---|---|---|
| 4 | `81/2401` | `0.033735943356934604` | `0.0` | `0` | advisory only (equals baseline) |
| 5 | `243/16807` | `0.014458261438686257` | `0.0` | `0` | **FAIL** `species1.beats_local_decay.d5` |
| 6 | `729/117649` | `0.0061963977594369675` | `0.0` | `0` | **FAIL** `species1.beats_local_decay.d6` |
| 7 | `2187/823543` | `0.0026555990397587` | `0.0` | `0` | **FAIL** `species1.beats_local_decay.d7` |

Rounding detail: the nearest double to the exact rational `3^d/7^d` is 1 ulp above the
gate's evaluated `(3.0/7.0)**d` baseline; this is a floating-point artifact, not a strict
mathematical beat. The exact excess is zero at every `d`. The standalone evaluator
therefore reports the gate's own baseline expression so that the strict comparison fails
with `excess = 0.0` at `d=5,6,7` (and equals the baseline at `d=4`).

## Gate result

`gate_harness.py candidates_lead/P3-LOCAL-DECAY-KILL` produced:

- evaluator exit code `0`, runtime `0.13 s`, no stderr;
- `gate_result.json`: **`passed: false`**, gate exit code `2`;
- `failed_checks` (exactly the intended three):
  - `species1.beats_local_decay.d5` — margin `0.014458261438686257`, baseline
    `0.014458261438686257`, excess `0.0`, required `> (3/7)^5`;
  - `species1.beats_local_decay.d6` — margin `0.0061963977594369675`, baseline
    `0.0061963977594369675`, excess `0.0`, required `> (3/7)^6`;
  - `species1.beats_local_decay.d7` — margin `0.0026555990397587`, baseline
    `0.0026555990397587`, excess `0.0`, required `> (3/7)^7`;
- 18 of 21 checks pass (metadata, runtime, output, finite-values, and the advisory d=4
  entry, which the verifier marks passed because the value is `<=` baseline, not above).

## Bucket duplication / novelty

- **Exact duplicate of Bucket 27** (Fixed-Level Terwilliger / Lasserre-k Hierarchy,
  `exp129`–`exp130`): conditioning on `k-1 = O(1)` vertices deletes at most
  `(k-1)3^d` of `7^d` vertices, giving relative loss `O((3/7)^d)` and fixed-level limit
  `vartheta(C_7)`. Master obstruction map line 46.
- Nearest adjacent closed walls: Bucket 25 (complete degree-2 RLT-2 + Shor/PSD +
  edge-zero) and Bucket 20 (`l_infinity` / degree-2 / Shor optimal-face Booleanity).
- `why_not_any_closed_bucket` in `manifest.json` states honestly that this is **NOT
  novel**, breaks no closed assumption, and is killed as a duplicate of Bucket 27 / the
  O(1)-vertex conditioning obstruction. It is retained only as a kill record.

## Prior-art record

`prior_art_queries` in `manifest.json` lists the seven FTS5 queries run read-only
against `memory/ARCHIVE_INDEX.sqlite`; full hits are recorded in
`../.../workers_lead/p3-w14/prior_art_search.json`. The authoritative prior-art anchors
are the master map line 46, `research/02_discovery_stages/stage23/cycle2/wedge_d_c2.md`
L154–160 (1-vertex conditioning `Las_{1.5}` exhausted asymptotically, `O((3/7)^d)`), and
`research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/spectrum/gen8_proposal.md`
L188–198 (`(d+1)/N = (3/7)^n`; fixed-`k` localization cannot give extensive decay).

## Files

- `manifest.json` — Species-1 manifest (`source: {pod: pod3_globald, agent: p3-w14}`).
- `evaluate.py` — standalone evaluator, stdlib only, prints the required Species-1 JSON.
- `output.json` — captured evaluator stdout.
- `gate_result.json` — frozen verifier output (`passed: false`).
- `submission.json`, `README.md` — kill-record metadata and this explanation.

Worker-side exact computations, prior-art record, and gate-harness capture live in
`runs/round1/pod3_globald/workers_lead/p3-w14/` (per the pod lead's roster redirect).

## Falsifier

Running the frozen gate on this candidate must yield `passed: false` with
`failed_checks == ["species1.beats_local_decay.d5", "species1.beats_local_decay.d6",
"species1.beats_local_decay.d7"]` and `excess == 0.0` for each. Any passing beat check
(or nonzero exact excess) would falsify this kill record.
