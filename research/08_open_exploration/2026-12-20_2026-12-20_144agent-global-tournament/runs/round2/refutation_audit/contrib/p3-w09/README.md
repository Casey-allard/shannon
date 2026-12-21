# p3-w09 — refutation audit: P2-W22-MS-QUAD-47 fails gate v7

**Agent:** p3-w09 (Pod 3, `pod3_globald`)  
**Workstream:** `refutation_audit` (Round 2, root gate v7)  
**Candidate under test:** `P2-W22-MS-QUAD-47` (frozen Round-1, Pod 2)  
**Status:** `refuted` (gate v7 rejection; `is_candidate: false`)  
**Directory:** `runs/round2/refutation_audit/contrib/p3-w09/`

## Result in one paragraph

Gate v7 (`2026-12-20-v7`) rejects `P2-W22-MS-QUAD-47` on the newly added Vrana
co-homomorphism monotonicity check `gate0.monotonicity.P6_le_Kbar_3`. The fresh
evaluator gives `phi(P6) = 3.295081967213115` and `phi(Kbar_3) = 3.0`, so
`P6 - Kbar_3 = 0.2950819672131151` (exact rational identification
`201/61 - 3 = 18/61 = 0.29508196721311475`), far above the gate tolerance `1e-12`.
Verifier output: `passed = false`, process exit code **2**, **42 checks = 41 PASS + 1 FAIL**,
`failed_checks = ["gate0.monotonicity.P6_le_Kbar_3"]`. The stored v6 gate result
passed all 38 of its checks and simply lacked the four new v7 co-homomorphism checks.

## What was reproduced

- `manifest.json` and `evaluate.py` in this directory are **byte-identical copies**
  of the frozen Round-1 candidate
  `runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/`; Round 1 was never modified.
- SHA-256:
  - `manifest.json`: `6a0af067c5aa6903d2028f97d8d9eee9908b9ecc30d5bc6f0f818a9d9107c5d4`
  - `evaluate.py`: `85da25aa970210fbe510a904fe7bb71dc92010f0ac459a6cacd08b35606144e8`
  - `stored_v6_gate_result.json` (copy of Round-1 `gate_result.json`):
    `7b4e53592b46ba32dc59584e6662bf893d65ea34c63ba73a45f36c1c488fe844`
- Fresh evaluator run (exit 0, empty stderr; exact stdout in
  `fresh_evaluator_output.json`, identical values to the stored v6 `raw_output`):
  `Kbar_2=2.0, Kbar_3=3.0, Kbar_4=4.0, P3=2.0, C4=2.0, P6=3.295081967213115,
  C9=4.2950819672131155, Pet=4.000000000000001, C5=2.333333333333334,
  C7=3.295081967213115, Cbar7=2.295081967213115, C5_sq=5.090909090909093,
  C7_sq=10.703427719821162, C7_x_Cbar7=7.385991058122205`.
- Gate v7 run: `checks/verify_candidate.py --manifest <here>/manifest.json
  --json-out <here>/v7_gate_result.json`, verifier runtime 2.786096 s, evaluator
  exit 0 / stderr empty.

## Exact failed check

| field | value |
|---|---|
| id | `gate0.monotonicity.P6_le_Kbar_3` |
| co-homomorphism | `P6 <= Kbar_3` (verified small-graph co-homomorphism added in v7) |
| observed | `{"P6": 3.295081967213115, "Kbar_3": 3.0}` |
| required | `P6 <= Kbar_3 (verified co-homomorphism)` |
| gate test | `P6 <= Kbar_3 + 1e-12` |
| excess `P6 - Kbar_3` | `0.2950819672131151` |
| excess over tolerance | `0.2950819672121151` |
| exact rational | `P6 = 201/61`, `Kbar_3 = 3`, excess `18/61 ≈ 0.29508196721311475` |

This is a genuine Vrana monotonicity violation: `P6` is a co-homomorphic image of
`Kbar_3` in the minimal poset, so any spectral point must satisfy
`phi(P6) <= phi(Kbar_3) = 3`; the candidate yields `201/61 > 3`.

## v6 → v7 comparison

| | stored v6 `gate_result.json` | fresh v7 `v7_gate_result.json` |
|---|---|---|
| gate version | `2026-12-20-v6` | `2026-12-20-v7` |
| passed | `true` | `false` |
| failed checks | `[]` | `["gate0.monotonicity.P6_le_Kbar_3"]` |
| total / pass / fail | 38 / 38 / 0 | 42 / 41 / 1 |
| evaluator values | stored `raw_output` | identical fresh values |

Checks added in v7 (all four absent in v6; no v6 check removed; the 38 common
checks have identical pass/fail status):

- `gate0.monotonicity.P3_le_Kbar_2` — PASS
- `gate0.monotonicity.C4_le_Kbar_2` — PASS
- `gate0.monotonicity.P6_le_Kbar_3` — **FAIL** (the only new failure)
- `gate0.monotonicity.P6_le_C7` — PASS (`P6 = C7 = 3.295081967213115`)

## Full gate-v7 pass/fail list (42 checks)

PASS `metadata.candidate_id`  
PASS `metadata.claim`  
PASS `metadata.definitions`  
PASS `metadata.source`  
PASS `metadata.closest_buckets`  
PASS `metadata.why_not_closed`  
PASS `metadata.prior_art_queries`  
PASS `metadata.species`  
PASS `metadata.script_path_contained`  
PASS `metadata.script`  
PASS `runtime.exited_zero`  
PASS `runtime.within_60_seconds`  
PASS `output.json`  
PASS `output.species`  
PASS `output.candidate_id`  
PASS `output.values_present`  
PASS `output.values_finite`  
PASS `gate0.known_lower_bound.C5_sq`  
PASS `gate0.known_lower_bound.C7`  
PASS `gate0.known_lower_bound.C7_sq`  
PASS `gate0.known_lower_bound.C7_x_Cbar7`  
PASS `gate0.known_lower_bound.P3`  
PASS `gate0.known_lower_bound.C4`  
PASS `gate0.known_lower_bound.P6`  
PASS `gate0.known_lower_bound.C9`  
PASS `gate0.known_lower_bound.Pet`  
PASS `gate0.monotonicity.Cbar7_le_C5`  
PASS `gate0.monotonicity.C5_le_C7`  
PASS `gate0.monotonicity.P3_le_Kbar_2`  
PASS `gate0.monotonicity.C4_le_Kbar_2`  
**FAIL `gate0.monotonicity.P6_le_Kbar_3`**  
PASS `gate0.monotonicity.P6_le_C7`  
PASS `gate1.validity.Kbar_2`  
PASS `gate1.validity.Kbar_3`  
PASS `gate1.validity.Kbar_4`  
PASS `gate1.submultiplicative.C5_sq`  
PASS `gate1.submultiplicative.C7_sq`  
PASS `gate1.submultiplicative.C7_x_Cbar7`  
PASS `gate2.C5`  
PASS `gate3.C7_below_vartheta`  
PASS `gate3.Cbar7_above_vartheta`  
PASS `complement_duality.C7_Cbar7`

Machine-readable versions (including every `observed`/`required` object) are in
`output.json` and `v7_gate_result.json`.

## What is proved vs. numerical

- **Exact refutation under gate v7:** the failing comparison is the exact claimed
  rationals `201/61 > 3` (fresh float values agree to `4.44e-16`), so this is a
  refutation of the candidate under the updated gate, not a numerical near-miss.
- The evaluator itself uses deterministic multi-start projected gradient descent
  for `q_{4/7}`; that numerical provenance is unchanged from Round 1. The audit
  reproduces its values and the gate's verdict; it claims no new Theta(C7) bound
  and moves no corridor bound.
- **Killed:** `P2-W22-MS-QUAD-47` as a gate-v7-eligible candidate (co-homomorphism
  monotonicity failure `P6 <= Kbar_3`). No other check failed.

## Files and re-run

- `script.py` — full reproduction: hash check of copies, fresh evaluator, gate v7,
  v6 comparison; writes `fresh_evaluator_output.json`, `v7_gate_result.json`,
  `output.json`.
- `manifest.json`, `evaluate.py` — byte-identical copies of the frozen Round-1 candidate.
- `stored_v6_gate_result.json` — copy of the stored Round-1 v6 gate result for comparison.
- `output.json` — complete machine-readable audit/analysis (script stdout).
- `fresh_evaluator_output.json` — exact fresh evaluator stdout.
- `v7_gate_result.json` — raw gate-v7 verifier output.
- `submission.json` — contract record.

```
cd runs/round2/refutation_audit/contrib/p3-w09
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

## Smallest falsifier

Re-run `script.py`; the refutation is falsified if the fresh evaluator yields
`P6 <= Kbar_3 + 1e-12` (e.g. `P6 <= 3`), if the v7 verifier reports `passed=true`
or fails any check other than `gate0.monotonicity.P6_le_Kbar_3`, or if the local
`manifest.json`/`evaluate.py` hashes differ from the frozen Round-1 files.
