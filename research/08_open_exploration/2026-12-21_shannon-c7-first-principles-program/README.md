# Shannon c7 first principles program

| Field | Value |
| :--- | :--- |
| Status | active — first-principles open-ended program |
| Started | 2026-12-21 |
| Question | What new proof mechanism can close the gap between the certified lower bound and Lovasz theta for Theta(C7), starting from the exact proof obligations, surviving open mechanisms, and first-principles constructions? |
| Builds on | `DIAGNOSIS.md`, `PLAN.md`; repo `PLAN.md`, `HANDOFF.md`, `memory/WORKING_STATE.md`; the 2026-12-20/21 campaigns and their SYNC audits |
| Assumption it breaks | The prior campaigns tested closed mechanisms; this program starts from the exact proof obligations and devotes separate teams to new monotone/multiplicative spectral points, non-product tensor subrank, equality constructions, entropy/optimization and nonconic algebraic invariants |

## Plan

Read `DIAGNOSIS.md` first. A solution must be a genuine all-n theorem:
either a new multiplicative upper bound below `ϑ(C7)=3.3176672073940954`,
or an asymptotic lower-bound construction reaching it, or an equivalent
collapse theorem. Finite-level numerical improvements are laboratory data, not
the goal.

The first tranche is six small pods (Pod S, T, L, E, A, V) described in
`PLAN.md`. Phase 0 is definition-first: every candidate must state its domain,
normalization, monotonicity, multiplicativity, evaluation target, and missing
lemma. Only then is a large computation allowed.

## Log

Dated entries, newest last. Record negative results too.

- **2026-12-21 12:34 EST** — Program created. `DIAGNOSIS.md` and `PLAN.md`
  written from the full prior record; six-pod first tranche chartered.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |

Status is one of: proved (Lean), proved (written proof, independently reviewed), computer-assisted (exact arithmetic), numerical, refuted, conjecture. See `CONTRIBUTING.md`.

## Closing summary

What changed in the corridor or in the diagnostic map, and what the next campaign should try.
