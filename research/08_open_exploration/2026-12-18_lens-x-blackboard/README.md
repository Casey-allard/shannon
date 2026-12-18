# Lens x blackboard

| Field | Value |
| :--- | :--- |
| Status | active (set it to closed in `research/campaigns.json` when done) |
| Started | 2026-12-18 |
| Question | When the SPC blackboard's five seats read the complex/time/geometry lens and vice versa, which combinations give a new test, obstruction or proof step for the C1 route on (u1, 0.6]? |
| Builds on | Prior campaigns and files found with `scripts/archive_search.py` (give paths) |
| Assumption it breaks | Which family of the diagnostic map (`memory/WORKING_STATE.md` §2) this avoids, and why earlier attempts there failed |

## Plan

## Log

Dated entries, newest last. Record negative results too.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |

Status is one of: proved (Lean), proved (written proof, independently reviewed), computer-assisted (exact arithmetic), numerical, refuted, conjecture. See `CONTRIBUTING.md`.

## Closing summary

What changed in the corridor or in the diagnostic map, and what the next campaign should try.

## Status (2026-12-18): stopped before the seats finished

The round was launched as a workflow (its script is copied to `checks/workflow_script.js`) and stopped minutes later because the session's usage quota was nearly exhausted. Any files under `seats/`, `checks/<seat>/` or `verify/` are partial and unverified. Nothing in this folder is a result.

What the round was meant to test (all still open):
1. **Does the complex plane decide the sign of C1?** Let G_p(t) = pᵀ(I + t·sA)^{⊗n}p / m be the probability generating function of the conflict count a under q, with roots t_j. Then D_o = Var_q(a) − E_q(a) = G″(1) − G′(1)² = −Σ_j (1 − t_j)^{−2}, so C1 = R + Σ_j (1 − t_j)^{−2}, with R as in the blackboard's theory-1. This two-line identity has not been checked here. It contains the blackboard's theory-2 (real roots, Poisson-binomial). A negative term needs a complex pair with |arg(1 − t)| in (π/4, 3π/4). Next: test the identity at the named points and use it as a separator on the blackboard pools.
2. **A window-aware hunt inside (u₁, 0.6]** for below-line strict minimisers with C1 ≤ 0. Seeds: repaired planes L, codes with distance-2 pairs, pinwheels, descents that cross the line, Lagrangian seeds. Also: continue SPC's S57 branch past 0.6225.
3. **C1 at a pin**, computed from the degenerate block (C1 = Φ − D_res), and spectral separators in the Fisher–Rao eigenbasis.
4. **The window dictionary** (chains of rook, face-diagonal and space-diagonal steps), and whether C1 < 0 is "time running diagonally", that is, q(111) sitting on space-diagonal windows.
5. **Does F_∞ keep a corner at 1/φ?** Check n = 4, 5 products and non-product searches. Also: n = 2 across the lens's exact events, and C₉ as a control.

To resume, rerun `checks/workflow_script.js` with the Workflow tool in a fresh session. It writes only inside this folder.

## Follow-up 2026-12-18

Top item 1 was checked in `../2026-12-18_root-identity/`: the identity is true, the outside-wedge criterion is a valid sufficient condition but does not separate the pools, and all C1<=0 points lie inside the wedge. No corridor movement. Items 2-5 remain open.
