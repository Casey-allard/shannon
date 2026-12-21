# c7-l-w3 — Phase 6: resumed m22 orbit enumeration — PARTIAL, timeout (retracted "completed")

Worker `c7-l-w3` (Pod L, task-79), Phase 6. Target: resume exhaustive
`Aut(Q)`-orbit enumeration of size-22 row-fibre integer solutions `m`
(entries0..2, sum22, maximal-clique constraints `Σ_{x∈C}m_x<=4`), seeded with
the 75 known distinct orbits (phase5 w3 67 + w1 8 extras), test lifts
`H_m -> complement(Q)`, and continue until MILP status infeasible (would give
`alpha(Q^2)<=21`) or a SAT lift (22-set).

## Correction (Pod V audit; retraction)

`outputs/m22_resume_final.json` previously had `completed: true`; this was
**WRONG** — the script classified `completed = (status!=0 or x is None)`, and
the final MILP ended with **HiGHS status 1: Time limit reached
(primal_status None)**. This is a timeout, **not** an infeasibility proof.
The file has been corrected to `completed:false` with
`last_status={status:1, message:"Time limit reached ... primal_status None"}`.
`outputs/test_remaining_log.txt` also shows a **new valid orbit** found after
the 76 known orbits (random-objective MILP hit time limit with an incumbent
solution), so the enumeration is **not exhaustive**.

## Exact honest status

* **Rigorous finite interval unchanged: `21 <= alpha(Q^2) <= 22`**. No proof
  of `alpha(Q^2)<=21`; no 22-set; no `M22_FOUND`.
* Seeded and lift-tested **75 known distinct orbits** (all UNSAT), plus ONE
  new orbit found by the resumed zero-objective MILP (`orbit 76`, all lifts
  UNSAT) = **76 orbits** enumerated/lift-tested in this run; then the MILP
  hit a 120 s time limit with no primal (`primal_status None`).
* A separate diagnostic (`scripts/test_remaining.py`) with random objectives
  found **another feasible new size-22 m solution** (`outputs/test_remaining_log.txt`:
  `m=[1,0,0,0,0,0,1,0,1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0,1,0,1,1,1,1,1,0,0,0,0,1,0,0,0,0,1,1,0,1,1,0,1,0,0]`)
  after 30 s; it is a new orbit not in the 76 known. Its lift was not tested
  before wrap-up. Therefore the orbit list is strictly incomplete and the
  all-UNSAT result is only for the 76 tested orbits.
* **NOT a proof of `alpha(Q^2)<=21`; no capacity/Theta claim.** The phase-5
  partial result remains partial; Pod V/other workers are continuing by
  C++ DFS.

## Files (phase6 member dir)

* `scripts/enumerate_m22_resume.py` — seeded resume from 75 known orbits
  (u0=1, full-orbit no-good cuts, Python MAC lift test); rebuilt 9041 initial
  cuts, tested 75 known lifts (all False, 25.8 s), found orbit76, then hit
  HiGHS status1 time limit at 158 s.
* `scripts/enumerate_m22_random.py` — randomized-objective continuation
  (started from progress76; killed after audit/correction; log
  `outputs/enumerate_m22_random_log.txt` shows only startup).
* `scripts/test_remaining.py` — LP/MILP diagnostic showing LP feasible and a
  random-objective MILP incumbent new orbit (new valid m) within 30 s.
* `outputs/m22_resume_final.json` (corrected `completed:false`, `last_status`
  time-limit), `outputs/m22_resume_progress.json`, `outputs/m22_resume_log.txt`,
  `outputs/test_remaining_log.txt`, `outputs/enumerate_m22_random_log.txt`.

No binaries/scratch were created. No exhaustive claim is made.
