# Pod E — Phase 62 brief (goal round 61): LONGER multi-start anneal/evolution from newest n12 D153 record Rphi .559088280290 (RREF in PHASE61_SYNTHESIS); broad neighborhoods/order, exact Rphi; seek lower/counterexample

**Phase 62 · task-245 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase62/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Newest n12 record from PHASE61_SYNTHESIS

Pod S w1 annealing found new D153 rank4 hitting RREF order0..11:
```
[[1,0,0,0,2,2,0,0,0,3,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4],
 [0,0,1,0,0,0,4,0,5,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0]]
```
Verified rank4, hitting bad0/2400, new D153 row space (different weight histogram from Phase60 D153 base), Z3.241831803464918; Rphi .5590882802896–.559088280289622,R2 .334066366978966,RJ .2517945674526,Rfull−.1444046802902,D153. Beats Phase61 permutation intermediate .5642481330892415 by .005159852800 and old D141 .5692533082091198 by .010165027920. Still positive above n9 .429682791149 by .129405489140; no Rphi≤0/no negative R2. Prior Phase60 D153 base `.5650165430524434` RREF rows in phase62? see phase61 brief; Phase61 order intermediate; this is new row space. Reuse exact n12 evaluator/validator from Phase61 w5 harness/scripts (`runs/phase61/pod_e_entropy/members/c7-e-w5/scripts/phase61_harness.py`, w1/w2 scripts), exact high precision/avoid φ-grid artifacts (grid offset ~5e−6).

## Task

Longer, broader multi-start annealing/evolution from newest D153 record minimizing exact Rphi. Moves: single/multi-entry RREF edits, row replacement/recombination/crossover, column shear, pivot changes, coordinate swaps/insertions/reversals/random permutations; order optimization coupled/alternating; hitting repair/reject; exact Rphi/R2/RJ/Rfull/D-trie; archive/diversity; multiple restarts/generations; substantial completed budgets. Also explore neighborhoods around newest record: all66 swaps, all288 single-entry edits if not already (check counts), feasible edits, top order permutations. Seek below `.559088280290` or Rphi≤0 / counterexample; validate any new best independently rank4/hitting2400/D/exact Rphi. Report completed generations/evaluations/restarts/time and best; no premature partial; checkpoint/resume if needed. No global optimality proof from stochastic search.

## Worker assignments

1. **w1:** verify newest D153 baseline; longer multi-start anneal/evolution over general rank4 hitting subspaces + order; all66/all288 neighborhoods around newest record optionally; exact Rphi; seek lower/≤0; archive/checkpoint; deliver docs.
2. **w2:** independent longer stochastic/evolutionary/order search from newest record (different moves/schedules/multi-start); exact evaluation; validate best; report budget/best.
3. **w3:** verify newest record/theory weight histogram/D/order guidance; no overclaim.
4. **w4:** independent deep anneal/evolution + edit neighborhoods/order; validate best; seek lower/≤0.
5. **w5:** PTC audit newest baseline and any new best candidate exact rank4/hitting2400/D/Rphi/R2; PASS/FAIL.

## Deliverables

Root `PHASE62_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
