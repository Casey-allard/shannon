# c7-pod-e — Phase 35 lead (Grassmannian local search over n9 hitting K: no drop/negative; R2 .006290758767 and Rphi .429682791149 unchanged; both local minima)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-173` · **Phase:** 35 (goal round 34). Roster unchanged 6. Corridor unchanged; no unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-173; created phase-35 dir + `PHASE35_BRIEF.md`; reactivated same five workers for Grassmannian local search over n9 3D hitting K.
2. w1 535 unique neighbors/179 feasible; best R2 neighbor ties baseline `.006290758767103`; R2 hillclimb stops; Rphi hillclimb reaches local optimum `.464076115061` (above global `.429682791149`).
3. w2 22 seeds/1075 unique evals; no drop/negative; best R2 n9best, best Rphi n9Rphimin `.429682791149`; n9best Rphi SA `.464045191`; n9Rphimin R2 hillclimb `.016867747` above.
4. w4 salvage 465 eval/3000 proposed; best R2 same n9best plane float noise; best Rphi `.429683371984`≈global no below; Rphi hillclimb from n9best `.444148282`; random seeds not generated. w3 geometry size `1,945,063,360,640,100`; both optima local minima under tested moves, distinct basins. w5 PTC PASS3/3 docs present.
5. Synthesized PHASE35_RESULTS.md/json, BLOCKER.md, LEDGER.md, ROSTER.json, POD_REPORT.md/json, outputs/lead_phase35_summary.json.

## Outcome

- **No R2≤0; no drop below n9 R2 `.006290758767` or global n9 Rphi min `.429682791149`. Both optima local minima under tested RREF edits/pivot-free swaps; distinct basins; Rphi local improvements trade R2 upward. Search nonexhaustive; no global/all-n proof; no R2/Rphi counterexample. No invalid support-E L; no unconditional Theta bound; corridor unchanged.**

## Files

`README.md`, `submission.json`, `outputs/lead_phase35_summary.json`. Root: `PHASE35_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, `PHASE35_BRIEF.md`.
