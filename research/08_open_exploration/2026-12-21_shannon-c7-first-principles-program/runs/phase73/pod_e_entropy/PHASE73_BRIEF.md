# Pod E — Phase 73 brief (goal round72; timeline solve-phase73, team board full): deep multi-start anneal/evolution/order around CURRENT n21 .9694505041325705–1328538 D7317 rank7 piv[0,1,2,3,4,8,12] (late Phase72 witness in run); seek lower Rphi or ≤0; verify candidates

Write ONLY under `runs/phase73/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## Current n21 record (late Phase72 w1, independently audited Pod V; PHASE72_SYNTHESIS)

Canonical RREF identity rows (rank7,pivots[0,1,2,3,4,8,12],hitting bad0/823542,D7317):
`[[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,1,0,0,0,2,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],[0,0,1,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],[0,0,0,1,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]]`
Rphi `.9694505041325705–.9694505041328538`,R2 `.610968499084`,RJ `.448792456566`,Rfull `−.419082599290`,Ea7.405797397545,target4.360997153262,Cfull `.019411015709757`,Z7.832192218161074. Beats prior n21 product .9726393666136968 by .003188862481; positive far above n9 .429682791149; R2 positive but higher old (not Pareto all). n24 record remains1.1169961080014525,D22759 (this n21 factor does not improve n24).

## Task

Deep multi-start annealing/evolution/order/wide neighborhoods on rank7 hitting K≤F7^21 starting from current n21 D7317 non-product witness; reuse phase72 w1 n21 evaluator/states (`runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/`, n21_lib) and phase72 search framework. Verify baseline exact first. Moves: hitting-safe column shears/swaps/signs/order SA/hillclimb; generator single/multi-entry edits,row replacements/sparse adds,crossover+re-RREF,wide-kick repairs,random restarts; maintain rank7,bad0/823542; exact Rphi/R2/RJ/Rfull/D; checkpoint/archive. Seek below `.9694505041325705` or Rphi≤0. Substantial completed multi-worker budgets/checkpoints; report proposals/valid evals/chains/order evals/time/best exact; validate any new best rank7,hitting,D,Rphi/R2; independent audit. No global proof; corridor unchanged.

## Deliverables

Root PHASE73_RESULTS.md/json,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,brief; members README.md,submission.json,scripts/,outputs/. w1 deep anneal/evolution; w2 independent deep search/order/lifts; w3 baseline/theory verify; w5 PTC audit.
