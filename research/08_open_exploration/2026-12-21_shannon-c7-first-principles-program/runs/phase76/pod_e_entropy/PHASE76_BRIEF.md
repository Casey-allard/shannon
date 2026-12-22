# Pod E — Phase 76 brief (goal round75; timeline solve-phase76, team board full): deep multi-start anneal/evolution/order from CURRENT n21 .9606797317418048–.7420659 D7633 rank7 piv[0,1,2,3,4,5,13] (K in PHASE74/75 synthesis); seek lower Rphi or ≤0; verify candidates

Write ONLY under `runs/phase76/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## CURRENT n21 record D7633 (Phase74 w2 FINAL, w5 FINAL PASS; canonical RREF identity rows, rank7,pivots[0,1,2,3,4,5,13],hitting bad0/823542,D7633)

`[[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],[0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]]`
Decimal70 Rphi .960679731741804039641112140823818700841429684718438040180020447470052 (Decimal80 …4696411, float .9606797317418057), R2 .6198393001165323,RJ .43623425454101294,Rfull−.4941434901343822,HminusL2.058242447593175,Ea7.539485984017253,target4.43972136265206,Cfull .01934003706397179,Z7.832192218161073. Positive above n9 .429682791149; R2 worse original baseline .6110491316828526; Rphi/Rfull/RJ record not Pareto all. History: original-order D7317 .9694505041325705 →peer Pod S D7633 natural .9644766238689861→w2 order descent .9609930033974079→w2 edit (i=3,j=5,+=3) .9606797317418057. w5 audited15 below-baseline RREF candidates all PASS incl best primary witness6badb91edf54ee9d.

## Task

Deep multi-start annealing/evolution/order/wide neighborhoods on rank7 hitting K≤F7^21 from CURRENT n21 D7633 record. Reuse phase74 w1/w2/w3/w5 scripts/evaluators (`runs/phase74/pod_e_entropy/members/...`, phase73/74 p74_lib/n21_lib/order_eval C++/fast evaluators). Verify baseline exact first. Moves: order SA/ILS/hillclimb swaps/insertions/reversals (order optimal for previous D7317; D7633 edit changed matrix so re-optimize order), hitting-safe column shears/swaps/signs, generator single/multi-entry edits, sparse row adds,crossover+re-RREF,wide-kick repairs,random restarts,peer lifts; exact Rphi/R2/RJ/Rfull/D; maintain rank7,bad0/823542; checkpoint/archive. Seek below .9606797317418048 (Decimal70 .96067973174180403964…) or Rphi≤0. Substantial completed multi-worker budgets/checkpoints; report proposals/valid evals/chains/order evals/time/best exact; validate any new best rank7,hitting,D,Rphi/R2; independent audit. No global proof; corridor unchanged.

## Deliverables

Root PHASE76_RESULTS.md/json,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,brief; members README.md,submission.json,scripts/,outputs/. w1 deep anneal/evolution; w2 independent deep search/order/lifts; w3 baseline/theory/order guidance; w5 PTC audit.
