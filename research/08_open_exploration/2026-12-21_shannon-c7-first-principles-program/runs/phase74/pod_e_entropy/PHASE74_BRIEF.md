# Pod E — Phase 74 brief (goal round73; timeline solve-phase74, team board full): deep multi-start anneal/evolution/order from CURRENT n21 .9677050396321487–.9677050396324391 D7317 rank7 ordered K (perm[0,2,3,1,5,4,6..20], piv[0,1,2,3,5,8,12]); seek lower Rphi or ≤0; verify candidates

Write ONLY under `runs/phase74/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## Current n21 record (Phase73 w2/w5 FINAL PASS; ordered permutation [0,2,3,1,5,4,6..20] of D7317)

Canonical RREF identity rows (rank7,pivots[0,1,2,3,5,8,12],hitting bad0/823542,D7317):
`[[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],[0,0,1,0,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],[0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],[0,0,0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,6,0,0,0,0,4,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]]`
Decimal70 Rphi .967705039632149813510109386390231523125301096277345190896381269081021,R2 .611049131682853015043795257962750200898850731194912689903766371445300,RJ .448789893720646983246346178048316280979755686768929408052016937124842,Rfull−.419082599290450171642647637737714910408120834064333623340635187083381; Ea7.405797397545264,target4.36099715326157,Cfull .01941101570975693,Z7.832192218161072. Positive above n9 .429682791149; R2 slightly worse baseline D7317 .6109684990837672, Rphi-only record not Pareto all. Previous baseline ordered original perm piv[0,1,2,3,4,8,12] Rphi .9694505041325705; swap[4,5] .9689125033620027.

## Task

Deep multi-start annealing/evolution/order/wide neighborhoods on rank7 hitting K≤F7^21 from CURRENT ordered n21 record. Reuse phase73 w1/w2/w3/w5 scripts/evaluators (`runs/phase73/pod_e_entropy/members/...`, phase72 w1 n21_lib etc). Verify baseline exact first (note ordered K rows above canonical identity; perm representation equivalent). Moves: order SA/hillclimb swaps/insertions/reversals (natural order no longer local optimum; order optimization productive: prior .96945→.967705), hitting-safe column shears/swaps/signs, generator single/multi-entry edits, row replacements/sparse adds,crossover+re-RREF,wide-kick repairs,random restarts,peer lifts; exact Rphi/R2/RJ/Rfull/D; maintain rank7,bad0/823542; checkpoint/archive. Seek below .9677050396321487 or Rphi≤0. Substantial completed multi-worker budgets/checkpoints; report proposals/valid evals/chains/order evals/time/best exact; validate any new best rank7,hitting,D,Rphi/R2; independent audit. No global proof; corridor unchanged.

## Deliverables

Root PHASE74_RESULTS.md/json,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,brief; members README.md,submission.json,scripts/,outputs/. w1 deep anneal/evolution; w2 independent deep search/order/lifts; w3 baseline/theory/order guidance; w5 PTC audit.
