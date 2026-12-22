# Pod E — Phase 78 brief (goal round77; timeline solve-phase78, team board full): deep multi-start anneal/evolution/order/structural from CURRENT n21 D7721 .9468978101681209–.9468978101683643 rank7 piv[0,1,2,3,4,7,11] (K in phase77 root); seek lower Rphi or ≤0; verify candidates

Write ONLY under `runs/phase78/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## CURRENT n21 record D7721 (Phase77 w1 wave1+w2 FINAL independently converged same K; w2 validation_newbest_own_D7721.json PASS31/31; w2 FINAL docs)

Canonical RREF identity rows (rank7,pivots[0,1,2,3,4,7,11],bad0/823542,D7721):
`[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]`
Rphi float .9468978101681209 (range .9468978101681209–.9468978101683643), Decimal80 .9468978101681192084840799038566473868923996867782800273216202237524624, R2 .6035790071966929,RJ .4161688672918826,Rfull−.46817531913866617,Ea7.4952505068511135,target4.4136727443008965,Cfull .019341592981391726,Z7.832192218161073. Positive above n9 .429682791149; R2 better original .611049 baseline but worse D7015 .560709; Rfull regresses vs D7633 baseline−.494143 but better D7015−.362249; Pareto over original D7317 baseline in Rphi/R2/RJ/Rfull. D7721 wide order-neighborhood820 neighbours0 improving strict local optimum under1e−13 (w2). History: D7317 original .9694505→D7633 .9594115→D7015 .9515559→D7721 .94689781. w2 wave3 found D7721 from D7015 by colfull pcfA column6; structural chain .948462341→adjacent .947767059→wide .94689781. w3 proved coordinate-order equivalence for D7633; for D7721 use canonical rows above and report order if changed.

## Task

Deep multi-start annealing/evolution/order/structural search on rank7 hitting K≤F7^21 from CURRENT D7721 record. Reuse phase77 w1/w2/w3/w5 scripts/evaluators (`runs/phase77/pod_e_entropy/members/...`). Verify baseline exact first. Moves: order SA/ILS/beam/hillclimb swaps/insertions/reversals/wide super-neighbourhood; structural random-gauge SA, column replacements (colfull), column SA, single-entry/multi-entry edits, row additions, crossover+re-RREF, wide-kick repairs,random restarts,peer lifts. Note D7721 was found by structural colfull; further structural exploration likely productive; order local optimum already820 wide neighbors no improvement. Exact Rphi/R2/RJ/Rfull/D; maintain rank7,bad0/823542; checkpoint/archive. Seek below .9468978101681209 (Decimal .94689781016811920848…) or Rphi≤0. Substantial completed multi-worker budgets/checkpoints; report proposals/valid evals/chains/order evals/time/best exact; validate any new best rank7,hitting,D,Rphi/R2; independent audit. No global proof; corridor unchanged.

## Deliverables

Root PHASE78_RESULTS.md/json,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,brief; members README.md,submission.json,scripts/,outputs/. w1 deep anneal/structural/evolution; w2 independent deep structural/order/lifts (continue from D7721); w3 baseline/theory/guidance; w5 PTC audit.
