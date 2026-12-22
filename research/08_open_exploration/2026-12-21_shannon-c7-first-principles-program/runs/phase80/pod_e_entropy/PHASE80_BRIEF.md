# Pod E — Phase 80 brief (goal round79; timeline solve-phase80, team board full): deep random-gauge structural SA/column-replacement/wide-order search from CURRENT n21 D7721 .9468978101681209–.9468978101683643 rank7 piv[0,1,2,3,4,7,11]; seek lower Rphi or ≤0; fresh random-gauge seeds distinct from Phase78; verify candidates

Write ONLY under `runs/phase80/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## CURRENT n21 record D7721 (Phase77 w1/w2 converged; Phase78 w5 baseline PASS exact; remains best)

Canonical RREF identity K (rank7,piv[0,1,2,3,4,7,11],bad0/823542,D7721):
`[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]`
Rphi float .9468978101681209–.9468978101683643, w5 Decimal100 .946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413943; R2 .6035790071966929 (w5 R2 .603579007196691502605955030338760181368154087487617168389570952422597646406380635837404626242819870), RJ .4161688672918826,Rfull−.46817531913866617,Ea7.4952505068511135,target4.4136727443008965,Cfull .019341592981391726,Z7.832192218161073. D7721 wide order-neighborhood820 neighbours0 improving strict local optimum under1e−13 (w2 Phase77); Phase78 random-gauge/structural/column searches found no genuine Rphi improvement; next distinct objective .9500975489620229 D7577. R2-only tied-order improvement D7721 other coordinate orders R2 .6032225582098106 (piv[0,1,2,3,4,7,9]) verified w5 Phase78, Rphi exact tie. Rphi positive above n9 .429682791149; R2 positive.

## Task

Deep FRESH random-gauge structural SA / column-replacement / wide-order search from D7721. Use genuinely fresh random seeds/gauges distinct from Phase78 (record seed provenance; do not reuse Phase78 rows/seeds). Reuse phase77/78 w1/w2/w5 scripts/evaluators (`runs/phase77,phase78/pod_e_entropy/members/...`), but new random seed sets. Moves: random-gauge GL(7,7)/sign/column-permutation restarts, structural SA with random-gauge moves, exhaustive/random column replacements (corrected feasible bval where(cj==3,1,6)), column SA, single/multi-entry edits,shears,sparse row adds,crossover+re-RREF,wide-kick repairs, peer lifts; wide-order SA/ILS/beam around structural children. Exact Rphi/R2/RJ/Rfull/D; maintain rank7,bad0/823542; checkpoint/archive. Seek below .9468978101681209 (Decimal .94689781016811920848…) or Rphi≤0. Substantial completed multi-worker budgets/checkpoints (several minutes); report fresh seeds, proposals/valid evals,time,best exact; validate any new best rank7,hitting,D,Rphi/R2; independent audit. No global proof; corridor unchanged.

## Deliverables

Root PHASE80_RESULTS.md/json,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,brief; members README.md,submission.json,scripts/,outputs/. w1 deep fresh random-gauge structural SA/column replacement; w2 independent fresh random-gauge search/order/lifts; w3 baseline/theory/guidance; w5 PTC audit.
