# Pod E — Phase 84 brief (goal round83; timeline solve-phase84, team board full): fresh random-gauge structural SA / column replacement / ILS / order on CURRENT n18 D2069 record .8201487036600299 (rank6, piv[0,1,2,3,5,9], hit117648 bad0); deep beyond old Phase69/71 searches; allow D change; seek lower Rphi or ≤0

Write ONLY under `runs/phase84/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## CURRENT n18 record D2069 (Phase69 w2, verified; remains best)

K18 canonical RREF (rank6,pivots[0,1,2,3,5,9],n=18,hitting bad0/117648=7^6−1 nonzero,D2069):
`[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]`
Rphi float .8201487036600299 (Decimal70 .820148703660028165857767889573380878146407734779547047446448609530270 / w3 Decimal80 .8201487036600281658577678895733808781464077347795470474464486095301803406474230), R2 .5210083565049737, RJ .3715502260715797, Rfull −.3661345472349429, Ea6.359843424194515,target3.7450739710074648,Cfull .03408358381113028,Z5.836946568352741. Positive far above n9 .429682791149; R2 positive. Earlier Phase71 deep anneal on this exact record found NO improvement below .8201487036600299/no≤0 (best baseline); Phase69/71 explored n18 extensively; Phase73+ concentrated on n21/n24 etc. HERE fresh random-gauge seeds distinct prior phases, allow D change.

## Task

Deep FRESH random-gauge structural SA / column-replacement / column-SA / ILS / beam / evolution / order search on n18 K18 (rank6,hitting all117648 nonzero,D may change). Reuse phase71/69/70 scripts/evaluators if useful (`runs/phase71/pod_e_entropy/members/c7-e-w1/... fast15? n15eval; phase69 w2 n18_lib.py; phase71 copies`) and phase78-83 structural frameworks adapted to n18; build/verify fast exact n18 evaluator (hitting117648 words; D ~2k full materialization/trie fast). Fresh seeds e.g. new84xxxx block distinct prior. Moves: random-gauge GL(6,7)/row mixing restarts (pure gauge on canonical K; useful after structural edits), sign/column ordering, column replacements/SA (derive/brute-validate rank6 hitting feasibility), column shears, single/multi-entry edits, sparse row additions/lifts, row replacements, wide-kick repairs,crossover+re-RREF, ILS/SA/beam/evolution; allow D change freely; accept only rank6,hitting bad0/117648. Exact Rphi/R2/RJ/Rfull/D; checkpoint/archive; substantial completed multi-worker budgets several minutes; seek below exact .8201487036600281658… or Rphi≤0. Report fresh seeds, proposals/exact feasible evals/time,best rows/exact metrics; validate any new best rank6,hitting bad0/117648,D,Rphi/R2/Decimal; independent audit. No global proof; corridor unchanged.

## Deliverables

Root PHASE84_RESULTS.md/json,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,brief; members README.md,submission.json,scripts/,outputs/. w1 deep fresh random-gauge structural SA/column replacement/ILS; w2 independent deep fresh search; w3 baseline verification/guidance/probes; w5 PTC audit.
