# Pod E — Phase 71 brief (goal round70; timeline solve-phase71, team board full): continue deep multi-start anneal/evolution on rank6 FINAL n18 .820148703660 D2069 (RREF in PHASE70 synthesis); seek lower Rphi or ≤0; verify candidates

Write ONLY under `runs/phase71/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## Baseline: FINAL n18 D2069 (Phase69 w2, Phase70 w3/w5 verified)

Canonical RREF identity rows (rank6,pivots[0,1,2,3,5,9],hitting bad0/117648,D2069):
`[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]`
Rphi `.8201487036600299` (Decimal70 `.820148703660028165857767889573380878146407734779547047446448609530270`),R2 `.5210083565049737` (w3 Decimal `.52100835650497189…`),RJ `.3715502260715797`,Rfull `−.3661345472349429`,H−L `1.764207812222712`,Ea `6.359843424194515`,target `3.7450739710074648`,Cfull `.03408358381113028`,Z `5.836946568352741`. Positive above n9 `.429682791149`; prior n18 D1689 `.8399756190046381` superseded; R2 regressed vs D1689 (Rphi/Rfull record, not Pareto all).

## Task

Continue deep multi-start annealing/evolution/wide neighborhoods/order on rank6 hitting K≤F7^18 starting from FINAL n18 D2069. Reuse phase69 w2 scripts/evaluators `runs/phase69/pod_e_entropy/members/c7-e-w2/scripts` (n18_lib/fast evaluator/search workers); change baseline seed to current D2069 K rows (do not warm-start only old D1689). Verify baseline rank6,bad0/117648,D2069,Rphi/R2. Moves: RREF/generator edits single/multi, row replacement/sparse row adds, column shears/swaps, crossover+re-RREF, order SA/swaps/insertions, peer-factor lifts/wide-kick repairs/random restarts; exact Rphi/R2/RJ/Rfull/D; maintain rank6/hitting. Substantial completed multi-worker budgets (several min), checkpoint/archive; report exact proposals/valid evals/chains/order evals/time/best. Seek below `.8201487036600299` or Rphi≤0; exact validate any candidate rank6,bad0/117648,D,Rphi/R2; independent audit. No global proof; corridor unchanged.

## Deliverables

Root PHASE71_RESULTS.md/json,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,brief; members README.md,submission.json,scripts/,outputs/. w1 deep search, w2 independent deep search/order/lifts, w3 baseline/theory verify, w5 PTC audit.
