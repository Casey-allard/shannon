# Pod E — Phase 67 brief (goal round 66; timeline solve-phase67, team board full): deep multi-start anneal/evolution on rank5 n15 record .701946172904(D539) and rank6 n18 record .854436835857356(D1617); wide neighborhoods/edits/orders; seek lower Rphi or ≤0

Write ONLY under `runs/phase67/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## Records

**n15 record** (Phase65/66, verified w1/w3/w5): rank5,D539,Rphi .7019461729036891 (exact Decimal .7019461729036831534),R2 .429171462758733,RJ .31821269425234,Rfull−.18767988723644,H−L1.47017317685226,Ea5.026707944855289,target2.960040338810423,bad0/16806,pivots[0,1,2,4,5]. K15 rows:
`[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]`.
**n18 record** = n15⊕line L=(1,2,3): rows `[K15 rows |0,0,0]` + `[0^15 |1,2,3]`; rank6,D1617,bad0/117648,Rphi .8544368358573444/w2 .8544368358573498/exact Decimal .8544368358573334774,R2 .510422673847398,RJ .3994639053409772,Rfull−.10642867614778817,H−L1.7642078122227125,Ea5.790955907966493,target3.4100773858161424; pivots[0,1,2,4,5,15]. Positive above n9 .429682791149.

## Task

Deep multi-start annealing/evolution on BOTH: rank5 hitting K≤F7^15 from n15 K; rank6 hitting K≤F7^18 from n18 K. Wide moves: RREF/generator single/multi-entry edits, row replacements/sparse row adds, column shears/swaps, crossover/recombination+re-RREF, coordinate order permutations/insertions/reversals SA/hillclimb, structured/direct-sum seeds, random repair; maintain rank/hitting (bad0 over all nonzero codewords 16806/117648); exact Rphi/R2/RJ/Rfull/D; archive best rows/permutation. Reuse fast evaluators from Phase65 w1 `runs/phase65/pod_e_entropy/members/c7-e-w1/scripts/` (n15eval.py) / Phase66 w1/w2 scripts; for n18 factor/evaluate product D-trie or own evaluator; hitting check vectorized/structural. Substantial completed budgets, multi-restart, checkpoint/resume; report exact total evals/generations/restarts/time, best exact. Seek below .701946172904 (n15) or .854436835857356 (n18), or≤0. Validate any new best exact rank,hitting,D,Rphi,R2. Stochastic incomplete not global proof.

## Deliverables

Root `PHASE67_RESULTS.md/json`,`BLOCKER.md`,`LEDGER.md`,`ROSTER.json`,`POD_REPORT.md/json`,this brief. Members README.md,submission.json,scripts/,outputs/. w1 n15 search, w2 n18 search/independent, w3 theory/verify, w4 independent search, w5 audit.
