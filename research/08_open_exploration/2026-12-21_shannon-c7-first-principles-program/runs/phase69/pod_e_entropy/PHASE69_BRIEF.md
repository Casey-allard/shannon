# Pod E — Phase 69 brief (goal round68; timeline solve-phase69, team board full): continue multi-start deep anneal/evolution from FINAL n15 .6874849560509868 D563 (canonical RREF in PHASE67_SYNTHESIS) and n18 .8399756190046381 D1689; seek lower Rphi or ≤0; verify any candidate

Write ONLY under `runs/phase69/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## Starting records (Phase67 final; PHASE67_SYNTHESIS and phase67 outputs)

**n15 D563**: canonical identity RREF rows `[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]`; rank5,pivots[0,1,2,5,9],hitting bad0/16806,D563,Rphi .6874849560509868 (exact Decimal .68748495605098631939),R2 .42503544806341464,RJ .30796384157479,Rfull−.2749749750577495,H−L1.4701731768522612,Ea5.228641366336081,target3.0789513795739736. Raw search key+order pi in phase67 root equivalent.
**n18 D1689**: w2 lift via block_diag(K15[:,order_pi],line(1,2,3)); exact K18 rows in `runs/phase67/pod_e_entropy/members/c7-e-w2/outputs/best_known.json`; RREF rank6,pivots[0,1,2,5,9,15],hitting bad0/117648,D1689,Rphi .8399756190046381 (Decimal .83997561900463664342),R2 .5062866591520687,RJ .3892150526634497,Rfull−.19372376396909718,H−L1.764207812222712,Ea5.992889329447282,target3.528988426579691. Both positive above n9 .429682791149.

## Task

Continue multi-start deep annealing/evolution/wide neighborhoods on BOTH records (n15 rank5≤F7^15; n18 rank6≤F7^18). Reuse fast evaluators from phase67 w1 `runs/phase67/pod_e_entropy/members/c7-e-w1/scripts/` (fast15/n15eval) and phase67/66 w2 n18_lib/fast evaluators; verify baseline exact. Moves: RREF/generator single/multi-entry edits, row replacements/sparse row adds, column shears/swaps, crossover/recombination+re-RREF, coordinate order permutations/insertions/reversals SA/hillclimb, structured/direct-sum seeds, random repair; maintain rank5/6 + hitting bad0 (16806/117648); exact Rphi/R2/RJ/Rfull/D; archive/checkpoint. Substantial completed budgets/multi-restart; report exact evals/generations/chains/restarts/time and best exact. Seek below .6874849560509868 (n15) or below .8399756190046381 (n18), or Rphi≤0. Validate any new best exact rank5/6,hitting,D,Rphi,R2; independent PTC audit. No global proof; corridor unchanged.

## Deliverables

Root PHASE69_RESULTS.md/json,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,brief. Members README.md,submission.json,scripts/,outputs/. w1 n15 search, w2 n18 search/independent, w3 baseline/theory verify, w5 PTC audit.
