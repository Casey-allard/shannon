# Pod E — Phase 83 brief (goal round82; timeline solve-phase83, team board full): DIRECT random-gauge structural SA / column replacement / shear / row-mixing search on CURRENT n27 rank9,D84931 code (n21 D7721⊕n6), identity Rphi1.2437452145094772; beyond order-only allow D change; seek lower Rphi or ≤0; deliver PHASE83_RESULTS

Write ONLY under `runs/phase83/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## CURRENT n27 = n21 D7721 ⊕ n6best (Phase79/81; identity block order Rphi1.2437452145094772, rank9,D84931)

K27 canonical RREF identity rows (9×27, rank9,pivots[0,1,2,3,4,7,11,21,22],hitting bad0 all7^9−1=40,353,606 nonzero,D84931=7721×11):
`[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2,0,0,0],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0,0,0,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5,0,0,0],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,3,4,6,2],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,3,2,0]]`
Exact Decimal160 Rphi1.24374521450947723254340422972370701946694620926202771671489840924906060680251687810200696657591728…; float identity1.2437452145094772; R2 .77553379714625456578…,RJ .56205988674194342122…,Rfull−.42000420806012129664…,Ea9.26564206445699152…,target5.456190130131173705…,Cfull .006498486846214765926…,Z14.10193071756907996…. Positive above n9 .429682791149; R2 positive. Phase81 only optimized orders; exact decomposition Rphi27(pi)=Rphi21(relative)+Rphi6(relative), interleavings neutral,identity optimal for n6; no order lower. HERE allow D change: direct structural search on 9×27 K27 (rank9,hitting all40,353,606 nonzero,D84931 baseline but D may change; maintain rank9,bad0/40,353,606). Note n27 bigger than n24 (rank9 vs8): build fast exact hitting evaluator (C++/parallel/pivot-restricted or exploit zero-tuple counting); D materialization from RREF free vars/MITM (~85k rows) and fast trie stats. Reuse phase80/81/82 member libs (n21/n24lib.n24lib.py, phase81 C++ order/fast evaluators, phase82 w1 n24lib.py) adapted to n=27,r=9.

## Task

Deep FRESH random-gauge structural SA / column-replacement / shear / row-mixing / sparse lifts search on n27 K27; allow D change freely; fresh seeds distinct prior phases (record provenance; e.g. new83xxxx block). Moves: random GL(9,7) row mixing/gauge restarts, column-replacement SA (feasibility condition for rank9/hitting target general; derive/brute-validate), column SA/random feasible columns for small critical Y columns, column shears K[:,j]+=aK[:,k], row shears/row additions, single/multi-entry edits, sparse rank-1 lifts/crossover+re-RREF, wide-kick repairs, peer lifts. Accept only rank9,hitting bad0/40,353,606. Exact Rphi/R2/RJ/Rfull/D. Checkpoint/archive; substantial completed multi-worker budgets several minutes; seek below exact1.24374521450947723254… or Rphi≤0. Report proposals/exact feasible evals/time/best rows/exact metrics; validate any new best rank9,hitting all40,353,606,D,Rphi/R2/Decimal; independent audit. No global proof; corridor unchanged.

## Deliverables

Root PHASE83_RESULTS.md/json,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,brief; members README.md,submission.json,scripts/,outputs/. w1 deep fresh structural/column/shear/row-mixing; w2 independent deep fresh search; w3 baseline verification/feasibility theory/guidance+probes; w5 PTC audit.


## CORRECTION (brief typo): K27 rows 0–6 above are printed with only 24 entries; RIGHT-PAD each of rows 0–6 with three zeros to length 27. Then K27 = blockdiag(K21 D7721, K6best), rank9, pivots[0,1,2,3,4,7,11,21,22], hitting bad0/40,353,606, D84931. Rows 7–8 already have 27 entries. Baseline is right-padded K27, not literal 24-col rows.
