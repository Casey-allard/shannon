# Phase 97 submission — rank1 multi-column nested-coset search: no genuine lower

**Worker:** c7-s-w2 (timeline solve-phase97).

## Result vs final w1 closure
9 targets, ~11,272 evals,37.0s. **No genuine lower; all best v are single-column
coordinate e_j (best coords13,34,31,28,31,34,37,40,43).** Deltas vs final
closure: n45−2.53e−14,n54_A12_B42−2.18e−13,n54_A21_B33+7.69e−5,
n57−1.55e−14,n60−1.51e−14,n63−2.75e−14,n66−4.88e−15,n69−5.73e−14,
n72+1.15e−13 — all within float rounding or worse, **genuineFalse**.
Current refs: n45 2.0458388268806873,n54 2.4507313918908102,
n57 2.580683479524297,n60 2.713337323670894,n63 2.8400864301790016,
n66 2.992425431624634(final corrected),n69 3.1323026108876055,
n72 3.2588129997531645.

## Method
Rank1 multi-column U=t_A v^T; exact D_B' reconstruction from Phase95 w5 nested
candidate (parent D_Bold + Aold cosets) and exact c=v_y·y+v_x·x weighted
histograms; formula Rphi=R_B'+Σ Pr(c)R_A(−c t_A); coset rows direct n21
7721/7517,n12 153/149; corrected run reproduces Phase96 single-column values
~1e−13. **Invalid initial corrected-kernel output identified (raw −1 vs6 group
bug + wrong B' old A scalar table; impossible1.925) and withdrawn/overwritten;
no invalid lower reported.** Corrected 01_rank1_multi.json all genuineFalse.

## Coverage/caveats
Covered rank1 functionals by coord/pair/SA on9 target sources; **general rank≥2
U not searched before wrap**. No propagation changes; w3 N900 confirms closure.
All numeric double; no exact certificate; no global-min/all-n proof; no
finite-only Theta(C7) claim. Files scripts/01_rank1_multi.py; outputs
01_rank1_multi.json,02_summary.json,run.log.
