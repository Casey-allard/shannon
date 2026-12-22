# c7-e-w5 — Phase 47: Witness A/B verified; Rφ optimization reaches .587187059249 (A) and .606524859952 (B); all positive, n9 target untouched

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-209`. **Harness PASS 6/6** (`outputs/ptc_phase47_report.json/.txt`).

## Witnesses independently verified
- **A** rows `[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]`: rank **4**, hitting **bad0/2400**, D=**171**, Z=3.241831803465, Ea=4.128111492897, target=2.430890490582, C_full=.107508399069; **R2=−.09165432488815428**, **Rφ=+.6311841667604514**, RJ=−.154220326134423, Rfull=−.200704186986727.
- **B** rows `[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]`: rank4,bad0/2400,D=**149**, Z=3.241831803465, Ea=3.931516899692, target=2.315123286149, C_full=.108724494008; **R2=−.012314902274761**, **Rφ=+.658238108060680**, RJ=−.053207557049, Rfull=−.096185111771.

## Rφ searches around A/B (all values positive)
| source | operation | best Rφ | R2 | D |
| :--- | :--- | ---: | ---: | ---: |
| A | all66 swaps: swap[4,8], order [0,1,2,3,8,5,6,7,4,9,10,11] | **.595788038085** | .082276316423 | 171 |
| A | all288 edits (RREF basis): pos[0,1] new6 | .626351127633 | — | 171 |
| A | swap hillclimb from best swap → best K rows below | **.58718705924926** | .096356606308 | 171 |
| B | all66 swaps: swap[4,6], order [0,1,2,3,6,5,4,7,8,9,10,11] | **.608158046014** | .082925689466 | 149 |
| B | all288 edits (RREF basis): pos[0,1] new6 | .657222128216 | — | — |
| B | swap hillclimb from best swap, order [0,1,3,2,6,5,4,7,8,9,10,11] | **.606524859952** | .101048631501 | 149 |
| B | single edit original basis [1,10] 0→6 (w2/w4) | **.626008880362** | .000929010348 | 151 |

Best overall Rφ `.58718705924926` at A-hill K rows `[[4,5,5,0,4,1,0,3,2,4,0,1],[5,3,5,4,1,6,0,3,5,2,0,5],[0,0,0,0,3,0,0,2,0,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]`; matches w1 `.5871870592492541`, w2 `.5871870592492545`, w4 `.5871870577846123` (w4 tiny φ rounding diff 1.46e−9 flagged). **No Rφ≤0; no Rφ below n9 `.429682791149`; best `.587187` is still above prior n12 Rφ record `.573899143626` (unchanged).** R2 negative remains only in R2 relaxations; Rφ positive at all tested points.

## Audit
- **w1 `n12_rphi_opt.json`:** valid; A/B witness values, swap bests, edits, hills match independent to `<1e−10`; `best_Rphi_overall .5871870592492541` at K rows above (D171,R2 .096356606307697,RJ .006419260028,Rfull −.200704186987); `best_R2_overall` witness A −.09165432488816094. No below/negative Rφ claim.
- **w2 `01_rphi_search.json`:** eval_count386,386 unique subspaces; best Rφ `.5871870592492545` at order `[0,1,3,2,8,5,6,7,4,9,10,11]` matches independent; `below_n9_Rphi=False`, `any_Rphi_le_0=False`; A/B swap bests match; edits A82/B81; B original-basis edit min `.6260088803620287` D151; swap/SA/combined all ≥ independent minima.
- **w3 `01_rphi_theory.json`:** φ properties (φ(1)=0, φ(1/7)=ln7, φ≥−lnC, φ not globally concave/convex — earlier loose wording corrected); witness A/B values match; Rφ=R2+ΣE[φ(C)+lnC]≥R2; order dependence vs D/target invariance; no overclaim; theory only.
- **w4 `Rphi_search.json`:** witnesses/swaps/edits/hill/SA audited; values match independent except tiny φ-grid differences (~1.5e−9 on best Rφ, ~8e−9 on B edit); all Rφ positive, no below/negative claim.
- No all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase47_harness.py`.
