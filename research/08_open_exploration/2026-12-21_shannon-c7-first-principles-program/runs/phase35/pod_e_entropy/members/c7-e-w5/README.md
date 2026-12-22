# c7-e-w5 — Phase 35: independent RREF/hitting/D-trie audit of Grassmannian n9 local search; no R2/Rφ drop

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-173`. **Harness PASS 3/3** (`outputs/ptc_phase35_report.json/.txt`).

## Independent baseline and candidate evaluations
- RREF of n9best rows `(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)` → canonical `[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]`, pivots `[0,1,6]`, rank3; all **342** nonzero codewords hit `{3,4}`; D=39. Values **R2=.006290758767**, **R_phi=.516431574789**, R_J=−.020822570100, R_full=.003175784869.
- Independently evaluated delivered candidates:
  - w1 neighbor pivot-free swap K `[[1,0,1,2,4,1,0,3,5],[0,1,2,3,2,5,0,6,6],[0,0,0,0,0,0,1,3,5]]`: R2=.006290758767, Rphi=.516431574789 (=baseline; no drop).
  - w1 Rphi hillclimb final K `[[1,0,6,6,3,5,0,3,5],[0,1,2,5,2,3,0,4,4],[0,0,0,0,0,0,1,2,3]]`: R2=.136762120178, **Rphi=.464076115061** (local improvement from .51643, still > global n9 Rphi min `.429682791`).
  - w3/w2 n9 Rphi-min K `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`: R2=.261451487651, **Rphi=.429682791149**, R_J=.202629573, R_full=−.047144443, D=41. Matches global n9 Rphi min; no Rphi below it.
- No candidate has R2 below `.006290758767` or Rphi below `.429682791`; no R2/Rphi≤0.

## Phase-35 member audit
- **w1 `grassmann_n9.json`:** canonical RREF baseline values match; 535 raw unique neighbors, 179 feasible; best neighbor R2=.006290758767 equal baseline; **hillclimb R2 steps 0 no drop**; **hillclimb Rphi 5 steps final .464076115061** (candidate independently reproduced), still above global Rphi min; no w1 claim of R2 drop.
- **w2 `01_grassmann_search.json`:** 22 seeds, **1075 evaluations**; `baseline_best` R2 `.006290758767` (n9best), Rphi `.429682791149` (n9Rphimin); `best_overall` same; hillclimb n9best R2 steps0; n9Rphimin R2 hillclimb to `.016867747` positive; Rphi hillclimb/SAs no value below `.429682791`; no negative. Independent evaluation matches n9best and n9Rphimin rows.
- **w3 `01_grassmann_geometry.json`:** pivot sets **84** =C(9,3), chart edges756, degree18 all, free-entry r histogram, sum7^r=Gaussian binomial `[9 choose3]_7=1945063360640100`; n9best single-entry best R2 `.135765961`; pivot swaps best R2 `.006290758767` equal baseline; Rphi min at n9Rphimin seed `.429682791149` (R2 .261451488,D41) independently reproduced; no drop below global Rphi min. Initial log KeyError R_phi was fixed in JSON.
- **w4 `grassmann_search.json`:** 3000 proposed, 465 evaluated, 2535 hitting fails; best R2 `.006290758767102167` vs baseline `.006290758767102389` difference `2.2e−16` (float noise; `below_baseline_R2=['n9best_R2']` is not a meaningful drop); best Rphi `.429683371984 > .429682791149`; `below_global_Rphi=[]`, `negative_R2=[]`, `negative_Rphi=[]`; no counterexample/improvement. Earlier matmul-shape crash log superseded by delivered JSON.
- **Conclusion:** No R2≤0, no Rphi≤0, no R2 below n9best `.006290758767`, no Rphi below global n9 `.429682791149`. w1/w2/w3/w4 searches numeric non-exhaustive; w4 2e−16 float “below” not accepted as improvement; no global local-optimality proof; no all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase35_harness.py`.
