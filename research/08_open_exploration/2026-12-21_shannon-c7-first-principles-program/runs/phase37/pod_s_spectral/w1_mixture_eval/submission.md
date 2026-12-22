# Phase 37 submission — `c7-s-w1`: general P9 mixture evaluator + curves

**Scope:** Phase 37, Pod S, task-180. Write scope only this directory.
**Verdict:** general affine-coset mixture evaluator implemented (H=K_a⊥∩K_b⊥ quotient, full D9 syndrome maps, overlap-correct weights). Singles C0–C4 validated. All 10 pairs×11 weights: minima always at pure vertices; no R2/Rphi drop or ≤0; interior humps large. Coset tests also humps only. No finite-only Θ claim.

## 1. Singles validated

| crystal | D | R_J | R2 | R_phi | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: |
| C0 | 39 | −.020822570100 | .006290758767 | .516431574789 | .003175784869 |
| C1 | 41 | .202629573138 | .261451487651 | .429682791149 | −.047144442521 |
| C2 | 39 | .186899977988 | .271504684115 | .481310713513 | .015904210271 |
| C3 | 33 | .060853091129 | .111998319064 | .480685241426 | .129422322167 |
| C4 | 33 | .108207721679 | .125286163881 | .483797849567 | .129422322167 |

All K hitting0 bad. D sizes as listed. Matches assignment.

## 2. Pair curves (110 evaluations, 121 s)

| pair | reps | min R2 (at vertex) | max R2 | min Rphi (at vertex) | max Rphi | t=.5 R2/Rphi |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| C0_C1 | 97 | .006290759 | .939978 | .429682791 | 1.256520 | .939978 / 1.256520 |
| C0_C2 | 97 | .006290759 | .901692 | .481310714 | 1.241419 | .901692 / 1.241419 |
| C0_C3 | 97 | .006290759 | .838252 | .480685241 | 1.206353 | .838252 / 1.206353 |
| C0_C4 | 13 | .006290759 | .655404 | .483797850 | 1.066712 | .655404 / 1.066712 |
| C1_C2 | 97 | .261451488 | .973406 | .429682791 | 1.277851 | .973406 / 1.277851 |
| C1_C3 | 97 | .111998319 | .912541 | .429682791 | 1.207939 | .912541 / 1.207939 |
| C1_C4 | 97 | .125286164 | .946659 | .429682791 | 1.234012 | .946659 / 1.234012 |
| C2_C3 | 97 | .111998319 | .900721 | .480685241 | 1.201149 | .900721 / 1.201149 |
| C2_C4 | 97 | .125286164 | .932608 | .481310714 | 1.210479 | .932608 / 1.210479 |
| C3_C4 | 97 | .111998319 | .867502 | .480685241 | 1.175829 | .867502 / 1.175829 |

In every pair, minima of R2/Rphi on grid occur at endpoints (pure vertices); no interior dip, no negative/drop below .006290759.

## 3. Coset translates (~24 s)

- C0 + shifted C0 disjoint coset (reps2): R2 max .908760 at t=.5; Rphi max1.294458; endpoints .006290759/.516431575.
- C0 + shifted C0 same support (shift∈K0⊥): identical metrics for all t (R2 .006290759,Rphi .516431575).
- C0+c0 + C1+c1 random shifts (reps98): max R2 .969858, Rphi1.283187; endpoints vertices.
- C0 + C4+shift (reps14): max R2 .976452, Rphi1.281864; endpoints vertices.
Cross transitions require full D9 syndrome maps (even disjoint same-crystal cosets have ~44 cross neighbors); evaluator handles them and overlap masses. Coset tests also humps only; no R2/Rphi drop.

## 4. Limits/files

11-point weight grid; 10 pairs +4 coset tests; not a proof for arbitrary mixtures/cosets. P9 exact by convexity + hitting verified. `scripts/01_mixture_curves.py` (~121 s), `scripts/02_coset_tests.py` (~24 s); outputs `01_mixture_curves.json`, `02_coset_tests.json`, `summary.json`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
