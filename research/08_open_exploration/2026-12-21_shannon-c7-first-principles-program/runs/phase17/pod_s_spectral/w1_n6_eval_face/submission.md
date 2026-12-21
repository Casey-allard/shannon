# Phase 17 submission — `c7-s-w1`: n=6 non-product face evaluation at u1

**Scope:** Phase 17, Pod S, task-121. Write scope only this directory.
**Verdict:** no n=6 non-product point with Rφ<0.304981325907 or ≤0 found. Best remains H×H with Rφ=.3049813259076658, R2=.1625024221773247. Exact evaluator validated; mixtures/tangent directions/p_outer all increase objectives. No finite-only Θ claim.

## 1. Exact evaluator

Copied Phase16 w2 sparse6_lib (exact sparse enumerator; W-neighbors≤729; levels0..5; φ, C_i, E[-lnC], E_adj; target `ΣE_adj ln(1/u1)`, m=θ⁻⁶). H×H (support2401) gives Rφ=.3049813259076658, R2=.1625024221773247, target=.9000740940114079, matching w2 and product additivity 2×H n3 (.152490662954, .081251211089). Runtime ~10–12 s.

## 2. Hyperplane-product mixtures (`01_n6_mixtures.json`)

Eight hyperplane points H_d in P3; products H_a×H_b support2401, Rφ=.304981325907, R2=.162502422177. Mixtures support4753:
- 0.5 P11+0.5 P22: Rφ=1.086573181, R2=.916789898.
- 0.1 P11+0.9 P22: Rφ=.622491034, R2=.398151909.
- 0.5 P12+0.5 P21: Rφ=1.086573181, R2=.916789898.
All above H×H; slopes `(Rφmix−RφHH)/α` positive (1.563 at .5; 3.175 at .1). No dip.

## 3. p_outer and p_t=(1−t)H×H+t p_outer (`02_outer_mixture.json`)

`p_outer` uniform on H6=ker(1,2,3,1,2,3), support16807, W⁶p=θ⁻⁶1, contains H×H. Coset symmetry under G0=H1×H1 (size2401, index7 in H6) reduces exact sequential evaluation to 7 coset reps; validated at t=0 against sparse6_lib to 7e-14; m=θ⁻⁶ error≤1e-18.

| t | Rφ | R2 | target |
| ---: | ---: | ---: | ---: |
| 0 | 0.304981325908 | 0.162502422177 | 0.900074094011 |
| .001 | 0.312993094038 | 0.165283111919 | 0.901990223994 |
| .01 | 0.365359608761 | 0.190331379579 | 0.919149124851 |
| .1 | 0.710509695857 | 0.442205463152 | 1.082197504039 |
| .5 | 1.776281817718 | 1.511383334563 | 1.618982291490 |
| 1=p_outer | 2.460887309355 | 2.301911489431 | 1.858618357316 |

Rφ/R2 strictly increase; slope at0 Rφ≈+8.011768, R2≈+2.78069. The feasible tangent direction d=p_outer−H×H (ker W^⊗6, z≥0 outside support) has positive slope; no descent.

## 4. Tangent directions from n3

v=H2−H1 (H2=(1,2,4)) ∈ker W^{⊗3}, v≥0 outside H1 support; d1=v⊗H1, d2=H1⊗v feasible tangent directions at H×H. ε=1e-4: n3 mix Rφ=.153350504722, R2=.081442733981; expected n6 Rφ=.305841167676, R2=.162693945070; slopes Rφ≈+8.598418, R2≈+1.915229 (positive). d2 symmetric same.

## 5. Conclusion/files

No Rφ≤0 and no sub-H×H value; H×H stays best (.304981325907 / .162502422177). No Hessian/global optimality claim. Files: `scripts/sparse6_lib.py`, `scripts/01_n6_mixtures.py`, `scripts/02_outer_mixture.py`, `outputs/01_n6_mixtures.json`, `outputs/02_outer_mixture.json`, `outputs/summary.json`, `README.md`, `submission.md`.

No files outside scope; no git/installs/`__pycache__`; no finite-only `Theta(C7)` claim.
