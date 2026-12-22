# Phase 48 submission — `c7-s-w1`: continuous Rphi optimization over n9 coset simplex

**Scope:** Phase 48, Pod S, task-213. Write scope only this directory.
**Verdict:** dense-capable coset evaluator validated; all342 vertex ray derivatives positive for R_phi and R2 (strict local min at q=δ0); 104 multi-coset perturbations/base and SLSQP weight optimization on sparse supports k=3,5,8 found no improvement: best C0 Rphi .516431576674 vs vertex .516431574789, C1 .429689492894 vs vertex .429682791149; no Rphi≤0, no R2≤0. Vertex remains best. No finite-only Θ claim.

## 1. Validation

C0 vertex R2=.006290758767,Rphi=.516431574789; C1 R2=.261451487652,Rphi=.429682791149. Phase37 w4 sparse known records match (C0 supp[270], C1 supp[160,279,170]).

## 2. Vertex directional slopes (all342 rays)

C0 min dRphi/dε=5.55219810505 at c193; C1 min=8.96450240151 at c11; all dRphi>0 and all dR2>0 for both. Strict first-order local minimum for Rphi and R2.

## 3. Perturbations/optimization

104 near-vertex multi-coset+random sparse perturbations per base: best C0 Rphi=.516927075558,R2=.006487230554; best C1 Rphi=.430301723918,R2=.261602524051; none below vertex, none≤0. SLSQP softmax Rphi optimization supports k=3,5,8 (2 starts each): C0 best .516431576674 (k5,near vertex), C1 best .429689492894; all above vertex; no Rphi≤0 or R2≤0. Dense343-dim nonconvex optimization not run (cost); sparse≤20 continuous/all rays/near perturb only.

## 4. Files

`scripts/coset_lib.py`,`01_continuous_coset.py`; outputs `01_continuous_coset.json`,`summary.json`; `README.md`,`submission.md`,`submission.json`. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
