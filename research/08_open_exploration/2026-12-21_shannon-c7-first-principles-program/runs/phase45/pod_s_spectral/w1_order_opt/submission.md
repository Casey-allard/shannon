# Phase 45 submission — `c7-s-w1`: order optimization of n12 witness

**Scope:** Phase 45, Pod S, task-204. Write scope only this directory.
**Verdict:** single swap [3,4] drops R2 from .040428933615 to .019390791170 (Rphi .647015195134, RJ −.020930932167); hillclimb Rphi best .597010956279 (still > known n12 min .573899143626); no order lower than swap for R2/RJ; sign flips invariant. w2 entry edit [3,6]=5 reports R2 .0132830642853,D171,Rphi .6382588224 (not independently run by w1). No R2≤0; no finite-only Θ claim.

## 1. Baseline/invariants

K12 Phase44 witness; D=149; baseline R2=.0404289336148249,Rphi=.661998980404623,RJ=−.003234735523714,Rfull=−.065035952278. Target/Rfull order-invariant.

## 2. Search

- **All66 single swaps** (2.12s): best **swap [3,4]** → R2=.019390791170123656,Rphi=.6470151951342253,RJ=−.0209309321667; this is the best R2/RJ found by w1.
- Random120 perms (2.19s): best R2 .191692017213, best Rphi .613190414049; none beat swap.
- Greedy swap hillclimb (identity+4 random starts, per R2/Rphi/RJ, max8 sweeps, 141.41s): R2 best stays .019390791170 at order [0,1,2,4,3,5,6,7,8,9,10,11]; RJ best same −.020930932167; **Rphi best .597010956279** at order [0,1,2,5,6,4,3,7,8,9,10,11] (Rphi still above known n12 best .573899143626). No lower R2 from multistart swaps.
- All12 single coordinate sign flips + global negation: max abs diff vs baseline R2/Rphi/RJ = **0.0** (invariant).

## 3. Limits / files

No local K9/K12 entry or shear edits by w1 in Phase45 (lead/w2 reports edit [3,6]=5 → R2 .0132830642853,D171,Rphi .6382588224; not independently run here). R2/Rphi remain positive. `scripts/01_order_opt.py`; outputs `01_order_opt.json`,`summary.json`; `README.md`,`submission.md`,`submission.json`. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.
