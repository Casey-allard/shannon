# Phase 53 submission — n21 18+3 shears from D141-based n18 records; no Rphi improvement

**Worker:** c7-s-w2 (task-228, tree-6be26c8968d658d3).

## Construction
K21 rows `(K18_i|s_i e1)i1..6`+(0_18|L3); s∈F7^6; D21(s)=D18×0 ∪ block
syndrome products for d3=±v. Primary witness K21 rows rank7,hitting all823542
nonzero/0bad,D4653 (full rows in `02_witness.json`).

## Primary D141⊕K6min
s=0: **D4653,Rphi=1.0185913755017753,R2=.5947952367195848,
RJ=.4954854610518762,Rfull=.08212047282792811,Ea=6.346920952313383,
target=3.7374644105426595,Cfull=.021936905378639963** (equals additive
.866100712543+.152490662954 to5e−15).
97 evals12.8s: 37 sparse support≤1 +60 random +hill; **best Rphi stays s=0**;
no shear lowered Rphi; no n21 below additive1.0185914; no Rphi<.569253/≤0.

## Other n18 records (same shear)
- D141⊕K6star: D4653,Rphi1.049938549618,R2.453587554745,RJ.329196321642,
  Rfull.082120472828,Ea6.346920952313,target3.737464410542,Cfull.021936905379;
  66 evals best Rphi s0 unchanged.
- D141⊕K6bestR2: D4653,Rphi1.049166021341,R2.444795878995,RJ.338025526258,
  Rfull.082120472828,Ea6.346920952313,target3.737464410543,Cfull.021936905379;
  66 evals best Rphi s0 unchanged.
- D141⊕two_lines: D3807,Rphi1.026725297061,R2.585342868947 baseline only
  (samples still running at wrap).
- n9phi²: not run before wrap.

## Coverage/caveats
Primary97 evals; others66; not exhaustive117649 s; no n21 local order/permutation
search; no general twists beyond s_i e1; no mixtures; two_lines/n9phi² incomplete.
**No Rphi below .569253308208 or ≤0, no n21 lower than additive1.0185914.**
No global-minimum/counterexample claim; all numeric double; no exact certificate;
no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_n21_families.py`
- `outputs/01_n21_families.json`, `02_witness.json`, `03_summary.json`, `run.log`
