# Phase 59 submission (partial at wrap) — n21 D141-family cross-check

**Worker:** c7-s-w2 (task-237, tree-6be26c8968d658d3).

## Primary family D141⊕K6min + H3 shear
K21=(K18_i|s_i e1)i1..7+(0_18|L3), s∈F7^7. **s=0: D4653,
Rphi=1.0185913755017753,R2=.5947952367195848,RJ=.4954854610518762,
Rfull=.08212047282792811,Ea=6.346920952313383,target=3.7374644105426595,
Cfull=.021936905378639963**; additive match .8661007125431222+.152490662954.
**171 total evals (s0+170 support≤2 nonzero),47.0s** before wrap; partial of577
support≤2 candidates. **Best Rphi stays s=0**; best sampled R2
**.5441249472285095 at s=[0,0,0,0,4,6,0]** (Rphi not logged, ≥best).
No Rphi below additive s0/global n21 .998936099358/n18 .859365582278/n12
.569253308208; no Rphi≤0.

## Not run due wrap
(b) D141⊕H3² shear n21; (c) D141⊕K6star/K6bestR2/D141×n9bestRphi shear n21; (d)
random thousands/low-syndrome/local neighborhoods/local orders/full witness
verification. Coverage is primary171 evals only.

## Caveats
Partial; no global-min/counterexample claim; all numeric double; no exact
certificate; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_crosscheck.py`
- `outputs/01_crosscheck_partial.json`, `02_summary.json`, `run.log`
