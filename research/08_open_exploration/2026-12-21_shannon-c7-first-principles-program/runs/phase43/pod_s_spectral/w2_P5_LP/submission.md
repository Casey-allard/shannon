# Phase 43 submission — P5 highspy attempts corrected; no vertex at wrap

**Worker:** c7-s-w2 (task-198, tree-6be26c8968d658d3).

## Bug/correction
highspy 1.16.1 available.  Initial attempts used CSR indptr with kColwise →
passModel error/kModelEmpty (**model-building bug, not LP solve**).  Fixed with
`AC=A.tocsc()`; corrected model A5=3125×16807,nnz759375,b=θ^-5 ones,p≥0 built.
Known line L=[1,2,3,0,0] validated: support2401,R2=1.488450032658642,
Rphi=1.6323564451156616,RJ=1.488450032658477,Rfull=1.488450032658581.

## Corrected attempts (all kTimeLimit)
1. default dual simplex, presolve on, time_limit45s, unit Gaussian: **kTimeLimit**
   51.2s, nit3580; incomplete p Ares4.232,sum8727.99,support1172,maxp102.16 —
   not feasible/not vertex/not evaluated.
2. solver='ipm', presolve on, time_limit45s, unit Gaussian: **kTimeLimit**
   45.26s, IPM it7; incomplete Ares2.64e−6,sum1.009796, all16807 positive —
   not basic/vertex/not evaluated.
3. dual presolve off was running at wrap and killed; no saved result.
**0 P5 vertices found/evaluated; 0 mixtures; no vertex R2/Rphi.**

## Read-only baselines (lead w3/w4)
H×p2 product **R2=.392719957,Rphi=.584176014,support1029** (best known);
p1^5 R2=1.319815131,Rphi=1.639784661,support3125; w4 line best R2=1.286922578
([0,1,3,2,2])/Rphi=1.486162931 ([1,3,2,2,2]); pair mixtures humps.  Our line
L=[1,2,3,0,0] R2=1.48845/Rphi1.63236 worse.  No lower than product .392720/.584176;
no R2/Rphi≤0 found.

## Coverage/caveats
2 corrected time-limited attempts (incomplete points), initial invalid kModelEmpty
attempts documented; 0 vertices/0 mixtures; no more runs per wrap.  No finite-only
Theta(C7) claim; all numeric.

## Files
- `scripts/01_highspy_P5.py`
- `outputs/01_highspy_P5.json`, `02_summary.json`, `run.log`
