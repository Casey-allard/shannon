# Phase 17 submission — n=6 non-product mixtures/perturbations of HxH

**Worker:** c7-s-w2 (task-121, tree-6be26c8968d658d3).

## Baseline and key non-product point

- Baseline **HxH**: `Rphi=.30498132590759086`, `R2=.16250242217730482`,
  `c=.050830220984598475`, `c2=.027083737029550803` (verified additive and direct
  sparse-n6 evaluator).
- **p_outer = uniform on H6=ker(1,2,3,1,2,3)** (support16807, P6 per w4):
  **Rphi=2.460887309353969**, **R2=2.3019114894321**, c=.4101478848923282,
  c2=.38365191490535006, target1.8586183573165376, Ephi4.319505666670507.
  Far above HxH; not a lower candidate.
- Exact sparse evaluator (`sparse6_lib.py`, copy of Phase16) validated on HxH and used
  for p_outer (113 s, support16807) and mixtures.

## Mixtures of HxH with another hyperplane product

Q = uniform on hyperplane direction (1,2,4); Q and H are both P3 minimizers
(Rphi=.15249066 each), so endpoints HxH and QxH (or QxQ) both have Rphi=.304981326,
R2=.162502422.

| mixture | t | Rphi | R2 | support |
|---|---:|---:|---:|---:|
| (1-t)HxH + t QxH |0.1|.5708415937298037|.35386434671281175|4459|
| (1-t)HxH + t QxH |0.5|.9556499593334999|.7813056960494895|4459|
| (1-t)HxH + t QxQ |0.5|1.0865731811755663|.916789897740198|4753|

All strongly above baseline (no dip); no lower interior point.

## Incomplete at wrap

Small-t mixtures `(1-t)HxH + t p_outer` at t=.02,.05 were launched in
`scripts/01_key_points.py` but not completed before the lead wrap request; no values are
claimed.  p_outer endpoint is already ~8x baseline; Q-mixtures rise steeply.

## Conclusion / caveats

No candidate below `Rphi=.30498132590759086` / `R2=.16250242217730482`; no `Rphi<=0`.
All values are floating-point numerical (no exact rational/algebraic certificates).
No finite-only Theta(C7) claim; no all-n positive bound proved.  Best known point remains
HxH; missing: a non-product n6 face point with lower Rphi/R2 or an all-n proof.

## Files

- `scripts/sparse6_lib.py`, `scripts/01_key_points.py`, `scripts/02_q_mixtures.py`
- `outputs/01_key_points.json`, `outputs/01_hxh_q_mixtures.json`, `outputs/03_summary.json`
