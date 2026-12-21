# Phase 17 / Pod S / c7-s-w2 — n=6 non-product mixtures/perturbations at u1

**Write scope:** this directory only (`runs/17/pod_s_spectral/w2_mixture_optim/` relative campaign; actual `runs/phase17/pod_s_spectral/w2_mixture_optim/`).
No git/installs/pycache/other-pod writes.

## Result

**No mixture/perturbation below HxH found; no R_phi<=0.**  Baseline remains
HxH: `Rphi=.30498132590759086`, `R2=.16250242217730482`, per-coordinate
`c=.050830220984598475`, `c2=.027083737029550803`.  New non-product point `p_outer=uniform
on H6=ker(1,2,3,1,2,3)` (support16807, in P6 per w4) is much worse:
`Rphi=2.460887309353969`, `R2=2.3019114894321`, `c=.4101478848923282`,
`c2=.38365191490535006`, target1.8586183573165376, Ephi4.319505666670507.
Mixtures of HxH with another hyperplane product also increase strongly (below).

## Exact sparse6 evaluator

Copied/validated Phase16 `scripts/sparse6_lib.py`: for sparse p on Z7^6 enumerates each
x's ≤3^6=729 strong-product neighbours (W_xy>0) and computes all sequential conditional
groups q_i, C_i, phi(C_i), E_adj exactly.  Validated on HxH: Rphi/.R2 match additive
values within ~1e-13.  Runtime: ~10 s HxH support2401, ~20 s union4459, ~23 s union4753,
113 s p_outer support16807.  All values floating-point numerical.

## Mixture evaluations (exact)

1. **HxH vs QxH**, Q = uniform on hyperplane direction (1,2,4) (another P3 minimizer;
   QxH has same endpoints Rphi=.304981326/R2=.162502422):
   - `t=0.1`: `Rphi=.5708415937298037`, `R2=.35386434671281175`, c=.0951402656
   - `t=0.5`: `Rphi=.9556499593334999`, `R2=.7813056960494895`, c=.1592749932
   Supports union4459.  Strong increase; no dip.
2. **HxH vs QxQ**, t=0.5: `Rphi=1.0865731811755663`, `R2=.916789897740198`, support4753.
   Strong increase.
3. **HxH vs p_outer** (uniform H6, support16807⊃HxH): p_outer endpoint computed:
   Rphi2.460887309353969, R22.3019114894321.  Small-t mixture `p_t=(1-t)HxH+t p_outer`
   was launched (`scripts/01_key_points.py`; t=.02,.05) but had not completed at the
   lead wrap request; not included (no claim).  Given endpoint is ~8x baseline and
   Q-mixtures rise steeply, no lower candidate is indicated.
4. HxH baseline and p_outer full per-level rows are in `outputs/01_key_points.json`.

## Tangent/perturbation remarks

`p_outer-p0` feasibility is w4's (support16807 vs2401; z≥0 outside HxH; all cosets
equal W6 p_outer=θ^-6).  Uniform product-direction slopes quoted by w4 (~19.616 Rphi,
~5.122 R2) are positive; our finite mixture values are consistent with a strong increase.
No negative directional derivative or lower interior point was found.  Full small-t
p_outer derivative is not reported (evaluation incomplete).

## Files

- `scripts/sparse6_lib.py` (exact evaluator copy), `scripts/01_key_points.py`
  (HxH baseline constants, p_outer + small-t mixture evaluation),
  `scripts/02_q_mixtures.py` (QxH/QxQ mixtures).
- `outputs/01_key_points.json`, `outputs/01_hxh_q_mixtures.json`,
  `outputs/03_summary.json`.

No finite-only Theta(C7) claim; no uniform all-n bound.  Best candidate remains HxH; exact
missing object: a non-product n6 face point with lower Rphi/R2 (or Rphi<=0).
