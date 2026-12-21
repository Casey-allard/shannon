# Phase 18 submission — R_J and R_full at n=6 from HxH

**Worker:** c7-s-w2 (task-124, tree-6be26c8968d658d3).

## Result: HxH remains best; no R<=0 or below-HxH

At HxH:
- `R_J = Σ_i −ln(E C_i) − target = 0.16250242217727662`
- `R_full = −ln C_full − target = 0.16250242217738253`
- `R2 = 0.1625024221773248`, target `0.9000740940114078`, `C_full=.34556431030135015`,
  `E_C=[.587847182779,1,1,.587847182779,1,1]`.
So R_J=R_full=R2=.162502422177 per 6 coordinates, c=.02708373703.

## Evaluator and validations

`scripts/eval6.py` exact sparse n6 evaluator with chunk-vectorized neighbours, computing
E_C_i, C_full, R_J, R_full, R2.  HxH runtime0.93 s, p_outer support16807 runtime7.4 s.
- HxH matches additive Phase16/17 values to <1e-13; H n3 R_J=.08125121108865752,
  R_full=.08125121108865285 (2x = HxH).
- `p1^⊗6` (support15625, direct7.08s): R_J=1.229999420399936, R_full=1.2299994204000297
  = 6× p1 n1 (.2049999034 each) — product additivity verified.

## p_outer = uniform on H6=ker(1,2,3,1,2,3), support16807

`R_J=2.2391122639650147`, `R_full=2.184750497753595`, `R2=2.3019114894320998` — far
above HxH (matches lead/w1 values).

## Ray p_t=(1-t)HxH+t p_outer

| t | R_J | R_full | R2 |
|---:|---:|---:|---:|
|0.001|.16465422910480143|.1629462222899114|.16528311191893663|
|0.01|.18407581149824193|.1671092111635437|.19033137957896362|
|0.1|.3837780328668672|.22584402278270255|.4422054631525494|
|0.5|1.3642359446505747|.9111024714815994|1.5113833345632595|
|1.0|2.2391122639650147|2.184750497753595|2.3019114894320998|

Secant slopes at .001/.01/.1: dR_J/dt=2.1518,2.1573,2.2128; dR_full/dt=.4438,.4607,.6334
— positive; ray increases monotonically, no dip below HxH.  R_J≤R2 (Jensen) confirmed.

## Caveats

No other mixtures evaluated for R_J/R_full; QxH/QxQ from Phase17 only had Rφ/R2.
All values floating-point numerical; no exact certificates; no logical proof for all n;
no finite-only Theta(C7) claim.  No candidate with R_J/R_full<=0 or below HxH.

## Files

- `scripts/eval6.py`, `scripts/01_validate_and_ray.py`
- `outputs/01_validate_ray.json`, `outputs/02_summary.json`
