# Phase 18 / Pod S / c7-s-w2 — R_J and R_full on the n=6 u1 face

**Write scope:** this directory only (`runs/phase18/pod_s_spectral/w2_n6_rj_rfull/`).
No git/installs/pycache/other-pod writes.

## Outcome

**No point below HxH and no R_J/R_full <=0 found.**  At HxH (n=6 product of n=3 H
hyperplane uniforms) both Jensen/Renyi-2 level bounds and full-row collision bound
give exactly the expected values:

- `R_J = Σ_i −ln(E C_i) − target = 0.16250242217727662`
- `R_full = −ln C_full − target = 0.16250242217738253`
- `R2 = Σ_i E[−ln C_i] − target = 0.1625024221773248`, target=`0.9000740940114078`
- `C_full=0.34556431030135015`; `E_C=[.587847182779,1,1,.587847182779,1,1]`.
This verifies `R_J=R_full=R2=.162502422177` at HxH (per-coordinate c=.02708373703).

## Fast exact evaluator

`scripts/eval6.py` is a sparse exact n=6 evaluator (neighbour enumeration `<=3^6=729`,
chunk-vectorized neighbour generation) extended to compute `E_C_i`, `C_full`,
`R_J`, `R_full` (and `R2`).  No phi/entropy loops, so HxH runtime is **0.93 s**
(vs ~10s Phase16/17 phi evaluator) and p_outer (support16807) is **7.4 s**.

Validations:
- HxH values match Phase16/17 additive expectations to <1e-13.
- H n3: R_J=.08125121108865752, R_full=.08125121108865285 (2x = HxH).
- `p1^⊗6` (support15625, direct fast_ec 7.08s): R_J=1.229999420399936,
  R_full=1.2299994204000297; exactly `6 × p1_n1` (p1_n1 R_J=.2049999034,
  R_full=.2049999034) — product additivity verified.

## p_outer and ray p_t=(1-t)HxH + t p_outer

`p_outer` = uniform on `H6=ker(1,2,3,1,2,3)` (support16807, P6 per w4).
Evaluated exact with fast_ec:

```
p_outer: R_J=2.2391122639650147, R_full=2.184750497753595, R2=2.3019114894320998
```

Ray values (all strictly above HxH; t=1 matches p_outer):

| t | R_J | R_full | R2 | c_J=R_J/6 |
|---:|---:|---:|---:|---:|
|0.001|0.16465422910480143|0.1629462222899114|0.16528311191893663|.02744237152|
|0.01|0.18407581149824193|0.1671092111635437|0.19033137957896362|.03067930192|
|0.1|0.3837780328668672|0.22584402278270255|0.4422054631525494|.06396300548|
|0.5|1.3642359446505747|0.9111024714815994|1.5113833345632595|.22737265744|
|1.0|2.2391122639650147|2.184750497753595|2.3019114894320998|.37318537733|

Secant slopes at t=.001/.01/.1: `dR_J/dt = 2.1518, 2.1573, 2.2128`; `dR_full/dt =
0.4438, 0.4607, 0.6334` — both **positive** (ray rises immediately; no decrease near
HxH).  Note R_J≤R2 as required by Jensen.

## Other

No other mixtures were evaluated for R_J/R_full before wrap; Phase17 QxH/QxQ mixtures
were evaluated only for Rφ/R2 (all above HxH).  All values are floating point numerical;
no exact rational certificates; no finite-only Theta(C7) claim and no all-n bound proved.
Best candidate remains HxH.

## Files

- `scripts/eval6.py`, `scripts/01_validate_and_ray.py`
- `outputs/01_validate_ray.json`, `outputs/02_summary.json`
