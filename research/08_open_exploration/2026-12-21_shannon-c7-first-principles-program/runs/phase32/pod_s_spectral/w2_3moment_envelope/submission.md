# Phase 32 submission — 3-moment/skewness G3 envelope on n9 R2 baseline

**Worker:** c7-s-w2 (task-165, tree-6be26c8968d658d3).

## Setup/algorithm
Y=-ln C in [0,L3=ln3=1.098612288668]; G3(mu,m2,m3)=mu+ln min E[e^{-Y}] on [0,L3]
with E1=1,E[Y]=mu,E[Y²]=m2,E[Y³]=m3. Moment LP support<=4; dual cubic
q(y)<=e^{-y}.  Authoritative sharp G3 from **w3 exact Hermite two-point**; conservative
dual-adjusted total from **w5**.  My raw grid LP (`02_g3_raw.json`,
sum .027085378887) overestimated actual gaps at levels1,3 by ~8e-8 due dual tolerance;
**not used as valid bound — kept diagnostic only; corrected downward.**

## Support assumption
Actual baseline max Y=-ln C = .633691526292 < L3=1.098612289 (min C=.530629349>1/3);
Y in [0,L3] holds.  Moments from Phase31/32 provided values (m2=var+mu²,
m3=kappa3+3mu var+mu³); `01_moments3.json`.

## Sharp G3 values (w3 exact) and sums
levels G3 = [0, .002319436705825, .017264762491057, .000726520848139, 0,
.006774367226907, 0,0,0].
**sumG3_w3 = .027085087271928432**; **sumG3_w5adj = .02708505237420658**.
G3>=G2 and <=actual gap; levels1,3 equal actual; levels2,5 slightly below actual
(total deficits ~2.824e-5 vs actual .027113328867).

## Tests
R2=.006290758767103055; R_J=-.020822570099732207; c0=R2/9=.000698973196345.
- **(a) sumG3 >= -R_J=.020822570099732:** w3 margin **+.006262517172 >0 PASS**;
  w5 adj margin **+.006262482274 >0 PASS**.  R_J+sumG3=+.006262517172>0.
- **(b) sumG3 >= -R_J+R2=.027113328867:** w3 margin **-.000028241595 <0 FAIL**;
  w5 adj margin **-.000028276493 <0 FAIL**.  Full baseline R2 .006290758767 not
  certified; margin short2.824e-5.
- max certified c_env3=(sumG3+R_J)/9 = .000695835241 (w3), .000695832475 (w5 adj),
  below c0=.000698973196; c0 not certified.

## Conclusion/caveats
3-moment/skewness envelope **passes SigmaG3>=-R_J** and certifies R2≥~.0062625>0 at
the n9 R2-minimum K9, but falls short of full actual gap .02711333 and baseline R2
.00629076 by ~2.824e-5 (relaxation at 3-atom levels2,5).  All numeric; no exact
rational certificate; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_moments3.py`
- `outputs/01_moments3.json`, `02_g3_raw.json` (diagnostic, invalid as bound),
  `02_g3_grid_refine.json`, `03_summary.json` (authoritative summary/tests)
