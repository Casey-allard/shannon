# Phase 32 / Pod S / c7-s-w2 — sharp 3-moment/skewness envelope G3 on n9 R2 baseline

**Write scope:** this directory only (`runs/phase32/pod_s_spectral/w2_3moment_envelope/`).
No git/installs/pycache/other-pod writes.

## Definition/algorithm

`Y_i=-ln C_i in [0,L3]`, `L3=ln3=1.0986122886681098`; `g_i=E[Y]+ln E[e^{-Y}]`,
`R2=R_J+sum g_i`.  Given `mu=E[Y]`, `m2=E[Y^2]`, `m3=E[Y^3]`:
`Mmin(mu,m2,m3)=min{E[e^{-Y}]: support[0,L3], E1=1,E[Y]=mu,E[Y^2]=m2,E[Y^3]=m3}`,
`G3=mu+ln Mmin`.  Primal moment LP support<=4; dual cubic
`q(y)=lam0+lam1y+lam2y^2+lam3y^3 <= e^{-y}` on [0,L3]; complementary contacts
(extended Chebyshev {1,y,y^2,y^3,e^{-y}}).  **Authoritative sharp values supplied by
w3 exact Hermite two-point computation; w5 conservative dual-adjusted total;
our own raw grid LP was numerically over-optimistic (dual tolerance) and is kept
only diagnostic (`02_g3_raw.json`), NOT used as a valid bound.**

## Baseline moments and support assumption

Provided Phase31/32 moments from n9 R2-minimum K9; m2=var+mu²,
m3=kappa3+3 mu var+mu³.  Values (see `01_moments3.json`):
mu=[.430449407248,.201015804015,.510114940819,.200706920045,0,.313551501677,0,0,0];
var=[0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0];
kappa3=[0,.000480695426,-.012927569734,.000012313453,0,-.002744899079,0,0,0].
Support check: actual maximum Y=-ln C over all baseline C distributions is
**Ymax=.633691526292** < L3=1.098612289 (min C=.530629349 >1/3), so Y∈[0,L3]
holds (indeed with room to spare).

## Sharp G3 per level (w3 exact Hermite two-point; w5 dual-adjusted total)

| i | mu | var | G2 (Phase31) | G3 (w3 exact) | actual gap |
|---:|---:|---:|---:|---:|---:|
|0|.430449407|0|0|0|0|
|1|.201015804|.004798711|.001449770685|**.002319436706**|.002319436706|
|2|.510114941|.029922283|.009806298213|**.017264762491**|.017281463891|
|3|.200706920|.001457489|.000440203380|**.000726520848**|.000726528389|
|4|0|0|0|0|0|
|5|.313551502|.012613254|.003922265174|**.006774367227**|.006785899881|
|6,7,8|0|0|0|0|0|

**w3 exact sum G3 = 0.027085087271928432.**  **w5 conservative dual-adjusted sum
G3_adj = 0.02708505237420658.**  G3>=G2 and G3<=actual gap; at levels1 and3 G3
equals actual gap (to numerical precision); at 3-atom levels2 and5 G3 is slightly
below actual (deficits ~1.67e-5 and ~1.15e-5).

## Tests

Baseline `R2=.006290758767103055`, `R_J=-.020822570099732207`, `-R_J=.020822570099732`,
`c0=R2/9=.000698973196345`.

- **(a) SigmaG3 >= -R_J:** w3 lhs .027085087272 vs rhs .020822570100; **margin
  +.006262517172 >0 -> PASS**.  w5 adj margin **+.006262482274 >0 -> PASS**.
  Equivalently `R_J+SigmaG3 = +.006262517172` >0, so the 3-moment envelope DOES
  certify positivity of `R_J+SigmaG3` (a nontrivial lower bound on R2).
- **(b) full baseline R2 certification requires SigmaG3 >= -R_J+R2 = .027113328867:**
  w3 shortfall **-0.000028241595 <0 -> FAIL**; w5 adj shortfall **-0.000028276493
  <0 -> FAIL**.  (`R_J+SigmaG3=.006262517172` vs R2=.006290758767; short by
  2.824e-5.)
- Largest certified constant `c_env3=(SigmaG3+R_J)/9` = **.000695835241 (w3)** /
  **.000695832475 (w5 adj)** < c0=.000698973196; c0 not certified.

## Conclusion

3-moment/skewness envelope improves sharply over G2 and **passes SigmaG3>=-R_J**
(margin .0062625), certifying R2≥~.0062625>0 at the n9 R2-minimum K9.  It does NOT
reach the full actual sum of gaps .02711333 nor baseline R2 .00629076 (shortfall
~2.82e-5); the residual is exactly the moment-envelope relaxation at 3-atom levels
2 and5.  No finite-only Theta(C7) claim; no exact rational certificate.

## Files
- `scripts/01_moments3.py` (reproduces `01_moments3.json`; raw grid LP diagnostics in
  `02_g3_raw.json` / `02_g3_grid_refine.json` marked non-authoritative)
- `outputs/01_moments3.json`, `02_g3_raw.json`, `02_g3_grid_refine.json`,
  `03_summary.json` (authoritative w3/w5 values + tests)
