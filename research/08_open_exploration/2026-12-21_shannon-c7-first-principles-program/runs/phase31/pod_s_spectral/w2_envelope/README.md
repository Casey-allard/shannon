# Phase 31 / Pod S / c7-s-w2 — sharp bounded-variable Jensen-gap envelope G(mu,var)

**Write scope:** this directory only (`runs/phase31/pod_s_spectral/w2_envelope/`).
No git/installs/pycache/other-pod writes.

## Envelope definition/algorithm

For `Y=-ln C in [0,L]`, `L=ln7=1.945910149055`, fixed mean `mu=E[Y]` and variance
`v=Var(Y)`, the sharp lower bound on the Jensen gap
`g=E[Y]+ln E[e^{-Y}]` is

```
G(mu,v)=mu+ln M_min(mu,v),
M_min(mu,v)=min{ E[e^{-Y}]: Y in [0,L], E[Y]=mu, Var(Y)=v }.
```

Primal is a 3-moment LP on [0,L] (extremal support ≤3); equivalently dual to maximizing
`a+b mu+c(mu^2+v)` over quadratics `q(y)=a+by+cy^2 <= e^{-y}` on [0,L].  We solved
grid moment LPs and, at the baseline points, obtained the exact two-point optimizer
`{a,L}` with `a=mu - v/(L-mu)`, `p_L=(mu-a)/(L-a)`:
`M_min=p_a e^{-a}+p_L e^{-L}`.  Sharpness is certified by the tangent quadratic
`q(y)=e^{-a}-e^{-a}(y-a)+c2(y-a)^2` with
`c2=(e^{-L}-e^{-a}+e^{-a}(L-a))/(L-a)^2`, which satisfies q<=e^{-y} on [0,L]
(grid min f−q ~1e-16) and touches at a (tangent) and L; weak duality gives the lower
bound and the two-point distribution attains it.  Feasibility domain
`0<=v<=mu(L-mu)`; G>=0 always (Jensen).  At v=0, G=0.

## Baseline per-coordinate moments (n9 R2-minimum K9, Phase30)

K9 rows `[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]`
(Dsize39); `Y_i=-ln C_i`.  R2=.006290758767103055, R_J=-.020822570099732207,
target=1.649547815036809; `sum mu_i = R2+target = 1.655838573803912`;
`sum actual gaps g_i = R2-R_J = .027113328866835`.

| i | mu | var | EC | G(mu,v) | actual gap g=mu+lnEC |
|---:|---:|---:|---:|---:|---:|
|0|.430449407|0|.650216817|0|0|
|1|.201015804|.004798711|.819798773|**.001449770685**|.002319436706|
|2|.510114941|.029922283|.610892988|**.009806298213**|.017281463891|
|3|.200706920|.001457489|.818746807|**.000440203380**|.000726528389|
|4|0|0|1|0|0|
|5|.313551502|.012613254|.735823056|**.003922265174**|.006785899881|
|6,7,8|0|0|1|0|0|

All G>=0 and G<=actual gap g_i; dual q feasible (min f−q ~ -3e-17..+8e-17) at
all four nondegenerate levels; baseline distribution has two-point extremizers
`{a,L}` with a=.198266,.489275,.199872,.305824 and p_L=.001574,.014307,.000478,.004711.

## Sum and tests (the key negative result)

`SigmaG = 0.015618537452138898`; `sum actual gaps = 0.027113328866836`.

- (a) `SigmaG >= -R_J` (c=0, i.e. certify R_J<=R2):
  RHS `-R_J=.020822570099732`; **margin = -0.005204032647593 <0 -> FAIL**.
- (b) `SigmaG >= -R_J + c0*n` with `c0=R2_baseline/n = .000698973196345` and
  `c0*n=R2=.006290758767103`; RHS `=.027113328866835`; **margin = -0.011494791414696
  <0 -> FAIL**.  Equivalently the envelope lower bound accounts for only
  .01561854 of the actual gap .02711333 (shortfall .01149479).
- Optimal envelope constant `c_env=(SigmaG+R_J)/n = -0.00057822584973259` is NEGATIVE:
  mean+variance marginals alone cannot certify even R_J<=R2 on this baseline.

Conclusion: the bounded-variable mean/variance envelope is strictly too weak at the
n9 R2-minimum K9; higher moment information (e.g. full EC distribution / Ephi) is
required.  No finite-only Theta(C7) claim; all numeric.

## Files
- `scripts/01_envelope.py`
- `outputs/01_baseline_moments.json`, `02_envelope_baseline.json`, `03_summary.json`
