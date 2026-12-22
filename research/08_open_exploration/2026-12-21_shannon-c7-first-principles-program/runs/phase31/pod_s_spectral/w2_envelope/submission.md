# Phase 31 submission — sharp bounded-variable envelope G(mu,var) on baseline n9 K9

**Worker:** c7-s-w2 (task-162, tree-6be26c8968d658d3).

## Envelope
Y=-ln C in [0,L=ln7], fixed mean mu, variance v: G(mu,v)=mu+ln min E[e^{-Y}]
(moment LP support<=3; dual quadratic q<=e^{-y}).  At baseline points minimizer is the
two-point distribution {a,L} with a=mu-v/(L-mu), p_L=(mu-a)/(L-a); tangent quadratic q
certifies sharpness (min(f-q)~1e-16 on grid; dual feasible).  G>=0; G<=actual gap.

## Baseline moments (n9 R2-min K9, Dsize39)
R2=.006290758767103055, R_J=-.020822570099732207, target1.649547815036809,
sum mu=1.655838573803912, sum actual gaps g_i=R2-RJ=.027113328866835.
| i | mu | var | G | actual g |
|---:|---:|---:|---:|---:|
|0|.430449407|0|0|0|
|1|.201015804|.004798711|.001449770685|.002319436706|
|2|.510114941|.029922283|.009806298213|.017281463891|
|3|.200706920|.001457489|.000440203380|.000726528389|
|4|0|0|0|0|
|5|.313551502|.012613254|.003922265174|.006785899881|
|6,7,8|0|0|0|0|

## Sum/tests — both FAIL
**SigmaG=0.015618537452138898**.
- (a) SigmaG >= -R_J (c=0): RHS .020822570099732, margin **-0.005204032648<0 FAIL**.
- (b) SigmaG >= -R_J+c0*n with c0=R2/n=.000698973196345 (c0*n=R2=.006290758767103):
  RHS .027113328866835, margin **-0.011494791414696<0 FAIL**.
- Optimal envelope constant c_env=(SigmaG+R_J)/n=**-0.00057822584973259<0**.
Mean+variance marginals alone cannot certify R_J<=R2 (let alone baseline R2) on this
n9 K9; actual gaps exceed the sharp lower bounds.

## Caveats
Computations numeric (double; LP grids/tangent checks); no exact rational certificate.
Baseline moments derived from Phase29/30 D-trie K9; no finite-only Theta(C7) claim.

## Files
- `scripts/01_envelope.py`
- `outputs/01_baseline_moments.json`, `02_envelope_baseline.json`, `03_summary.json`
