# Phase 21 / Pod S / c7-s-w2 — full 586-orbit Handelman LP; Farkas, rational rounding, slack

**Write scope:** this directory only (`runs/phase21/pod_s_spectral/w2_gram_or_dual/`).
No git/installs/pycache/other-pod writes.

## Headline

Full degree≤3 Handelman **orbit-sum evaluation LP** on 140 random positive points of P3
(586 nonnegative orbit variables, w4 orbit data read-only): `M c = q, c>=0` is
**INFEASIBLE**; a Farkas dual y was extracted and **a denominator-1000 rational rounding**
of it has robust margins:
`q·y=-0.0012239837042946622`, `min(M^T y)=+1.1843951790732696e-09`, max|y|=1,
`||y||_1=108.266`.  A simple `sign(y)` vector **fails** (`min M^T y=-4`, q·y=-5.05), so
the rounded 3-decimal vector (not pure ±1) is the simplest found certificate.

**Interval/error bound:** if exact `A~,q~` satisfy entrywise `|A~-A|<=eps_A`,
`|q~-q|<=eps_q` with `eps_q < |q·y|/||y||_1 = 1.13053378e-05` and
`eps_A < min(M^T y)/||y||_1 = 1.09396780e-11`, then the same rational y certifies
`M~c=q~,c>=0` infeasible.  Our double-precision evaluation is expected well inside these
tolerances (~1e-12 or smaller), but this is a floating evaluation of random sample
points and q (not an exact rational sample system), so this is a **robust numerical
obstruction to the degree-3 Handelman ansatz**, not a formal global proof.

## Sample system

- Orbit data: w4 `orbits_degree0123_members.json.gz` (read-only), 586 orbits counts
  [1,1,20,564], 6,784,540 degree-3 monomials.
- 140 random positive affine-face points `p=u+alpha Qz` (`Q=null_space(W)`343x218;
  min p>=1e-5/1e-4, renormalized if needed).  A shape140x586, rank(A)=137 (tol1e-9).
- q=L_{C0*}(p)=1−lnC0−C_full/C0−target at C0*=.40488174868787347; **actual q range
  [1.2514463017588375, 1.2658222974420497]** (random boundary-near face points; earlier
  draft misquoted the degree2 H/uniform range here — corrected).
- Primal HiGHS `M c=q, c>=0`: infeasible (status2/model_status8).
- Farkas original y (|y|≤1): `q·y=-0.001307884884198529`, `min(M^T y)=-8.7e-19`.

## Rational rounding / sign test / slack LPs (`outputs/03_farkas_round.json`, `04_farkas_slack.json`)

- **y rounded to denominator1000**: integer vector `y_num` (|y|<=1) gives
  `q·y=-0.0012239837042946622 <0`, `min M^T y=+1.1843951790732696e-09 >0`.
- **sign(y)**: q·y=-5.0477842 but `min M^T y=-4.0` → not a valid Farkas vector.
- **Exact uniform slack** `A c + t·1 = q`, c>=0, t free, maximize t: **t*=-0.36149809548683476**
  (HiGHS optimal; a negative t, i.e. Ac overestimates q by .3615 uniformly).
- `A c + t1 <= q` maximize t: t*=1.2514463017588375 (=min q, attained at c=0; trivial).
- `A c - t1 >= q` maximize t: unbounded (overfit).
- **Minimax residual** `min_{c>=0} max_i |(Ac)_i-q_i|`: **s*=2.1815550223646332e-05**
  (HiGHS optimal) — no exact nonnegative fit; smallest uniform residual ~2.18e-5.

## Degree-2 / other status

Degree-2 orbit LP (22 vars,39 samples) also infeasible, Farkas q·y=-.86952695756
(`01_degree2_handelman.json`) — superseded by full586 result.
No Gram/SOS SDP run; no degree-4 Handelman; no certificate of Q>=0; no counterexample
(Phase20 numeric min +.0022247375 at H).  Remaining: degree-4/higher multipliers or
coordinate-symmetry block Gram SDP; or exact rational sample system to formalize the
interval bound into a rigorous certificate.

## Files
- `scripts/01_degree2_handelman.py`, `scripts/02_handelman586.py`
- `outputs/01_degree2_handelman.json`, `02_handelman586.json`, `03_farkas_round.json`,
  `04_farkas_slack.json`, `handel586_A140.npy`, `handel586_q140.npy`

No finite-only Theta(C7) claim; no all-n proof.
