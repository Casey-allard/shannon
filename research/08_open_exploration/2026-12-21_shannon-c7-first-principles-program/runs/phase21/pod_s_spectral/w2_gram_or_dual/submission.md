# Phase 21 submission — full 586-orbit Handelman LP; rational Farkas/interval bound; slack

**Worker:** c7-s-w2 (task-132, tree-6be26c8968d658d3).

## Full 586-orbit result (w4 orbit data, read-only)
- 140 random positive affine-face P3 samples; A 140×586 rank137; q=L_{C0*}(p) range
  [1.2514463017588375,1.2658222974420497].
- Primal `M c=q, c≥0`: **INFEASIBLE** (HiGHS).
- Farkas raw y: q·y=-0.001307884884198529, min(Mᵀy)=-8.7e-19, max|y|=1.
- **Rounded y at denominator1000** (`03_farkas_round.json`, integer y_num):
  **q·y=-0.0012239837042946622**, **min(Mᵀy)=+1.1843951790732696e-09**, max|y|=1,
  ||y||₁=108.266.
- **Error/interval bound:** if exact sample values differ entrywise by eps_A, eps_q with
  eps_q < |q·y|/||y||₁ = **1.13053378e-05** and eps_A < min(Mᵀy)/||y||₁ =
  **1.09396780e-11**, the same rational y certifies exact sampled infeasibility.  Double
  evaluation expected within tolerances (~1e-12) but sample points/q are floating, so
  this is a robust numerical obstruction to the degree-3 Handelman ansatz, not a formal
  rational certificate for exact algebraic samples.
- **sign(y) fails**: q·y=-5.0478 but min(Mᵀy)=-4.0.  Rounded 3-decimal vector is not pure
  ±1 but is a valid Farkas vector.

## Slack / dual objective LPs (`04_farkas_slack.json`)
- exact uniform slack `A c + t·1 = q`, c≥0, t free max t: **t*=-0.36149809548683476**
  (negative; Ac=q+0.3615 uniformly).
- underfit `A c + t·1 <= q` max t: t*=1.2514463017588375 (=min q, c=0 trivial).
- overfit `A c - t·1 >= q` max t: unbounded.
- **minimax residual** min_{c≥0} max_i |(Ac)_i-q_i|: **s*=2.1815550223646332e-05**
  (no exact nonnegative fit; smallest uniform residual ≈2.18e-5).
- Degree-2 LP also infeasible (Farkas q·y=-.86952695756); superseded by 586 result.
- No Gram/SOS SDP; no degree-4 Handelman; no certificate Q≥0; no counterexample; Phase20
  min remains +.0022247375 at H.  y shared in output `03_farkas_round.json`.

## Files
- `scripts/01_degree2_handelman.py`, `scripts/02_handelman586.py`
- `outputs/01_degree2_handelman.json`, `02_handelman586.json`, `03_farkas_round.json`,
  `04_farkas_slack.json`, `handel586_A140.npy`, `handel586_q140.npy`

No finite-only Theta(C7) claim; no all-n proof.
