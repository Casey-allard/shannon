# Phase 13 submission — theta of m=5 line quotients Q_H

**Worker:** c7-s-w2 (task-110, tree-6be26c8968d658d3).

## Theta complete for all 14 reps

`Q_H=Cay(F7^5/H,S)`, `H=<v>`, `H∩D5={0}`, `D5={0,±1}^5`, `S=pi(D5\{0})` distinct in
`Z7^4`; `|V|=2401`.  Target `theta(C7)^5/7 = 57.42037978586719`,
`theta(C7)=3.317667207394095`.  Delsarte/Lovasz theta LP solved with HiGHS for every
orbit rep in `lead/outputs/m5_line_orbits.json`.

**12 theta-tight reps** (all `theta=57.420379785867...`):
`(0,0,1,2,3),(1,1,1,1,2),(1,1,1,1,3),(0,0,1,1,2),(0,1,1,1,2),(0,1,1,1,3),
(1,1,1,2,2),(1,1,1,3,3),(0,1,1,2,2),(1,1,1,2,3),(0,1,1,2,3),(1,1,2,2,3)`.

**Only two non-tight:**
- `(0,0,0,1,2)`: degree188, `theta=36.51728326918375` (= `theta(C7)^3` numerically);
- `(0,0,1,1,3)`: degree224, `theta=54.99651823704445`.

| rep | deg | theta | theta-tight? | dual gap |
|---|---:|---:|---|---:|
|(0,0,0,1,2)|188|36.517283269184|no|5.4e-13|
|(0,0,1,2,3)|242|57.420379785867|yes|5.0e-13|
|(1,1,1,1,2)|226|57.420379785867|yes|2.6e-13|
|(1,1,1,1,3)|240|57.420379787404|yes|7.9e-10|
|(0,0,1,1,2)|206|57.420379785867|yes|5.7e-13|
|(0,0,1,1,3)|224|54.996518237044|no|1.5e-13|
|(0,1,1,1,2)|218|57.420379785867|yes|4.3e-13|
|(0,1,1,1,3)|236|57.420379785867|yes|4.2e-13|
|(1,1,1,2,2)|234|57.420379785868|yes|2.2e-12|
|(1,1,1,3,3)|238|57.420379785893|yes|2.5e-11|
|(0,1,1,2,2)|230|57.420379785867|yes|6.4e-13|
|(1,1,1,2,3)|242|57.420379785857|yes|1.7e-11|
|(0,1,1,2,3)|242|57.420379785867|yes|6.3e-13|
|(1,1,2,2,3)|242|57.420379785868|yes|7.8e-14|

`(1,1,1,1,3)` has the largest tolerance deviation `1.5e-9`; tight classification is
`|theta-target|<1e-8`.  All exact LP values are in `outputs/01_theta_m5.json`.

## Theta' status

**Not obtained for any m=5 rep.** Dense Schrijver LP (2401 inequalities x1201 variables)
and a violated-cut-generation variant were both too heavy and were stopped at lead
wrap-up; no theta' values/counts are claimed.  Phase12 showed theta' can be strictly
below theta even for a theta-tight rep, so m=5 theta' count remains open.  Script
`02_theta_prime_m5.py` is included for future runs but has no output file.

## Verification details

- Quotients built from D5; `H∩D5={0}`, `0∉S`, S symmetric, degrees
  188,242,226,240,206,224,218,236,234,238,230,242,242,242 (sum sizes of 14 orbits).
- Fourier spectra for all 2401 characters: lambda0=degree, max |imag|≤1.94e-13,
  distinct counts 21..174; full data per rep in output.
- LP: variables `y0` + 1200 pair values `F(k)=F(-k)`; constraints sum and edge cosine
  sums; objective `2401*y0`.  Equivalent to the full 2401x2401 translation-averaged theta
  SDP.  HiGHS optimal all; primal/dual gaps ≤7.92e-10, mostly ~1e-12.  Calibration of the
  same LP formulation on m=3/m=4 was done in Phase12 (`5.21675475274` / `17.307456172`).
- **Numerical only:** float LP values; no exact algebraic theta or rational dual
  certificate; matching `theta^5/7` is within LP tolerance, not exact proof.

## Multiplicativity and covering

- Q_H Cayley ⇒ vertex-transitive; theta multiplicative under strong product for
  vertex-transitive graphs, so `theta(Q_H^2)=theta(Q_H)^2` exactly for all14 reps (squares
  of table values; no huge LP).
- `alpha^H(C7^{5n})=7^n alpha(Q_H^n)` (lift/descent with `H∩D5={0}`), hence
  `Theta(Q_H)≤Theta(C7)^5/7`.  This is a Theta relation, not a theta identity.
- Conditional only: if any of the 12 theta-tight Q_H is Theta-tight, then
  `Theta(C7)^5≥7Theta(Q_H)=theta(C7)^5 ⇒ Theta(C7)=theta(C7)`.  No finite-only C7 claim;
  theta-tightness of Q_H is open.

## Files

- `scripts/m5_lib.py`, `scripts/01_theta_m5.py`, `scripts/02_theta_prime_m5.py`
- `outputs/01_theta_m5.json`
