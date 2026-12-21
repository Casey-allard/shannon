# Phase 12 submission — theta of m=4 line quotients Q_H

**Worker:** c7-s-w2 (task-105, tree-6be26c8968d658d3).

## Resolution of the five/six discrepancy

Independently computed **Lovasz theta** and **Schrijver theta'** for all eight line-orbit
representatives of `Q_H=C7^{boxtimes 4}/H` (`H=<v>≤F7^4`, `H∩D4={0}`, `D4={0,±1}^4`,
`S=pi(D4\{0})` distinct cosets in `Z7^3`, degree=|S|).

**Six reps are theta-tight**:
`(0,1,2,3),(1,1,1,2),(1,1,1,3),(0,1,1,2),(1,1,2,2),(1,1,2,3)`, all
`theta=17.3074561721845...=theta(C7)^4/7`.
**Five reps are theta'-tight** (same list without `(0,1,1,2)`).
Genuine theta non-tight reps are only:
`(0,0,1,2)` `theta=11.0069156990180`; `(0,1,1,3)` `theta=16.5768640430461`
(theta' values `15.3670249893239`).
The lead's `17.180196128` and `15.367024989` are exactly our **Schrijver theta'** for
`(0,1,1,2)` and `(0,1,1,3)`: theta' adds `f(x)>=0`; the Lovasz theta LP does not.  The
memo's "five theta-tight" is therefore the theta' count (matches independent w1/w5).

## Full table

| rep | degree | theta | theta' | theta tight | theta' tight |
|---|---:|---:|---:|---|---|
| (0,0,1,2) | 62 | 11.006915699018 | 11.006915699018 | no | no |
| (0,1,2,3) | 80 | 17.307456172185 | 17.307456172185 | yes | yes |
| (1,1,1,2) | 72 | 17.307456172184 | 17.307456172185 | yes | yes |
| (1,1,1,3) | 78 | 17.307456172185 | 17.307456172184 | yes | yes |
| (0,1,1,2) | 68 | **17.307456172185** | 17.180196127587 | **yes** | no |
| (0,1,1,3) | 74 | **16.576864043046** | 15.367024989324 | no | no |
| (1,1,2,2) | 76 | 17.307456172185 | 17.307456172184 | yes | yes |
| (1,1,2,3) | 80 | 17.307456172184 | 17.307456172185 | yes | yes |

Target `theta(C7)^4/7=17.307456172184548`; theta(C7)=3.317667207394095.

## Graph/spectrum/S verification

- `H∩D4={0}` verified for all reps; `0∉S`, S symmetric, |S|=degree = 62,80,72,78,68,74,76,80
  (matches lead degree list; pi is not injective on D4, so degrees vary).
- Full 343x343 adjacency matrices built from S: symmetric, zero diagonal, row sums equal
  degree; numpy eigenvalues agree with Fourier formula `lambda_k=sum_s omega^{k.s}` to
  max abs diff ≤2e-13 (all imaginary parts ≤9e-14).
- Spectrum min/max: (62,-17.8407,62),(80,-22.6523,80),(72,-14.7506,72),
  (78,-15.4155,78),(68,-19.4446,68),(74,-21.0484,74),(76,-13.9487,76),
  (80,-17.2174,80).  Full per-rep spectrum/multiplicity and explicit primal F / dual
  marginals are in `outputs/01_theta_all.json`.

## LP correctness/certification

LP theorem: translation-averaging the 343x343 Lovasz theta SDP over the abelian group gives
variables F(chi)>=0, sum F=1, sum F cos(chi.s)=0 for s in S, max343 F(0) — exactly the
Delsarte LP solved.  Adding all f(x)=sum F cos(chi.x)>=0 gives Schrijver theta'.
- Calibration m=3 line (1,2,3): LP `5.216754752740525` vs known `5.216754752740535`
  (theta(C7)^3/7) — matches the full SDP record.
- HiGHS status optimal for all; primal/dual objectives agree to ≤3.2e-13.
- **Numerical only:** values are floating-point LP outputs; matching `theta^4/7` to
  ~1e-13 is not an exact algebraic certificate; no rational dual rounding was done.
  Do not overclaim exact identities.

## theta(Q_H^2), cover relation, non-tight comparison

- Q_H is a Cayley (hence vertex-transitive) graph; Lovasz theta is multiplicative under
  strong product for vertex-transitive graphs, so `theta(Q_H^2)=theta(Q_H)^2` exactly for
  all eight reps (squares in outputs/02_verify_graph_cover.json).  No 117649-vertex LP
  was attempted.
- Coset-lift equality `alpha^H(C7^{4n})=7^n alpha(Q_H^n)` holds even without injectivity
  of pi on D4: preimage of independent set is independent (H∩D4={0} handles fibers),
  and H-invariant independent set descends (adjacent reps imply adjacent cosets).
  Therefore `Theta(Q_H)≤Theta(C7)^4/7`.  This is a Theta relation, not a theta identity;
  the theta values were computed independently by Delsarte LP.
- Conditional only: if one of the six theta-tight Q_H is itself theta-tight for Theta
  (`Theta(Q_H)=theta(Q_H)`), then `Theta(C7)^4≥7Theta(Q_H)=theta(C7)^4 ⇒ Theta(C7)=theta(C7)`.
  No finite-only C7 claim; theta-tightness of Q_H is open.
- theta' is strictly below theta on (0,1,1,2) (gap .1272600446) and (0,1,1,3) (gap
  1.209839054); equality on the other six.

## Files

- `scripts/quotient_lib.py`, `scripts/01_theta_all.py`, `scripts/02_verify_graph_cover.py`
- `outputs/01_theta_all.json`, `outputs/02_verify_graph_cover.json`
