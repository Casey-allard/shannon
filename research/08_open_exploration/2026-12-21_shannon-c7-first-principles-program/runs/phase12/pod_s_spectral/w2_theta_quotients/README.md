# Phase 12 / Pod S / c7-s-w2 — Lovasz theta of m=4 line quotients Q_H

**Write scope:** this directory only (`runs/phase12/pod_s_spectral/w2_theta_quotients/`).
No git/installs/pycache/other-pod writes.

## Verdict (corrected count)

For `Q_H=C7^{boxtimes 4}/H`, `H=<v>≤F7^4`, `H∩D4={0}`, `D4={0,±1}^4`, with connection set
`S=pi(D4\{0})` distinct (`pi:Z7^4→Z7^3`, kernel H):

- **SIX reps have Lovasz theta equal to `theta(C7)^4/7 = 17.307456172184565`:**
  `(0,1,2,3),(1,1,1,2),(1,1,1,3),(0,1,1,2),(1,1,2,2),(1,1,2,3)`.
- **FIVE reps are Schrijver `theta'`-tight** (same list without `(0,1,1,2)`).
- Only **TWO reps are genuinely theta non-tight**: `(0,0,1,2)` `theta=11.006915699`;
  `(0,1,1,3)` `theta=16.576864043`.
- The memo/lead "five theta-tight" count is the **theta' count**.  The lead values
  `17.180196128` and `15.367024989` are exactly our Schrijver `theta'` values for
  `(0,1,1,2)` and `(0,1,1,3)`; the Lovasz `theta` LP (without the extra `f(x)>=0`
  constraint) gives `17.307456172` (tight) and `16.576864043` (not tight).  Independent
  w1/w5 results agree with six theta-tight.

## Table (HiGHS LP, dual gaps ≤3.2e-13)

| rep v | degree | theta (Delsarte/Lovasz) | theta' (Schrijver) | theta tight? | theta' tight? |
|---|---:|---:|---:|---|---|
| (0,0,1,2) | 62 | 11.006915699 | 11.006915699 | no | no |
| (0,1,2,3) | 80 | 17.307456172 | 17.307456172 | **yes** | **yes** |
| (1,1,1,2) | 72 | 17.307456172 | 17.307456172 | **yes** | **yes** |
| (1,1,1,3) | 78 | 17.307456172 | 17.307456172 | **yes** | **yes** |
| (0,1,1,2) | 68 | **17.307456172** | 17.180196128 | **yes** | no |
| (0,1,1,3) | 74 | **16.576864043** | 15.367024989 | no | no |
| (1,1,2,2) | 76 | 17.307456172 | 17.307456172 | **yes** | **yes** |
| (1,1,2,3) | 80 | 17.307456172 | 17.307456172 | **yes** | **yes** |

Target `theta(C7)^4/7=17.307456172184548` (theta(C7)=7/(1+2u1), u1=1/(2cos(pi/7))).
Degrees match the lead list (62,80,72,78,68,74,76,80); S is symmetric, 0 not in S, and
`H∩D4={0}` for all eight reps.

## Method and verification

For normal Cayley Q_H on abelian G=Z7^3 (343 vertices), averaging the theta SDP over
translations gives the exact Delsarte LP: variables `F(chi)>=0` (chi in dual G), `sum
F=1`, `sum F(chi) cos(chi.s)=0` for one representative s of each ± pair in S, maximize
`343*F(0)`.  This is algebraically identical to the full 343x343 Lovasz theta SDP on the
Cayley graph; no symmetry assumption beyond translation averaging (which preserves the
objective/constraints).  Adding `f(x)=sum F(chi) cos(chi.x)>=0` for all x gives
Schrijver `theta'`.
- Calibration: m=3 line `(1,2,3)`, S size26, LP gives `5.216754752740525`, equal to
  known `theta(Q)=theta(C7)^3/7=5.216754752740535` and to the full SDP record.
- Full 343x343 adjacency matrices built from S for all eight reps: symmetric, zero
  diagonal, all row sums=degree, eigenvalues from `numpy.linalg.eigvalsh` agree with
  the Fourier formula `lambda_k=sum_{s in S} omega^{k.s}` to max abs diff ≤2e-13.
  Spectrum min/max ranges: (62,-17.8407,62), (80,-22.6523,80), (72,-14.7506,72),
  (78,-15.4155,78), (68,-19.4446,68), (74,-21.0484,74), (76,-13.9487,76),
  (80,-17.2174,80).
- Primal F vectors and dual marginals saved; LP dual objective equals primal to
  ≤3.2e-13 (HiGHS status optimal).

## Multiplicativity / cover

- Q_H is a Cayley graph hence vertex-transitive; Lovasz theta is multiplicative under
  strong product for vertex-transitive graphs, so
  `theta(Q_H^2)=theta(Q_H)^2` exactly for all eight reps (values in
  `outputs/02_verify_graph_cover.json`); no giant 117649-vertex LP was run.
- Coset lift: `alpha^H(C7^{4n})=7^n alpha(Q_H^n)` holds even when pi is not injective on
  D4 (the h in H^n absorbs block differences; `H∩D4={0}` keeps fibers independent).
  Hence `Theta(Q_H)≤Theta(C7)^4/7`.  This is a Theta relation (not a theta identity);
  the theta values above were computed independently by LP.  For the six theta-tight
  reps, `Theta(Q_H)=theta(Q_H)=theta(C7)^4/7` would force `Theta(C7)=theta(C7)`; this
  is conditional on the unknown theta-tightness of Q_H, not a proof.
- `theta'` is smaller on `(0,1,1,2)` (17.180196128 <17.307456172) and on
  `(0,1,1,3)` (15.367024989 <16.576864043); equality theta=theta' holds on the other six.

## Exactness note

All theta/theta' values are floating-point LP outputs of HiGHS; `theta=theta^4/7` matches
are within ~1e-13 but are **numerical**, not exact algebraic certificates.  No formal
rational dual rounding or exact algebraic theta proof was performed in this block; do
not cite these as exact identities.  No finite-only Theta(C7) claim or proof of
theta-tightness of Q_H.

## Files

- `scripts/quotient_lib.py` — quotient/S/Fourier construction.
- `scripts/01_theta_all.py` — theta and theta' LPs, spectra, primal F/dual marginals →
  `outputs/01_theta_all.json`.
- `scripts/02_verify_graph_cover.py` — full 343 adjacency checks, multiplicativity,
  cover argument → `outputs/02_verify_graph_cover.json`.
