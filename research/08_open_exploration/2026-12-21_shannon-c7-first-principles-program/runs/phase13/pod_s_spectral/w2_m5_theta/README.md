# Phase 13 / Pod S / c7-s-w2 — Lovasz theta of m=5 line quotients Q_H

**Write scope:** this directory only (`runs/phase13/pod_s_spectral/w2_m5_theta/`).
No git/installs/pycache/other-pod writes.

## Result (theta complete for all 14 reps; theta' NOT obtained)

For `Q_H=C7^{boxtimes 5}/H`, `H=<v>≤F7^5`, `H∩D5={0}`, `D5={0,±1}^5`, `S=pi(D5\{0})`
distinct in `Z7^4`, the Delsarte/Lovasz theta LP was solved for **all 14 orbit reps**
from `runs/phase13/pod_s_spectral/lead/outputs/m5_line_orbits.json`.

- Target `theta(C7)^5/7 = 57.42037978586719` (`theta(C7)=3.317667207394095`).
- **12 of 14 reps are theta-tight** (within LP tolerance 1e-8; most ~1e-12):
  `(0,0,1,2,3),(1,1,1,1,2),(1,1,1,1,3),(0,0,1,1,2),(0,1,1,1,2),(0,1,1,1,3),
  (1,1,1,2,2),(1,1,1,3,3),(0,1,1,2,2),(1,1,1,2,3),(0,1,1,2,3),(1,1,2,2,3)`.
- **Only two reps are theta non-tight:**
  * `(0,0,0,1,2)`: degree188, **theta=36.51728326918375 = theta(C7)^3** (numerical);
  * `(0,0,1,1,3)`: degree224, **theta=54.99651823704445**.
- **Schrijver theta' was not obtained for any m=5 rep in this block.** Both the dense LP
  (2401 inequalities x1201 vars) and a cut-generation variant were too slow and were
  stopped at the lead's wrap request; no theta' values are claimed.  Since Phase-12 m=4
  showed theta' can be strictly below theta (one tight-theta rep was not theta'-tight),
  theta' counts for m=5 remain open; script `02_theta_prime_m5.py` is included for
  future runs.

## Theta table (HiGHS, all optimal)

| rep v | degree | theta | theta-tight? | dual gap |
|---|---:|---:|---|---:|
| (0,0,0,1,2) | 188 | 36.517283269184 | no (=theta^3) | 5.4e-13 |
| (0,0,1,2,3) | 242 | 57.420379785867 | yes | 5.0e-13 |
| (1,1,1,1,2) | 226 | 57.420379785867 | yes | 2.6e-13 |
| (1,1,1,1,3) | 240 | 57.420379787404 | yes | 7.9e-10 |
| (0,0,1,1,2) | 206 | 57.420379785867 | yes | 5.7e-13 |
| (0,0,1,1,3) | 224 | 54.996518237044 | no | 1.5e-13 |
| (0,1,1,1,2) | 218 | 57.420379785867 | yes | 4.3e-13 |
| (0,1,1,1,3) | 236 | 57.420379785867 | yes | 4.2e-13 |
| (1,1,1,2,2) | 234 | 57.420379785868 | yes | 2.2e-12 |
| (1,1,1,3,3) | 238 | 57.420379785893 | yes | 2.5e-11 |
| (0,1,1,2,2) | 230 | 57.420379785867 | yes | 6.4e-13 |
| (1,1,1,2,3) | 242 | 57.420379785857 | yes | 1.7e-11 |
| (0,1,1,2,3) | 242 | 57.420379785867 | yes | 6.3e-13 |
| (1,1,2,2,3) | 242 | 57.420379785868 | yes | 7.8e-14 |

Some tight values differ from the target by up to `1.5e-9` due to LP tolerance/conditioning
(largest for `(1,1,1,1,3)`); classification tight means `|theta-target|<1e-8`.

## Method/verification and caveats

- LP: translation-averaged Lovasz theta SDP on abelian `G=Z7^4`; variables `y0=F(0)` and
  `y_p=F(k)=F(-k)` for 1200 pairs `{k,-k}` (1201 vars); constraints
  `y0+2 sum y_p=1`, `y0+2 sum y_p cos(k.s)=0` for one rep of each ± pair in S; maximize
  `2401*y0`.  This is the same Delsarte LP used and calibrated for m=4 in Phase12
  (m=4 line case reproduced `theta(Q)=5.21675475274` vs known).  Calibration here: not
  rerun m=4 in this block, but the LP formulation is identical with group Z7^4.
- Quotient verified per rep: `H∩D5={0}`, `0∉S`, S symmetric, `|S|=degree`, degrees
  188,242,226,240,206,224,218,236,234,238,230,242,242,242.  Fourier spectrum
  `lambda_k=sum_s omega^{k.s}` computed for all 2401 characters: lambda0=degree, max abs
  imaginary ≤1.94e-13; distinct eigenvalue counts 21..174 recorded.
- HiGHS optimal all14; LP primal/dual gap ≤7.92e-10 (mostly ~1e-12).  Primal y vectors and
  dual marginals saved in `outputs/01_theta_m5.json`.
- **Numerical only:** no exact algebraic theta or rational dual certificate; matching
  `theta^5/7` is floating-point to LP tolerance, not an exact proof.

## Multiplicativity / cover relation

- `Q_H` is a Cayley graph hence vertex-transitive; Lovasz theta is multiplicative under
  strong product for vertex-transitive graphs, so `theta(Q_H^2)=theta(Q_H)^2` exactly for
  all14 reps (no 2401^2-vertex LP attempted).  Values are the squares of the table entries.
- Coset lift: `alpha^H(C7^{5n})=7^n alpha(Q_H^n)` holds even when pi is not injective on
  D5, because `H∩D5={0}` keeps fibers independent and H^n-invariance absorbs block
  differences.  Hence `Theta(Q_H)≤Theta(C7)^5/7`.  This is a Theta relation, not a theta
  identity; theta values were computed independently by LP.
- Conditional only: if any of the 12 theta-tight Q_H is Theta-tight
  (`Theta(Q_H)=theta(Q_H)`), then `Theta(C7)^5≥7Theta(Q_H)=theta(C7)^5`, so
  `Theta(C7)=theta(C7)`.  Theta-tightness is unproved; no finite-only C7 claim.

## Files

- `scripts/m5_lib.py` — quotient/S/pair/character matrices.
- `scripts/01_theta_m5.py` — theta LP, spectra, primal/dual data →
  `outputs/01_theta_m5.json`.
- `scripts/02_theta_prime_m5.py` — theta' dense/cut LP attempt (not completed; no output).
