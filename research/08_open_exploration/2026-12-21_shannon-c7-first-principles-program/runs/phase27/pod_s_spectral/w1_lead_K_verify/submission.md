# Phase 27 submission — `c7-s-w1`: lead n=6 hitting-plane crystal verified

**Scope:** Phase 27, Pod S, task-150. Write scope only this directory.
**Verdict:** K and p=uniform K⊥ verified. Lead E[a],C_full,R_full,R_J,R2,R_phi reproduced. **R_full negative** (−.0653470008) while R_J (.105648767), R2 (.190253473), R_phi (.328820051), and H−L (.588069271) positive. Only R_full positivity fails. No finite-only Θ claim.

## 1. K/P6 checks

Basis v1=(1,1,2,4,6,4), v2=(5,3,2,1,5,6). |K|=49 (48 nonzero), hitting {3,4}: 0 bad; K∩B6={0}; K⊂A6={0}∪{some coord∈{3,4}}. |K⊥|=2401 enumerated; K⊥∩D6 size13. Uniform p: `max|W⁶p−θ⁻⁶1|=6.51e−19`; pᵀWp=θ⁻⁶=.0007498995261957689; Fourier support K; P6/KKT verified.

## 2. Exact row statistics and values

Rows: 2401 x's, 13 neighbors each, δ∈K⊥∩D6, weights u1^{#nonzero δ}.
E_C levels: [.4941442359709267,.8265849031289910,.7282974669664807,.9247949246534216,1,1].
E_H levels: [.8756753165855264,.2995665811891830,.4910343571053514,.1067536935098795,0,0] (sum1.7730299484).
E[−lnC] levels: [.7049278287610777,.2428191628411242,.3268074377683170,.1006597213047602,0,0] (sum1.3752138843).
Eφ levels: [.7252597193445502,.2535851735954069,.4281821417585336,.1067536935098795,0,0] (sum1.5137807287).

E[a]=2.012287188989356; target=1.1849606776491175; C_full=.3264058684183343; R_full=−.06534700081814604; R_J=.10564876690010072; R2=.19025347302616158; R_phi=.3288200505592529; H=ln2401=7.783640596221253; L6=6lnθ=7.195571325480348; **H−L=.5880692707409052** (lead brief 4.47989 is incorrect). Product identity E[∏q_j]=C_full diff −3.7e−14.

## 3. Interpretation

R_full negative only; R_J/R2/R_phi positive; actual gap positive. R_full≤H−L still true (negative<positive), so R_full is simply not a positive lower bound at this crystal; it does not refute TRMI or entropy floor. No finite-only `Theta(C7)` claim.

## Files

`scripts/01_verify_K_crystal.py`; outputs `01_verify_K_crystal.json`, `summary.json`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`.

## Addendum: orbit5 verified — R_J negative

w2 orbit5 basis `v1=(0,2,3,1,1,0)`, `v2=(1,5,3,2,0,2)` independently verified (`scripts/02_verify_orbit5.py`, `outputs/02_verify_orbit5.json`): |K|=49 hitting 0 bad, K∩B6={0}, K⊂A6, |K⊥|=2401, K⊥∩D6=11, W⁶p−θ⁻⁶1 residual 6.51e−19. Values: E[a]=1.7703915576058782, C_full=.3359850893598507, **R_J=−.0203981199593579 (NEGATIVE)**, R2=.0307471079749773, R_phi=.3281945784727502, R_full=.0481711110785470 all positive; H−L=.5880692707409052. Matches w2 to ~4e−13. R_J positivity fails at a genuine P6 crystal; R2/R_phi/R_full remain positive; no finite-only Θ claim.
