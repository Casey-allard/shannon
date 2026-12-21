# Phase 20 submission — `c7-s-w1`: symmetry-reduced SOS/Handelman certificate attempt for `Q_{C0*}≥0` on P3

**Scope:** Phase 20, Pod S, task-130. Write scope only this directory.
**Verdict:** **no actual SOS/Handelman certificate, no dual gap.** Q_C0* evaluated positive on known P3/face points (min H L=.002224737484); no P3 negative found; symmetry-reduced degree-3 Handelman LP formulated with **586 orbit variables** but not assembled/solved. No finite-only Θ claim.

## 1. Q_C0* values (`outputs/01_C0star_values.json`)

Corrected cubic from Phase19: `L_C0=Q_C0/m²=1−lnC0−C_full/C0−target`, `C0*=.4048817487`.
| point | C_full | target | L |
| :--- | ---: | ---: | ---: |
| H n3 | .5878471828 | .4500370470 | **.002224737484** |
| p1³ n3 | .3575138405 | .4135814927 | .607570697476 |
| p1⊗p2 n3 | .4350501641 | .3663793558 | .463269206900 |
| uniform n3 | .0478297518 | .9293091787 | .856718409642 |
| H×H n6 | .3455643103 | .9000740940 | .150591726362 |
| uniform n6 | .002287685 | 1.8586183573 | .039891620638 |
| p_outer n6 | .0175382888 | 1.8586183573 | .002224811201 |

**Phase19 correction:** our prior “no fixed C0 works globally” was based only on C_H/Cstar; it is wrong. w4 C0* makes all five known points positive (H min; p_outer nearly active). Tangent cubic route is not obstructed by known points; actual certificate open.

## 2. P3 searches

30 random LP vertices at C0*: L in [.4456905733,.5542702565].
SLSQP from uniform: L=.8567184096 (uniform stationary); from .99H+.01uniform: L=.002224737469 at H (status4 boundary, p_min −7e−14); valid random starts gave `.23220255,.24845841,.27072820`; one diverged infeasible ignored. No valid negative; H sampled minimum `.00222473748`. Not a proof; no counterexample.

## 3. Handelman formulation / exact size obstruction

P3 parameter `p=pH+Bz`, z∈R218; inequalities `g_i=p_i=pH_i+(Bz)_i≥0` (343). Degree-3 Handelman:
`Q_C0*(z)=Σ_{|α|≤3} c_α g(z)^α, c_α≥0`.

Symmetry group `G=F7³⋊(sign flips × S3)` order **16464**; orbit counts of monomials in p/g: degree0..3 = `[1,1,20,564]`, cumulative **586 nonnegative variables**. Equality constraints are coefficients of invariant cubic polynomials in z (dim count not assembled). Full nonsymmetric basis ~6.8M monomials; 586 is the reduced target.

**Not done:** expanding 586 orbit sums in z (dense orbit sums up to16464 terms) and matching Q; no LP/SDP solved → no certificate, no solver status/objective/gap, no dual/separation. Remaining task: assemble 586-variable Handelman LP in invariant polynomial basis or use w2 sparse Gram SDP; if infeasible extract dual/separation, if feasible verify exact coefficient identity and nonnegativity/PSD.

## Files

- `scripts/jfull_lib.py`, `scripts/q_lib.py` (copied exact evaluator).
- `outputs/01_C0star_values.json`, `outputs/02_handelman_status.json`, `README.md`, `submission.md`.

No files outside scope; no git/installs/`__pycache__`; no finite-only `Theta(C7)` claim.
