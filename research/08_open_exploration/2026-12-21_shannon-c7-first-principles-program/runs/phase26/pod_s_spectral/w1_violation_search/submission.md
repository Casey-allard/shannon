# Phase 26 submission — `c7-s-w1`: arbitrary-p slicing-surplus violations

**Scope:** Phase 26, Pod S, task-147. Write scope only this directory.
**Verdict:** arbitrary-p slicing inequality `R_J(p)≥Σw_aR_J(p_a)` is **FALSE**; found 90 negative-surplus arbitrary distributions (n2/n3). All known P_n values remain positive; this refutes the global slicing induction, not R_J>0 on P_n/TRMI. No finite-only Θ claim.

## 1. Convention and P_n validation

Phase25 Pod E w2 `ev` convention: row-normalized `K_x(y)∝p_yW_xy`; `m=pᵀWp`; `target=(pᵀM1p/m)ln(1/u1)`; sequential EC_i expectation weighted p_x; first-coordinate slices `w_a=Σ_zp(a,z)`, `p_a(z)=p(a,z)/w_a`; `D=R_J(p)−Σw_aR_J(p_a)`.
Known points: p1²/p1³/p1⊗p2 D=.205; H .081251211; uniform2/3 .703599411; p2 .124612993 (R_J .234696531). Matches Phase25 table; all positive.

## 2. Search results (`outputs/02_random_search.json`)

Families: dense/sparse Dirichlet (alpha .03–50), random supports, Hamming balls/spheres, cosets/lines, mixtures/translations/perturbations, slice-biased asymmetric.

| n | samples | negative | min D | witness | max D | median |
| ---: | ---: | ---: | ---: | :--- | ---: | ---: |
| 2 | 959 | 52 | **−0.09094932236** | sparse5_a3.0, support5 | .703599 | .15432 |
| 3 | 494 | 38 | **−0.06873338256** | ball_frac0.25_a1.0, support5 | .703599 | .092526 |

n=4 not attempted (expensive dense W).

## 3. Verified witnesses (`03_witness_verification.json`, `04_witnesses.json`, npy)

- n2 best: R_J=.256886832, slice sum=.347836154, D=−.09094932236, EC=[1,.619051485], sum1,min0,support5.
- n3 best: R_J=.194271038, slice sum=.263004420, D=−.06873338256, EC=[.950284936,.731473703,.972198719], sum1,min0,support5.
- Lead example: recomputed R_J=.191753016, slice sum=.240429573, D=−.04867655767, EC=[.985351759,.710018138]; matches lead exactly within float.

All90 violation p-lists saved; best witnesses saved as `best_p_n2.npy`, `best_p_n3.npy`, `04_witnesses.json`.

## 4. Interpretation

Slicing induction `R_J(p)≥ΣwR_J(p_a)` fails already at n2 support5; typical violation has R_J(p)>0 but weighted slice sum larger. These are arbitrary non-P_n distributions; no P_n known point is negative; no refutation of R_J>0 on P_n/TRMI. No finite-only `Theta(C7)` claim.

## 5. Files

`scripts/01_search_surplus.py`, `scripts/surplus_lib.py`, `scripts/02_random_search.py`; outputs `02_random_search.json`, `03_witness_verification.json`, `04_witnesses.json`, `best_p_n2.npy`, `best_p_n3.npy`, `summary.json`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`.
