# Phase 26 / Pod S / worker `c7-s-w1` — arbitrary-p search for slicing-surplus violations

**Write scope:** only `runs/phase26/pod_s_spectral/w1_violation_search/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**VIOLATIONS FOUND.** The arbitrary-p slicing inequality
```
R_J(p) ≥ Σ_a w_a R_J(p_a),   w_a=Σ_z p(a,z), p_a(z)=p(a,z)/w_a
```
is **FALSE** over arbitrary distributions p. Search found **90 negative-surplus samples** (52/959 n=2, 38/494 n=3); best n2 **D=−0.09094932236**, best n3 **D=−0.06873338256**, both support5 witnesses saved; lead's n2 example independently verified **D=−0.04867655767**. This does **not** refute R_J>0 on P_n/weak-TRMI; all known P_n surpluses remain positive.

## 1. Exact convention and known-point validation

Matches Phase25 Pod E w2 `ev` convention for arbitrary p: row-normalized `K_x(y)∝p_y W_xy`; `m=pᵀWp`; `target=(pᵀM1p/m)ln(1/u1)`; sequential `EC_i` expectation weighted by `p_x` over X (Phase25 script convention; equals q-weighting on P_n because `Wp=m1`). First-coordinate slices; `D=R_J(p)−Σw_aR_J(p_a)`.
Validated known values (matching Phase25 table):
p1² D=.205; p1³ .205; p1⊗p2 .205; H .081251211; uniform2/uniform3 .703599411; p2 **.124612993** (and R_J p2 .234696531). All P_n known values positive.

## 2. Search effort and results (`outputs/02_random_search.json`)

Families: Dirichlet dense alpha .03–50; sparse supports k=1..49 (n3 up to120) with alphas; uniform random supports; Hamming balls/subsets and spheres around random centers; coset/line uniforms and translations; mixtures/perturbations of known points; slice-biased Dirichlet asymmetric distributions.

| n | samples | negative | min D | witness family | max D | median |
| ---: | ---: | ---: | ---: | :--- | ---: | ---: |
| 2 | 959 | 52 | **−0.09094932236** | sparse5_a3.0 (support5) | .703599 | .15432 |
| 3 | 494 | 38 | **−0.06873338256** | ball_frac0.25_a1.0 (support5) | .703599 | .092526 |

n=4 not attempted (dense W 2401×2401; not cheap at wrap).

**Explicit witnesses verified (`outputs/03_witness_verification.json`, `outputs/04_witnesses.json`, `best_p_n2.npy`, `best_p_n3.npy`):**
- n2 best: R_J=.256886832, slice sum=.347836154, **D=−.09094932236**, EC=[1.0,.619051485], sum1, min0, support5.
- n3 best: R_J=.194271038, slice sum=.263004420, **D=−.06873338256**, EC=[.950284936,.731473703,.972198719], sum1,min0,support5.
- Lead example (`lead/outputs/lead_violation_example.json`): independently recomputed R_J=.191753016, slice sum=.240429573, **D=−.04867655767**, EC=[.985351759,.710018138]; matches lead.

All 90 violations with p-lists in `02_random_search.json`; best vectors in `04_witnesses.json` and npy files.

## 3. Interpretation

- The proposed arbitrary-p slicing/induction inequality is false even at n=2, small support5. Typical violation: R_J(p)>0 but weighted slice R_J sum exceeds it; slicing cannot supply a universal inductive lower bound without an extra potential/correction.
- These are **arbitrary distributions, not P_n** (supports5 vs P_n face dim24; likely far from face). P_n known points (H,p2,p1 products,uniform) all have positive surplus as in Phase25; no counterexample to positive R_J on P_n, weak TRMI, or collision floors.
- Potential reason: first-coordinate slices of nonface p can be near-deterministic/low-entropy; q-weighting convention equals Phase25 script. This is a numerical search finding, not a rigorous classification.
- No finite-only `Theta(C7)` claim.

## Files/reproduce

- `scripts/01_search_surplus.py` (also copied `surplus_lib.py`) — arbitrary-p R_J/surplus evaluator; known-point check.
- `scripts/02_random_search.py` — random/structured search and witness discovery (~3.1 s).
- `outputs/02_random_search.json` (90 violations+known values), `03_witness_verification.json`, `04_witnesses.json`, `best_p_n2.npy`, `best_p_n3.npy`, `summary.json`.
- `README.md`, `submission.md`.

Run pinned; no `__pycache__`.
