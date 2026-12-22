# Phase 48 / Pod S / worker `c7-s-w1` — continuous R_phi optimization on n9 coset simplex

**Write scope:** only `runs/phase48/pod_s_spectral/w1_dense_simplex/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Used Phase37 w4 dense-capable coset evaluator (copied `scripts/coset_lib.py`) for n9 C0 (n9bestR2) and C1 (n9bestRphi) coset simplex q∈Δ343. Vertices and known Phase37 sparse records validated. **All342 single-coset directional slopes at q=δ0 are strictly positive for both R_phi and R2**, confirming vertices are strict first-order local minima. Random near-vertex multi-coset perturbations (104 points), random sparse q, and continuous SLSQP softmax weight optimization on sparse supports k=3,5,8 (multiple starts) **never beat the vertex R_phi** and never produced R_phi≤0 or R2≤0. Vertex R_phi remains best at n9: C0 .516431574789, C1 .429682791149. No finite-only Θ claim.

## 1. Validation (`01_continuous_coset.json`, 33.4 s total)

`CosetEval` from Phase37 w4 computes p(y)=q_{K y}/117649∈P9 and row DP over D9 with syndrome weights. Validation:
- q=δ0 C0: R2=.006290758767103055, Rphi=.5164315747890063, RJ=−.02082257009973, Rfull=.00317578486879.
- q=δ0 C1: R2=.261451487651482, Rphi=.429682791149131.
- Phase37 w4 sparse known records re-evaluated match (C0 support[270] R2 .006290758767/Rphi .516431574789; C1 support[160,279,170] R2 .261451487652/Rphi .429682791149). Dense evaluator is dense-capable; full 343-dim optimization restricted to sparse supports per fallback allowed; vertex/sparse validation exact to ~1e−13.

## 2. Vertex local behavior (`directions` in JSON)

Finite-difference slopes along all342 rays q=(1−1e−5)δ0+1e−5 δ_c:

| base | min dRphi/dε (coset c) | all342 dRphi>0? | min dR2/dε | all342 dR2>0? |
| :--- | :--- | :--- | :--- | :--- |
| C0 | **5.55219810505** (c=193; Rphi .516487096770) | **True** | 3.44005704447 | True |
| C1 | **8.96450240151** (c=11; Rphi .429772436173) | **True** | 3.18726690545 | True |

Every single-coset ray increases R_phi and R2; any feasible direction is a positive combination of rays, so first-order directional derivative at vertex is >0 (strict local minimum). JSON has all684 slope rows.

## 3. Near-vertex perturbations & random sparse q (`multi_perturb`)

- 104 points per base: q=(1−ε)δ0+ε w for ε ∈{1e−4,.001,.01,.05,.1,.25,.5}, supports k=2,5,10,20 (Dirichlet); plus global random sparse q supports k=2,3,5,8,12,20. Total208 evals, ~6 s/base.
- Best Rphi and R2 (all above vertex; no below-vertex):
  - C0 (vertex Rphi .516431574789,R2 .006290758767): best Rphi **.516927075558**; best R2 .006487230554.
  - C1 (vertex Rphi .429682791149,R2 .261451487652): best Rphi **.430301723918**; best R2 .261602524051.
- `any_Rphi_le0=false`, `any_R2_le0=false`, `any_below_vertex_Rphi=false` both bases.

## 4. Continuous weight optimization (`optimization`)

SLSQP on softmax logits for R_phi, supports k=3,5,8 random subsets including0; 2 starts per support; maxiter25; total 12 runs per base (~33 s total script):

| base | best optimized Rphi | vertex Rphi | best run info |
| :--- | ---: | ---: | :--- |
| C0 | .516431576674 | .516431574789 | k=5, nonzero1 (effectively vertex; +1.9e−9 above) |
| C1 | .429689492894 | .429682791149 | k=3, +6.7e−6 above |

All optimized points stay **at/above vertex R_phi**; no below-vertex or negative. Other runs/supports in JSON; many collapse toward boundary vertex (small nonzero counts). R2 tracked; all R2 positive; no R2≤0.

## 5. Interpretation / limits

- **q=δ0 is a strict first-order local minimum** of R_phi (and R2) over the full coset simplex: all342 ray derivatives positive. Random/multi-coset perturbations and sparse continuous optimization found no escape/lower Rphi; best remains vertex .429682791149 (C1) / .516431574789 (C0). No Rphi<.429682791149 and no Rphi≤0 / R2≤0.
- Since φ(C)≥−ln C (entropy ≥ collision entropy/Rényi H2), R_phi≥R2 pointwise; all sampled points have R2>0 so R_phi≤0 cannot occur there. No finite-only `Theta(C7)` claim.
- Coverage limit: dense 343-dim nonconvex optimization not run due per-eval cost (full dense rows≈343×19683); sparse supports≤20 continuous + all single rays + near-vertex perturbations only. Not a global proof over Δ343.

## Files/reproduce

- `scripts/coset_lib.py` (Phase37 w4 evaluator copied read-only), `01_continuous_coset.py` (all validation/directions/perturb/SLSQP, 33.4 s).
- `outputs/01_continuous_coset.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
