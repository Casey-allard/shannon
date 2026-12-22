# Phase 58 / Pod S / worker `c7-s-w1` — Hessian/second-order KKT at n9 C1 coset-simplex vertex

**Write scope:** only `runs/phase58/pod_s_spectral/w1_hessian_C1/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

At the n9 C1 bestRphi coset-simplex vertex q=δ0 (K rows C1; Rphi=.429682791149129, R2=.261451487651,D41):

**There is no finite classical Hessian at the vertex: R_phi fails to be C² along every one of the342 feasible rays.** Fitting R(t)=R0+A t+C_log t log(1/t)+... on t∈{1e−7,3e−7,1e−6,3e−6,1e−5,3e−5,1e−4,3e−4} gives **C_log>0 for all342 rays**, range **[.642822048, 1.000026314]** (min c=11, max c=259), A range [.596769,.2.648237], max slope-fit residual 6.05e−4. Therefore:
- secant slope `(R(t)−R0)/t = A + C_log log(1/t) + O(t)` **diverges to +∞ as t→0** (e.g. c11 slopes 11.9249 at t=1e−7 and 6.7748 at t=3e−4; c259 17.7336→9.7159); Phase48 finite-window derivative at ε=1e−5 (min8.9645 c11) is a **secant approximation**, not the true vertex derivative.
- generalized second derivative `≈ −C_log/t` **diverges to −∞ along every ray** (at t=1e−5: −64,282 to −100,003; at t=1e−7: −6.43e6 to −1.00e7). All342 rays are negative-curvature/negative-divergent rays, not finite negative eigenvalues.
- **Second-order KKT classification:** no finite Hessian/eigenvalues/eigenvectors exist at the vertex. Nevertheless the vertex is a **strict local minimum** with an infinite positive first-order barrier: R(t)−R0=C_log t log(1/t)+A t+...>0 for all sufficiently small t>0, all342 C_log>0. Critical cone is empty. The negative divergence is a generalized concavity cusp (from φ near deterministic C=1), not a finite-maximum/negative-eigenvalue instability.

**No lower point found:** all342 rays over t∈{1e−6,1e−5,1e−4,1e−3,1e−2,.05,.1,.25,.5,.9} stay at/above vertex; 336 multi-coset/t evaluations (random/targeted supports k2–20, t from1e−5 to.5) all stay at/above vertex. **Best remains q=δ0: R_phi=.429682791149129, R2=.261451487651481.** No R_phi<.429682791149, no R_phi≤0.

## 1. Ray curvature and log-singularity (`01_ray_nonanalytic.json`, 13.59 s)

For each c=1..342, q(t)=(1−t)δ0+t e_c evaluated with Phase48 dense coset evaluator (copied `coset_lib.py`) at8 t values in [1e−7,3e−4]. Fit slope(t)=A+C_log log(1/t)+B t; equivalently R(t)=R0+A t+C_log t log(1/t)+0.5 B t².

Key ranges/samples:

| quantity | range/sample |
| :--- | :--- |
| C_log all342 | min **.642822048188** (c=11); max **1.000026314** (c=259); all>0 |
| A finite part | .596769–2.648237 |
| slope at t=1e−7 | c11 11.924919; c259 17.733634; all positive |
| slope at t=3e−4 | c11 6.774781; c259 9.715937 |
| generalized second deriv −C_log/t at t=1e−5 | −64,282.2 (c11) to −100,002.6 (c259): all **negative** |
| generalized second deriv −C_log/t at t=1e−7 | −6.43e6 to −1.00e7 |
| max slope-fit residual | 6.046e−4 |

Full342-row table (A,C_log,B,residual,slopes,R2 slope fits) in `01_ray_nonanalytic.json`. R2 along rays fits smoother linear slopes (R2_A range; R2_B in rows) because −lnC is smoother near C=1; Rphi's φ(C) has the t log(1/t) non-C² behavior.

## 2. Random multic-coset directions (`02_general_curvature_search.json`, 51.14 s)

- 10 random directions (supports k=2 or3, Dirichlet weights; q=δ0+t v with v_c≥0 sum v=0) also fit C_log>0: **.86935–.97335**, A1.528–2.621, residual≤1.8e−4. So non-C²/log divergence is not only coordinate rays; it holds along multi-coset feasible rays too.
- Finite-t quadratic ray curvature looks negative but t-dependent (diverges); consistent with w4 finite-window negative curvatures −103.8..−55.5 and w2 −351..−138: those are **finite-difference curvatures at finite t**, not eigenvalues of a finite vertex Hessian.

## 3. Local search / no descent

- All342 rays sampled at t∈{1e−6,1e−5,1e−4,1e−3,1e−2,.05,.1,.25,.5,.9}: no point below vertex; min sampled Rphi equals vertex within1e−13.
- 336 multi-coset evaluations: 30 random supports (k2,3,5,8,12,20×5 Dirichlet), plus targeted low-C/low-A supports (top5/10/20 cosets×3, k5/10/20), each t∈{1e−5,1e−4,1e−3,1e−2,.05,.2,.5}: all Rphi **≥ vertex** .429682791149131. Best remains q=δ0.
- No R_phi<.429682791149 found; no R_phi≤0. Negative generalized curvature does not yield finite-step descent because infinite positive first-order barrier dominates near0 and all tested line directions are above vertex.

## 4. Implications / proof-route assessment

- Vertex is a **strict local minimum with non-C² cusp**: first variation infinite positive along feasible directions and generalized second variation infinite negative. Classical KKT Hessian test / finite eigenvalue/eigenvector classification does not apply at this boundary point; one cannot assign finite λ_min.
- This is a **boundary/cusp artifact**, not evidence of a saddle or a nearby lower Rphi point. Any proof of local minimality at vertices should use the explicit t log(1/t)+A t+o(t) expansion (C_log>0) or subgradient/entropy inequality, not a finite Hessian PSD computation.
- All tested steps stay above vertex; no newer lower than `.429682791149`; Phase48/prior best unchanged. No finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/coset_lib.py` (Phase48 w4 CosetEval copied read-only), `01_ray_nonanalytic.py` (13.59 s), `02_general_curvature_search.py` (51.14 s).
- `outputs/01_ray_nonanalytic.json` (342 ray fits), `02_general_curvature_search.json` (ray scans,336 search evals,10 random-direction log fits), `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
