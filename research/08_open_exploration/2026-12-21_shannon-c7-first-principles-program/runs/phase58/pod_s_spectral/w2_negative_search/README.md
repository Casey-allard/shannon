# Phase 58 / Pod S / c7-s-w2 — negative-curvature/local search around n9 C1 coset vertex

**Write scope:** this directory only (`runs/phase58/pod_s_spectral/w2_negative_search/`).
No git/installs/pycache/other-pod writes.

## Result: vertex is strict local min; no Rphi below .429682791149 or ≤0

C1 K rows [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]];
q∈Δ343; p_q=q_Ky/|K⊥|; exact sparse row-DP evaluator CM Phase37.
**Vertex q=δ0={0:1}: Rphi=.42968279113892316, R2=.2614514876514804,
R_J=.2026295731376686, R_full=−.047144442520557606, Ea=2.9012878582537067.**
Search total **2401 exact evals,19.2s** (incl. curvature scan); best remains vertex,
delta vs vertex 0; **no Rphi<.429682791149, no Rphi≤0**.

## (a) All342 ray curvatures (`01_curvature_search.json`)

For each c=1..342 evaluated R along q=(1−t)δ0+tδ_c at t=.002,.005,.01,.5,
fit quadratic R=R0+a t+(b/2)t²; plus refined top20 negative rays at
t=.05,.1,.2,.3,.4,.6,.8,.9,.99.
- **All342 slopes positive: a∈[5.342053, 7.998694].**
- **All342 fitted curvatures NEGATIVE: b∈[−351.396076, −137.824513]**
  (nonconvex humps along every pure interior ray; concavity not descent).
- Every ray value remains above vertex: global `min_seen` over t grid
  **.440754565318** (at small t); midpoint t=.5 min Rphi
  **1.145225105290** at c=112 (R2 .891027699930); refined top-negative20 min
  **.489967957289** at c=244 (curv−339.459,slope7.717); top most negative
  curvature c238/154 (curv−351.396,slope7.934,min_seen .445595).
- First-order all-positive + concave humps explain nonconvexity yet no ray dip
  below vertex.

## (b) Multi-coset local search

- 11 supports: [0]+smallest-slope cosets, [0]+most-negative-curvature cosets,
  mixed, and8 random supports [0]+4 random cosets.  For each, 3 starts
  (uniform+2 Dirichlet) SLSQP on simplex weights, maxiter15,ftol1e−9.
- Plus random sparse k=5,10 local transfer hillclimbs (3 trials each,30 steps).
- **853 optimization evals (plus curvature/refine); best Rphi stayed vertex
  .42968279113892316, q={0:1}, delta0.**  No trajectory point below vertex.
  All supports containing vertex drove weights to vertex boundary; random
  interior starts did not find descent below vertex.

## (c)/(d) Verdict
C1 vertex is a boundary strict local minimum to first order, with negative
curvature along every pure ray but positive first slopes; multi-coset
SLSQP/sparse searches found no lower interior point.  **No Rphi≤0, no target
below .429682791149.**

## Coverage gaps/caveats
- Ray curvature fit uses3 small t values; t=.5 plus refined20; not every
  large-t profile for all342.  Multi-coset search only11 supports/33 SLSQP
  starts + sparse hillclimbs; no dense trust-region Hessian/SLSQP on full342,
  no simulated annealing long run.  Negative curvature here is pure-ray
  (coordinate) not full Hessian eigenvectors.
- All numeric double; no exact certificate; no finite-only Theta(C7) claim; no
  global minimum/all-n proof.

## Files
- `scripts/01_curvature_search.py`
- `outputs/01_curvature_search.json`, `02_summary.json`, `run.log`
