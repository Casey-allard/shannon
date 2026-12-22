# Phase 58 submission — C1 coset negative-curvature/local search: vertex stays best

**Worker:** c7-s-w2 (task-234, tree-6be26c8968d658d3).

## Vertex baseline
q={0:1}: **Rphi=.42968279113892316,R2=.2614514876514804,RJ=.2026295731376686,
Rfull−.047144442520557606,Ea=2.9012878582537067.** Total2401 exact evals19.2s;
best remains vertex, delta0; no Rphi<.429682791149, no Rphi≤0.

## All342 pure rays
t=.002,.005,.01,.5 quadratic fit + refined top20 at t up to.99:
- slopes positive all: [5.342053,7.998694];
- **curvatures negative all: [−351.396076,−137.824513]** (nonconvex humps);
- min ray value seen **.440754565318**; midpoint min **1.145225105290** c112
  (R2 .888? JSON .891027699930); refined top-neg min **.489967957289** c244.
All ray values above vertex.

## Multi-coset local search
11 supports ([0]+small-slope, [0]+neg-curv,mixed,8 random [0]+4 cosets), 3
starts each SLSQP maxiter15 ftol1e−9 on simplex weights; plus random sparse
k5,10 transfer hillclimb (3 trials×30 steps).  Best remains vertex
.42968279113892316,{0:1}; no trajectory point below vertex.  Endpoint supports
drove weights to vertex; no descent found.

## Coverage/caveats
Pure-ray curvature only (not full Hessian eigenvectors); only3 small t values;
11 supports/33 SLSQP starts+sparse hillclimbs; no dense342 trust-region/SA long
run.  All numeric double; no exact certificate; no finite-only Theta(C7) claim;
no global-min/all-n proof.

## Files
- `scripts/01_curvature_search.py`
- `outputs/01_curvature_search.json`, `02_summary.json`, `run.log`
