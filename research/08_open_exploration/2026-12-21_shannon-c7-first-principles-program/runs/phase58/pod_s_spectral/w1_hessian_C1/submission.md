# Phase 58 submission — `c7-s-w1`: non-C² vertex, log-divergent curvature at n9 C1

**Scope:** Phase 58, Pod S, task-234. Write scope only this directory.
**Verdict:** At C1 vertex (Rphi .429682791149,R2 .261451487651,D41), all342 rays fit R(t)−R0=A t+C_log t log(1/t)+..., C_log>0 range .642822–1.000026; slope=A+C_log log(1/t)→+∞, generalized second derivative≈−C_log/t→−∞ along every ray. No finite Hessian exists at vertex; no finite eigenvalues/eigenvectors; vertex is strict non-C² local min with infinite positive first-order barrier (empty critical cone). 10 random multi-coset directions also C_log .869–.973>0. All342 rays×10 t values and336 multi-coset/t evals stay≥vertex; best remains q=δ0 Rphi .429682791149; no lower/no≤0. Phase48 ε=1e−5 slopes are secant approximations (c11 slope11.92 at1e−7,6.77 at3e−4). No finite-only Theta claim.

## 1. Ray fit

t grid{1e−7,3e−7,1e−6,3e−6,1e−5,3e−5,1e−4,3e−4}; all342 C_log>0; min c11 .642822,A1.56385,slopes11.9249@1e−7→6.7748@3e−4; max c259 C1.000026,A1.61515,slopes17.7336→9.7159; A range .5968–2.6482; max fit resid6.05e−4; generalized curvature −C/t at1e−5 −64282..−100003, at1e−7 −6.43e6..−1.00e7. R2 slopes smoother. Full rows in output.

## 2. Random/search

10 random k2/k3 directions C_log .86935–.97335>0,A1.528–2.621. Ray t-scan342×10 all≥vertex;336 multic evals all≥vertex; best vertex. No Hessian/eigenvalues finite; w4/w2 finite-window negative curvatures are t-dependent diverging quantities. No Rphi<.429682791149 or≤0. `scripts/coset_lib.py`,`01_ray_nonanalytic.py`,`02_general_curvature_search.py`; outputs `01_ray_nonanalytic.json`,`02_general_curvature_search.json`,`summary.json`; README/submission. No files outside scope; no __pycache__.
