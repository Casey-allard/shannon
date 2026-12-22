# Phase 37 submission — same-K coset-simplex mixture optimization

**Worker:** c7-s-w2 (task-180, tree-6be26c8968d658d3).

## Evaluator/validation
Fixed hitting K9, H=K⊥ size117649, quotient Q=F7³ (343 cosets). p(y)=q_{Kx}/H∈P9
for any q∈Δ343 (Fourier support⊂K⊂A9, Wp=θ^-9 1). Exact sparse row-DP evaluator:
row conditional P(d)∝q_{a+Kd}u1^{a(d)}, d∈D9; compute EC/E−lnC/Ephi/Eadj/C_full;
average over cosets weight q_a. Vertex q=δ0 validates:
C0 R2=.006290758767102167,Rphi=.5164315747914952,RJ=-.0208225700997335,
Rfull=.0031757848687939,Ea=2.801243955545723,Cfull=.191527553174288,Z matches Hm;
C1 R2=.2614514876514804,Rphi=.42968279113892316,RJ=.2026295731376686,
Rfull=-.04714444252056,Ea=2.901287858253707.  P9 residual machine level.

## Search (2,825 evals: C0 1422, C1 1403)
Per K: all342 pair midpoints, t-grids (12 random differences×19), random sparse
Dirichlet supports3,4,5,6,8 (600 q), weight coordinate descent.  **All interior
mixtures have R2/Rphi >= vertex.** Pair midpoints worst (C0 best .6056 R2 at
s=89; C1 .8625 at s=57). Random sparse best C0 nonvertex R2=.1187 at {0:.95,307:.05}.
Coordinate descent pushes weights to vertex boundary from above: C0 best
nonvertex R2=.006290760512 at q≈{0:1−7.74e-10,307:7.74e-10}; C1 best nonvertex
R2=.2640102664,Rphi=.4375990054 > vertex .2614514877/.4296827911.
**No R2≤0/Rphi≤0; no drop below n9 R2 .006290758767.** Best remain vertices C0/C1;
independently consistent with w4's 5,730-point coset search.

## Key witnesses (q dicts in outputs/02_cosets_search.json)
Vertex C0 q={0:1}: R2=.006290758767,Rphi=.516431575. Vertex C1 q={0:1}:
R2=.261451488,Rphi=.429682791. Nonvertex near-vertex witness C0
q={0:.9999999992257361,307:7.742639e-10}: R2=.006290760512,Rphi=.516431589650.
All P9 automatic; coordinate descent boundary approach confirms strict local min.

## Caveats
**Different-K crystal mixtures (C0..C4 cross-K) were not evaluated here** (support
union ~M·117649; general evaluator w1 pending; w4 coverage gap too). Dense q not
exhaustively optimized. All numeric double; no exact certificate; no finite-only
Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_coset_mixture.py`, `02_search_cosets.py`
- `outputs/02_cosets_search.json`, `03_summary.json`, `cosets_search.log`
