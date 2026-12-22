# Phase 42 submission — P4 random-objective vertices + fixed arbitrary-p evaluator; P5 setup/one timeout

**Worker:** c7-s-w2 (task-195, tree-6be26c8968d658d3).

## Evaluator fix
w1 pn_lib `digits_n` mutates `supp` via asarray/idx//=7; fixed our copy with
`supp.copy()`, validated known n4 line L=[1,2,3,0]: R2=.7848506218736011,
Rphi=.892423554034596,RJ=.78485062187361,Rfull=.784850621873608,D support343,
Ares5.2e−18.  n5 line L=[1,2,3,0,0]: R2=1.488450032658642,Rphi=1.632356445115662,
RJ=1.488450032658477,Rfull=1.488450032658581,support2401,Ares2.6e−18.
w1 saved n4 vertices: v0 R2=.948095114326,Rphi1.160974094287; v1
R2=.904327573585,Rphi1.118161538302, both support625.

## P4 LP vertices
A4 625×2401 nnz50625.  **24/24 random objectives status0 success**, support625,
sum1, A residual tiny, total51.9s.  **Own min R2=.9066738747201755 (trial19
sparse_max); own min Rphi=1.1167810152488906 (trial18 sparse_min)**; ranges
R2 .906674–1.042006,Rphi1.116781–1.225357.  Including w1 saved2: 26 vertices,
combined minR2 .904327573585 (w1 vertex1), minRphi1.116781015249 (trial18).
All far above known n4 line (.784850622/.892423554), n3 H (.081251/.152491),
n6/n9 minima/target .006290758767/.429682791149; **no drop, no R2/Rphi≤0**.

## P5
A5 3125×16807 nnz759375; known line evaluated above.  One Gaussian-min attempt
time_limit25 → **status1 Time limit reached**, 28.11s,nit3150; **no vertex; 0 P5
vertices evaluated**; no P5 mixtures.  Stopped at lead wrap; no more runs.

## Mixtures/coverage
**26 P4 vertices (24 own+2 saved w1), 0 P5 vertices, 0 mixtures.**  No P4 vertex
mixture/local search completed.  Objectives kinds/trial/support indices in
`01_lp_vertices.json`; no global minimum claim.  All numeric double; no exact
certificate; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_lp_vertices.py`
- `outputs/01_lp_vertices.json`, `02_summary.json`, `run.log`
