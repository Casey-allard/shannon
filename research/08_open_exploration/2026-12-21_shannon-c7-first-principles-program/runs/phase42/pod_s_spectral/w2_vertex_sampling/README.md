# Phase 42 / Pod S / c7-s-w2 — P4/P5 random-objective LP vertices + fixed evaluator

**Write scope:** this directory only (`runs/phase42/pod_s_spectral/w2_vertex_sampling/`).
No git/installs/pycache/other-pod writes.  Phase41/42 w1 pn_lib read-only.

## Evaluator bug fix + validation

w1 `pn_lib.digits_n` does `idx=np.asarray(idx,dtype=int); idx//=7`, which **mutates
its input `supp` in place**; `eval_pn` used `supp=np.where(...)[0]` and then
`xd=digits_n(supp,n)`, turning supp to zeros and making Cfull=0/EC log crash on
vertices.  Our `eval_fixed` calls `digits_n(supp.copy(),n)` (same for ysel copy).
Validated:
- n4 known hitting line L=[1,2,3,0]: support343, A-resid5.2e−18,
  R2=.7848506218736011, Rphi=.892423554034596, RJ=.78485062187361,
  Rfull=.784850621873608 (matches w1 JSON).
- n5 known hitting line L=[1,2,3,0,0]: support2401, A-resid2.6e−18,
  R2=1.488450032658642, Rphi=1.632356445115662, RJ=1.488450032658477,
  Rfull=1.488450032658581.
- w1 saved n4 vertices evaluated correctly: vertex0 R2=.948095114326,
  Rphi1.160974094287,RJ.790910956591,Rfull.719440520557,support625,Ares2.45e−15;
  vertex1 R2=.904327573585,Rphi1.118161538302,RJ.739496757501,Rfull.581212110204,
  support625,Ares6.90e−16.

## P4 HiGHS random-objective vertices

A4=Wsel^{⊗4} shape625×2401, nnz50,625; b=θ^-4 ones; p≥0.  **24 random-objective
solves all status0 success**, support **625**, sum1, max A residual tiny (see JSON),
total 51.9s (0.97–4.61s each).  Objectives: Gaussian min/max, sparse(80) min/max,
seeds fixed20261242; trial/kind/status/seconds/support indices in
`01_lp_vertices.json`.

- **Own 24-vertex min R2=.9066738747201755** (trial19 `sparse_max`);
  **own min Rphi=1.1167810152488906** (trial18 `sparse_min`).
- Own ranges: R2 .906674–1.042006; Rphi 1.116781–1.225357; all positive far above
  known n4 hitting-line crystal (.7848506/.8924236), n3 H (.081251/.152491),
  n6/n9 minima and target .006290758767 / .429682791149.
- Including w1 saved vertices: 26 P4 vertices; combined min R2=.904327573585
  (w1 vertex1 sparse), combined min Rphi=1.116781015249 (trial18).  **No drop
  below known n4/n3/n9 values; no R2≤0/Rphi≤0.**

## P5 setup / attempt

A5=Wsel^{⊗5} shape3125×16807, nnz759,375; known hitting line feasible/evaluated
above.  One Gaussian-min random-objective attempt with time_limit25 returned
**status1 Time limit reached**, 28.11s, nit3150; **no vertex returned; 0 P5 vertices
evaluated**.  (P4 loop took ~52s; P5 first solve was still running at lead wrap and
was stopped; no more P5 attempts.)  No P5 vertex R2/Rphi or mixtures.

## Mixtures / coverage

No local/random mixtures of new vertices were completed (P5 no vertices; P4 vertex
mixture not run before wrap).  Counts: **26 P4 vertices evaluated (24 own+2 w1
saved), 0 P5 vertices, 0 mixtures**.  Known crystals/feasibility validated.  Not a
many-vertex search at P5; P4 random-objective vertices are much worse than known
hitting-line crystal.  No global minimum/counterexample claim; no finite-only
Theta(C7) claim; all numeric.

## Files
- `scripts/01_lp_vertices.py`
- `outputs/01_lp_vertices.json`, `02_summary.json`, `run.log`
