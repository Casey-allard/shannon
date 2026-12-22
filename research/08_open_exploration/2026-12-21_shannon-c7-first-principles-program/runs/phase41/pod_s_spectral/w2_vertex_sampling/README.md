# Phase 41 / Pod S / c7-s-w2 — P6 LP matrix validation + bounded random-objective LP attempt

**Write scope:** this directory only (`runs/phase41/pod_s_spectral/w2_vertex_sampling/`).
No git/installs/pycache/other-pod writes.

## Result at wrap: matrix/feasibility verified; LP attempt hit time limit; no vertex sampled

Independently built reduced P6 face LP:
- W1 diag1 adjacency u1; first5 rows `Wsel=W1[:5,:]` rank5.
- `A=Wsel^{⊗6}` sparse via scipy kron: **shape15625×117649, nnz=11,390,625**,
  build0.46s; b=θ^-6 ones; equations A p=b equivalent to W^{⊗6}p=θ^-6 1
  (W rank5^6=15625, other rows redundant).  p≥0.  Sum p=1 follows.
- Known crystals verified feasible (support2401 each, sum1, max|Ap−b|=7.59e−19):
  Kstar, orbit5_R2min, leadK.

**One random Gaussian objective** `c=rng.standard_normal(117649)` with
`scipy.optimize.linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs',
options={'presolve':True,'time_limit':25})` reached time limit:
status=1, success=False, message Time limit reached (HiGHS status13, primal
status infeasible/incomplete), nit=2284, wall27.77s.  **No vertex returned**; saved
`01_p6_setup_lp.json` only.  No random LP vertices sampled/evaluated by this block;
no vertex R2/Rphi values; no targeted LP objectives/mixtures of LP vertices done.

## Known n6 baselines / pairing clarification

| crystal | R2 | R_phi | R_J | R_full |
|---|---:|---:|---:|---:|
|R2-min orbit5|**.021955432225**|.327422050195|−.011568915343|.048171111079|
|Rphi-min orbit (scan)|.171954789950|**.296847404341**|.145891019450|.048171111079|
|K*|.030747107975|.328194578473|−.020398119960|.048171111079|
|leadK|.190253473026|.328820050559|.105648766899|−.065347000818|

Lead baseline `.030747/.296847` pairs K* R2 with a different-orbit Rphi-min, not one
crystal (consistent w3/w4 correction).  Values read/verified w4 Phase41 local
outputs (read-only).  No R2<.021955432225, no Rphi<.296847404341, no ≤0 found.

## Mixtures / read-only context

No LP vertices were obtained to mix; own mixture evaluation not completed.
Read-only w4 Phase41 `01_n6_coset.json`: local single-coset scans (e.g.336 tested
for orbit5_R2min) and random coset mixtures found no improvement over vertex bases;
no drop below n6 minima.  w1/w4 full HiGHS LP processes were still running at wrap
(no outputs); not used as results.

## Coverage/caveats

- 1 bounded LP attempt (time limit25s, wall27.77s) → 0 vertices; **not many
  objectives**, no LPs solved to optimality.  Cannot sample/claim many LP vertices.
- No own convex-mixture evaluation; no targeted-away objectives.
- Matrix/feasibility known crystals verified.  LP is huge (15625 equalities, 11.4M
  nnz); full solve needs longer time or dedicated HiGHS warm-start.
- No counterexample/drop claim; no finite-only Theta(C7) claim; all numeric.

## Files
- `scripts/01_p6_setup_lp.py`
- `outputs/01_p6_setup_lp.json`, `02_summary.json`, `setup_lp.log`
