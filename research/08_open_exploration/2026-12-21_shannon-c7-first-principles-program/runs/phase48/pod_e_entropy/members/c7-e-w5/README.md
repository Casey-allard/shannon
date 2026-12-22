# c7-e-w5 — Phase 48: independent 343-coset evaluator; C1 crystal Rφ=.429682791149 exact; uniform q=6.332394697/6.659396020; no optimized best q delivered

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-212`. **Harness PASS 2/2** (`outputs/ptc_phase48_report.json/.txt`).

## Independent H-periodic 343-coset evaluator
For n9 plane K (3×9), `H=K⊥` size117649, quotient syndromes `s=Kx∈F7^3` 343 cosets. `q∈Δ343` is the mass distribution on cosets; `p_q` uniform within each coset (`p_x=q_s/|H|`). Row weights `q[s+Kd mod7] W_d/Z_s`, averaged over starting syndrome `s~q`. Independent implementation: all `3^9=19683` offsets, syndromes, weights, base-3 prefix levels, bincount collisions, exact scalar φ for key values (grid φ for fast scan).

**C1 = n9 Rφ-min plane** rows `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`:
- `q=δ0` (crystal, uniform on H): **R2=.261451487651482**, **Rφ=.429682791149130** (exact, matches baseline `.429682791149`), Ea=2.901287858253707, target=1.708459928276000, D41.
- `q=uniform(343)` = uniform on all F7^9 (NOT crystal): **R2=6.332394697065**, **Rφ=6.659396019626** (grid φ; w4 grid 6.659396015693), Ea=4.734427876208, target=2.787927535974.
- Cross-check n9best plane: vertex R2 `.006290758767`, Rφ `.516431574789`; uniform q R2 `6.332394697065` (same global uniform).
- **Brief wording correction:** uniform q is the uniform global F7^9 face point, not the crystal; crystal is `q=δ0` (any syndrome vertex has same H-periodic row values).

## Audit
- **w1:** output dir empty at audit run; no 343-coset evaluator or optimized q claims delivered.
- **w2:** output dir empty at audit run; no SLSQP/PG/FW/EG q claims delivered.
- **w3 `01_coset_theory.json`:** quotient343,H size117649,D41,ZD=2.415977352616,EaD=2.901287858254,targetD=1.708459928276,Eafull=4.734427876208,targetfull=2.787927535974, C1 plane values all correct; face/row-law/convention (δ0=crystal, uniform q=global uniform) correct. **FLAG:** its `R2_Rphi_uniform_q=14.725263805523` is **wrong** (`9ln7−targetfull`); correct values are **R2 6.332394697065 / Rφ 6.6593960196** (w4 grid6.659396015693). Theory no overclaim.
- **w4 `coset_opt.json`:** correct X-syndrome-averaged evaluator; C1 vertex0 R2 `.261451487651482`, Rφ `.429682747353297` (grid-φ value **4.38e−8 below exact `.429682791149` — interpolation artifact, not a real below**); uniform q R2 `6.332394697065`, Rφ `6.659396015693`; C2 n9best vertex R2 `.006290758767`, Rφ `.516431574319` (tiny grid error). Dirichlet/perturb samples on C1: e.g. perturb ε=.02 R2 `.397761377199`, Rφ `.624151821362`; ε=.05 `.599212669/.872338270`; ε=.2 `1.569978495/2.000593665` — all above baseline. Note explicitly **random/perturb only; no completed SLSQP/PG**; no optimized best q beyond vertex; no below/negative claim.
- **No optimized best q (SLSQP/PG/etc.) was delivered by w1/w2/w4**; only crystal vertex and random/perturb samples. No q below `.429682791149` or Rφ≤0; no best-q claim to recompute; no all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase48_harness.py`.
