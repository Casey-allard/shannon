# Pod E — Phase 38 brief (goal round 37): M≥3 multi-weight convex mixtures of n9 hitting crystals; optimize R2/Rphi

**Program:** Shannon C7 first-principles program · **Phase:** 38 (goal round 37)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-182` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase38/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

**Optimize R2/Rphi over convex hulls of ≥3 n9 hitting crystals** (M≥3
uniform K_j⊥), using Dirichlet samples/SLSQP/projected/hillclimb on weights;
**include remaining Phase37 crystals** (w2 12-crystal set beyond scanned
pair). Seek below n9 R2 `.006290758767` or Rphi `.429682791149`, or ≤0.
Deliver PHASE38_RESULTS/blocker/ledger. No unconditional Theta claim; EOH
out of scope.

## Baselines / prior Phase37

- n9best rows RREF `[(1,0,1,2,4,1,0,0,6),(0,1,2,3,2,5,0,1,3),(0,0,0,0,0,0,1,2,3)]`:
  R2 `+.006290758767`, Rphi `+.516431574789`, D39.
- n9Rphimin rows `[(1,0,4,3,5,1,0,6,0),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)]`:
  R2 `+.261451487651`, Rphi `+.429682791149`, D41.
- n9localRphi rows from Phase35/local (R2 `.136762120178`,Rphi `.464076115061`).
- Phase37 w2 12 crystals in `runs/phase37/pod_e_entropy/members/c7-e-w2/outputs/01_mix_search.json`
  (n9best, n9Rphimin, n9scan_greedy_1 R2 .424640/Rphi .680415, etc; 12 total).
- Phase37 w1 all3 pairs among3 crystals rank5/mult2401/97 support classes;
  every pair interior strongly above endpoints (max R2~.94–.95, Rphi~1.26);
  minima at endpoints. Pod S Phase37 all10 pairs among5 crystals interiors
  above endpoints. No M≥3 continuous optimization completed.
- All uniform n9 crystals are P9 face; convex p=Σλ_jp_j∈P9. `Wp_j=θ^-9 1`
  all face points ⇒ `m=θ^-9` constant, `p_i^TWp_j=θ^-9`, `Z0=Nθ^-9=
  2.415977352616`.

## M≥3 mixture evaluator (exact; key)

`p_x=Σ_{k:x∈H_k}λ_k/N`. Row law from Phase37:
`μ_{k,x}(d)=W_d1_{x+d∈H_k}/Z0` is a probability over box offsets d∈D9 for
EVERY x (not only x∈H_k), and mixture conditional row is
`K_x(x+d)=Σ_k λ_k μ_{k,x}(d)`. Thus for each x in union H_k, row weights
over d are `Σ_kλ_k W_d1_{x+d∈H_k}/Z0`; compute sequential C_i trie per x,
average by p_x. For M=3/4, exact via common intersection L=∩H_k cosets:
x classes in H_k/L (size7^{6−dimL}); row to coset y+L; p_x=(Σλ_k1_{x∈H_k})/(N);
or directly union support (M≤4) with vectorized D9. Verify endpoints and
pair slices reproduce Phase37 values (n9best↔n9Rphimin t=.5 R2 .9399781556,
Rphi1.2565195259; t=.25 .650018827861/1.035452667144). Include cost/timing;
approximate only if flagged and not used for claimed minima.

## Phase-38 tasks

1. **w1:** extend exact mixture evaluator to M≥3 (triple of Phase37 w1
   crystals first; then groups of 3–4 from w2 12 sharing common subspace if
   possible). Verify endpoints/pair slice. Dirichlet samples/grid/SLSQP/
   projected/hillclimb on weights; optimize R2 and Rphi; seek below
   `.006290758767`/`.429682791149` or ≤0; report best weights/values/coverage.
2. **w2:** use the 12 Phase37 crystals (including remaining 10 not pair
   scanned); select ≥3-crystal subsets; evaluate/optimize weights with exact
   evaluator via common intersections/coset classes; Dirichlet/SLSQP/
   projected/hillclimb; seek drop/≤0; report best subset/weights/values/
   coverage.
3. **w3:** theory: M≥3 convex hull geometry, intersection L/dim, coset class
   counts, row law; Carathéodory/local minima; any convexity/concavity or
   lower-envelope argument; obstruction to drop below vertices; no overclaim.
4. **w4:** independent M≥3 search on diverse crystals from Phase37 w2 set;
   Dirichlet weights/grid/SLSQP/coordinate descent/projected; exact evaluator;
   seek drop/≤0; report minima/coverage.
5. **w5:** PTC audit: independent M≥3 mixture evaluator endpoints/pair slice
   and best weights; audit w1–w4 values/claims; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE38_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
