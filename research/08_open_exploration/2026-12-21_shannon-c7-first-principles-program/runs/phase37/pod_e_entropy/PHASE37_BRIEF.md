# Pod E — Phase 37 brief (goal round 36): convex mixtures of distinct n9 hitting-plane crystals; optimize weights for R2/Rphi

**Program:** Shannon C7 first-principles program · **Phase:** 37 (goal round 36)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-179` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase37/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Construct **convex mixtures of distinct n9 hitting-plane crystals**
(`p_j=uniform on H_j=K_j⊥`, size117649), optimize weights (grid/1D/SLSQP/
projected) for **R2/Rphi**; **seek below n9 R2 `.006290758767`/Rphi
`.429682791149` or ≤0**. Deliver PHASE37_RESULTS/blocker/ledger. No
unconditional Theta claim; EOH out of scope.

## Baselines / crystal set

- n9 best-R2 shear K rows `[(1,0,1,2,4,1,0,0,6),(0,1,2,3,2,5,0,1,3),(0,0,0,0,0,0,1,2,3)]`
  RREF (original rows (4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)):
  R2 `+.006290758767`, Rphi `+.516431574789`, R_J `−.0208225701`, D39.
- n9 Rphi-min rows `[(1,0,4,3,5,1,0,6,0),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)]`:
  Rphi `+.429682791149`, R2 `+.261451487651`, D41, R_J `.202629573138`.
- Other n9 crystals from prior searches: Phase35 neighbor/local outputs
  (e.g. w1 local Rphi .464076 plane, w2 SA .464045, w4 .444148), Phase29/30
  PodS n9 shears/neighbors, random greedy/RREF hitting planes; collect a
  diverse set (M≥2, ideally 5–20 distinct). Verify each hitting342/rank3
  and uniform-H D-trie baseline.
- Face convexity: convex combo of P9 face points lies in P9 (R2/Rphi/RJ/
  Rfull valid; H−L `≤.882103906111`; only R2/Rphi live).

## Mixture evaluator (derive/verify; key challenge)

`p=Σ_j λ_j p_j`, `p_j=1/N` on `H_j=K_j⊥`, N=117649, support union H_j.
`m=p^TWp=Σ_{ij}λ_iλ_j W_ij/N²`, with
`W_ij=|H_i∩H_j|·Σ_{d∈D9∩(H_i+H_j)}W_d` (check; generic intersections
small). Row conditional at x∈union: `p_yW_xy/m`, y=x+d,d∈D9={0,±1}^9;
since p_y=Σ_{j:x+d∈H_j}λ_j/N, row weights over d are
`Σ_{j:x+d∈H_j}λ_j W_d / Z_x`, `Z_x=Σ_{j:d∈D9∩(x+H_j)}λ_j W_d`; normalize.
x distribution is p_x=Σ_{j:x∈H_j}λ_j/N. Enumerate union or exploit symmetry
(component row distributions; quotient by intersections). Compute sequential
C_i trie per x (or grouped x classes) for R2/Rphi. Exact for small M may be
heavy: union ≤M*117649, offsets19683; use vectorized/sparse/cached evaluator
or exact algebraic reduction. At endpoints verify uniform-H values. Include
timing/cost; approximate/Monte Carlo only if clearly flagged and not used
for claimed minima.

## Phase-37 tasks

1. **w1:** implement exact mixture evaluator for M small (2–5 crystals);
   verify endpoints n9best/n9Rphimin and m/W_ij formula; scan 2-way mixtures
   λ=(1−t,t) dense grid +1D optimize for R2/Rphi; seek below minima/≤0.
2. **w2:** assemble diverse crystal set from prior outputs/random hitting
   planes (M≥5–10); multi-weight grid/Dirichlet random/SLSQP/projected
   optimize R2/Rphi on simplex; seek below .006290758767/.429682791149 or
   ≤0; report best weights/crystals/values/coverage.
3. **w3:** theory: convexity/concavity/Jensen behavior of R2/Rphi along
   mixtures; relation to R_J/Rfull; prove mixtures cannot beat vertex? or
   identify mechanism/candidate; exact mixture formulas/symmetry; no overclaim.
4. **w4:** independent broad mixture search: random pairs/triples, Dirichlet
   weights, SLSQP/coordinate descent, crystals from different orbits/local
   Rphi improvements; seek drop/negative; report minima/coverage.
5. **w5:** PTC audit: independent mixture evaluator endpoints/pair checks,
   audit w1–w4 weight/values/claims; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE36? no—PHASE37_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member: README.md, submission.json, scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
