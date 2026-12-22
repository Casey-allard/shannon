# c7-e-w4 — Phase 37: crystal endpoints verified; exact mixture search NOT completed (partial, no claims)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 37; same roster) |
| Target | convex mixtures of distinct n9 hitting-plane crystals; optimize weights R2/Rφ; seek below `.006290758767`/`.429682791149` or ≤0 |
| Status | **PARTIAL: only exact crystal endpoints verified.** n9best R2 `.006290758767102389`, Rφ `.516431574789006`; n9 Rφ-min R2 `.2614514876514813`, Rφ `.429682791149131`; Phase35 local Rφ `.4441482822481968`; Rφ+R2-improved `.11895224339246702`. **No exact mixture evaluator, pairwise/triple/Dirichlet/SLSQP mixture optimization, or negative/drop counterexample was completed before deadline.** No mixture minima are claimed. EOH out of scope; corridor unchanged. |

## 1. Verified crystal endpoints (exact D-trie, numeric)

| crystal RREF rows | D | R2 | Rφ | hitting |
|---|---:|---:|---:|---|
| n9best `(1,0,1,2,4,1,0,0,6),(0,1,2,3,2,5,0,1,3),(0,0,0,0,0,0,1,2,3)` | 39 | **.006290758767102389** | **.516431574789006** | true |
| n9 Rφ-min `(1,0,4,3,5,1,0,6,0),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)` | 41 | .2614514876514813 | **.429682791149131** | true |
| Phase35 local Rφ `.444148` rows `(1,0,0,4,5,2,4,4,6),(0,1,0,2,4,0,6,0,6),(0,0,1,0,0,0,4,0,5)` | 33 | .26692902997935475 | .4441482822481968 | true |
| Phase35 R2-improved rows `(1,0,0,0,4,2,5,5,4),(0,1,0,0,5,6,2,3,6),(0,0,1,4,0,0,5,0,5)` | 47 | .11895224339246702 | .5296042420865821 | true |

All hit `{3,4}` over342 nonzero codewords; values from
`scripts/01_mix_endpoints.py`, `outputs/mix_endpoints.json`. Endpoints
reproduce prior baselines (float digits).

## 2. Mixture evaluator / search status — honest partial

The exact mixture evaluator for `p=Σ_jλ_jp_j` with `p_j=uniform H_j`
(`H_j=K_j⊥`, size117649) was **not implemented** in the available time:
union rows depend on x's joint syndrome in all K_j, row support over
`D9=19683` offsets, and exact per-x trie work over the union is heavy.
Consequently **no pairwise/triple grid, Dirichlet random, SLSQP/coordinate
descent, or mixture weight optimization was run**; no mixture minima or
counterexample is reported. Endpoint checks only confirm the individual
crystal baselines; they do not test convex combinations.

## 3. Missing work / obstruction

Need exact mixture evaluator (component indicator lookup per x + offset
syndrome classes; union/Monte Carlo only if flagged), then weight scans/SLSQP
over diverse crystals (including n9best, n9 Rφ-min, local Rφ improvements
and other orbits). Currently no evidence for or against a mixture below
`.006290758767` R2 / `.429682791149` Rφ; no negative found (not searched).
No uniform proof; no unconditional Θ claim; EOH out of scope; corridor
unchanged.

## 4. Artifacts

* `scripts/01_mix_endpoints.py` → `outputs/mix_endpoints.json`, `.log`
Read-only inputs: prior n9 rows and Phase35 local rows. Only this member dir
written; no pycache; no git.
