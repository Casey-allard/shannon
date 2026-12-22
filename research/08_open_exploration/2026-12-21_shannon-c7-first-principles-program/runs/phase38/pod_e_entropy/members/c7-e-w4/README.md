# c7-e-w4 — Phase 38: w2 12-crystal inventory; M≥3 exact mixture optimization NOT completed (partial)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 38; same roster) |
| Target | convex hulls of ≥3 n9 hitting crystals; exact M≥3 mixture evaluator; Dirichlet/grid/SLSQP/projected weight optimization; seek below `.006290758767`/`.429682791149` or ≤0 |
| Status | **PARTIAL: 12-crystal set inventoried and endpoint values confirmed; exact M≥3 mixture evaluator and weight search not completed; no mixture minima/drop/negative claim.** Endpoint minima remain n9best R2 `.006290758767`, n9Rphimin Rφ `.429682791149`. EOH out of scope; corridor unchanged. |

## 1. Crystal inventory (Phase37 w2 set)

`scripts/01_inventory.py` loads
`runs/phase37/pod_e_entropy/members/c7-e-w2/outputs/01_mix_search.json`
and lists all 12 crystals with rows/D sizes/endpoint R2/Rφ:
`n9best` D39 R2 .006291/Rφ .516432; `n9Rphimin` D41 .261451/.429683;
`n9scan_greedy_1,2,10,100,101,500` D41–43 R2 .409–.441/Rφ .672–.738;
`p35_n9best_R_phi_R_phi` D39 .122738/.480239;
`p35_n9Rphimin_R2_R2` D39 .016868/.519133;
`p35sa_n9best_R_phi` D39 .261294/.464045;
`p35sa_n9Rphimin_R2` D41 .127334/.474772.
Full rows/values in `outputs/crystal_set.json`. All are hitting n9 crystals
from Phase37; no new rows generated.

## 2. M≥3 mixture search status — honest blocker

The exact M≥3 evaluator was **not implemented/completed**: row law
`K_x(x+d)=Σ_kλ_kW_d1_{x+d∈H_k}/Z0`, `Z0=2.415977352616`, but enumerating
syndrome tuples/coset classes for 3+ crystals and trie-averaging over x is
heavy; no Dirichlet grids, SLSQP, projected gradient or coordinate descent
was run. **No M≥3 weight vector was evaluated; no mixture minimum,
below-baseline point, or negative counterexample is claimed.** Phase37
pair curves (w1 3 crystals; PodS 10 pair curves) all had interiors above
endpoints, but that does not settle M≥3 hulls.

## 3. Missing work

Implement exact M≥3 mixture evaluator (common intersection/syndrome classes
or union-support vectorized D9), verify endpoints/pair slices (e.g.
n9best↔n9Rphimin t=.5 R2 .9399781556/Rφ1.2565195259), then Dirichlet/SLSQP/
projected/coordinate optimization on triples/quads from 12-crystal set.
Until then no drop/negative claim. No uniform proof; no unconditional Θ
claim; EOH out of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_inventory.py` → `outputs/crystal_set.json`, `.log`
Read-only input: Phase37 w2 `01_mix_search.json`. Only this member dir
written; no pycache; no git.
