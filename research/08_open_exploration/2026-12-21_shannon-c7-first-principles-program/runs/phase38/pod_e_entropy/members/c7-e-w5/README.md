# c7-e-w5 — Phase 38: exact M=3 mixture evaluator; endpoints/pair slices reproduced; no simplex drop

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-182`. **Harness PASS 3/3** (`outputs/ptc_phase38_report.json/.txt`).

## Independent exact M=3 evaluator
Crystals: K1=n9best, K2=n9Rphimin (rows as prior), plus **K3=`[[1,0,6,2,3,2,0,6,3],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`**, a third hitting crystal constructed inside rowspan(K1+K2): rank3, all 342 nonzero words hit `{3,4}`. It is **not** in the Phase37 w2 12-crystal set; chosen so K1+K2+K3 rank=5, giving a compact exact test.

`L=H1∩H2∩H3` dim4 size2401; `H_i/L` size49; **union cosets 139**; `Z0=Nθ^-9=2.415977352616`; coset weight `Σ_k λ_k ind_k/49`; row leaves `d` with weights `W_d Σ_k λ_k 1[x+d∈H_k]/Z0`, exact trie per coset.

| weights (λ1,λ2,λ3) | R2 | R_phi | R_J |
| :--- | ---: | ---: | ---: |
| (1,0,0) n9best | **.006290758767** | **.516431574789** | −.020822570100 |
| (0,1,0) n9Rphimin | .261451487651 | **.429682791149** | .202629573138 |
| (0,0,1) K3 | .383500767848 | .660584614714 | .283758568462 |
| (.75,.25,0) | **.650018827861** | **1.035452667144** | .543138956560 |
| (.5,.5,0) | **.939978155608** | **1.256519525908** | .807480510000 |
| (.25,.75,0) | **.850674145693** | **1.107898941649** | .719562749111 |
| (1/3,1/3,1/3) | 1.333360593110 | 1.636345882000 | 1.181306903455 |

Pair slices λ=(.75,.25,0),(.5,.5,0),(.25,.75,0) reproduce Phase37 K1/K2 t=.25/.5/.75 **exactly**; pure endpoints include K3; all weights sum1 and `Zerr<1e−9`. **Coarse 15-point simplex grid (weights multiples .25): minima at endpoints** `.006290758767` (R2) and `.429682791149` (Rφ); interiors high; no R2/Rφ≤0, no below-endpoint drop.

## Audit
- **w3 `01_hull_geometry.json`:** 12 crystals; pair rank histogram `{5:8,6:58}`; triple rank `{7:9,8:91,9:120}`, coset classes min `.7057e4` at `(n9best,n9Rphimin,n9scan_greedy_100)` rS7, max351919 at rS9; quadruple rS `{8:4,9:491}`, coset min65197/max468595; theory L dim `9−rS`, inclusion–exclusion counts, Carathéodory does not imply vertex minimum, no quasiconcavity proof. Geometry only; no mixture values/minima claimed. Our custom triple has rS5/cosets139 because K3 lies in rowspan(K1+K2); w3’s 12-crystal triples have min rS7/cosets7057.
- **w4 `crystal_set.json`:** 12 crystal endpoints verified (n9best R2 `.006290758767`, n9Rphimin Rφ `.429682791149`); `M3_status` explicitly **“M>=3 exact mixture evaluator and Dirichlet/grid/SLSQP/projected optimization NOT completed; endpoints only”**; no M≥3 minima/counterexample claims; partial.
- **w2:** output directory empty at audit run; no w2 M≥3 search/minima claims accepted.
- **w1:** no new phase38 M≥3 mixture JSON output at audit run; old files only; no w1 M≥3 claims accepted.
- **No M≥3 drop found** in our exact triple endpoints/pair slices/15-point simplex grid; Phase37 pair interiors above endpoints; w1/w2 full M≥3 optimization absent, w4 endpoints only; coverage limited; no global convexity/concavity/all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase38_harness.py`.
