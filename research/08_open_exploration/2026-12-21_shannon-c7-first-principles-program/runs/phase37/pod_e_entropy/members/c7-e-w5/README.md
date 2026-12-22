# c7-e-w5 — Phase 37: exact coset-reduced mixture evaluator; endpoints minimal, pair mixtures rise; no R2/Rφ drop

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-179`. **Harness PASS 2/2** (`outputs/ptc_phase37_report.json/.txt`).

## Exact mixture evaluator (K1=n9best, K2=n9Rphimin)
K1 rows `[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]`; K2 rows `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`. Both dim3, share row3 ⇒ rank(K1+K2)=5, **L=H1∩H2 dim4 size2401**; H_i/L size **49**; union has 49+49−1=**97 cosets** of L. Coset X-weight `(λ1 ind1+λ2 ind2)/49`.
Row law: `K_x(x+d)=W_d Σ_l λ_l 1[x+d∈H_l]/Z0`, `Z0=Nθ^-9=2.415977352616`; `N=117649`, m=θ^-9. All cosets check `ΣW=Z0` (Zerr<1e−9), total weight1. Exact trie per coset (97) gives R2/Rφ.

**Grid λ=(1−t,t):**
| t | R2 | R_phi | R_J |
| :-: | ---: | ---: | ---: |
| 0 | **.006290758767** | **.516431574789** | −.020822570100 |
| .25 | .650018827861 | 1.035452667144 | .543138956560 |
| .50 | .939978155608 | 1.256519525908 | .807480510000 |
| .75 | .850674145693 | 1.107898941649 | .719562749111 |
| 1 | **.261451487651** | **.429682791149** | .202629573138 |

Endpoints reproduce K1 and K2 exactly. Interiors are far **above** both endpoints (t=.5 max in grid); no R2/Rφ drop; all positive.

## Audit
- **w2 `01_mix_search.json`:** 12 crystals, pair scans only `n9best__n9Rphimin` and `n9best__n9scan_greedy_1`; pair cosets **97**, `cweight=1/49=.0204081632653`, matching our corrected evaluator; grid t=.5 matches our exact values (.939978156/1.256519526); `any_pair_R2_le_0=False`, `any_pair_Rphi_le_0=False`, `any_below_n9_R2=False`, `any_below_n9_Rphi=False`; **min pair R2 `.006290758767` at t=0 (n9best)**, **min pair Rφ `.429682791149` at t=1 (n9Rphimin)**. No mixture below endpoints, no negative.
- **w3 `01_mixture_theory.json`:** N117649,Z0=2.415977352616,θ^-9; ranks r1=3,r2=3,r_sum=5,**intersection_dim4,size2401** matches our calculation; shift weight checks constant Z0; endpoints match; row law `μ_{k,x}(d)=W_d1_{x+d∈H_k}/Z0` averaged by λ; P9 convex face, entropy concavity, H−L≥.882103906111; no general convexity/concavity theorem, no overclaim. Note w3 W_ij text generic overlap343 vs this pair shared-row intersection2401; its ranks are correct.
- **w4 `mix_endpoints.json`:** only 4 crystal endpoints (n9best/n9Rphimin/others) verified; `mixture_status` explicitly “exact mixture evaluator not completed; no pairwise/triple/Dirichlet/SLSQP mixture evaluations”; no mixture minima claimed; partial deliverable.
- **w1:** no new phase37 mixture JSON output at audit run; old outputs only; no w1 mixture claims accepted.
- **No mixture drop:** our exact endpoints/grid + w2 pair scan agree; interiors increase sharply; no R2/Rφ≤0; no below-min result; search coverage limited (2 pairs w2, endpoints-only w4, w1 absent) and no global convexity/all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase37_harness.py`.
