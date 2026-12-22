# Pod S — POD_REPORT (Phase 28)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-153` |
| Phase | 28 — n9 3D hitting subspaces and R2/R_phi minima |
| Write scope | `runs/phase28/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-28 complete |

## Verdict
**No R2≤0 or R_phi≤0 found.** New numeric n9 minima: **R2=+.006290758767** (w4/w5, below n6 min +.021955432225 but positive), **R_phi=+.429682791149** (above n6 min +.296847404346). Direct sums positive: orbit6 K⊕L3 R2=.271504684115,Rphi=.481310713513,RJ=.186899977988,Rfull=+.015904210271; orbit5 K*⊕L3 R2=.111998319064,Rphi=.480685241426,RJ=.060853091129,Rfull=+.129422322167; three lines R2=RJ=Rfull=.243753633266,Rphi=.457471988861. w1 order interleaving sampled minima: orbit6 R2=.140976276606,Rphi=.479817881888,RJ=.103382989704; orbit5 R2=.103206643314,Rphi=.464653772400,RJ=.060853091129; Rfull invariant. w2 19,208 fixed-order rank-1 shears min RJ=.160265520280,R2=.243753633266,Rphi=.457471988858; no nonpositive. w4 3,125+6,000 evals: best R2 candidate rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]] (D39,Ea2.801243955546,target1.649547815037,C=.191527553174,R2+.006290758767,Rphi.516431574789,RJ−.020822570100,Rfull+.003175784869); best Rphi candidate rows [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]] (D41,Ea2.901287858254,target1.708459928276,C=.189889019428,R2.261451487651,Rphi+.429682791149,RJ.202629573138,Rfull−.047144442521). 1,874 evals had negative RJ/Rfull; no R2/Rphi≤0. w3 structure r∈{1,2,3}, r1 any shear over hitting line (2401/K6/line), r2/r3 no example/impossibility; formulas/product additivity; shears deepen negative Rfull to −.204708 orbit6/−.077177 orbit5 in 24 samples. w5 final audit pass true,audit_complete true; independently matched all key values/candidates. All float64, no exhaustive/all-order/global exact minimum, no interval/rational cert; R2/Rphi positivity unproved; no finite-only Θ claim.

## Key results
- w1: verified split hitting/P9/order scan; sampled minima positive.
- w2: exhaustive 19208 rank-1 shears fixed order; minima above n6; no nonpositive.
- w3: rank structure/weight enumerator/shear coupling/product additivity; r2/r3 open; sampled shears deepen Rfull negativity.
- w4: broad shear/hillclimb; best R2 .006290758767 (< n6 min), best Rphi .429682791149 (> n6 min); no R2/Rphi≤0.
- w5: final audit pass; independently matched direct sums, order minima, w2 shears, w4 best candidates.
- Lead: synthesis/report.

## Blockers
No R2/Rphi≤0; no rigorous global/exact minima; all float64; no exhaustive all 3D K or all orders; r2/r3 no examples/impossibility; r1 non-hitting-line shears open; R2/Rphi positivity unproved; no finite-only Θ claim; corridor unchanged.

Files: PHASE28_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n9_split_verify/,
w2_n9_extensions/, w3_n9_structure/, w4_n9_search_opt/, w5_phase28_audit/.
