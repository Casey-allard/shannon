# Pod S — POD_REPORT (Phase 29)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-156` |
| Phase | 29 — 4D hitting subspaces at n12, R2/R_phi minima |
| Write scope | `runs/phase29/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-29 complete |

## Verdict
**No R2≤0 or R_phi≤0 at n12.** Lowest numeric n12 **R2=+.043910864451** (w1 order-minimized K*⊕K*; w5 independently verified) and **R_phi=+.573899143626** (w4 permutation candidate; w5 independently verified). Both minima are above the n9 minima (.006290758767 R2, .429682791149 R_phi) and n6 minima (.021955432225/.296847404346); n12 did not lower either in the tested set. R_J negative at K*⊕K* base (−.040796240) and R_full negative at lead⊕lead/mixed products; R2/R_phi positive. All float64 finite sums; hitting exact on2400 nonzero; no exhaustive/all-order/exact global min/interval or rational certificate. w5 final audit pass true, audit_complete true, discrepancies empty.

## Direct products (w1,w3,w5)
dim4, |K|=2401 (2400 nonzero), hitting0 bad, |K⊥|=7^8=5,764,801, exact P12, H−L12=1.1761385414818104. Base values: lead⊕lead R2 .380506946,Rphi .657640101,RJ .211297534,Rfull −.130694002; **K*⊕K* R2 .061494216,Rphi .656389157,RJ −.040796240,Rfull +.096342222**; K*⊕lead/lead⊕K* R2 .221000581,Rphi .657014629,RJ .085250647,Rfull −.017175890; n9r2best⊕L3 R2 .087541970,Rphi .668922238,RJ .060428641,Rfull +.084426996; n9rphibest⊕L3 R2 .342702699,Rphi .582173454,RJ .283880784,Rfull +.034106769; four_lines R2=RJ=Rfull .325004844,Rphi .609962652. D sizes169/121/143/117/123/81.

## w1 order/interleaving scan (sampled)
Min R2: lead⊕lead .119450131034; **K*⊕K* .043910864451** (global lowest n12 R2; order[6,9,7,0,8,3,4,5,2,11,10,1]; RJ .005354763912,Rphi .654844100390,Rfull +.096342222157,D121,bad0); K*⊕lead/lead⊕K* .081680497742; n9r2best .087541969856; n9rphibest .189927572688; four_lines .325004844355. Min Rphi: .654654437868, .639585159641, .639490328380 (K*⊕lead)/.654749269129, .616535854326, .582173454103, .609962651815. All positive; K*⊕K* base RJ negative, min-order RJ positive. w5 independently matched K*⊕K* minR2 .043910864451/minRphi .639585159641.

## Rank-1 shears (w2,w3,w4,w5)
w2: K12=K9×0+span{(u,L)}, L=(1,2,3), 117,649 shears/K9/line all hitting; 5 keys; 8,725 sampled/hillclimbed of 588,245 possible. Minima R2/Rphi at u=0 split for every key; no shear lowered below split; global min R2 .087541969856,Rphi .582173454092,RJ .034997508545; no nonpositive; witnesses hitting true D81–151. w3: rank r∈{1,2,3,4}; r1 any shear over hitting image line, r2/r3/r4 no example/impossibility; weight/product/shear formulas; 60 random shears (20 each n9 lead/K*/bestR2) all R2/Rphi larger than split (bestR2 R2 .134660–.180248 vs .087541970; Rphi .706974–.743415 vs .668922238); Rfull more negative down −.182476634; RJ positive60; R2 nonmonotone/order-dependent. w4: 5,559 evals; no R2/Rphi≤0; **best_Rphi +.573899143626** at K rows [[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]], perm[0,1,8,6,9,10,5,3,2,4,11,7]; D141,Z3.241831803465,Cfull .111068502502,Ea3.812281431596,target2.244909977707,RJ .272202479484,R2 .348599872351,Rphi .573899143626,Rfull −.047301849339; w5 independently verified2400 nonzero0 bad,D141,values match. w4 best searched R2 .0899069144 above baseline and K*⊕K*; w4 summary omitted K*⊕K*. Not exhaustive.

## Audit/blockers
w5 final pass:true,audit_complete:true,discrepancies empty; calibrated n6/n9; verified products, w1 K*⊕K* minR2/minRphi, w2 witnesses/minima, w4 best Rphi. Open: no R2/Rphi≤0; no rigorous global/exact minima (float64, heuristic/sampled; no exhaustive all4D K/all orders); r2–r4 existence open; r1 non-hitting image lines open; 8,725/588,245 shears sampled; R2/Rphi positivity unproved; R_J/R_full failures persist; no finite-only Θ claim; corridor unchanged.

Files: PHASE29_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n12_products/, w2_n12_shears/,
w3_n12_theory/, w4_n12_opt/, w5_phase29_audit/.
