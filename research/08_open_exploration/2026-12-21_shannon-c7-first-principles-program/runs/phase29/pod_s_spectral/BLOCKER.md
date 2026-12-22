# Pod S — Phase 29 BLOCKER (task-156, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: construct 4D hitting subspaces K≤F7^12, evaluate
R2/R_phi by trie, optimize/shear/search for minimal R2; report
minima/counterexample. No finite-only Θ claim.

## VERIFIED RESULTS

1. **n12 products K6a⊕K6b (w1,w3,w5):** dim4,2400 nonzero all hit{3,4}0 bad,
   |K⊥|=7^8=5,764,801 exact P12; H−L12=8ln7−12lnθ=1.1761385414818104.
   Base values: lead⊕lead D169,Ea4.024574378,target2.369921355,
   Cfull.106540791,RJ.211297534,R2.380506946,Rphi.657640101,Rfull−.130694002.
   **K*⊕K* D121,Ea3.540783115,target2.085034772,Cfull.112885980,
   RJ−.040796240,R2.061494216,Rphi.656389157,Rfull+.096342222.**
   K*⊕lead/lead⊕K* D143,Ea3.782678747,target2.227478064,
   Cfull.109667505,RJ.085250647,R2.221000581,Rphi.657014629,
   Rfull−.017175890. n9r2best⊕L3 D117,Ea3.565491919,target2.099584862,
   Cfull.112588933,RJ.060428641,R2.087541970,Rphi.668922238,
   Rfull+.084426996. n9rphibest⊕L3 D123,Ea3.665535821,target2.158496975,
   Cfull.111625725,RJ.283880784,R2.342702699,Rphi.582173454,
   Rfull+.034106769. four_lines D81,Ea3.056991852,target1.800148188,
   Cfull.119414693,RJ=R2=Rfull.325004844,Rphi.609962652.
2. **w1 order/interleaving scan (sampled; not exhaustive12!):** minima R2/Rphi:
   lead⊕lead .119450131034/.654654437868,RJ.044263557232; **K*⊕K*
   R2 .043910864451 (GLOBAL LOWEST n12 R2 found; order
   [6,9,7,0,8,3,4,5,2,11,10,1]; RJ.005354763912,Rphi.654844100390,
   Rfull+.096342222157,D121,bad0), Rphi .639585159641;** K*⊕lead
   .081680497742/.639490328380; lead⊕K* .081680497742/.654749269129;
   n9r2best⊕L3 .087541969856/.616535854326; n9rphibest⊕L3
   .189927572688/.582173454103; four_lines .325004844355/.609962651815.
   All R2/Rphi positive; RJ K*⊕K* base negative but min-order RJ positive;
   Rfull invariant values as above. w5 independently recomputed K*⊕K* minR2
   .043910864451 and minRphi .639585159641.
3. **w2 rank-1 shears n9→n12:** K12=K9×0+span{(u,L)}, L=(1,2,3),
   u∈F7^9 modK9,117,649 shears per K9 per hitting line, all hitting.
   5 K9 keys; **8725 shears sampled/hillclimbed of 588,245 possible**. For
   every key sampled minima R2/Rphi at u=0 split; **no shear lowered R2 or
   Rphi below split**. Global sampled min R2=.087541969856 (bestR2 key),
   Rphi=.582173454092 (bestRphi key), RJ min=.034997508545 (shear lowers RJ
   below direct; positive). No R2/Rphi/RJ≤0; witnesses hitting true,D81–151.
4. **w3 theory/shears:** rank r∈{1,2,3,4}; r1 any shear over hitting image
   line,117,649 per K9/line; r2 K0 dim2 n6 hitting plane + affine 2-plane
   lifts avoid B9 over bad w; r3 K0 1D hitting line in F7^9 + affine line
   lifts; r4 graph A:F7^3→F7^9 At∉B9 all215 bad t; no r2–r4 example/no
   impossibility. Weight formulas N_a,Z=7^8θ^-12,E,Cfull,target,Rfull;
   product additivity; shear D12={(d9,d3)∈D9×D3:d9∈K9⊥,d3·L=−d9·u}.
   60 random shears (20 each n9 lead/K*/bestR2), fixed order: all R2/Rphi
   larger than split (bestR2 R2 .134660–.180248 vs split .087541970; Rphi
   .706974–.743415 vs .668922238); Rfull more negative down −.182476634
   (bestR2),−.175259496(n9 lead), K*[−.048138,+.051432]; RJ positive all60.
   R2 nonmonotone/order-dependent; Hitting rate≤1/3 tight n12 dim4; no all-n
   proof.
5. **w4 broad search:** 5,559 evaluations (rank-1 shears from n9 bases with
   random u; K6lead+random hitting K6'+shear; coordinate permutations);
   negative_count0 for R2/Rphi (some Rfull/RJ negative). **Best Rphi
   +.573899143626 (GLOBAL LOWEST n12 Rphi found):** K rows
   [[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],
   [0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]],
   perm[0,1,8,6,9,10,5,3,2,4,11,7]; D/A_size141,Z3.241831803465,
   Cfull.111068502502,Ea3.812281431596,target2.244909977707,
   RJ.272202479484,R2.348599872351,Rphi.573899143626,Rfull−.047301849339.
   w5 independently verified2400 nonzero0 bad,D141,all match.
   w4 best searched R2=.0899069144 (above baseline .08754197 and K*⊕K* min
   .043910864); w4 summary omitted K*⊕K*, so not global min. Not exhaustive.
6. **w5 final audit:** pass:true,audit_complete:true (early false superseded),
   discrepancies empty. Independent n12 D-trie calibrated n6/n9; verified
   products, w1 min-order R2 .043910864451 and minRphi .639585159641,
   w2 witnesses/minima, w4 bestRphi K (2400 nonzero0 bad,D141,values match).
   Global lowest R2 .043910864451; lowest Rphi .573899143626; both positive.

## REMAINING BLOCKERS

### B1. No R2/Rphi≤0 at n12
All tested positive; lowest R2 .043910864451>0, lowest Rphi .573899143626>0.
No proof of positivity. Both minima above n9 minima .006290758767/
.429682791149 and n6 .021955432225/.296847404346; n12 did not lower in tested
set.

### B2. No rigorous global minima/exact certificate
All float64 finite sums; no interval/rational exact values; no exhaustive
all-4D hitting K≤F7^12 or all coordinate orders. w1 order scan sampled/
hillclimb; w2 8725/588245 shears sampled; w4 5559 heuristic. Direct products
give algebraic additivity only.

### B3. Structural coverage gaps
r2 (K0 dim2 n6 hitting plane + affine 2-plane B9-avoiding lifts), r3 (K0
dim1 n9 hitting line + affine lines), r4 (graph A:F7^3→F7^9 avoiding B9 on215
bad t) have no constructed example and no impossibility proof. r1 only
hitting image lines L=(1,2,3); non-hitting L open; not all8 hitting lines×
117649 shears×orders. General greedy/random column covers not completed
w3/w4 beyond shears/permutations/random K6'.

### B4. R_J/R_full failures persist; R2/Rphi live
K*⊕K* base R_J=−.040796240<0; lead⊕lead Rfull−.130694002, mixed
lead/K*−.017175890; w3 shears deepen Rfull; R_J/R_full positivity already
refuted. Only R2/Rphi positive tested and unproved. H−L12=1.176138541 positive.
No finite-only Θ claim; corridor unchanged
3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker to carry forward
> **No R2/Rphi≤0 at n12. Lowest n12 R2=+.043910864451 at order-minimized
> K*⊕K*; lowest Rphi=+.573899143626 at w4 permutation candidate; both above
> n9 minima .006290758767/.429682791149. n12 products base K*⊕K* R2
> .061494216,Rphi .656389157,RJ−.040796; w2 8725 sampled shears all R2/Rphi
> minima at u=0 split, no lowering/nonpositive; w3 60 shears raise R2/Rphi,
> deepen negative Rfull; w4 5559 evals no R2/Rphi≤0; w5 pass. All float64,
> no exhaustive/all-order/exact global min; r2-r4 open; R2/Rphi positivity
> unproved.**
