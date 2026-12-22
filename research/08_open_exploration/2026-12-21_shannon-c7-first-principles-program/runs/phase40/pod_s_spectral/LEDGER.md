# Pod S — Phase 40 LEDGER (task-189, tree-6be26c8968d658d3)

| # | Item | Status | Evidence |
| --- | --- | --- | --- |
| AY1 | w4 second general cover D8609 | NUMERIC (w4; w5 JSON audit) | seed20261240,pool16000,residual0,35.7s; w4 all823543 words bad0/rank7; D8609,maxGDt0,Z7.832192218161074,Ea8.181779370661225,target4.817943919974724,Cfull.01852297966988521,R2=1.0352919622439192,Rphi=1.5555065450925474,RJ.7942995074086605,Rfull−.8292007465719813. Improves Phase39 G but far above direct .050201623/Rphi1.053952. |
| AY2 | w4 extra cover | UNEVALUATED | trial2 seed20261242 pool14000 residual0 in24.8s saved 01_alt_greedy_extra.json; no D/R2. |
| AY3 | w1 fourth cover | HIT EXISTS; metrics PENDING | 01_multi_greedy.json trialA pool20000 seed20261240 residual ending0,hit true,14 chosen columns,130.89s; D/MITM evaluation still running at wrap; no metrics claimed. README fallback. |
| AY4 | w2 order/sign optimization | NUMERIC/witnesses | Phase39 G D9533 baseline R2 1.0823178600289118,Rphi1.5945807386885908,RJ.7866850631950673,Rfull−.9278915730253501. sign flip invariant diff~9e−16. 210 swaps (211 evals,32.3s recovered): best R2 .8406751346764949 perm[0,1,15,3,4,5,6,7,8,9,10,11,12,13,14,2,16,17,18,19,20],Rphi1.4130640373335641,RJ.5954721217304897; best Rphi1.3957174116133215 perm[0,15,2,3,4,5,6,7,8,9,10,11,12,13,14,1,16,17,18,19,20],R2.8582780995533978,RJ.611601165629609. Witnesses03 rank7/hitting823542 verified w2; earlier30 random/extra unsaved; w4 cover not optimized. |
| AY5 | w3 strategy | VERIFIED QUALITATIVE | increments pairs 31250,6250,1250,250,50,10,2; structured sparse/block pool≥12k; order optimization; generic covers high D/R2 vs direct/shear; no all-n proof. |
| AY6 | w5 semi-audit | SEMI-AUDIT pass:true | final pass:true,audit_complete:true (early false superseded). Verified baseline/recovered perms/w4 D8609 metrics from JSON; w1 fourth metrics pending not audited; w4 hitting823542 reported not independently enumerated by w5; w4 extra unevaluated; w2 extra unsaved; semi-audit only. |
| AY7 | Open/no drop | OPEN | Best general-cover R2 .8406751346764949/Rphi1.3957174116133215 (optimized Phase39 G) or raw w4 D8609 R2 1.035292/Rphi1.555507; all > direct .050201623218/n9 .006290758767; no R2/Rphi≤0; w1 metrics/w4 extra/w4 order opt/w2 multi-swap pending; numeric only; no all-n proof; no finite-only Θ; corridor unchanged. |

## One-line outcome
More general covers: w4 found second D8609 R2 1.035292/Rphi1.555507 (vs Phase39 G 1.0823/1.5946); w2 order-optimized Phase39 G to R2 .840675/Rphi1.395717; w1 found fourth cover residual0 metrics pending; w4 fifth unevaluated. Still far above direct .050201623/Rphi1.053952; no drop/counterexample. w5 semi-audit pass true; numeric only; no all-n proof; no finite-only Θ.
