# LEDGER (Phase 44) - Pod E, task-200

**Timeline:** tree-6be26c8968d658d3. **Lead:** c7-pod-e. **Roster:** unchanged6. Corridor unchanged. No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-44 results | Status |
| :--- | :--- | :--- | :--- |
| S1 | semigroup predictions | 2a=.043910864451/a+b=.028246190992/2b=.012581517534/2a+b=.050201623218 match known R2 minima within5e-15; Rphi product values 2a .654844100390,a+b .843853624984,2b1.032863149578,2a+b1.171275675179. FLAG n12 brief Rphi .573899143626 not product .654844100390 (different orbit). | verified |
| F1 | n15/n18 factorization | n15best 6+9 literal rank1 MI0 residual0; n18best9+9 literal rank1 MI0; n18 6+12 nonliteral rank49 MI3.89182. | literal products |
| F2 | n12 factorization | n12best contiguous6+6 rank2401=7^4 MI7.783640596 residual~1.7e-7 NONliteral; separate n12_block n6R2min² literal rank1 MI0 attains2a. n12best is order-minimized K*⊕K* (K*R2 .030747) product only noncontiguous Phase29 partition block0={0,3,5,8,9,10},block1={1,2,4,6,7,11}; value equals2a numerically. | nonliteral contiguous; attains 2a by permuted product |
| F3 | n21 variants | A n12best+n9,B n6+n6+n9,C n9+n12best,D n9+n6+n6 all value2a+b; literal rank1 across some splits (A 12+9;B12+9&6+15;C9+12;D9+12&15+6), nonliteral others rank49/343/2401 MI>0 due block order/permutation. | mixed literal across splits |
| T1 | w2 formula/w3 theory | rank_R(flatten_A|B uniform Kperp)=7^{rankKA+rankKB-rankK}; MI=(rA+rB-r)ln7; product iff exponent0. Dense n6 SVD all5 splits match; n6a,n9b primitive nonproduct(all splits rank7-49); n12 order-min K*⊕K* no contiguous product splits. Direct sum/tensor additivity contiguous; R2/Rphi/RJ order-dependent; permuted order can lower n12. KKT nonlinear couples all prefixes, no block decoupling; no proof optimality forces product; n9best shear nonproduct low .00629; nonproduct equal/lower not excluded. | formula proved; no rigidity proof |
| A1 | audit | w5 PASS3/3 docs present independent products; w2/w3 docs present; all w1-w5 docs present; w4 flattening tests product/literal/nonproduct rank49 no violation. No R2/Rphi<=0; no violation below semigroup; no all-n proof. | partial audit |

## Verdict

Known n15/n18 minima literal products; n12 best nonliteral across contiguous6+6 but order-minimized product across noncontiguous permutation attaining semigroup2a; n21 variants value2a+b literal across some splits only. No non-product state beats semigroup prediction; no R2/Rphi<=0. No KKT/block-forcing proof. w2/w3/w5 docs present; w1 docs/w4 outputs missing. Corridor unchanged; EOH out of scope.
