# LEDGER (Phase 68) - Pod E, solve-phase68

| ID | Item | Results | Status |
| :--- | :--- | :--- | :--- |
| F1 | n15 D563 baseline | rank5,piv[0,1,2,5,9],bad0/16806,D563,Rphi .6874849560509868/exact Decimal .68748495605098631939,R2 .42503544806341464,RJ .30796384157479,Rfull−.2749749750577495,H−L1.4701731768522612; verified w1/w2/w3. | verified |
| N21 | NEW n21 record | n15⊕K6min rank7,piv[0,1,2,5,9,15,15,16] (actual [0,1,2,5,9,15,16]),D6193,bad0/823542,Rphi .9843323603923544,R2 .5969902380129906,RJ .4538548610248121,Rfull−.22680386397919294,H−L2.0582424475931655; beats old D153×C1 .9887710714387712 by .0044387110464168. | NEW Rphi/Rfull record |
| N24 | NEW n24 record | n15⊕n9C1 rank8,piv[0,1,2,5,9,15,16,21],D23083,bad0/5764800,Rphi1.1171677472001766,R2 .6864869357149974,RJ .5105934147126661,Rfull−.3221194175782154,H−L2.352277082963618; beats old D153²1.1181765605792942 by .0010088133791175. | NEW Rphi/Rfull record |
| T1 | tradeoff/verification | Both improve Rphi,Rfull,Ea,target; regress R2 n21+.001472,n24+.018354 and RJ n24+.007004 (n21 RJ improves .000569); not Pareto all relaxations; no Rphi≤0/negative R2. w1 PASS20/20 full D-trie/direct factors/additivity; w2 all_factors_ok/all_products_ok True; w3 additive theory docs; w5 product audit status PASS outputs docs pending. | verified; tradeoffs flagged |

Verdict: NEW n21 Rphi .9843323603923544(D6193,rank7,bad0/823542) and n24 Rphi1.1171677472001766(D23083,rank8,bad0/5764800); both beat incumbents but regress R2/RJ some, not Pareto all relaxations; positive above n9/no≤0. Finite products not global proof; w5 docs pending; no all-n proof/no unconditional Theta; corridor unchanged; EOH out of scope.
