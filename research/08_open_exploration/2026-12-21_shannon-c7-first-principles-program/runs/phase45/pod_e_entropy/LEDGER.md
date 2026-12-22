# LEDGER (Phase 45) - Pod E, task-203

**Timeline:** tree-6be26c8968d658d3. **Lead:** c7-pod-e. **Roster:** unchanged6. Corridor unchanged. No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-45 results | Status |
| :--- | :--- | :--- | :--- |
| W1 | witness | K rank4 pivots[0,1,6,9],hitting0/2400,D149,Z3.241831803465; base R2 .040428933615,Rphi.661998980405,RJ−.003234735524,Rfull−.065035952278 verified w2/w3/w4/w5. | verified |
| O1 | best R2 | ALL66 swaps+greedy: best R2 .0193907911701241 at swap(3,4) perm[0,1,2,4,3,5,6,7,8,9,10,11]; Rphi .647015185295,RJ−.020930932167,Rfull−.065035952278; halved witness; still3.08× n9 R2 .006290758767; >n9 .006291; no≤0. w2/w4 match. | improved; no drop toward n9 below target |
| O2 | best Rphi | greedy Rphi hillclimb .597010947055(w4;w2 .597010956279) at perm[0,1,2,5,6,4,3,7,8,9,10,11], R2 .164495308787,RJ .111944386256; all66 min Rphi .613381437984(w4;w2 .613381447428) swap(3,6) R2 .108498900121. Both >n9 .429682791149. | improved; still >n9 |
| C1 | coverage | w2 2200 unique perms~18s (all66,greedy,2 SA runs×120,3 random restarts×2; SA weak .2631/.60736, random Rphi .6039–.6116); w4 all66+hillclimb,24 restarts+6000-step SA killed; D149 invariant; nonexhaustive12!. w5 report PASS3/3 docs pending. | partial coverage |
| M1 | Missing | w5 docs; exhaustive/global order optimization/proof; SA/restarts complete; no all-n proof; no R2/Rphi counterexample; no invalid support-E L; no unconditional Theta bound. | open |

## Verdict

Best R2 .0193907911701241 at swap(3,4) halves witness but remains3.08× n9 .006290758767; best Rphi .597010947055 remains >n9 .429682791149; no R2/Rphi≤0; D149 invariant; search nonexhaustive; no global order-min proof; no all-n proof; no unconditional Theta; corridor unchanged; EOH out of scope.
