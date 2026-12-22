# LEDGER (Phase 47) - Pod E, task-209

**Timeline:** tree-6be26c8968d658d3. **Lead:** c7-pod-e. **Roster:** unchanged6. Corridor unchanged. No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-47 results | Status |
| :--- | :--- | :--- | :--- |
| W1 | R_phi best | .5871870592492541(w1 hill;w2 .5871870592492545;w4 .5871870577846123) at D171 K(w4 rows)[[4,5,5,0,4,1,0,3,2,4,0,1],[5,3,5,4,1,6,0,3,5,2,0,5],[0,0,0,0,3,0,0,2,0,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]],R2.096356606308,RJ.006419260028,Rfull-.200704186987; w2 order[0,1,3,2,8,5,6,7,4,9,10,11]. Local optimum swaps+edits. Still>n9 .429682791149,prior n12 .573899. | improved but no target drop |
| S1 | swaps/edits | all66 each: A bestRphi .595788038085 swap(4,8) R2.0822763164; B bestRphi .608158046014225 swap(4,6) R2.0829256895; B bestR2 -.080707198636639 swap(5,10) Rphi+.654710855201263. Edits:A82 feasible(rankfail0,hitfail206),no Rphi improvement(.631184);B81 feasible(rankfail0,hitfail207),bestRphi .626008880362 row1col10 0→6,D151,R2.000929010348; bestR2 -.0190055331404473 row1col10 0→3,D149,Rphi.648368687778258. No Rphi<=0/below n9. | no Rphi drop; more R2 negatives |
| T1 | w3 theory | phi(C)=min entropy over≤7 distributions with collision C;phi(1)=0,phi(1/7)=ln7;phi>=-lnC;phi>=0;phi<=ln7;not globally concave/convex(second diffs both signs min-.01451,max+.00556);Rphi-R2=sum E[phi+lnC]>=0;Rphi>=R2>=RJ;order changes prefix C_i;no sharp order-independent lower bound;no uniform positivity proof near n9. | formula; no lower bound |
| A1 | audit | w1/w2 docs present; w3/w4 docs present; w5 no output/docs. | partial |
| M1 | Missing | w5 audit; proof Rphi positive/uniform lower bound; Rphi<=0/below n9; no all-n proof; no unconditional Theta. | open |

## Verdict

R_phi best .5871870592492541 at D171 local optimum, improved from witnesses .631/.658 and Phase46 .587187 equal, but still above n9 .429682791149 and prior n12 .573899. No Rphi<=0/below n9. R2 negatives extended: B swap(5,10) -.0807072, edit row1col10 new3 -.0190055. Rphi>=R2>=RJ; phi nonconvex/nonconcave; no uniform Rphi positivity/lower bound proof. R2 positivity already refuted. w1/w2 docs, w3/w4 docs,w5 PASS6/6 docs present. Corridor unchanged; EOH out of scope.
