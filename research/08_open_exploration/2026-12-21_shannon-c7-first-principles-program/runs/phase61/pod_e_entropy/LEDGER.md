# LEDGER (Phase 61) - Pod E, task-242

| ID | Item | Results | Status |
| :--- | :--- | :--- | :--- |
| N1 | NEW RECORD | D153 order pi=[0,1,2,4,5,8,6,9,7,10,11,3], K RREF rows given in brief/README; rank4,bad0/2400,D153,Rphi .5642481330892415 (w5 .564248133089245),R2 .3392741907888168 (w5 .33927419078882215),RJ .2557037819542396 (w5 .25570378195424137),Rfull−.14757344989641386. Beats baseline .5650165430524434 by .000768409963; positive above n9 .429682791149; no≤0/negativeR2. | VERIFIED new record |
| B1 | D153 baseline | rank4,piv[0,1,2,3],bad0/2400,D153,Z3.2418318034649185,Ea4.0347080778503805,target2.375888712210673,R2 .3432971489908172,Rphi .5650165430524434,RJ .257369186785597,Rfull−.14757344989641386; w5 independent matches. | verified |
| S1 | all66 swaps | all rank4,D153,bad0; min Rphi equals baseline at pair[3,6]; below0; max .747123843058. w2/w4/w5 independent. | no lower |
| E1 | all288 edits | rankfail0,hitfail183,feasible105; all105 exact; best equals baseline at edit r0c0val6 D153; below0; no≤0; best feasible R2 .333540683652 at edit[1,3,6],D123. w2/w4/w5. | no lower |
| P1 | permutation hill/SA | w2 corrected SA10×180 over2804 unique orders,11.94s found new record; polish0 steps. w4 independent greedy0 steps,SA10×120=1210 trials identity best,31s, did not visit w2 order; reported grid min .565023006027 high artifact. | new record via w2; verified |
| A1 | audit | w5 PASS4/4 docs: independently verified new record/baseline/all66/all105 counts; w3 theory docs; ALL w1-w5 docs present; w1 FINAL docs/output present. | verified; w1 complete docs present |

Verdict: NEW n12 Rphi record .5642481330892415 (D153 reordered), beats .565016543052 by .000768409963, still positive above n9 .429682791149. All66 swaps and all105 feasible single-entry edits no lower; w4 SA no improvement. Finite permutation search not global proof; no all-n proof/no unconditional Theta; corridor unchanged; EOH out of scope.
