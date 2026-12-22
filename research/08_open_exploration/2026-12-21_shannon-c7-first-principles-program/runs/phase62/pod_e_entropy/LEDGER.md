# LEDGER (Phase 62) - Pod E, task-245

| ID | Item | Results | Status |
| :--- | :--- | :--- | :--- |
| B1 | newest D153 baseline | RREF rows in brief; rank4,piv[0,1,2,3],bad0/2400,D153,Z3.241831803464918,Rphi .5590882802896195,R2 .3340663669789712,RJ .25179456745263584,Rfull−.14440468029020392,Ea4.029036883450888,target2.3725491578988067; weight hist differs Phase60 D153 base. w3/w5 verified. | verified; positive above n9 |
| W1 | w1 deep | outputs existing wall35.04s,sub exact1401,sub proposals5060,order evals37297,best .5590882802896151 improvement0.0 below_record False positive True; orderSA12 restarts20.03s baseline; all66 swaps/all123 feasible edits no lower; best feasible R2 .3306887285682856 reported not w5 audit. docs/submission present. | complete outputs; no improvement |
| W2 | w2 complete | baseline .5590882802896164,R2 .3340663669789663,RJ .2517945674526336,Rfull−.1444046802902026; all66 swaps best baseline swap[2,6]; all288 edits rankfail0,hitfail165,feasible123,best baseline within1.3e−15; orderSA8×140 baseline; general30 restarts/gens,1364 unique spaces+1074 unique orders,3150 attempts,1240 hitting-feasible,46.85s; below flags false; top20 archive. docs present. | complete; no improvement |
| W4 | w4 complete | baseline .5590882802896151,R2 .334066366978966; all66 swaps; all288 edits rankfail0,hitfail165,feasible123; swap hill0; permutationSA8×120=960; evolution59 gens,pop28,proposals3418,unique2229,cache322,rankfail249,hitfail2012,42.1s; best grid baseline artifact exact baseline; no lower. docs present. | complete; no improvement |
| T1 | w3 theory | verified baseline; all288 raw single-entry edits rankfail0,hitfail165,feasible123; all66 hitting-safe; separating prefix none injective size4/5,size6=45,size7=189,size8=246; injective6-prefix trailing deterministic target; no proof. docs present. | verified theory |
| A1 | audit | w5 FINAL docs present PASS2/2 (baseline.D153_newest_verified,audit.phase62_member_claims) docs present; w1 docs/submission present; w2/w3/w4 docs present. | partial docs |

Verdict: NO improvement below .559088280290 or Rphi≤0 in completed w1/w2/w4 searches; best equals baseline. w1 low positive R2 .3306887285682856 reported not w5-audited. Finite stochastic incomplete, not global proof; no all-n proof/no unconditional Theta; corridor unchanged; EOH out of scope.
