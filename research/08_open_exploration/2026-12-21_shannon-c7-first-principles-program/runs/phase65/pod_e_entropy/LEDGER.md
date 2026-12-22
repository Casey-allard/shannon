# LEDGER (Phase 65) - Pod E, task-254

| ID | Item | Results | Status |
| :--- | :--- | :--- | :--- |
| B1 | baseline K15_0 | D153⊕line rank5,piv[0,1,2,3,12],bad0/16806,D459,Rphi .7115789432432673 (w5 .7115789432432749),R2 .41531757806761904,RJ .33304577854130235,Rfull−.06315346920154896,HminusL1.4701731768522621; w1/w3/w5 independent. | verified baseline |
| S1 | w1 search | wall59.21s: single-entry450 rankfail0/hitfail180/feasible270 below0; column shears1260 rankfail0/hitfail465/feasible795 below0; swaps105 below0; orderSA8×800 below0; random200 hitting0 badmean107.9. Additional191s: multi-entry k2/3/4/6/8 feasible189/106/57/14/4 all below0; row replacement37/6/0 below0; sparse row add223/153/119/91 below0; repair4/12 hit steps44,39,82,92 minRphi.99690; crossover800 feasible69 below0. Total~2000 exact candidate evals+6400 order evals. Best baseline unchanged. | no improvement |
| A1 | audit | w5 FINAL docs present PASS,candidates n_occ47,n_unique23,bad_claims[],best_independent baseline .7115789432432749 logical improvement8.4e−15 float noise not new record; w3 baseline high precision outputs; w2 baseline output only no search; w1 docs present,w3 docs present. | no new candidate |

Verdict: NO improvement below .7115789432432673 or Rphi≤0 in w1 substantial search; best remains baseline D153⊕line. w2 independent search missing; stochastic incomplete not global proof; no all-n proof/no unconditional Theta; corridor unchanged; EOH out of scope.
