# LEDGER (Phase 46) - Pod E, task-206

**Timeline:** tree-6be26c8968d658d3. **Lead:** c7-pod-e. **Roster:** unchanged6. Corridor unchanged. No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-46 results | Status |
| :--- | :--- | :--- | :--- |
| N1 | R2<=0 counterexample | n12 D171 witness swap(6,11) order[0,1,2,3,4,5,11,7,8,9,10,6],rank4,bad0/2400,D171,Ea4.128111493,target2.430890491,Cfull.107508399,R2 −.091654324888,Rphi+.631184166760,RJ−.154220326134,Rfull−.200704186987. w1(w1 MITM+brute),w2,K direct+order D-trie,w4 all66,w5 two full-offset implementations all confirm. Candidate RREF rows[[1,0,1,4,2,1,0,0,2,1,0,2],[0,1,2,2,3,5,0,0,6,5,0,6],[0,0,0,0,0,0,1,0,0,5,3,4],[0,0,0,0,0,0,0,1,5,1,0,4]]. R2 positivity on n12 face REFUTED; Rphi positive; HL unchanged. | CONFIRMED R2<=0 |
| N2 | negative edit | row3 col7 0->5: D149, valid hitting rank4, R2 −.01231490227476595,Rphi.658238108061,RJ−.053207557049,Rfull−.096185111771 confirmed w1/w4/w5. w2 85 feasible/.013078 inconsistent; flag vs82 feasible other four. | confirmed negative |
| S1 | swaps/edits/SA | all66 swaps .18s: best R2 negative above; best swap Rphi .595788038085 swap(4,6) order[0,1,2,3,6,5,4,7,8,9,10,11] R2.0822763164. w1 288 edits .40s: rankfail0,hitfail206,feasible82; best R2 negative edit; best Rphi equals witness .638258822395. SA/hill Rphi best .587187057785–.587187059249 still>n9 .429682791149; no negative Rphi. SA positive R2+.001893861361<n9 .006290758767 at D171(w2;w4 swap[5,11]). | R2<=0 found; Rphi no drop |
| T1 | w3 theory | witness verified D171,Z3.241831803465,hist; R2 .0132830642853>n18 2b .012581517534 (brief wording false); permutation invariants,D not monotone,min separating prefix6(no4/5;57 six-subsets injective,size7 266,size8 320); no rearrangement/order lower bound; edits nonlocal. docs present. | theory/numeric correction |
| A1 | audit | w2/w3 docs present; w1/w4 complete docs present (outputs present); w5 docs present PASS4/4. Missing docs; no analytic explanation/all-n proof; Rphi positivity remains; no Rphi<=0; no unconditional Theta. | partial docs |

## Verdict

CONFIRMED n12 R2<=0 counterexample −.091654324888 at swap(6,11), independently verified four ways; negative edit −.012314902275 too. R2 positivity relaxation REFUTED on n12 face; Rphi remains positive (.631184), no Rphi<=0/below n9 .429682791149; Rphi best .587187 above n9. H−L true gap unchanged; corridor unchanged; no all-n proof; no unconditional Theta; EOH out of scope.
