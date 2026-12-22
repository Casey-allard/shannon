# LEDGER (Phase 53) - Pod E, task-227

**Timeline:** tree-6be26c8968d658d3. **Lead:** c7-pod-e. **Roster:** unchanged6. Corridor unchanged. No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-53 results | Status |
| :--- | :--- | :--- | :--- |
| B1 | baselines | Base1 n9C1² D1681,R2 .522902975303,Rphi .859365582298; Base1 n21 s0 D5043,R2 .604154186392,Rphi1.011856245252,RJ .486510357364,Rfull−.013037673952 (n21 record). Base2 n18 D1551,R2 .51354402563073,Rphi .86610071255048; Base2 n21 s0 D4653,R2 .59479523671938,Rphi1.0185913755041374 above record by .00673513. Brute hitting K18 all117648,K21base823542; structural all shears rank7/hitting823542. w5 checks. | verified |
| W1 | w1 partial full scan | parallel8 workers returned2500/58825 canonical rows(4.25% canonical,~2.13% all117649) in38.1s killed for final; best Rphi seen baseline s0 1.0118562452519053,bestR2 .5397811456910526,D observed5043–9745; zero covered below n18 record/n9/≤0; projected full~900s. symmetry s↔−s verified5 pairs max diff1.776e−15. docs/output present. | PARTIAL/not full |
| W2 | w2 partial Base2 | only3/58825 canonical: s0 D4653 Rphi1.0185913755041374,R2.59479523671938; s000001 D5781 Rphi1.145101231102,R2.593322120327; s000010 D4935 Rphi1.247078119584,R2.819754431547. Best scanned s0 above record; cube15 precompute74s; each eval0.66–0.82s; full~11–13h single/~1.4–1.6h8 cores beyond window. docs/output present. | PARTIAL |
| W4 | w4 partial Base1 | only5/117649 shears; s0 grid Rphi1.011864730004 high8.5e−6 artifact exact1.011856245252; units e0/e3 D5289 R2.760415230547,Rphi1.223122971726; e1 D5453 .823491962616/1.248883389752; e2 D6437 .655040746863/1.120329719605 all higher; Base2 not scanned; no order/local; docs. | PARTIAL |
| T1 | w3 theory all117649 D/trie Base1 | K21 shear family; D21(s)=D18zero+Ns+N−s; Z21=Z18zero+u1^3(Qs+Q−s); exact enumeration via n9 convolution: D range4723–9873,268 distinct values,hist JSON; min4723 s=((3,5,0),(3,5,0)); max9873 ((0,0,3),(0,0,3)); product s0 D5043 NOT min; Z21=7.832192218161 constant; symmetry canonical58825; Base2 D profile not enumerated; D only NOT Rphi. docs present. | D enumerated; no Rphi |
| A1 | audit | w5 docs present PASS5/5 (n18.base1_verified,n18.base2_verified,n21.base1_s0_record,n21.base2_s0_product,audit.phase53_inventory); README/submission pending; w1/w2/w3/w4 docs present. | audit PASS5/5 docs pending |
| M1 | Missing | full117649 Rphi/R2 scan; order variants/local; Base2 full scan; proof no shear beats record/n9/≤0; lower bound/KKT proof; no all-n proof; no unconditional Theta. | open |

## Verdict

Full117649 F7^6 n21 Rphi scan not completed: w1 2500/58825 canonical rows (~2.13% all),w2 3 rows,w4 5 shears; zero evaluated below n21 record1.011856245252 or n18 record .859365582298 or n9 .429682791149 or≤0. w3 enumerated all117649 D/trie Base1 only (D4723–9873,min4723 s((3,5,0),(3,5,0)),max9873 s((0,0,3),(0,0,3)),Z constant7.832192218161). w5 report PASS5/5 docs pending. Corridor unchanged; EOH out of scope.
