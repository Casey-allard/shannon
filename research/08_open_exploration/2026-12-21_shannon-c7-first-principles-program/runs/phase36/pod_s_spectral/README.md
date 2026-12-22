# Pod S — Phase 36 (`c7-pod-s`, task-177, tree-6be26c8968d658d3)

Focus: construct/optimize 7D hitting subspaces at n21; evaluate R2/Rphi; seek
minima/counterexample. No finite-only Θ claim.

**FINAL:** No n21 R2≤0 or Rphi≤0; no drop below n9 R2 .006290758767. Lowest
n21 R2 **.050201623218** at direct n12bestR2⊕n9bestR2 and n15bestR2⊕n6bestR2
(w1; w5 verified AB direct; D4719), above n18 .012581517534 and n9
.006290758767. Lowest n21 Rphi **1.053952245671** at w2 shear key
n6bestR2⊕n9bestRphi⊕line s[0,0,0,0,0,5] D4961,R2 .455361709827 (w4 finds same
value 1.053952245685 at s[0,0,0,0,0,2]); below seven-lines direct
1.067434640676. Best sheared R2 .121268174001 (w2 keyD n6bestR2⊕n9bestR2⊕line
s[1,5,0,0,0,0],D4563,Rphi1.157844119309,RJ.040227680418,Rfull+.067322318160)
above direct best .050201623218. n21 dim7=n/3 tight; |K|823543/823542 nonzero,
direct bases hitting0 bad; |K⊥|7^14; H−L21=14ln7−21lnθ=2.058242447593166.
w2 926 evals over5 keys (effective s∈F7^6=117649); w4 363 shears over3 K18
bases no R2 improvement. w3 18+3 shear theorem any φ,7^12 shears but effective
s F7^6; n9 shear R2 .125286→.006291(95%), n18 .109497→.040017(63.5%) still
above direct; no n21 shear beat direct. w1 order scan R2 unchanged, Rphi
minima AB1.115165026,C1.164610847; w5 re-audit pass:false/audit_complete:false
/core true only because w4 outputs appeared after its re-audit; verified
w1/w2/w3 numeric/AB direct, w4 not audited by w5. All float64; no exact cert;
no all-n proof; corridor unchanged.

Read: PHASE36_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_n21_direct/, w2_n21_shears/, w3_n21_theory/,
w4_n21_search/, w5_phase36_audit/.
