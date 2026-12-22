# Pod S — Phase 36 BLOCKER (task-177, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: construct/optimize 7D hitting subspaces at n21; evaluate
R2/Rphi; seek minima/counterexample. No finite-only Θ claim.

## VERIFIED RESULTS

1. **Direct sums n21 (w1,w3,w5):** dim7=n/3 tight; |K|=823543 (823542 nonzero),
   hitting{3,4}0 bad,K∩B21={0},|K⊥|7^14 exact P21; H−L21=14ln7−21lnθ=
   2.058242447593166. Values:
   - AB n9bestR2²⊕L3 D4563: Ea6.3667358742026465,target3.7491326770793356,
     Cfull.021563882767355307,RJ+.039606070889,R2 .093832728623,
     Rphi1.185353812532,Rfull+.087602780826.
   - C n12bestR2⊕n9bestR2 D4719: R2 **.050201623217962066**,
     Rphi1.171275675179,RJ−.015467806188,Rfull+.099518007026.
   - D n15bestR2⊕n6bestR2 D4719: R2 **.050201623217962066**,
     Rphi1.171275675179,RJ−.029714103487,Rfull+.099518007026.
   - E seven_lines D2187: R2=RJ=Rfull.568758477621,Rphi1.067434640676.
   **Lowest n21 R2 .050201623218 at C and D — still above n18 .012581517534
   and n9 .006290758767.** AB Rfull=.087602781 is one L3 block; assignment's
   .250105203 used 3×line inconsistent. w1 closing table typo AB target/Cfull;
   JSON/w5 authoritative.
2. **w1 sampled order scan (17 evals/base; not exhaustive):** R2 unchanged
   for all bases; min Rphi AB1.115165026,C1.164610847,D1.171275675; Rfull
   invariant. No R2/Rphi≤0.
3. **n21 shear extensions (w2 search complete outputs, fallback docs):**
   K21 rows (v_i|φ_i)i1..6 from K18 plus (0_18|(1,2,3)); all shears hitting.
   Effective reduction D3∩L⊥={0,±v},v=(1,1,6) ⇒ values depend only on
   s_i=φ_i·v∈F7,i1..6 (F7^6=117649); 7^6 φ-fibers. Five K18 keys; **926 evals**
   (303+244+107+165+107; sparse≤1+random+hillclimb; not exhaustive117649).
   Baselines R2/Rphi/D: n9best² .093832728623/1.185353812536/4563;
   n6bestR2⊕n9bestRphi⊕line .445909342054/1.062086167230/4059;
   n9bestR2⊕n9bestRphi .348993457507/1.098605028883/4797;
   n6bestR2⊕n9bestR2⊕line .190748613170/1.148834950882/3861;
   n9leadK6line⊕n9Kstarline .464754214267/1.114486617889/3861.
   Best shear R2 **.12126817400090761** key4 s[1,5,0,0,0,0],D4563,Rphi
   1.157844119309,RJ.040227680418,Rfull+.067322318160. Best shear Rphi
   **1.0539522456709673** key2 s[0,0,0,0,0,5],D4961,R2.455361709827,
   RJ.336951677244,Rfull+.049197779637. Key1 best R2 baseline; best Rphi
   1.137264688178 s[6,1,1,0,6,4],D8129,R2.289542680636,RJ.136058877325,
   Rfull−.376338483294; key2 best R2 .376428902885; key3 best R2 baseline;
   key3 best Rphi1.076095348238 s[0,0,1,0,0,0],D6355; key4 best Rphi
   1.126325270237 s[0,0,0,0,1,0],D5115; key5 best R2 baseline; best Rphi
   1.106352696330 s[0,0,2,0,0,0],D4719. Some shears negative RJ/Rfull (min
   Rfull−.586563 key3); no R2/Rphi≤0; no shear beat direct best R2 .050201623;
   best shear R2 .121268 > direct; best shear Rphi1.053952 < seven-lines
   direct1.067435. w2 witnesses full7×21 rows/hitting verified by w2 only;
   w5 semi-audit numeric only, not fully re-evaluated.
4. **w3 theory:** n21 dim7 tight; 18+3 shear theorem any φ; distinct shears
   modulo L-valued φ 7^12=13,841,287,201 but effective s∈F7^6=117649;
   verified 3 random φ on six-line K18 all823542 nonzero0 violations; D18/d3
   orthogonality formulas; general block triangular. n9 shear R2 .125286→
   .006291 (95%); n18 Phase34 .109497→.040017 (63.5%) still above n18 direct
   .0125815; n21 split .09383, no shear drop below direct/n9 in w2 search;
   R2≤Rphi. Support types4/probabilities crystal-specific; finite-state/KKT
   barriers; no all-n proof.
5. **w5 re-audit:** **pass:false,audit_complete:false,core_checks_pass:true**
   pending w4 outputs only. Independently verified AB direct D4563 values;
   w1 AB/C/D/E values and order scans; w2 five shear keys minima numeric
   (not fully re-evaluated), no R2/Rphi≤0/no drop below n9; w3 effective s∈F7^6
   and direct/theory match. w4 only scripts/no outputs -> unaudited.
   w5 no final pass.

3b. **w4 independent n21 search (completed after w5 re-audit):** n21 shear family
   K21 rows [K18_i|φ_i]+line; MITM syndrome matching/evaluator validated n9
   .006290758767,n12 K* order-min .043910864451,n18 n9bestR2² .012581517534,
   n21 shear baseline .093832728623,direct n12bestR2⊕n9bestR2 .050201623218.
   **363 n21 shears over3 K18 bases** (12 random s + greedy coordinate
   hillclimb3 steps for R2/Rphi each): no R2 improvement over s=0 baseline;
   no R2/Rphi≤0; no R2 below n9 .006290758767. Direct n12bestR2⊕n9bestR2
   .050201623218 is best R2; full7×21 matrix in outputs/03_final_check.json
   hitting all823542 nonzero verified. Shear baseline s0 R2.093832728623,
   Rphi1.185353812532,D4563; best shear Rphi s[0,0,0,0,0,2],D4961,R2
   .455361709826,Rphi1.053952245685,RJ.336951677244,Rfull+.049197779637
   (matches w2 keyB best Rphi1.053952245671 within rounding/ray differences).
   Search not exhaustive117649/general7×21 covers.

## REMAINING BLOCKERS

### B1. No n21 counterexample/drop; direct min above n18/n9
Best n21 R2 .050201623218 (direct C/D) > n18 .012581517534 > n9 .006290758767.
Best shear R2 .121268174 > direct. Best n21 Rphi1.053952245671 > n9 Rphi
.429682791149; positive. No R2≤0/Rphi≤0.

### B2. w4 unfinished/w5 audit incomplete
w4 completed after w5 re-audit (363 shears/no R2 improvement); w5 audit
remains pass:false/audit_complete:false because its re-audit predates w4
outputs; w4 candidates/minima not independently audited by w5; w2 witnesses
only w2-verified. w4 search not exhaustive117649/general7×21 covers.

### B3. Search incomplete/numeric only/no all-n proof
w2 only926 of16807 s/key five keys; no exhaustive all K18/other families;
w1 order scan sampled17/base. All float64 finite sums; no exact/interval
certificate; no uniform all-n proof; no R2≤0; corridor unchanged
3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker
> **No n21 R2/Rphi≤0 and no drop below n9 .006290758767. Lowest n21 R2
> .050201623218 at direct n12bestR2⊕n9bestR2 and n15bestR2⊕n6bestR2; lowest
> n21 Rphi1.053952245671 at w2 shear key2 s[0,0,0,0,0,5] (below seven-lines
> direct1.067435). Best shear R2 .121268174001 above direct. w2 926 evals; w4 363
> shears no R2 improvement; w1 direct/order complete; w3 theory complete;
> w5 audit pass:false/incomplete only because w4 outputs appeared after its
> re-audit. Numeric only; no all-n proof; no finite-only Θ.**
