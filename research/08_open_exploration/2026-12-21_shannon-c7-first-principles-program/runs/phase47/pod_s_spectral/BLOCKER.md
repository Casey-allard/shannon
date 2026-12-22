# Pod S — Phase 47 BLOCKER/VERDICT (task-210, tree-6be26c8968d658d3)

**NO Rphi below n9 .429682791149 found; NO Rphi≤0 counterexample.** Best
values: n9 **.429682791149** unchanged (w4 n9 seed1500 random+2000 swaps best
identity); n12 improved to **.5692533082091198** (w1 exact order DP and w4 perm
search from D141 Phase29 Rphi seed; old best .573899143626; still .13957 above
n9); n15 product **.7265301954854206** (n6 Rphi-min⊗n9 Rphi-min D451,R2
.4334062776); n18 product n9phi² **.8593655822778619** (D1681,R2.522902975303,
new lower n18 Rphi vs prior n9best²1.032863). All Rphi positive; no Rphi≤0.

**n12 new Rphi record:** D141 source seed (Phase29 best-Rphi; K rows in w4
01_Rphi_perms.json/w1 03_validate_Rphi_best.json) baseline R2.348599872351,
Rphi.573899143626,RJ.272202479484,Rfull−.047301849339; best permutation
(w4 [0,1,8,4,5,3,6,7,2,9,10,11]; w1 [0,1,8,4,5,2,3,6,7,9,10,11] tie same stats)
gives **Rphi=.5692533082091198,R2=.3415892356811647,RJ.26834323051312214,
Rfull−.047301849339272284,D141,rank4,hitting2400 bad0,Z3.241831803464918.**
w4 1700 perms/288 edits104 hitting: no further Rphi improvement (edits best
unchanged). w1 exact DP below_n9/below0 false. D171 min Rphi .587187059249
(R2.0963566063); D149 min Rphi .6065248599517 (R2.1010486315).

**Tensor products/orders w1:** min n6min² D121 .5936948086827165,R2
.343909579899,RJ.2917820389,Rfull.096342222157; n6Rphimin×K* .609010513787;
K*²/.624326218892; n9bestRphi×L3 D123 **.5821734541027812**,R2.342702698740,
RJ.283880784226,Rfull.034106768568; n9bestR2×L3 .616535854326; four_lines
.609962651815; leadK².654654437868. Best tensor .582173454>.569253308; all
above n9. w2: n15 product .726530195485,R2.433406277601,RJ.348520592588,Rfull
.001026668558; order105 swaps no improve. n18 n6min³ .890542213039,R2
.515864369849; n9phi² .8593655822778619,R2.522902975303,RJ.405259146275,Rfull
−.094288885041; order153 swaps no improve. n18 neg12×n6min .928031571112,R2
.080300465061,Rfull−.152533075908. Witnesses02 rank5/hitting16806 or rank6/
hitting117648 all0bad verified w2. Docs present.

**Negative n12→n15 shear scan (w2 all2401 s,9.5s):** K15=(K12neg_i|φ_i)i1..4+
(0_12|L); best Rphi **.7709314767377458** s[5,2,0,3],D609,R2.129506658128,
RJ.007169092948,Rfull−.360725040164; **best R2 −.014817757157220779**
s[0,0,0,2],D523,Rphi.841804708941229,RJ−.08303055841055,Rfull−.207024893683;
baseline s0 R2−.010403. **n15 also has negative R2 from negative n12 factor,
but Rphi positive .8418**; no Rphi≤0/no Rphi<.42968/.573899.

**w3 structural:** φ7(C)=min H(p) over7-symbol distributions with collision C;
φ(1/m)=lnm,nonincreasing,φ(1)=0; not piecewise linear/global concave—curved
locally concave pieces/cusps at1/m. Rigorous H(p)≥−ln C ⇒ φ(C)≥−ln C (equality
iff uniform on support, C=1/m); φ≥1−C. Therefore **Rphi≥R2 always; Rphi≤0
implies R2≤Rphi≤0; negative R2 does NOT imply negative Rphi.** Equality
Rphi=R2 iff every conditional uniform on support. Empirical gaps Rphi−R2:
n9 .510141; D171 n12 .624976; negative double n12 .670553. Tensor additivity
Rphi/gap; products don't lower per-symbol average; shears/orders can lower
Rphi (n9 bestgap .483798<.516432; n12 .569253<2×n6min .593695) but none tested
below n9/≤0. Support chords s2/s3 tied to numerical local concavity not proved;
weak bound n−ΣEC_i−target negative at n9; no Rphi≥cn proved; Rphi=0 would
need deterministic conditionals C=1 & target/Ea=0 not achieved in P_n; no P_n
Rphi=0 example/no impossibility proof; no all-n proof.

**Audit/open:** w5 semi-audit final **pass:true,audit_complete:true**: audited w1 exact DP/tensors and w2 records; noted w1/w4 best-order strings differ but same Rphi/R2 values; raw DP value fields pre-target totals; post-target physical. w1/w2/w3/w4 docs present. D149 global min R2−.098152577055 at order[0,1,2,3,10,6,4,5,7,8,9,11], Rphi.643255619926 positive; D171 global min R2−.091654324888 at swap6,11; D171/D149/D141 global min Rphi .587187059249/.606524859952/.569253308209. Semi-audit only. Open: no Rphi below n9/no Rphi≤0;
best n9 .429682791149,n12 .569253308209,n15 .726530195485,n18 .859365582278;
new n12 Rphi only order-optimized D141 seed; negative-R2 families have worse
Rphi .631–.842; no exhaustive non-product Rphi scan; float64 only; no exact/
interval cert; no finite-only Θ claim; corridor unchanged3.2588407547461085≤
Θ(C7)≤3.3176672073940954.
