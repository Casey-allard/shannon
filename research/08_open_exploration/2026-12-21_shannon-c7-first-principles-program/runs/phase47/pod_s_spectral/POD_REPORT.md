# Pod S — POD_REPORT (Phase 47)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-210` |
| Phase | 47 — broader Rphi search n12/n15/n18, negative-R2 families, structural bounds |
| Write scope | `runs/phase47/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-47 complete; w5 semi-audit final pass:true,audit_complete:true |

## Verdict
**NO Rphi below n9 .429682791149 found and NO Rphi≤0 counterexample.** Best Rphi values: **n9 .429682791149 unchanged**; **n12 improved to .5692533082091198** (new record vs old .573899143626; still .13957 above n9); **n15 product .7265301954854206**; **n18 product n9phi² .8593655822778619** (new lower n18 Rphi vs prior1.032863). All Rphi positive. **R2≤Rphi always** (w3 rigorous via φ(C)≥−lnC); Rphi≤0 would require R2≤0. Negative-R2 n12/n15 witnesses have positive Rphi .631–.842. Rphi positivity remains unrefuted numerically.

## n12 exact order DP (w1) and permutation search (w4)
Exact subset DP over all12! /4096 masks,total5.23s:
| D set | D | global min Rphi | best order | R2 at minRphi | global min R2 |
|---|---:|---:|---|---:|---:|
| **D141 Phase29 seed** |141| **.5692533082091198** | [0,1,8,4,5,2,3,6,7,9,10,11] (w4 [0,1,8,4,5,3,6,7,2,9,10,11], same values) | .3415892356811647 | .081062779559 |
| D171 primary |171| **.5871870592492545** | [0,1,3,2,6,5,4,7,8,9,10,11] | .096356606308 | **−.091654324888** (swap6,11) |
| D149 edit |149| **.6065248599517146** | same-pattern | .101048631501 | **−.098152577055** (order [0,1,2,3,10,6,4,5,7,8,9,11]) |
D141 validated rank4/hitting2400 bad0,D141; baseline R2 .348599872351,Rphi .573899143626,RJ.272202479484,Rfull−.047301849339. Best order Rphi .569253308209,R2 .3415892356811647,RJ.26834323051312214,Rfull−.047301849339272284,D141,Z3.241831803464918. w4 tested1700 perms;288 edits104 hitting no improvement. D149 global min R2−.098152577055 more negative than Phase46; at that order Rphi .643255619926 positive. D171 at swap6,11 Rphi .631184166766 positive. below_n9/below0 false.

## Tensor products and n15/n18 (w1,w2)
- w1 exact global orders: **n6 Rphi-min² D121 .5936948086827165** at identity,R2 .343909579899,RJ.291782038900,Rfull.096342222157; n6Rphimin×K* .609010513787; K*²/.624326218892; n6Rphimin×lead .624174623276; **n9bestRphi×L3 D123 .5821734541027812**,R2.342702698740,RJ.283880784226,Rfull.034106768568; n9bestR2×L3 .616535854326; four_lines .609962651815; leadK².654654437868. Best tensor .582173454>.569253308; all above n9.
- w2 products: **n15 n6min⊗n9phi D451,R2 .4334062776010508,Rphi .7265301954854206**,RJ.348520592588,Rfull.001026668558; order105 swaps no improve. **n18 n6min³ D1331,R2 .515864369849,Rphi .8905422130394967**,RJ.437673058350,Rfull.144513333236. **n18 n9phi² D1681,R2 .5229029753030008,Rphi .8593655822778619**,RJ.405259146275,Rfull−.094288885041; order153 swaps no improve. n18 neg12×n6min D1881,R2 .080300465061,Rphi .928031571112,Rfull−.152533075908. Witnesses full rows rank5/hitting16806 or rank6/hitting117648 verified w2.
- **Negative n12→n15 shear scan all2401 s (9.5s):** K15=(K12neg_i|φ_i)i1..4+(0_12|L); **best Rphi .7709314767377458** s[5,2,0,3],D609,R2 .129506658128,RJ.007169092948,Rfull−.360725040164; **best R2 −.014817757157220779** s[0,0,0,2],D523,Rphi .841804708941229,RJ−.08303055841055,Rfull−.207024893683; baseline s0 R2−.010403. n15 also negative-R2 but Rphi positive.

## w3 structural lower-bound/equality view
φ7(C)=min H(p) over7-symbol distributions with collision C; support≤m if C≥1/m; φ(1/m)=lnm,nonincreasing,φ(1)=0; table C.4→φ.980132,−lnC.916291,gap+.063841; C.6→.589514/.510826,+.078689; C.8→.352127/.223144,+.128983; exact zeros C=1/m. Not piecewise linear/global concave—curved locally concave pieces/cusps at1/m (9 positive second-diff spikes/1998 grid;1990 negative). **Rigorous:** H(p)≥−lnC (Rényi monotonicity)⇒φ(C)≥−lnC,equality iff uniform on support (C=1/m); φ≥1−C. Therefore **Rphi≥R2 always; Rphi≤0⇒R2≤Rphi≤0; negative R2 does NOT imply negative Rphi.** Equality Rphi=R2 iff every conditional uniform on its support a.s. Gaps Rphi−R2: n9 .510141; D171 .624976; negative double .670553. Support chords s2/s3 tied to numerical local concavity (not proved); weak bound n−ΣEC_i−target negative at n9; no Rphi≥cn proved. Tensor additivity Rphi/gap; products don't lower per-symbol average; non-product shears/orders can lower Rphi (n9 bestgap .483798<.516432; n12 .569253<2×n6min .593695), but no tested point below n9/≤0. Rphi=0 would require deterministic conditionals C=1 & target/Ea=0 not achieved in P_n; no P_n Rphi=0 example/no impossibility proof; no all-n proof.

## Audit/open
w5 semi-audit final **pass:true,audit_complete:true**: audited w1 exact DP/tensor findings and w2 records; flagged w1/w4 best-order string difference same values; raw DP `value` fields pre-target totals, physical R2/Rphi/RJ are post-target; no Rphi<n9/no Rphi≤0; semi-audit only (no full independent DP/D-trie recompute). w1/w2/w3/w4 docs present. **Open:** no Rphi below n9 .429682791149/no Rphi≤0; best values n9 .429682791149,n12 .569253308209,n15 .726530195485,n18 .859365582278; new n12 Rphi only order-optimized D141 seed; negative-R2 families have worse Rphi .631–.842; no exhaustive non-product Rphi scan; no universal Rphi lower bound/all-n proof; float64 only; no exact/interval cert; no finite-only Θ claim; corridor unchanged.

Files: PHASE47_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n12_Rphi/, w2_n15_n18_Rphi/,
w3_Rphi_bounds/, w4_Rphi_search/, w5_phase47_audit/.
