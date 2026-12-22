# c7-v-w5 Phase-85 submission — **SNAPSHOT04:49:58 EVIDENCE ONLY: NO strict lower n15 Rphi below exact Decimal `.687484956050986319391373981148873460695794098531819743712886993026…`; no Rφ≤0/no proof/Θ; no new n15 lower → no n30/n36 propagation; PodE incomplete/PodS w1 partial → no negative proof.** Independently full-audited baseline (`scripts/audit_p85_n15.py`): **rank5,piv `[0,1,2,5,9]`, brute ALL16806 bad0, full MITM D563, hist sum563**; my float Rφ`.6874849560509904`,R₂`.4250354480634151`,R_J`.30796384157476275`,Rfull−`.2749749750577508`,Z4.349988393135242,Ea5.228641366336082,target3.078951379573974,Cfull.06056873733902423,H−L1.470173176852261. Exact Decimal diff4.1e−15 rounding; carried/brief metrics match. **n15 order search complete (w2):** all120 perms each contiguous5-block[0..4],[5..9],[10..14] identity best Rφ; bestR₂ `.3039139398105508` perm `[0,4,2,1,3,5..14]` Rφ`.7438764473559298`; bestR_J `.2215746973337267` perm `[0,4,1,3,2,5..14]` Rφ`.7439281746454571`; unique676 evals,105 swaps+100 random+150 SA+51 insertions+50 reversals sec1.3; no lower. **My independent full audit bestR₂ order:** rank5,piv`[0,2,3,5,9]`,hit16806 bad0,D563,hist same; Rφ`.7438764473508717` WORSE baseline by +.0563914912999; R₂`.3039139398105437` LOWER/better by −.1211215082529; R_J`.22173543974963117` lower/better by −.0862284018251; Rfull/Z/Ea/target/Cfull same → secondary R₂/R_J order tradeoff at much worse Rφ, **NOT record.** **w1 partial structural SA:** main proposals3715,rank_reject2101,rank5=1614,hitpass1614,Dbuilds1614,sec19.99; b proposals3896,rank_reject2275,rank5=1621,hitpass1621,Dbuilds1621,sec20.07; best both baseline `.6874849560509926`,D563,rank5; complete False, no chain below. **w4 gauge search + deep SA complete:** wall1.97s/12.84s, attempts260/1600, accepted92/550, best baseline D563, `genuine_below_baseline False`,delta5.77e−15; archive order_rswap27 `.6874849560509921`; **my full audit archive0:** rank5,piv`[0,1,2,5,7]`,hit16806bad0,D563,hist same,Rφ`.6874849560509904` = baseline rounding → order/coordinate-equivalent tie **NOT record**. **w3 gauge/probes:** rowGL6/sign3 valid D563 ties; valid replace1 D633 bestRφ`.9395859859754485`; shears D453–609 bestRφ`.7060442572703081`; all valid structural worse; invalid scaling/replacements rejected. w5 early `passFalse/coreTrue` baseline PASS superseded. **PodE:** w1 scripts fast15/n15eval/phi_collision starting, no candidate outputs; w5 none; roots S/E absent poll. **No new n15 lower → no n30/n36 propagation:** n30 old `1.3749699121019736` unchanged; n36 current `1.6343827662191206` D4346923 unchanged; old additive ref1.6402974073200598; n45=n24⊕n21 explicitly does not use n15. Finite/partial → evidence only, not negative proof. Entry count **8**.

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.** PHASE85 SNAPSHOT04:49:58 EVIDENCE ONLY: NO strict lower n15 Rphi below exact Decimal .687484956050986319391373981148873460695794098531819743712886993026… at snapshot; NO Rphi≤0/no proof/Θ; NO new n15 lower→no n30/n36 propagation;PodE incomplete/PodS w1 partial→NOT negative proof. Independent scripts/audit_p85_n15.py outputs/independent_phase85_n15_audit.json baseline brief K15:rank5,piv[0,1,2,5,9],brute ALL16806 nonzero hittingbad0,full-kernel MITM D563,hist sum563{0:1,3:2,4:4,5:10,6:12,7:28,8:44,9:70,10:98,11:100,12:106,13:66,14:20,15:2};my float Z4.349988393135242,Ea5.228641366336082,target3.078951379573974,Cfull.06056873733902423,Rphi.6874849560509904,R2.4250354480634151,RJ.30796384157476275,Rfull−.2749749750577508,HminusL1.470173176852261. Exact Decimal record.687484956050986319391373981148873460695794098531819743712886993026…,float.6874849560509868;my float diff4.1e−15 rounding. Carried R2/RJ/Rfull/Ea/target/Cfull/Z match;brief R2.42503544806341464,RJ.30796384157479,Rfull−.2749749750577495,HminusL1.4701731768522612;w2 base safe Rphi.687484956042697 offset−8.3e−12? (base safe differs exact−8.29e−12) and R2.4250354480634222/RJ.3079638415747965;w4 safe.6874849560509926(+3.3e−15? actually +3.3e−15? .0509926-.050986319=6.28e−15? value .6874849560509926 vs .6874849560509868 diff5.8e−15) all evaluator rounding;exact Decimal authoritative. NO LOWER: w2 order complete all120 perms each contiguous5-block[0..4],[5..9],[10..14] identity best Rphi for all;block0_4 bestR2.3039139398105508 perm[0,4,2,1,3,5..14] Rphi.7438764473559298,bestRJ.2215746973337267 perm[0,4,1,3,2,5..14] Rphi.7439281746454571;unique676 evals,105swaps+100random+150SA+51insertions+50reversals sec1.3;best identity,no_Rphi_below_baseline True,no_Rphi_nonpositive True. My independent full audit bestR2 order:rank5,piv[0,2,3,5,9],brute16806bad0,MITM D563,hist same sum563;Rphi.7438764473508717 WORSE baseline+.0563914912999,R2.3039139398105437 lower/better−.1211215082529,RJ.22173543974963117 lower/better−.0862284018251,Rfull−.2749749750577508,Z/Ea/target/Cfull same;secondary R2/RJ tradeoff at much worse Rphi NOT record. w1 structural SA two partial states:main proposals3715,rank_reject2101,rank5=1614,hit_reject0,hit_pass1614,Drebuilds1614,stats1614,sec19.99;b proposals3896,rank_reject2275,rank5=1621,hitpass1621,Dbuilds1621,stats1621,sec20.07;best both Rphi.6874849560509926,R2.4250354480634222,RJ.3079638415747916,D563,rank5;globalbest safe baseline D563,no chain below;complete False. w4 independent gauge search complete wall1.969s,eval_order54,gauge10,mutation_attempts260,accepted_hitting92,best baseline D563;deep SA complete wall12.840s,mutation_attempts1600,accepted_hitting550,best baseline;genuine_below_baseline False,delta5.773e−15,Rphi_le0 False;archive order_rswap27 Rphi.6874849560509921. My independent full audit w4 archive order_rswap27:rank5,piv[0,1,2,5,7],brute ALL16806bad0,MITM D563,hist same sum563;Rphi.6874849560509904,R2.4250354480634151,RJ.3079638415747623,Rfull−.2749749750577508,Z/Ea/target/Cfull same → order/coordinate-equivalent same D/hist rounding tie NOT record. w3 gauge/probes:rowGL6/sign3 valid D563 best Rphi.6874849560509864/.6874849560509873 ties;perm_swaps105 best baseline/minR2.17694674916724207;perm_random50 best.774911042848073;nonzero scaling8 invalid0;replace1 60trials valid1 bestRphi.9395859859754485,R2.6127732102370702,D633;replace2 30valid0;replace3 15valid0;shears60trials valid21 D453–609 bestRphi.7060442572703081,R2.3812647869169621;all valid structural worse. w5 early passFalse/coreTrue baseline MITM7/8 D563 hit16806bad0 Rphi.6874849560509886 superseded. PodE w1 scripts fast15/n15eval/phi_collision starting no candidates;w5 none;roots S/E absent poll04:49:58. PROPAGATION:none;no new n15 lower→n30=n15² remains Rphi1.3749699121019736,R2~.8500708961268293,RJ~.6159276831495486,Rfull−.549949950115499,Ea10.457282732672162,target6.157902759147948;n36=n21D7721⊕n15 current Rphi1.6343827662191206,D4346923,R2 1.0286144552600938,RJ.7241327088650547,Rfull−.7431502941964174,Ea12.723891873187196,target7.4926241238748705,Cfull.0011714958650082305,Z34.06994524180484,oldref1.6402974073200598 unchanged;n45=n24⊕n21 explicitly does NOT use n15 unchanged. Other records n15 D563,n21D7721,n24D23163,n27 identity,n33,n39,n42,n48best,n18,n12,n9 lower positive unchanged. AUDIT:current target D563 not stale old;full MITM7+8/brute ALL16806bad0 baseline+orders;gauge ties not new;w4 order tie same D/hist not record;w2 bestR2 secondary not record;valid structural probes D633/shears worse;invalid scaling/replacements rejected;exact Decimal rounding≤3e−12 flagged;no D-slicing/shrunken transport/Phase78 fake shears;Python ints no int64 overflow. Finite partial no negative proof/no global-all-n/no Rphi≤0/no negativeR2 at records/no proof/Θ;Rphi sole live unproved;R2 positivity refuted Phase46/47;corridor unchanged;alpha(C7^4)=108 never upper authority108–112 Lean114;alpha(Q_H²)=21;theta open;n2 global OPEN;no PodT;no pycache/npy from me.


## P85-N15-CURRENT-D563-FULLKERNEL-VALID — VALID CURRENT N15 D563 BASELINE full-kernel; exact Decimal reference; record unchanged; no proof/Θ.

**Pod:** lead, Pod S w1/w2/w3/w4/w5, Pod E w1/w5 + my independent full audit  
**Claim:** Independently verify CURRENT n15 D563 canonical K15 rank5,piv[0,1,2,5,9],all16806 nonzero hittingbad0,full D/hist/metrics vs exact Decimal.

**Checks:**
- `baseline`: scripts/audit_p85_n15.py outputs/independent_phase85_n15_audit.json evaluates brief K15: rank5,piv[0,1,2,5,9],brute ALL16806 nonzero hittingbad0,full-kernel MITM D563,hist sum563{0:1,3:2,4:4,5:10,6:12,7:28,8:44,9:70,10:98,11:100,12:106,13:66,14:20,15:2}. My float Z4.349988393135242,Ea5.228641366336082,target3.078951379573974,Cfull.06056873733902423,Rphi.6874849560509904,R2.4250354480634151,RJ.30796384157476275,Rfull−.2749749750577508,HminusL1.470173176852261.
- `exact`: Brief exact Decimal Rphi.687484956050986319391373981148873460695794098531819743712886993026…,float.6874849560509868;my float diff4.1e−15 rounding. Carried R2.4250354480634151 positive,RJ.3079638415747743,Rfull−.2749749750577504,Ea5.228641366336081,target3.078951379573974,Cfull.06056873733902423,Z4.349988393135242–243 match;brief R2.42503544806341464,RJ.30796384157479,Rfull−.2749749750577495,HminusL1.4701731768522612;my RJ diff−1.2e−14,Rfull−4e−16,R2+5e−16 rounding. w2 base R2.4250354480634222/RJ.3079638415747965/w4 safe .6874849560509926 offsets≤3e−12;exact Decimal authoritative.
- `verdict`: VALID CURRENT N15 D563 BASELINE full rank5,D563,all16806 hittingbad0,hist/metrics;exact Decimal reference;positive;remains record;no proof/Θ.

**Exact checks/outcomes:**
- K15 brief rank5,piv[0,1,2,5,9],brute16806bad0,MITM D563,hist sum563;my float Z4.349988393135242,Ea5.228641366336082,target3.078951379573974,Cfull.06056873733902423,Rphi.6874849560509904,R2.4250354480634151,RJ.30796384157476275,Rfull−.2749749750577508,H−L1.470173176852261
- exact Decimal .68748495605098631939 vs my float diff4.1e−15;carried/brief R2/RJ/Rfull/Ea/target/Cfull/Z match rounding;w2/w4 safe variants rounding;exact Decimal authoritative

**Verdict:** VALID CURRENT N15 D563 BASELINE full-kernel; exact Decimal reference; record unchanged; no proof/Θ.
**Proof gaps:** finite baseline;no global/all-n proof;noΘ
**Prior art:** Phase67/69/70/79 n15 audits;Phase85;internal Phase85
**Receipts:** outputs/independent_phase85_n15_audit.json; outputs/verify_p85_n15_output.txt

## P85-N15-ORDER-NO-LOWER-SECONDARY-R2-RJ — VALID N15 ORDER SEARCH: identity optimal; bestR2/RJ order secondary lowerR2/RJ at worse Rphi.743876/.743928 NOT record; no lower/no proof/Θ.

**Pod:** Pod S w1/w2/w3/w4 + my independent audit  
**Claim:** n15 order search complete all120 permutations each contiguous5-block +105 swaps/random/SA etc identity best Rphi D563 hit16806bad0; bestRJ/R2 orders secondary tradeoffs at worse Rphi NOT record.

**Checks:**
- `w2`: Pod S w2 full MITM D563 rank5 hit16806bad0 baseline safe .687484956042697,R2.4250354480634222,RJ.3079638415747965;all120 permutations of each contiguous5-block[0..4],[5..9],[10..14] identity best Rphi for all;block0_4 secondary bestR2 .3039139398105508 perm[0,4,2,1,3,5..14] Rphi.7438764473559298;bestRJ .2215746973337267 perm[0,4,1,3,2,5..14] Rphi.7439281746454571;unique676 evals,105 swaps+100 random perms+150SA+51 insertions+50 reversals sec1.3;best identity;no_Rphi_below_baseline True,no_Rphi_nonpositive True. w1 order.log/swaps105/hillclimb best baseline;w3 swaps105 bestRphi baseline/minR2.17694674916724207;random perms50 best.774911042848073 worse;w4 order/gauge baseline.
- `my_secondary`: My independent full audit w2 bestR2 order perm[0,4,2,1,3,5..14]: rank5,piv[0,2,3,5,9],brute ALL16806bad0,MITM D563,hist same sum563;Rphi.7438764473508717 WORSE baseline .6874849560509904 by+.0563914912998813;R2.3039139398105437 LOWER/better baseline.4250354480634151 by−.1211215082528714;RJ.22173543974963117 LOWER/better baseline.30796384157476275 by−.0862284018251316;Rfull−.2749749750577508,Z4.349988393135242,Ea5.228641366336082,target3.078951379573974,Cfull.06056873733902423 same. Secondary R2/RJ order tradeoff at much worse Rphi,NOT record. w2 reported Rphi.7438764473559298 diff5e−12,R2 diff1e−15 rounding.
- `verdict`: VALID N15 ORDER SEARCH: identity optimal Rphi;all120 per-block/w2/w3/w4 none lower;bestR2/RJ order secondary lowerR2/RJ but Rphi.743876/.743928 worse → NOT record;no proof/Θ.

**Exact checks/outcomes:**
- w2 all120 perms each contiguous5-block identity best Rphi;bestR2 .3039139398 perm[0,4,2,1,3,5..14] Rphi.7438764474;bestRJ .2215746973 perm[0,4,1,3,2,5..14] Rphi.7439281746;unique676/105swaps/100random/150SA sec1.3 no lower;w3 swaps/random best baseline/.774911 worse;w1/w4 identity best
- my independent full audit bestR2 order rank5,piv[0,2,3,5,9],hit16806bad0,D563,hist same;Rphi.7438764473508717 worse+.05639149;R2.3039139398105437 lower/better−.12112151;RJ.22173543974963117 lower/better−.08622840;Rfull/Z/Ea/target/Cfull same;secondary tradeoff NOT Rphi record

**Verdict:** VALID N15 ORDER SEARCH: identity optimal; bestR2/RJ order secondary lowerR2/RJ at worse Rphi.743876/.743928 NOT record; no lower/no proof/Θ.
**Proof gaps:** finite order samples;no global/all-n proof;noΘ
**Prior art:** Phase85 n15 order search;internal Phase85
**Receipts:** outputs/independent_phase85_n15_audit.json; .../pod_s_spectral/w2_n15_order/outputs/02_summary.json

## P85-N15-W1-STRUCTURAL-SA-PARTIAL-BASELINE — VALID W1 STRUCTURAL SA PARTIAL: best baseline D563 rank5; no lower; partial only evidence; no proof/Θ.

**Pod:** Pod S w1 + my audit  
**Claim:** Verify w1 fresh random-gauge structural SA partial states: many rank5/hitting valid proposals, best remains baseline D563; no lower.

**Checks:**
- `w1`: Two partial states frozen: main counters proposals3715,rank_reject2101,rank5=1614,hit_reject0,hit_pass1614,D_rebuilds1614,stats_evals1614,sec19.99;best Rphi.6874849560509926,R2.4250354480634222,RJ.3079638415747916,D563,rank5,archive_top20 baseline first;complete False,chain14,step199. b proposals3896,rank_reject2275,rank5=1621,hit_reject0,hit_pass1621,D_builds1621,stats1621,sec20.07;best same .6874849560509926,R2.4250354480634222,RJ.3079638415747916,D563,rank5;complete False,chain15,step129. Structural logs massive partial;globalbest safe .6874849560509926 D563;no chain below baseline;best baseline.
- `verdict`: VALID W1 STRUCTURAL SA PARTIAL: rank5/hitting-valid proposals with D rebuilds,best baseline D563;no lower/no≤0;partial only evidence,no proof/Θ.

**Exact checks/outcomes:**
- w1 main proposals3715,rank_reject2101,rank5=1614,hitreject0,hitpass1614,Drebuilds1614,stats1614,sec19.99;b proposals3896,rank_reject2275,rank5=1621,hitpass1621,Dbuilds1621,stats1621,sec20.07;best both .6874849560509926,R2.4250354480634222,RJ.3079638415747916,D563,rank5
- states complete False,partial,archive baseline first;globalbest safe .6874849560509926 D563;no chain below;no lower/no≤0

**Verdict:** VALID W1 STRUCTURAL SA PARTIAL: best baseline D563 rank5; no lower; partial only evidence; no proof/Θ.
**Proof gaps:** partial structural SA;no global/all-n proof;noΘ
**Prior art:** Phase85 w1 structural SA;internal Phase85
**Receipts:** .../pod_s_spectral/w1_n15_gauge_sa/outputs/05_state.json; .../pod_s_spectral/w1_n15_gauge_sa/outputs/05_state_b.json

## P85-W4-INDEPENDENT-GAUGE-DEEP-SA-NO-LOWER — VALID W4 COMPLETE: best baseline D563; archive order_rswap27 same D/hist tie NOT record; no lower/no proof/Θ.

**Pod:** Pod S w4 + my independent audit  
**Claim:** w4 independent gauge search and deep SA complete: best baseline D563; archive order_rswap27 rounding tie same D/hist,NOT new record.

**Checks:**
- `w4`: w4 01 gauge search complete wall1.969s,eval_order54,gauge_evals10,mutation_attempts260,accepted_hitting92,eval_mutations_accepted92,best baseline D563 rank5 Rphi.6874849560509926,R2.4250354480634222,RJ.3079638415747916,Rfull−.27497497505775037,genuine_below_baseline False,delta_vs_baseline5.77e−15 rounding,Rphi_le0 False. w4 02 deep SA complete wall12.840s,eval_order54,gauge_evals10,mutation_attempts1600,accepted_hitting550,eval_mutations_accepted550,best baseline same;genuine_below_baseline False,delta5.77e−15,Rphi_le0 False;archive top10 Rphi.6874849560509921 prov order_rswap27 first,others mut_334.. etc;no strict lower.
- `my_audit`: My full independent audit w4 archive0 order_rswap27: rank5,piv[0,1,2,5,7],brute ALL16806 nonzero hittingbad0,full MITM D563,hist same sum563;Rphi.6874849560509904,R2.4250354480634151,RJ.3079638415747623,Rfull−.2749749750577508,Z/Ea/target/Cfull/H−L identical baseline within rounding. D563 same histogram;order_rswap27 is order/coordinate-equivalent tie,NOT new lower;w4 safe .6874849560509921 vs exact.687484956050986319 diff3.8e−15 rounding.
- `verdict`: VALID W4 COMPLETE GAUGE/DEEP SA: best baseline D563;archive order_rswap27 same D/hist rank5 hitbad0 rounding tie NOT record;no lower/no≤0/no proof/Θ.

**Exact checks/outcomes:**
- w4 gauge search wall1.97s54 eval order/10gauge/260mutations/92accepted/best baseline D563;deep SA wall12.84s1600mutations/550accepted/best baseline;genuine_below False,delta5.77e−15,Rphi_le0 False
- my full audit archive order_rswap27 rank5,piv[0,1,2,5,7],hit16806bad0,D563,hist same;Rphi.6874849560509904,R2.4250354480634151,RJ.3079638415747623 identical baseline;order/coordinate-equivalent tie not lower

**Verdict:** VALID W4 COMPLETE: best baseline D563; archive order_rswap27 same D/hist tie NOT record; no lower/no proof/Θ.
**Proof gaps:** finite gauge/SA sample;no global/all-n proof;noΘ
**Prior art:** Phase85 w4 independent gauge/deep SA;internal Phase85
**Receipts:** outputs/independent_phase85_n15_audit.json; .../pod_s_spectral/w4_independent_n15/outputs/02_n15_deep_sa.json

## P85-W3-GAUGE-PROBES-NO-LOWER — VALID W3/W5: gauge ties D563; valid structural replacements/shears worse; early w5 superseded; no lower/no proof/Θ.

**Pod:** Pod S w3/w5 + my audit  
**Claim:** w3 gauge/probes: rowGL/sign exact ties D563; valid structural replacements/shears all higher; w5 early audit superseded.

**Checks:**
- `w3`: rowGL6 valid all D563 bestRphi.6874849560509864;sign3 valid all D563 bestRphi.6874849560509873;perm_swaps105 bestRphi.6874849560509877/minR2.17694674916724207;perm_random50 best.774911042848073/minR2.40244235366562586;nonzero scalings8 invalid0 valid;replace1 60 trials valid1 bestRphi.9395859859754485,R2.6127732102370702,D633;replace2 30 valid0;replace3 15 valid0;shears60 trials valid21 bestRphi.7060442572703081,R2.3812647869169621,D453–609;all valid structural worse,lower_Rphi0.
- `w5`: w5 early audit passFalse audit_completeFalse core_checks_passTrue: baseline independently full MITM7/8 D563,hitting16806bad0,Rphi.6874849560509886,R2.42503544806341376,RJ.3079638415747703,Rfull−.2749749750577499;at that early time no candidate outputs present→superseded by later w1/w2/w3/w4 outputs and my audit.
- `verdict`: VALID W3/W5 PROBES: gauge ties D563 only; valid structural replace1 D633 Rphi.93959,shears D453–609 best.70604 both worse;invalid replace2/3/scaling rejected;early w5 superseded;no lower/no proof/Θ.

**Exact checks/outcomes:**
- w3 rowGL6/sign3 valid D563 ties bestRphi.6874849560509864/.9873;swaps best baseline;random best.77491 worse;scaling8 invalid;replace1 valid1 D633 bestRphi.9395859859;replace2/3 valid0;shears valid21 D453–609 bestRphi.7060442573;all valid structural worse,lower0
- w5 early passFalse/coreTrue baseline MITM7/8 D563 hit16806bad0 Rphi.6874849560509886;superseded by later outputs+my audit

**Verdict:** VALID W3/W5: gauge ties D563; valid structural replacements/shears worse; early w5 superseded; no lower/no proof/Θ.
**Proof gaps:** finite probes;no global/all-n proof;noΘ
**Prior art:** Phase85 gauge theory/w5 audit;internal Phase85
**Receipts:** .../pod_s_spectral/w3_n15_gauge_theory/outputs/01_n15_gauge.json; .../pod_s_spectral/w5_phase85_audit/outputs/verify_phase85_audit.json

## P85-NO-LOWER-SNAPSHOT-AND-PROPAGATION — CONDITIONAL/EVIDENCE-ONLY SNAPSHOT: no strict lower n15 at04:49:58; no n30/n36 propagation; workers baseline/ties/worse; PodE incomplete→no negative proof; no new record/no Rphi≤0/no proof/Θ.

**Pod:** Pod S w1/w2/w3/w4/w5, Pod E w1/w5, lead + my audit  
**Claim:** At snapshot04:49:58 no strict lower n15 Rphi below exact Decimal .68748495605098631939 found at snapshot;no n30/n36 propagation;PodE incomplete→evidence only,no negative proof.

**Checks:**
- `status`: Pod S w1 two partial structural SA states best baseline D563;w2 order complete no lower;w3 gauge/probes complete no lower;w4 gauge search+deep SA complete best baseline D563;w5 early semi-audit baseline PASS core but passFalse incomplete superseded. PodE w1 scripts fast15/n15eval/phi_collision starting;no candidate outputs;PodE w5 none yet;roots S/E absent poll04:49:58.
- `propagation`: No new n15 lower→no propagation. n30=n15² remains baseline n15old² Rphi1.3749699121019736,R2~.8500708961268293,RJ~.6159276831495486,Rfull−.549949950115499,Ea10.457282732672162,target6.157902759147948; n36=n21D7721⊕n15 remains currentRphi1.6343827662191206,D4346923,R2 1.0286144552600938,RJ.7241328650547? exact .7241327088650547,Rfull−.7431502941964174,Ea12.723891873187196,target7.4926241238748705,Cfull.0011714958650082305,Z34.06994524180484,oldref1.6402974073200598;n45=n24⊕n21 explicitly does NOT use n15 unchanged. My baseline audit confirms current n15 D563 and all workers best baseline;no n30/n36 new products.
- `verdict`: EVIDENCE-ONLY SNAPSHOT04:49:58: no strict lower n15 Rphi;workers baseline/ties/secondary order tradeoff/worse structural probes;PodE incomplete→NOT negative proof;no new n30/n36 record;final state needed.

**Exact checks/outcomes:**
- PodS w1 partial baseline D563;w2 order complete no lower;w3 gauge/probes no lower D633/shears worse;w4 gauge+deep SA complete baseline;w5 early core PASS superseded;PodE w1 scripts starting no candidates;roots absent poll
- no new n15 lower→no n30/n36 propagation;n30 old1.3749699121019736 unchanged;n36 current1.6343827662191206 unchanged;n45 no n15;partial/incomplete evidence only no negative proof

**Verdict:** CONDITIONAL/EVIDENCE-ONLY SNAPSHOT: no strict lower n15 at04:49:58; no n30/n36 propagation; workers baseline/ties/worse; PodE incomplete→no negative proof; no new record/no Rphi≤0/no proof/Θ.
**Proof gaps:** partial/incomplete searches;no exhaustive/global/all-n proof;no negative evidence;noΘ
**Prior art:** Phase85 n15 structural/gauge;internal Phase85
**Receipts:** outputs/independent_phase85_n15_audit.json; .../pod_s_spectral/w4_independent_n15/outputs/02_n15_deep_sa.json

## P85-RECORDS-THEORY-CARRIED-ALPHA — VALID RECORDS/THEORY/CARRIED: n15 D563,n30,n36 and all others unchanged; positive; no new lower/no propagation/no proof/Θ.

**Pod:** current records + carried + my audit  
**Claim:** Records/theory/carried alpha; no new n15 lower→no n30/n36 propagation.

**Checks:**
- `records`: n15 CURRENT D563 exact Decimal Rphi.68748495605098631939,float.6874849560509868,rank5,piv[0,1,2,5,9],hit16806bad0. n30=n15² baseline Rphi1.3749699121019736;n36=n21D7721⊕n15 current Rphi1.6343827662191206,D4346923;old n36 additive ref1.6402974073200598;both unchanged/no propagation. n45=n24⊕n21=2.0462862832899127 D178841523 explicitly not using n15 unchanged. n21D7721 .9468978101681209–.3643,D7721;n24D23163 exact Decimal1001.0993884731217695325;n27 identity exact Decimal1601.2437452145094772325,D84931;n33 identity1.5059860904577344 D1181313;n39 1.7670465138281628 D15974749;n42 1.8937956203362614 D59613841;n48best2.1906430246776196 D655752251;n18 .8201487036600281658 D2069;n12 .5590882802896155 D153;n9 .429682791149 lower absolute;all positive. No new n15 lower→no propagation.
- `theory`: Finite partial searches no strict lower at snapshot;no Rphi≤0/no negativeR2 at records/no proof/Θ;Rphi sole live relaxation all-n unproved;R2 positivity refuted Phase46/47 remains;corridor unchanged3.258840745≤Θ≤3.317667207;alpha(C7^4) authority only108≤alpha≤112 Lean114 never upper;alpha(Q_H²)=21;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20 no22-set;theta open;n2 global OPEN;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926;c_cap retracted;Rfull valid/not ordered R2;no Pod T.

**Exact checks/outcomes:**
- n15 D563 exact Decimal record unchanged;n30=1.3749699121019736 unchanged;n36 current1.6343827662191206 D4346923 unchanged;old ref1.6402974073200598;n45 no n15;no propagation;n21,n24,n27 identity,n33,n39,n42/n48,n18,n12,n9 unchanged positive
- finite partial no strict lower/no Rphi≤0/no negativeR2/no proof/Θ;Rphi sole live unproved;R2 positivity refuted;corridor unchanged;alpha(C7^4)=108 never upper authority108–112 Lean114;alpha(Q_H²)=21;theta open;n2 OPEN;no Pod T

**Verdict:** VALID RECORDS/THEORY/CARRIED: n15 D563,n30,n36 and all others unchanged; positive; no new lower/no propagation/no proof/Θ.
**Proof gaps:** snapshot;later valid lower supersedes;no global/all-n proof;noΘ
**Prior art:** Phase67/69/70/79/84 records;internal Phase85
**Receipts:** outputs/independent_phase85_n15_audit.json; .../PHASE84_SYNTHESIS.md

## P85-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Fresh random-gauge structural SA/order/deep search on n15 D563 allowing D change;full MITM/brute baseline/order;gauge probes;propagation thresholds for n30/n36 only;internal Phase85;no external prior hit.
- `hygiene`: Roots S/E absent poll04:49:58;PodS w1/w2/w3/w4 outputs present,w5 early semi-audit passFalse/coreTrue superseded;PodE w1 scripts fast15/n15eval/phi_collision starting no candidate outputs;no pycache/npy from me;worker own pycache/dylib in scopes noted;no PodT;strict scope. Active target current n15 D563 canonical K15;full independent MITM7/8 D563/brute ALL16806bad0 baseline;w4 order_rswap27 same D563/hist rank5/piv[0,1,2,5,7] rounding tie not record;w2 bestR2 order secondary R2/RJ lower at worse Rphi.743876 not record;w3 valid structural D633 replace1 Rphi.93959,worse shears D453–609 best.70604 worse;gauge rowGL/sign D563 ties;invalid scaling/replacements rejected. Exact Decimal vs float rounding≤3e−12 flagged;no D-slicing/shrunken transport/Phase78 fake shears;Python ints no int64 overflow. n15/n30/n36/n45 etc records unchanged;no new lower→no propagation. Finite/partial searches→evidence only no negative proof/no global/all-n proof/no Rphi≤0/no negativeR2 at records/no proof/Θ;Rphi sole live unproved;R2 positivity refuted;corridor unchanged;alpha(C7^4)=108 never upper authority108–112 Lean114;n2 global OPEN.

**Exact checks/outcomes:**
- prior standard/internal;roots S/E absent poll;PodS w1-w4/w5 early;PodE w1 scripts no candidates;no pycache/npy from me;worker own pycache/dylib noted;no PodT
- current target D563 not stale;gauge ties not new;w4 order_rswap27 D563 same hist rounding tie not record;w2 bestR2 order secondary not record;w3 structural D633/shears worse;exact Decimal rounding flagged;full MITM/brute;no slice/transport/overflow
- n15/n30/n36/n45 records unchanged;no propagation;finite partial no negative proof/global-all-n/no proof/Θ;Rphi sole live unproved;R2 positivity refuted;corridor unchanged;alpha(C7^4)=108 never upper;n2 OPEN

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase85.txt

## Summary JSON
```json
{
 "n_candidates": 8,
 "complete_proof_exists": false,
 "answer": "PHASE85 SNAPSHOT04:49:58 EVIDENCE ONLY: NO strict lower n15 Rphi below exact Decimal .687484956050986319391373981148873460695794098531819743712886993026\u2026 at snapshot; NO Rphi\u22640/no proof/\u0398; NO new n15 lower\u2192no n30/n36 propagation;PodE incomplete/PodS w1 partial\u2192NOT negative proof. Independent scripts/audit_p85_n15.py outputs/independent_phase85_n15_audit.json baseline brief K15:rank5,piv[0,1,2,5,9],brute ALL16806 nonzero hittingbad0,full-kernel MITM D563,hist sum563{0:1,3:2,4:4,5:10,6:12,7:28,8:44,9:70,10:98,11:100,12:106,13:66,14:20,15:2};my float Z4.349988393135242,Ea5.228641366336082,target3.078951379573974,Cfull.06056873733902423,Rphi.6874849560509904,R2.4250354480634151,RJ.30796384157476275,Rfull\u2212.2749749750577508,HminusL1.470173176852261. Exact Decimal record.687484956050986319391373981148873460695794098531819743712886993026\u2026,float.6874849560509868;my float diff4.1e\u221215 rounding. Carried R2/RJ/Rfull/Ea/target/Cfull/Z match;brief R2.42503544806341464,RJ.30796384157479,Rfull\u2212.2749749750577495,HminusL1.4701731768522612;w2 base safe Rphi.687484956042697 offset\u22128.3e\u221212? (base safe differs exact\u22128.29e\u221212) and R2.4250354480634222/RJ.3079638415747965;w4 safe.6874849560509926(+3.3e\u221215? actually +3.3e\u221215? .0509926-.050986319=6.28e\u221215? value .6874849560509926 vs .6874849560509868 diff5.8e\u221215) all evaluator rounding;exact Decimal authoritative. NO LOWER: w2 order complete all120 perms each contiguous5-block[0..4],[5..9],[10..14] identity best Rphi for all;block0_4 bestR2.3039139398105508 perm[0,4,2,1,3,5..14] Rphi.7438764473559298,bestRJ.2215746973337267 perm[0,4,1,3,2,5..14] Rphi.7439281746454571;unique676 evals,105swaps+100random+150SA+51insertions+50reversals sec1.3;best identity,no_Rphi_below_baseline True,no_Rphi_nonpositive True. My independent full audit bestR2 order:rank5,piv[0,2,3,5,9],brute16806bad0,MITM D563,hist same sum563;Rphi.7438764473508717 WORSE baseline+.0563914912999,R2.3039139398105437 lower/better\u2212.1211215082529,RJ.22173543974963117 lower/better\u2212.0862284018251,Rfull\u2212.2749749750577508,Z/Ea/target/Cfull same;secondary R2/RJ tradeoff at much worse Rphi NOT record. w1 structural SA two partial states:main proposals3715,rank_reject2101,rank5=1614,hit_reject0,hit_pass1614,Drebuilds1614,stats1614,sec19.99;b proposals3896,rank_reject2275,rank5=1621,hitpass1621,Dbuilds1621,stats1621,sec20.07;best both Rphi.6874849560509926,R2.4250354480634222,RJ.3079638415747916,D563,rank5;globalbest safe baseline D563,no chain below;complete False. w4 independent gauge search complete wall1.969s,eval_order54,gauge10,mutation_attempts260,accepted_hitting92,best baseline D563;deep SA complete wall12.840s,mutation_attempts1600,accepted_hitting550,best baseline;genuine_below_baseline False,delta5.773e\u221215,Rphi_le0 False;archive order_rswap27 Rphi.6874849560509921. My independent full audit w4 archive order_rswap27:rank5,piv[0,1,2,5,7],brute ALL16806bad0,MITM D563,hist same sum563;Rphi.6874849560509904,R2.4250354480634151,RJ.3079638415747623,Rfull\u2212.2749749750577508,Z/Ea/target/Cfull same \u2192 order/coordinate-equivalent same D/hist rounding tie NOT record. w3 gauge/probes:rowGL6/sign3 valid D563 best Rphi.6874849560509864/.6874849560509873 ties;perm_swaps105 best baseline/minR2.17694674916724207;perm_random50 best.774911042848073;nonzero scaling8 invalid0;replace1 60trials valid1 bestRphi.9395859859754485,R2.6127732102370702,D633;replace2 30valid0;replace3 15valid0;shears60trials valid21 D453\u2013609 bestRphi.7060442572703081,R2.3812647869169621;all valid structural worse. w5 early passFalse/coreTrue baseline MITM7/8 D563 hit16806bad0 Rphi.6874849560509886 superseded. PodE w1 scripts fast15/n15eval/phi_collision starting no candidates;w5 none;roots S/E absent poll04:49:58. PROPAGATION:none;no new n15 lower\u2192n30=n15\u00b2 remains Rphi1.3749699121019736,R2~.8500708961268293,RJ~.6159276831495486,Rfull\u2212.549949950115499,Ea10.457282732672162,target6.157902759147948;n36=n21D7721\u2295n15 current Rphi1.6343827662191206,D4346923,R2 1.0286144552600938,RJ.7241327088650547,Rfull\u2212.7431502941964174,Ea12.723891873187196,target7.4926241238748705,Cfull.0011714958650082305,Z34.06994524180484,oldref1.6402974073200598 unchanged;n45=n24\u2295n21 explicitly does NOT use n15 unchanged. Other records n15 D563,n21D7721,n24D23163,n27 identity,n33,n39,n42,n48best,n18,n12,n9 lower positive unchanged. AUDIT:current target D563 not stale old;full MITM7+8/brute ALL16806bad0 baseline+orders;gauge ties not new;w4 order tie same D/hist not record;w2 bestR2 secondary not record;valid structural probes D633/shears worse;invalid scaling/replacements rejected;exact Decimal rounding\u22643e\u221212 flagged;no D-slicing/shrunken transport/Phase78 fake shears;Python ints no int64 overflow. Finite partial no negative proof/no global-all-n/no Rphi\u22640/no negativeR2 at records/no proof/\u0398;Rphi sole live unproved;R2 positivity refuted Phase46/47;corridor unchanged;alpha(C7^4)=108 never upper authority108\u2013112 Lean114;alpha(Q_H\u00b2)=21;theta open;n2 global OPEN;no PodT;no pycache/npy from me.",
 "key_findings": [
  "independent full baseline rank5,piv[0,1,2,5,9],brute ALL16806bad0,MITM D563,hist563;my float Rphi.6874849560509904,R2.4250354480634151,RJ.30796384157476275,Rfull\u2212.2749749750577508,Z4.349988393135242,Ea5.228641366336082,target3.078951379573974,Cfull.06056873733902423;exact Decimal .68748495605098631939 diff4.1e\u221215 rounding;brief/carried/w2/w4 variants rounding",
  "w2 order complete all120 perms each contiguous5-block identity best Rphi;bestR2 perm[0,4,2,1,3,5..14] Rphi.7438764474;bestRJ perm[0,4,1,3,2,5..14] Rphi.7439281746;unique676 no lower;my full audit bestR2 rank5,piv[0,2,3,5,9],D563,hit16806bad0,Rphi.7438764473508717 worse+.05639149,R2.3039139398105437 lower/better,RJ.22173543974963117 lower/better \u2192 secondary tradeoff NOT record",
  "w1 structural SA partial main proposals3715/rank5pass1614/Drebuilds1614/sec19.99,b proposals3896/rank5pass1621/Dbuilds1621/sec20.07;best both baseline.6874849560509926,R2.4250354480634222,RJ.3079638415747916,D563,rank5;complete False,no chain below",
  "w4 gauge search wall1.97s/260mut/92accepted+deep SA wall12.84s/1600mut/550accepted best baseline D563,genuine_below False,delta5.77e\u221215;archive order_rswap27 independently rank5,piv[0,1,2,5,7],hit16806bad0,D563,hist same,Rphi.6874849560509904 same baseline \u2192 rounding order tie NOT record",
  "w3 rowGL6/sign3 D563 ties;valid replace1 D633 best.9395859859,shears D453\u2013609 best.7060442573 worse;invalid scaling/replacement rejected;w5 early superseded;no new n15 lower\u2192no n30/n36 propagation;n30 old1.3749699121019736,n36 current1.6343827662191206 unchanged;n45 no n15;PodE scripts starting/roots absent poll;partial finite no global-all-n/no negative proof/no Rphi\u22640/no negativeR2/no proof/\u0398;Rphi sole live unproved;R2 positivity refuted;corridor unchanged;alpha(C7^4)=108 never upper;n2 OPEN;no PodT;no pycache/npy from me"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase85.txt",
  "outputs/independent_phase85_n15_audit.json",
  "outputs/verify_p85_n15_output.txt"
 ]
}
```
