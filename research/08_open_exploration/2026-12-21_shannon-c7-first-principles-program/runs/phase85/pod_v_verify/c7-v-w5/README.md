# c7-v-w5 (Phase 85) — **SNAPSHOT04:49:58 EVIDENCE ONLY: NO strict lower n15 Rphi below exact Decimal `.687484956050986319391373981148873460695794098531819743712886993026…`; no Rφ≤0/no proof/Θ; no new n15 lower → no n30/n36 propagation; PodE incomplete/PodS w1 partial → no negative proof. Count: 8 entries.**

## Independent full-kernel baseline and order audits

`scripts/audit_p85_n15.py` → `outputs/independent_phase85_n15_audit.json`:
- Brief K15: **rank5,RREF piv `[0,1,2,5,9]`, brute ALL16806 nonzero hittingbad0, full-kernel MITM D563, hist sum563** `{0:1,3:2,4:4,5:10,6:12,7:28,8:44,9:70,10:98,11:100,12:106,13:66,14:20,15:2}`.
- My direct float: **Z4.349988393135242,Ea5.228641366336082,target3.078951379573974,Cfull.06056873733902423,Rphi.6874849560509904,R2.4250354480634151,RJ.30796384157476275,Rfull−.2749749750577508,H−L1.470173176852261.**
- Exact Decimal `.687484956050986319391373981148873460695794098531819743712886993026…`, float `.6874849560509868`; my float diff4.1e−15 rounding. Carried R₂.4250354480634151 positive,R_J.3079638415747743,Rfull−.2749749750577504,Ea5.228641366336081,target3.078951379573974,Cfull.06056873733902423,Z4.349988393135242–243 match; brief R₂.42503544806341464,R_J.30796384157479,Rfull−.2749749750577495,H−L1.4701731768522612. w2/w4 safe variants rounding; exact Decimal authoritative.

## Order search complete — no lower; secondary R₂/R_J tradeoff not record

- **Pod S w2:** full MITM D563 rank5 hit16806 bad0 baseline safe `.687484956042697`; all120 permutations of each contiguous5-block[0..4],[5..9],[10..14]: identity best Rφ for all. block0_4 bestR₂ `.3039139398105508` perm `[0,4,2,1,3,5..14]` Rφ`.7438764473559298`; bestR_J `.2215746973337267` perm `[0,4,1,3,2,5..14]` Rφ`.7439281746454571`. unique676 evals,105 swaps+100 random+150 SA+51 insertions+50 reversals sec1.3; best identity; `no_Rphi_below_baseline True`,`no_Rphi_nonpositive True`. w1 swaps105/hillclimb best baseline; w3 swaps105 best baseline/minR₂.17694674916724207, random50 best.774911042848073 worse; w4 order baseline.
- **My independent full audit bestR₂ order:** rank5,piv `[0,2,3,5,9]`, brute ALL16806 bad0,MITM D563,hist same sum563; **Rφ`.7438764473508717` WORSE baseline by +.0563914912999; R₂`.3039139398105437` LOWER/better by −.1211215082529; R_J`.22173543974963117` lower/better by −.0862284018251; Rfull/Z/Ea/target/Cfull same.** Secondary R₂/R_J order tradeoff at much worse Rφ, **NOT record**.

## Partial structural/gauge searches — no lower at snapshot

- **w1 random-gauge structural SA partial:** main proposals3715,rank_reject2101,rank5=1614,hit_reject0,hit_pass1614,D_rebuilds1614,stats1614,sec19.99; b proposals3896,rank_reject2275,rank5=1621,hit_pass1621,D_builds1621,stats1621,sec20.07. Best both **Rphi.6874849560509926,R2.4250354480634222,RJ.3079638415747916,D563,rank5**; archive baseline first; complete False, chain14/15; no chain below baseline.
- **w4 gauge search + deep SA complete:** w4-01 wall1.969s, eval_order54,gauge10,mutation_attempts260,accepted_hitting92,best baseline D563,`genuine_below_baseline False`,delta5.77e−15,Rφ≤0 False. w4-02 deep SA wall12.840s,eval_order54,gauge10,mutation_attempts1600,accepted_hitting550,best baseline D563,genuine_below False,delta5.77e−15,Rφ≤0 False; archive top10 order_rswap27 `.6874849560509921` first, mutations others tied safe. **My full audit archive0 order_rswap27:** rank5,piv `[0,1,2,5,7]`, brute ALL16806 bad0,MITM D563,hist same sum563; Rφ`.6874849560509904`,R₂`.4250354480634151`,R_J`.3079638415747623`,Rfull−`.2749749750577508`,Z/Ea/target/Cfull same baseline → coordinate/order-equivalent D563 same-hist rounding tie, **NOT record.**
- **w3 gauge/probes:** rowGL6/sign3 valid D563 best Rφ`.6874849560509864/.6874849560509873` ties; perm_swaps105 best baseline/minR₂.17694674916724207; perm_random50 best.774911042848073; nonzero scalings8 invalid; replace1 60 trials valid1 best Rφ`.9395859859754485`,R₂.6127732102370702,D633; replace2 30 valid0; replace3 15 valid0; shears60 trials valid21 D453–609 best Rφ`.7060442572703081`,R₂.3812647869169621. All valid structural worse; lower_Rphi0.
- **w5 early audit** `passFalse,audit_completeFalse,core_checks_passTrue`: baseline independently full MITM7/8 D563,hit16806bad0,Rφ`.6874849560509886`; at that early time no candidate outputs → superseded by later w1/w2/w3/w4 outputs and my audit.
- **PodE:** w1 scripts fast15/n15eval/phi_collision starting, no candidate outputs; w5 none; **roots S/E absent poll04:49:58.** Partial/incomplete → evidence only, **not negative proof; final state needed.**

## Audit and propagation

- Active target CURRENT n15 D563 canonical K15; full MITM7+8/brute baseline/order D563/hist; gauge rowGL/sign same D ties not new; w4 order_rswap27 same D/hist rounding tie not record; w2 bestR₂ secondary R₂/R_J lower at worse Rφ not record; valid structural probes D633/shears worse; invalid scaling/replacements rejected. Exact Decimal vs float rounding≤3e−12 flagged; no false lower; no D-slicing/shrunken transport/Phase78 fake shears; Python ints safe, no int64 overflow.
- **Propagation: none.** No new n15 lower. **n30=n15²** remains baseline old² Rφ`1.3749699121019736`,R₂~`.8500708961268293`,R_J~`.6159276831495486`,Rfull−`.549949950115499`,Ea10.457282732672162,target6.157902759147948. **n36=n21 D7721⊕n15** remains current Rφ`1.6343827662191206`,D4346923,R₂1.0286144552600938,R_J.7241327088650547,Rfull−.7431502941964174,Ea12.723891873187196,target7.4926241238748705,Cfull.0011714958650082305,Z34.06994524180484; old additive ref1.6402974073200598. **n45=n24⊕n21 explicitly does NOT use n15** — unchanged. No new n30/n36/n45 record.
- No Rφ≤0/no negative R₂ at records/no proof/Θ; Rφ sole live relaxation all-n unproved; R₂ positivity refuted Phase46/47 remains; corridor unchanged `3.2588407547461085≤Θ≤3.3176672073940954`; α(C7⁴) authority only `108≤α≤112` (Lean114), never upper; α(Q_H²)=21; θ open; **n2 global OPEN**; no Pod T; no pycache/npy from me (worker own pycache/dylib in scopes noted).

## Records

**n15 CURRENT D563 exact Decimal Rφ.68748495605098631939,float.6874849560509868,rank5,piv[0,1,2,5,9],hit16806bad0 — unchanged. n30 `1.3749699121019736` unchanged; n36 current `1.6343827662191206` D4346923 unchanged; n45 not using n15 unchanged.** n21 D7721 `.9468978101681209–.3643`; n24 D23163 exact Decimal100 `1.0993884731217695325`; n27 identity exact Decimal160 `1.2437452145094772325` D84931; n33 `1.5059860904577344` D1181313; n39 `1.7670465138281628` D15974749; n42 `1.8937956203362614` D59613841; n48best `2.1906430246776196` D655752251; n18 `.8201487036600281658` D2069; n12 `.5590882802896155` D153; n9 `.429682791149` lower absolute; all positive. **Count 8. No complete proof; no corridor movement.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_p85_n15.py`,
`scripts/verify_lib_ref.py`, `outputs/independent_phase85_n15_audit.json`,
`outputs/verify_p85_n15_output.txt`, `outputs/prior_art_phase85.txt`,
`outputs/final_sha256.txt`. Pinned env; only in-scope writes; no
git/installs/pycache/npy from me.
