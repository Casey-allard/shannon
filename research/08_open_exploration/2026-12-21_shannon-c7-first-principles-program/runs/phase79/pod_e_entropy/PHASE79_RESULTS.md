# PHASE 79 RESULTS — Additive lattice refresh from n21 D7721 .9468978101681209

**Phase 79, goal round78, timeline solve-phase79.** Corridor unchanged; EOH out of scope.

## Verification

- w1: ALL 139/139 checks PASS on n24,n27,n33,n36,n39,n42.
- w2: independent Decimal130 factors+products all_factor_checks_pass True, all_product_checks_pass True, ALL ASSERTIONS PASSED.
- w3: predictions 42/42 checks PASS, old lattice comparisons,n30 check.

## Products (block_diag with current n21 D7721)

| n | rank | pivots | D | Rphi exact prefix | old Rphi | delta new-old | improves |
|---|---:|---|---:|---|---:|---:|---|
| n24 | 8 | [0, 1, 2, 3, 4, 7, 11, 21] | 23163 | 1.0993884731217695325182… | 1.0993884731214152 | 3.543325182000848493705487… | False |
| n27 | 9 | [0, 1, 2, 3, 4, 7, 11, 21, 22] | 84931 | 1.2437452145094772325434… | 1.2465732363406063 | -0.00282802183112906745659… | True |
| n33 | 11 | [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24] | 1181313 | 1.5059860904577344141471… | 1.5076336597110167 | -0.00164756925328228585284… | True |
| n36 | 12 | [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 26, 30] | 4346923 | 1.6343827662191055278754… | 1.6402974073200598 | -0.00591464110095427212454… | True |
| n39 | 13 | [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24, 26, 30] | 15974749 | 1.7670465138281473743418… | 1.7808284354018356 | -0.01378192157368822565815… | True |
| n42 | 14 | [0, 1, 2, 3, 4, 7, 11, 21, 22, 23, 24, 25, 28, 32] | 59613841 | 1.8937956203362384169681… | 1.9213594634836113 | -0.02756384314737288303184… | True |

n24 is the same current product (exact additive1.09938847312176953… inside reported range1.0993884731214152–.121775), NO new record. n27,n33,n36,n39,n42 are NEW additive-lattice Rphi records. Full exact Decimal strings in PHASE79_RESULTS.json products.

## n30 avoided

{'n21+n9_Rphi': 1.376580601317252, 'n15+n15_Rphi': 1.3749699121019736, 'n21+n9_minus_n15sq': 0.0016106892152782937, 'current_dp_n30': {'min_Rphi': 1.3749699121019736, 'lengths': [15, 15]}, 'worse_than_current': True, 'statement': 'AVOID n30: n21(D7721)+n9 = 1.376580601317252 is worse than current n15^2 = 1.374969912101974 by +0.001610689215278'}

## Audit status

w1/w2/w3 outputs verified; w5 PTC report/docs and w1/w2/w3 README docs pending. Finite additive products only; no all-n/global proof; no unconditional Theta; corridor unchanged; EOH out of scope.

Phase79 additive lattice refresh from CURRENT n21 D7721 .9468978101681209: w1 full-product verification ALL139/139 checks PASS on n24,n27,n33,n36,n39,n42; w2 independent factor+product verification ALL factor/product checks PASS (Decimal130); w3 factor audit+additive theory+predictions42/42 checks PASS. Products block_diag verified rank/D/pivots/additive metrics; w2 D: n24 D23163 rank8 piv[0,1,2,3,4,7,11,21]; n27 D84931 rank9 piv[...,21,22]; n33 D1181313 rank11 piv[...,21,22,23,24]; n36 D4346923 rank12 piv[...,21,22,23,26,30]; n39 D15974749 rank13 piv[...,21,22,23,24,26,30]; n42 D59613841 rank14 piv[...,21,22,23,24,25,28,32]. Hitting all nonzero follows exact Cartesian product of audited factors; w1/w2 validate kernel/hitting/product checks. RECORD RESULTS: n24=n21 D7721⊕line confirms current n24 product1.09938847312176953… (float1.0993884731217696) inside reported range1.0993884731214152–.121775, NO improvement (same product, delta vs lower endpoint+3.54e−13 is rounding/report range); n27=n21⊕n6best=1.24374521450947723… — IMPROVES old n27 1.2465732363406063 by−.002828021831129067 (brief expected~1.243745214514 within float); n33=n21⊕n12D153=1.50598609045773441… — IMPROVES old n33 1.5076336597110167 by−.001647569253282286; n36=n21⊕n15D563=1.63438276621910553… — IMPROVES old n36 1.6402974073200598 by−.005914641100954272; n39=n21⊕n18D2069=1.76704651382814737… — IMPROVES old n39 1.7808284354018356 by−.013781921574 (brief expected~1.767046513829 within float); n42=n21⊕n21(D7721)=1.89379562033623842… — IMPROVES old n42 1.9213594634836113 by−.02756384314737288. So n27,n33,n36,n39,n42 all NEW ADDITIVE-LATTICE Rφ records (Rφ additive); n24 unchanged confirmation. R2/RJ/Rfull/HminusL/Ea/target additive, Cfull/Z multiplicative; exact predicted metrics in PHASE79_RESULTS.json products. n30 check: n21+n9 Rphi1.376580601317252 worse than current n15²1.3749699121019736 by+.001610689215278 => avoided, current n30 remains n15². w1 summary all_pass True n_pass139 n_checks139; w2 verdict all_factor_checks_pass True,all_product_checks_pass True; w3 all_checks_ok True42 checks0 failed. n24 current value reported float range lower differs3.54e−13 from exact additive .94689781016811920848…+.152490662953650324… =1.0993884731217695325…; within reported n24 range, no new record; brief range rounding not error in product. Metrics positive, Rφ far above n9 .429682791149, no Rφ≤0; R2 positive. w3 old-record comparisons used old lattice DP (e.g. n27 old from n15+n12 1.2465732363406063; n33 old n18+n15 1.5076336597110167; n36 old n18²1.6402974073200598; n39 old reported1.7808284354018356/factorDP1.7795601965606154; n42 old reported1.9213594634836113/factorDP1.918822985801171). No global proof; additive products finite-n; no all-n proof/no unconditional Theta; corridor unchanged; EOH out of scope. w1/w2/w3 outputs present (w3 predictions42 checks,w1 139 checks,w2 all passed); w5 audit outputs in progress PTC report pending; README/submission docs pending w1/w2/w3; w5 docs pending.


W3 FINAL COMPLETE: docs README/submission/scripts/outputs; 277/277 checks PASS (155 factor+80 additive theory+42 predictions). Factor audit exact all6 K rows, hitting brute bad0,D MITM/DP, additive theory directly on9 pairs up to n27 D86139 (Decimal80 residual1.08e−76 additive,3.94e−77 multiplicative; holds contiguous/reversed/interleaved). Old lattice comparisons: n24 same current product NO new; n27 old1.2465732363406032 improves−.0028280218311; n33 old1.5076336597110167 improves−.0016475692533; n36 old1.6402974073200598 improves−.0059146411010; n39 old1.7808284354017636 improves−.0137819215736; n42 old1.9213594634834674 improves−.0275638431472; n30 avoided. w5 PTC report/docs and w1/w2 docs pending.


W1 FINAL COMPLETE: README/submission/scripts/outputs present;139/139 checks PASS10.24s. All6 factors exact full brute hitting/D free-var+MITM; products rank sum/hitting product/D exact Cartesian/MITM/hist convolution; n24 direct brute all5,764,800 nonzero bad0; direct trie checks n24/n27 additive≤5.8e−13, interleaving≤6e−13; Decimal110 residual≤1.4e−14,HminusL=lnZ≤1.3e−107. New records n27,n33,n36,n39,n42 unchanged; n24 same product. Only w2 docs,w5 PTC report/docs pending.


W2 FINAL COMPLETE: README/submission/scripts/outputs present; ALL ASSERTIONS PASSED full run74s. Three-solver factor D exact(free-var enum,MITM,F7 DP); n24 MITM full D23163==Cartesian+DP count+brute hitting5.76M; n27 MITM full D84931==Cartesian+brute hitting40,353,606; n33/n36 full Cartesian D arrays1,181,313/4,346,923 verified Kd=0; n39/n42 kernel block-diag identity+3-solver-exact factors(no16M/60M materialization); all additive/multiplicative identities Decimal130. All products Rphi>0/R2>0;n30 avoided. Only w5 PTC report/docs pending.


W5 FINAL INDEPENDENT PTC AUDIT PASS overall_pass=True (factors PASS/products PASS/peers w1/w2/w3 PASS); docs README/submission/scripts/outputs present. n24 brute hitting bad0/5,764,800; n27 brute hitting bad0/40,353,606; n33+ hitting exact direct-sum theorem from exhaustively hitting factors+200,000 random nonzero coefficient pairs all hit,all nonzero counts7^rank−1. D exact Cartesian product sets materialized n24..n39; n42 streamed all59,613,841 rows chunks valid. Exact Decimal100 additive identities Rphi/R2/RJ/Rfull/H−L/Ea/target/H,Z/Cfull multiplicative; direct float64 trie fullD n24..n39 maxdiff1.7e−13..1.38e−10; Decimal70 direct trie n24/n27 max4.5e−69/2.96e−68. Tolerance note raw strict−5e−12 float flags on n33/n36/n39 float64 rounding only; 04_finalize reclassified at1e−9 exact Decimal+all structural unchanged. Peer audit w1 139/139 PASS,w2 factor/product all pass,w3 all_checks_ok; product Decimal Rphi agree w1≤6.5e−71,w2≤5e−91,w3≤8.2e−78,same record labels; peer docs README/submission all present. ALL w1/w2/w3/w5 docs/results complete; no global proof; corridor unchanged.
