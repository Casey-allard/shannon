# w5_phase68_audit — Phase 68 additive-products/n24 landscape audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-264** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase68/pod_s_spectral/w5_phase68_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known n15 D451 baseline/predicted n21/n24 recorded; no Phase68 worker outputs at audit time.

## Known baseline n15new D451 (Phase67 verified)
K rows [[1,0,0,0,0,2,0,0,0,0,0,4,2,0,0],[0,1,0,0,0,0,3,5,6,2,0,0,0,1,0],[0,0,1,0,0,0,0,0,2,0,0,0,0,3,0],[0,0,0,1,0,0,0,5,0,0,4,0,0,0,0],[0,0,0,0,1,0,0,0,2,5,0,0,3,2,2]]; rank5,hitting16806 bad0,D451,Z4.349988393135243; Rφ=.7000072712166161,R2=.4257401471622231,RJ=.33071044732193844,Rfull=−.16227928678795545; Ea5.028424058018903,target2.9610508936797304,Cfull.060884807185510065.

## Predicted products (to verify)
- **n21=n15new⊕K6min:** Rφ≈.9968546755631127 (given .996854675557974), R2≈.5976949371117862, D4961, rank7, hitting823542; current n21 .9887710714387765 → predicted **worse**, not global improvement.
- **n24=n15new⊕n9C1:** Rφ≈1.129690062365745; given target 1.129690063365747 differs sum by~1e−9 — flagged. R2≈.6871916348137028,D18491,rank8,hitting5764800; current n24 1.118176560579 → predicted **worse**, not global improvement.
- Current records: n15 .7000072712166161; n18 ordered .8524971950493065; n21 .9887710714387765; n24 1.118176560579.

## Pending
No Phase68 w1/w2/w4 full product witness outputs/table or w3 landscape outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT — w1 products validated additive; n21/n24 NOT global improvements
- **n21=n15newD451⊕K6min:** rank7,hitting823542 bad0,D4961,Z7.832192218161072; Rφ=.996854675557981,R2=.5976949371117817,RJ=.47660146677166626,Rfull=−.11410817570940868; Ea6.798815615624782,target4.003568279510007,Cfull.02045638738288088; additivity diffs≤3.4e−13. **WORSE than current n21 .9887710714387665 by +.0080836041192 — not new record.**
- **n24=n15newD451⊕n9C1:** rank8,hitting5764800 bad0,D18491,Z10.509473441956603; Rφ=1.1296900623657509,R2=.6871916348137095,RJ=.5333400204605034,Rfull=−.20942372930851416; Ea7.929711916272611,target4.669510821955731,Cfull.011561356334491481; diffs≤8.9e−13. **WORSE than current n24 1.1181765605792329 by +.0115135017865 — not new record.** Prompt n24 target1.129690063365747 has +1e−9 typo; correct additive .062365745/direct .0623657509.
- **w1 n18 identity=.852497934170271** beats Phase66 .8544368358573391 by .001938901687068 but is **above current ordered n18 .8524971950493065** from Phase67 by .00000073912 — not global.
- Other additive: n21+2L3 1.004988597124>current; n27 1.259095551506 improves prior1.261034453193; n30 1.400014542433 improves prior1.403892345807; all8 hitting lines equal .1524906629536505,D3. No Rφ≤0. w2/w3/w4 outputs present not fully audited at wrap; semi-audit; no finite-only Θ claim.

## FINAL WRAP — w4/w2 confirmations; w3 output present pending docs
- **n21 confirmed:** w4 Rφ .9968546755579881,w1 .996854675557981,w2 .996854675564709 rounding, predicted .996854675557974; R2 .5976949371117799/.7817/.0055; RJ .4766014667717009/.66626; Rfull−.11410817570940779; D4961,rank7,hitting823542 all bad0. **Worse than current .9887710714387765 by .008083604119 — not record.**
- **n24 confirmed:** w4 direct Rφ1.1296900623657384,w1 1.1296900623657509,w2 additive1.1296900623570634 rounding; **correct additive Rφ1.129690062365747; lead1.129690063365747 had +1e−9 typo**. R2 .6871916348136937/.7095/.7062; RJ w4 .5333400204596099; Rfull−.20942372930851306; Ea7.92971191627261,target4.669510821955731,Cfull.011561356334491478; D18491,rank8,hitting all5764800 bad0 (w4 direct;w2 derived). **Worse than current1.1181765605792329 by .011513501786 — not record.**
- Other additive: n27 n15new+n12new1.259095551506233; n30 n15new²1.400014542433233; n30 n12new²+K6min1.415023964921; n21 n15new+2L3 1.004988597124; no new n21/n24; n18 ordered .8524971950493065 remains best n18. w2 lattice n15..30 no combo beats current records; n24 direct int64 overflow in w2 additive only, w4/w1 direct valid. w3 landscape output present pending docs. No Rφ≤0; semi-audit; no finite-only Θ claim.

## URGENT CORRECTION — D451 outputs STALE/RETRACTED; final n15 is D563
- **RETRACT** all D451-based n21/n24 results in this folder (D4961/D18491; "worse than current" claims). Workers used stale intermediate n15 D451 .7000072712166161, not final verified Phase67 n15 D563 .6874849560509868.
- **Final n15 D563 canonical K15 rows** [[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]]; **w5 independent MITM:** rank5,hitting16806 bad0,D563,Z4.349988393135243; Rφ=.6874849560509886 (lead .6874849560509868),R2=.42503544806341376,RJ=.3079638415747703,Rfull=−.2749749750577499,Ea5.228641366336081,target3.0789513795739736,Cfull.0605687373390242.
- **Corrected n21=n15final⊕K6min predicted:** Rφ=.9843323603974852 (lead .9843323603923446 rounding),R2=.596990238012978,RJ=.4538548610248356,Rfull=−.2268038639791996,Ea6.99903292394196,target4.12146876540425,Cfull.020350192627265375,D6193,rank7,hitting823542. **New record beats current .9887710714387765 by .0044387110413.**
- **Corrected n24=n15final⊕n9C1 predicted:** Rφ=1.1171677472001176 (lead1.1171677472001178),R2=.6864869357148947,RJ=.5105934147124418,Rfull=−.3221194175783082,Ea8.12992922458979,target4.787411307850418,Cfull.011501338141271666,D23083,rank8,hitting5764800. **New record beats current1.1181765605792329 by .0010088133789.**
- Corrected full K21/K24 product witnesses not yet present in rerun outputs at update — pending independent verification. Prior w2/w3/w4 stale outputs not corrected; no Rφ≤0; still>n9 .429682791149129; semi-audit; no finite-only Θ claim.

## CORRECTED WITNESSES FINAL — NEW n21/n24 records verified
- Corrected full K21/K24 rows now present in w4 02_final_D563_verify.json and w1 02_final_n15D563_products.json; w5 independently checked block-diagonal structure, numpy ranks7/8, factor-theorem D sizes/hitting counts, additive stats from final n15 D563 + factors. D451/D4961/D18491 stale outputs remain RETRACTED.
- **NEW n21=n15final⊕K6min:** rank7,hitting823542 bad0,D6193,Z7.832192218161072,Ea6.99903292394196,target4.12146876540425,Cfull.02035019262726538; **Rφ=.9843323603923722(w4)/.9843323603923446(lead)/.9843323603892946(w2 rounding); R2=.5969902380129781,RJ=.4538548610244,Rfull=−.22680386397920405**; additive sums match; **beats current .9887710714387765 by .0044387110413 — NEW record.**
- **NEW n24=n15final⊕n9C1:** rank8,hitting5764800 bad0,D23083,Z10.509473441956604,Ea8.129929224589787,target4.787411307849974,Cfull.01150133814127166; **Rφ=1.1171677472000816(w4)/1.1171677472001178(lead)/1.1171677471816202(w2 rounding); R2=.6864869357149246,RJ=.5105934147135223,Rfull=−.32211941757830775**; additive sums match; **beats current1.1181765605792329 by .001008813379 — NEW record.**
- No Rφ≤0; still far above n9 .429682791149129. w2 FINAL/w3 updated outputs present; semi-audit via factor theorem/additivity; no huge direct enumeration; no finite-only Θ claim.

## FINAL w1 corrected outputs — NEW n18 record too!
- Old D451 files renamed STALE_D451_* marked not current. w1 corrected n21 .9843323603923553,n24 1.1171677472001136 agree w4/lead within~1e−14.
- **NEW n18 = n15finalD563⊕L3:** rank6,hitting117648 bad0,**D1689**,Z5.836946568352742; **Rφ=.8399756190046421,R2=.5062866591520692,RJ=.3892150526633893,Rfull=−.19372376396909674**,Ea5.992889329447281,target3.5289884265796907,Cfull.035605161609234846. **Beats prior identity n18 .852497934170271 by .012522315165629 and beats current ordered n18 .8524971950493065 by .0125225760446645 — NEW global n18 best.**
- Other additive: n21+2L3 .992466281958>new n21; n27 1.246573236341 improves prior1.259095551506; n30 n15final²1.374969912102 improves prior1.400014542433; all8 lines equal .1524906629536505,D3. Additivity diffs≤1.18e−12. No Rφ≤0; still>n9 .429682791149129; semi-audit; no finite-only Θ claim.
