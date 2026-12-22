# w5_phase68_audit — Phase 68 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-264** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Baselines/predictions recorded; no Phase68 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase68_baselines.json`, `outputs/verify_phase68_audit.json` (valid JSON).

## Baseline/predictions
n15 D451 .7000072712166161. n21=n15new+K6min predicted Rφ .996854675563 > current .9887710714388; n24=n15new+n9C1 predicted Rφ1.129690062366 > current1.118176560579; both predicted worse, not global improvements. Prompt n24 target1.129690063365747 differs arithmetic sum~1e−9 flagged. Current records n18 ordered .8524971950493065 etc.

## Pending
No Phase68 w1/w2/w4 product witnesses/table or w3 landscape outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT — w1 products additive; n21/n24 worse than current
w1 n21=.996854675557981,D4961,rank7,hitting823542 bad0,R2 .5976949371117817,RJ .47660146677166626,Rfull−.11410817570940868; worse current .9887710714387665 by+.0080836041192. w1 n24=1.1296900623657509,D18491,rank8,hitting5764800 bad0,R2 .6871916348137095,RJ .5333400204605034,Rfull−.20942372930851416; worse current1.1181765605792329 by+.0115135017865; prompt target +1e−9 typo. w1 n18 identity .852497934170271 beats Phase66 but above current ordered .8524971950493065; not global. n27 1.259095551506 improves prior1.261034453193; n30 1.400014542433 improves prior1.403892345807; not global. No Rφ≤0; w2/w3/w4 present not fully audited; semi-audit; no finite-only Θ claim.

## FINAL WRAP — w4/w2 confirmations; w3 output present pending docs
n21 confirmed w4 .9968546755579881,w1 .996854675557981,w2 .996854675564709;D4961,rank7,hitting823542 bad0;worse current .9887710714387765 by .008083604119. n24 correct additive Rφ1.129690062365747 (lead +1e−9 typo),w4 direct1.1296900623657384,w1 1.1296900623657509;D18491,rank8,hitting5764800 bad0;worse current1.1181765605792329 by .011513501786. n27 1.259095551506233,n30 1.400014542433233,n30 n12²+K6min1.415023964921,n21 n15new+2L3 1.004988597124; no new n21/n24; n18 ordered remains best. w2 lattice no beat, n24 int64 overflow additive only. w3 output pending docs. No Rφ≤0; semi-audit; no finite-only Θ claim.

## URGENT CORRECTION — D451 outputs RETRACTED; final n15 D563; corrected n21/n24 NEW records predicted
RETRACT earlier D4961/D18491 and "worse than current" claims: stale n15 D451. Final n15 D563 K rows above; w5 independent: rank5,hitting16806 bad0,D563,Z4.349988393135243,Rφ .6874849560509886,R2 .42503544806341376,RJ .3079638415747703,Rfull−.2749749750577499,Ea5.228641366336081,target3.0789513795739736,Cfull.0605687373390242. Corrected predicted n21 .9843323603974852,R2 .596990238012978,RJ .4538548610248356,Rfull−.2268038639791996,Cfull.020350192627265375,D6193,rank7,hitting823542; new record by.0044387110413. n24 1.1171677472001176,R2 .6864869357148947,RJ .5105934147124418,Rfull−.3221194175783082,Cfull.011501338141271666,D23083,rank8,hitting5764800; new record by.001008813379. Corrected full K21/K24 witnesses pending rerun; no Rφ≤0; semi-audit; no finite-only Θ claim.

## CORRECTED WITNESSES FINAL — NEW n21/n24 records verified
Corrected K21/K24 rows from w4/w1 present; independent block structure/ranks7/8/factor D sizes/hitting623? counts/additivity match. **n21 NEW record:** rank7,hitting823542 bad0,D6193,Z7.832192218161072,Ea6.99903292394196,target4.12146876540425,Cfull.02035019262726538,Rφ=.9843323603923722(w4)/.9843323603923446(lead rounding),R2=.5969902380129781,RJ=.4538548610244,Rfull−.22680386397920405; beats .9887710714387765 by.0044387110413. **n24 NEW record:** rank8,hitting5764800 bad0,D23083,Z10.509473441956604,Ea8.129929224589787,target4.787411307849974,Cfull.01150133814127166,Rφ1.1171677472000816(w4)/1.1171677472001178(lead rounding),R2=.6864869357149246,RJ=.5105934147135223,Rfull−.32211941757830775; beats1.1181765605792329 by.001008813379. D451/D4961/D18491 RETRACTED. No Rφ≤0; >n9; semi-audit; no finite-only Θ claim.

## FINAL w1 corrected outputs — NEW n18 record
w1 corrected n21 .9843323603923553,n24 1.1171677472001136 agree w4/lead rounding. **NEW n18=n15finalD563⊕L3:** rank6,hitting117648 bad0,D1689,Z5.836946568352742,Rφ=.8399756190046421,R2 .5062866591520692,RJ .3892150526633893,Rfull−.19372376396909674,Ea5.992889329447281,target3.5289884265796907,Cfull.035605161609234846; beats prior identity .852497934170271 by.012522315 and current ordered .8524971950493065 by.012522576 — NEW global n18 best. n21+2L3 .992466>new n21; n27 1.246573 improves prior;n30 1.374970 improves prior; not global. D451/D4961/D18491 stale RETRACTED. No Rφ≤0; >n9; semi-audit; no finite-only Θ claim.
