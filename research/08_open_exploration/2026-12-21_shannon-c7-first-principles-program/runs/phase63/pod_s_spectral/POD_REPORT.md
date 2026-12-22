# Pod S — POD_REPORT (Phase 63)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-249` |
| Phase | 63 — independent product construction/records n15/n18/n21 from n12new |
| Write scope | `runs/phase63/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-63 complete; **w5 semi-audit final pass:true,audit_complete:true** |

## Headline: THREE NEW ADDITIVE RECORDS from n12new D153 .5590882802896164
| product | n | D | rank | hitting nonzero/bad | **Rphi** | old Rphi | improvement | R2 | RJ | Rfull |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **n12new⊕L3(1,2,3)** |15|459|5|16806/0|**.7115789432432673**|.7217439711627707|**.010165027919**|.41531757806761815|.33304577854127304|−.0631534692015503|
| **n12new⊕n6 Rphi-min** |18|1683|6|117648/0|**.8559356846309822**|.8593655822778619|**.003429897647**|.5060211569285333|.39768558690263056|−.09623356921165627|
| **n12new⊕n9bestRphi** |21|6273|7|823542/0|**.9887710714387765**|.9989360993582488|**.010165027919**|.5955178546304545|.4544241405896292|−.19154912281076086|

n12new identity K rows [[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],D153,Rphi .5590882802896164,R2 .3340663669789663,RJ .25179456745262874,Rfull−.1444046802902026,Ea4.029036883450887,target2.372549157898806,Cfull.10772813676838937. Factors: L3=(1,2,3) rank1,D3,Rphi .1524906629536505,R2 .081251211089; n6 Rphi-min K [[0,0,0,1,2,3],[3,1,2,0,0,1]] rank2,D11,Rphi .2968474043413578,R2 .17195478994956304,RJ .14589101945006377,Rfull .04817111107854677; n9bestRphi K [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]] rank3,D41,Rphi .429682791149131,R2 .2614514876514813,RJ .2026295731376715,Rfull−.047144442520557606. Full product K matrices w4/w1 outputs01_products.json.
n15 Ea4.793284846562089,target2.8225862049045243,Cfull.06332768170534316; n18 Ea5.799428441056767,target3.415066543729083,Cfull.03619504765869751; n21 Ea6.930324741704595,target4.081009086174807,Cfull.0204563902557056. Additivity checked diff≤1.93e−14; n18 w4 .8559356846309822 vs sum using n6min .2968474043464966 .855935684636113 diff5.1e−12 rounding; n15~4e−16;n21~3e−14. **w5 corrected early-audit predicted n18 R2 .3560217992 (wrongly used n6 R2-min .021955) to correct .5060211569285293 matching w4 .5060211569285333; use correct R2.** All products above n12 .559088/n9 .429682791149; Rphi positive; no Rphi≤0.

## w4 independent construction/verification + factor scan
Rank5/6/7; hitting all nonzero coefficients 16806/117648/823542 bad0; D153×3=459,153×11=1683,153×41=6273; metrics table; additivity≤1e−15. **Factor scan:** all8 hitting L3 lines identical line Rphi .1524906629536505; n6 factor min K6min .296847404341; n9 min n9bestRphi .429682791149; no better additive variant. Other factors: K6star→n18 .887282858749531,R2 .36481347495395156; K6bestR2→.8865103304720265,R2 .356021799204421; two_lines H3²→.8640696061920079,D1377,R2 .49656878915629665; n9bestR2→n21 1.07551985507813,R2 .34035712574635024; line_alt identical. No Rphi≤0. Docs/output present.

## w1 products/combinations
Independent values match rounding: n15 .7115789432432664,R2 .4153175780676177,RJ .3330457785412730,Rfull−.0631534692015503; n18 .8559356846309791,R2 .5060211569285320,RJ .3976855869026297,Rfull−.0962335692116567; n21 .9887710714387667,R2 .5955178546304545,RJ .4544241405896292,Rfull−.1915491228107609. Additivity maxdiff Rphi1.93e−14,R2 6.88e−15,RJ6.71e−13,Rfull8.9e−16,target1.8e−15,Cfull0. Combinations: n15 new .711579<n9bestRphi+n6min .726530<n12new+2L3 .8640696061969174; n18 new .855936<n9bestRphi² .859365582298262<n12new+2L3 .8640696061969174; n21 new .988771<n12new+n6min+L3 1.0084263475846247<n9bestRphi²+L3 1.0118562452519124<n12new+3L3 1.016560269150568. No further additive improvement found. Docs/output present.

## w2 variants/orders/local twists
Products reproduce rounding: n15 .7115789432392696,R2 .41531757806762526,RJ .333045778541301,Rfull−.0631534692015503,Ea4.793284846562089,target2.8225862049045243,Cfull.06332768170534316; n18 .8559356846330468,R2 .5060211569285333,RJ .39768558690271094,Rfull−.09623356921165671; n21 .9887710714255613,R2 .595517854630744,RJ .4544241405903646,Rfull−.19154912281076086.
- **n15 all2401 shears s∈F7⁴ appended L3 to new K12 (12.1s): best Rphi .7115789432392696 at s=0 split; no shear improves.** Next s[0,5,0,2]/[0,2,0,5] .7650207460167038,D451; s[2,2,0,2] .770937302075581. BestR2 .35210001510824895 at s[0,3,2,3],Rphi .8001088616806262,D569 higher.
- **n18 twists80 evals φ_i∈F7² no Rphi improve;** base .8559356846330468,bestR2 base .506021156928564.
- Factor alternatives w2: K6star .887282858749531,R2 .36481347495395156; K6bestR2 .8865103304720265,R2 .356021799204421; two_lines .8640696061920079,R2 .49656878915629665; n9bestR2 1.07551985507813,R2 .34035712574635024;line_alt same.
- **Order tests: any block order/interleaving maxdiff Rphi1.33e−15(n15),0.0(n18),5.33e−15(n21) — additive/invariant. Single swaps: n15 105 bestRphi identity,bestR2 .2156746615458096 at perm[0,1,9,3,4,5,6,7,8,2,10,11,12,13,14],Rphi .7773699244586605 higher; n18 153 bestRphi identity,bestR2 .30637824040674744 same 12-block swap,Rphi .9217266658524377; n21 sampled80 swaps base best.**
Docs/witnesses/output present.

## w3 product theory
For tensor p=pA⊗pB conditionals factor independent of other block prefix: **Rphi,R2,RJ,Rfull,target,E[a],gap additive; Cfull multiplicative; b* margin additive; Rphi/R2/RJ/Rfull invariant under arbitrary coordinate order/interleaving for products (multiset of conditional laws union). No tensor product lowers additive sum; only non-product shears/twists can beat sums.** Per-symbol Rphi n9 .047742532350,n12 .046590690024 best,n15 .047438596216,n18 .047551982480,n21 .047084336735 best extended; all new products beat n9 per-symbol. Factor per-symbol n12 .0465907<n9 .0477425<n6 .0494746<H3 .0508302; n21 uses best extra n9. Improvements: n15 vs old D141⊗H3 −.010165027919(1.408%); n18 vs old n9phi² −.003429897642(0.399%); n21 vs old D141⊗n9bestRphi −.010165027920(1.017%; vs n9phi²⊕H3 1.011856 −.023085173793,2.281%). Rphi≥R2 strict gaps: n12 .225021913,H3 .071239452,n6 .124892614,n9 .168231304; product gaps .296261365/.349914528/.393253217. b* additive margins n12 .458254768,H3 .152485126,n9 .41684088;n15 new+H3 .610739894;n21 new+n9 .875095648 positive. No Rphi≤0 candidate; all positive. Best lever improve n12 factor (k× gain); better additive factors n6/H3 weak per-symbol; non-product couplings only route below sum; n24 new² Rphi1.118176561,D153²,per-symbol .046590690. n12 below n9 needs−.12940548914(23.15%) from .559088,per-symbol<.035806899 vs .046590690; no theorem forbids; no evidence. No all-n/universal proof. Docs present.

## Audit/open
w5 semi-audit final **pass:true,audit_complete:true**: n15/n18/n21 new additive records independently verified by w4/w1/w2 and match predicted .711578943244/.855935684636/.988771071439; all above n12 .559088/n9 .429682791149; no Rphi≤0; factor scan no better additive variant; nonproduct n15 all2401/n18 twists80 no beat; order invariance; corrected early n18 R2 prediction; semi-audit only no full independent recompute of all products. w1/w2/w3/w4 docs present.

**Open:** three new additive records; Rphi positive/no Rphi≤0; still above n12 .559088/n9 .429683; best lever n12 factor; non-product couplings beyond n15 all2401/n18 twists80 not exhaustive; no all-n proof/universal bound; float64 only; no exact/interval cert; no finite-only Θ claim; corridor unchanged.

Files: PHASE63_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_products/, w2_product_variants/,
w3_product_theory/, w4_independent_products/, w5_phase63_audit/.
