# Pod S lead submission — Phase 63 (task-249)

- Claimed task-249; same five workers under runs/phase63/pod_s_spectral/.
- **THREE NEW ADDITIVE Rphi RECORDS from n12new D153 .5590882802896164,
  independently constructed/verified w4,w1,w2,audited w5:**
  - **n15=n12new⊕L3(1,2,3): Rphi .7115789432432673,D459,rank5,hitting16806
    bad0,R2 .41531757806761815,RJ .33304577854127304,Rfull−.0631534692015503,
    Ea4.793284846562089,target2.8225862049045243,Cfull.06332768170534316; old
    .7217439711627707 → improvement .010165027919 (1.408%).**
  - **n18=n12new⊕K6 Rphi-min: Rphi .8559356846309822,D1683,rank6,hitting117648
    bad0,R2 .5060211569285333,RJ .39768558690263056,Rfull−.09623356921165627,
    Ea5.799428441056767,target3.415066543729083,Cfull.03619504765869751; old
    .8593655822778619 → improvement .003429897647 (0.399%).**
  - **n21=n12new⊕n9bestRphi: Rphi .9887710714387765,D6273,rank7,hitting823542
    bad0,R2 .5955178546304545,RJ .4544241405896292,Rfull−.19154912281076086,
    Ea6.930324741704595,target4.081009086174807,Cfull.0204563902557056; old
    .9989360993582488 → improvement .010165027919 (1.017%; vs n9phi²⊕H3
    1.011856245232 −.023085173793,2.281%).**
- n12new identity K rows [[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],
  [0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],D153,Rphi .5590882802896164,
  R2 .3340663669789663,RJ .25179456745262874,Rfull−.1444046802902026. Factors
  L3 rank1,D3,Rphi .1524906629536505; n6min K [[0,0,0,1,2,3],[3,1,2,0,0,1]]
  rank2,D11,Rphi .2968474043413578,R2 .17195478994956304,Rfull.04817111107854677;
  n9bestRphi rank3,D41,Rphi .429682791149131,R2 .2614514876514813. Full product
  K matrices w4/w1 outputs01_products.json. Additivity diff≤1.93e−14; w5
  corrected early n18 R2 prediction (now .5060211569285). All above n12/n9;
  Rphi positive,no Rphi≤0.
- w4 factor scan: all8 hitting L3 lines identical .1524906629536505;n6min
  .296847404341;n9min .429682791149; no better additive variant. Other factors:
  K6star→n18 .887282858749531,R2.36481347495395156;K6bestR2→.8865103304720265,
  R2.356021799204421;two_lines H3²→.8640696061920079,D1377,R2.49656878915629665;
  n9bestR2→n21 1.07551985507813,R2.34035712574635024. No Rphi≤0. docs present.
- w1 independently reproduces products/additivity maxdiff Rphi1.93e−14,R2
  6.88e−15,RJ6.71e−13,Rfull8.9e−16,target1.8e−15,Cfull0;combos confirm n15/n18/
  n21 new best among tested additive splits;docs present.
- w2 variants/orders: n15 all2401 shears s∈F7⁴ appended L3 bestRphi s0
  .7115789432392696 no improve;bestR2 .35210001510824895 at s[0,3,2,3],Rphi
  .8001088616806262,D569 higher;n18 twists80 no Rphi improve;factor alts worse;
  block order/interleaving maxdiff≤5.33e−15 invariant;single swaps bestRphi
  identity,bestR2 orders tradeoff;docs/witnesses present.
- w3 theory: tensor additivity Rphi,R2,RJ,Rfull,target,E[a],gap;Cfull mult;b*
  additive;order/interleaving invariant for products;no product lowers sum.
  Per-symbol Rphi n9 .047742532350,n12 .046590690024,n15 .047438596216,n18
  .047551982480,n21 .047084336735;all new products beat n9 per-symbol. Rphi≥R2
  strict gaps;b* margins n12 .458254768,H3 .152485126,n9 .41684088,n15 .610739894,
  n21 .875095648 positive. No Rphi≤0 candidate;docs present.
- w5 semi-audit final pass:true,audit_complete:true: three new additive records
  independently verified;corrected early n18 R2;no Rphi≤0;factor scan no better;
  nonproduct n15 all2401/n18 twists80 no beat;order invariance;semi-audit only
  no full independent recompute all products.
- Open: three new additive records; Rphi positive/no Rphi≤0; still above n12
  .559088/n9 .429683; best lever n12 factor; non-product couplings beyond tested
  n15 all2401/n18 twists80 not exhaustive; no all-n proof/universal bound;
  float64 only;no exact/interval cert;no finite-only Θ claim;corridor unchanged.
