# Pod S — PHASE 63 RESULTS (task-249, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase63/pod_s_spectral/`. **Status:** Phase-63 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** independently construct tensor products n12new⊕line/n6/n9, verify and
compare with previous n15/n18/n21 records; seek further additive improvements.

# HEADLINE: THREE NEW ADDITIVE R_phi RECORDS from n12new D153 .5590882802896164:
# n15 .7115789432432673 (D459), n18 .8559356846309822 (D1683), n21
# .9887710714387765 (D6273); all improve previous records and independently
# verified (w4, w5). Still above n12 .559088/n9 .429682791149; no Rphi≤0.

| product | n | D | rank | hitting nonzero/bad | **Rphi** | old Rphi | improvement | R2 | RJ | Rfull |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **n12new⊕L3(1,2,3)** |15|459|5|16806/0|**.7115789432432673**|.7217439711627707|**.010165027919**|.41531757806761815|.33304577854127304|−.0631534692015503|
| **n12new⊕n6 Rphi-min** |18|1683|6|117648/0|**.8559356846309822**|.8593655822778619|**.003429897647**|.5060211569285333|.39768558690263056|−.09623356921165627|
| **n12new⊕n9bestRphi** |21|6273|7|823542/0|**.9887710714387765**|.9989360993582488|**.010165027919**|.5955178546304545|.4544241405896292|−.19154912281076086|

**n12new factor (identity order):** K rows [[1,0,0,0,2,2,0,0,0,3,0,0],
[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],
[0,0,0,1,0,4,6,5,6,0,2,0]],D153,Rphi.5590882802896164,R2.3340663669789663,
RJ.25179456745262874,Rfull−.1444046802902026,Ea4.029036883450887,target
2.372549157898806,Cfull.10772813676838937. **Factors:** L3=(1,2,3) rank1,D3,
Rphi.1524906629536505,R2.081251211089; n6 Rphi-min K [[0,0,0,1,2,3],
[3,1,2,0,0,1]] rank2,D11,Rphi.2968474043413578,R2.17195478994956304,RJ
.14589101945006377,Rfull.04817111107854677; n9bestRphi K [[6,4,4,4,2,1,3,6,0],
[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]] rank3,D41,Rphi.429682791149131,R2
.2614514876514813,RJ.2026295731376715,Rfull−.047144442520557606. Full product
K matrices in w4 outputs/01_products.json / w1 outputs/01_products.json.
- **n15** Ea4.793284846562089,target2.8225862049045243,Cfull.06332768170534316;
  **n18** Ea5.799428441056767,target3.415066543729083,Cfull.03619504765869751;
  **n21** Ea6.930324741704595,target4.081009086174807,Cfull.0204563902557056.
  Additivity checked to machine precision (e.g. n15 diff4.4e−16). w4/w1/w2
  values differ by ~1e−11 rounding, all above n12 .559088/n9 .429682791149;
  **no Rphi≤0**.

---

## 1. w4 independent construction/verification (complete; docs present)
Block-diagonal products appended factor rows (zeros elsewhere). Verified rank,
hitting all nonzero product coefficients via factor theorem/check:
n15 rank5,hitting16806 bad0; n18 rank6,hitting117648 bad0; n21 rank7,hitting
823542 bad0. D via factor product:153×3=459,153×11=1683,153×41=6273. Metrics
table above; additivity diff≤1e−15. **Factor scan:** all8 hitting L3 lines give
identical line Rphi.1524906629536505; n6 factor min remains K6min .296847404341;
n9 factor min n9bestRphi .429682791149; no better additive variant found. Other
factors: K6star .328194578→n18 .887282858749531; K6bestR2 .32742205→.88651033047;
two_lines H3² .304981326→n18 .8640696062; n9bestR2 n9C0 .516431575→n21
1.075519855. No Rphi≤0/counterexample. w4 docs/output present.

## 2. w1 products/compare (outputs present; docs fallback if pending)
Independent n12new/L3/n6/n9 factor records and products match:
n15 .7115789432432669,n18 .8559356846309742,n21 .9887710714387474; combination
summaries verify additive: n15=n12+2L3 .8640696061969174; n18=n9bestRphi²
.859365582298262 (old better? new lower); n21=n12+n6min+L3 1.0084263475846247;
n21=n12+3L3 1.016560269150568; n21=n9bestRphi²+L3 1.0118562452519124.
Order_tests_n15 block preserving; alternative factors n6min .296847404341,
Kstar .328194578473,n9bestRphi .429682791149,n9C0 .516431574789,n9C4bestgap
.483797849567,n6Kstar .328194578473. w1 README/submission/summary/outputs present.

## 3. w2 variants/orders/local twists (outputs present; docs fallback if pending)
Products reproduce: n15 .7115789432392696,R2.41531757806762526,RJ
.333045778541301,Rfull−.0631534692015503,Ea4.793284846562089,target
2.8225862049045243,Cfull.06332768170534316; n18 .8559356846330468,R2
.5060211569285333,RJ.39768558690271094,Rfull−.09623356921165671,Ea
5.799428441056768,target3.4150665437290835,Cfull.03619504765869751; n21
.9887710714255613,R2.595517854630744,RJ.4544241405903646,Rfull
−.19154912281076086,Ea6.930324741704594,target4.081009086174807,Cfull
.0204563902557056. (Differences ~1e−11 rounding vs w4.)
- **n15 all2401 shears s∈F7^4 appended L3 to new K12 (12.1s): best Rphi
  .7115789432392696 at s=0 split; no shear improves.** Top next s[0,5,0,2]/
  [0,2,0,5] .7650207460167,D451; s[2,2,0,2] .7709373021. BestR2 .35210001510824895
  at s[0,3,2,3],Rphi.8001088616806262,D569 (Rphi higher). No below additive.
- n18 twists80 evals (φ_i∈F7² perturbations) no Rphi improve; bestRphi base s0
  .8559356846330468; bestR2 base .506021156928564.
- Factor alternatives K6star .887282858749531,R2.36481347495395156;K6bestR2
  .8865103304720265,R2.356021799204421;two_lines .8640696061920079,R2
  .49656878915629665 (D1377); n9bestR2 .075519? n21 1.07551985507813,R2
  .34035712574635024;line_alt_132 same .7115789432392696.
- **Order_tests: interleaving/any block order maxdiff Rphi 1.33e−15 (n15),
  0.0 (n18),5.33e−15 (n21); additive/order-invariant for products. Single swaps:
  n15 105 swaps bestRphi base unchanged, bestR2 .2156746615458096 at perm
  [0,1,9,3,4,5,6,7,8,2,10,11,12,13,14],Rphi.7773699244586605 higher; n18 153
  swaps bestRphi base,bestR2 .30637824040674744 at perm[0,1,9,3,4,5,6,7,8,2,10,
  11,12..17],Rphi.9217266658524377 higher; n21 sampled80 swaps base best.**
w2 README/submission/02_witnesses_verified/03_summary/outputs present.

## 4. w3 product theory (complete; docs present)
For tensor p=pA⊗pB conditionals factor independent of other block prefix:
**Rphi,R2,RJ,Rfull,target,E[a],gap additive; Cfull multiplicative; b* margin
additive; Rphi/R2/RJ/Rfull invariant under arbitrary coordinate order/
interleaving for products (multiset of conditional laws union). No tensor product
can lower additive sum; only non-product shears/twists can beat additive sums.**
New n12 D153v2: Rphi.5590882802896164,R2.3340663669789663,D153. Products:
new⊕H3 n15 .7115789432432665,D459,R2.415317578068,gap.296261365176,Rfull
−.063153469202,per-symbol.047438596216; new⊕n6min n18 .8559356846356164,D1683,
R2.506021156929,gap.349914527707,per-symbol.047551982480; new⊕n9bestRphi n21
.9887710714387454,D6273,R2.595517854627,gap.393253216812,Rfull−.191549122811,
per-symbol.047084336735. **Per-symbol comparison n9 .047742532350,n12new
.046590690024 best,n15 .047438596216,n18 .047551982480,n21 .047084336735 best
extended; all three new products beat n9 per-symbol.** Factor per-symbol ordering
n12 .0465907 < n9 .0477425 < n6 .0494746 < H3 .0508302; n21 uses best available
extra n9 so best extended per-symbol. **Improvements:** n15 new .711578943243 vs
old D141⊗H3 .721743971163 −.010165027919 (1.408%); n18 new .855935684636 vs old
n9phi² .859365582278 −.003429897642 (0.399%); n21 new .988771071439 vs old
D141⊗n9bestRphi .998936099358 −.010165027920 (1.017%); vs old n9phi²⊕H3
1.011856245232 −.023085173793 (2.281%). **Equality/gaps/b*:** Rphi≥R2 rigorous;
gaps new n12 .225021913,H3 .071239452,n6 .124892614,n9 .168231304; products
gaps additive .296261365/.349914528/.393253217; strict. b* additive margins new
n12 .458254768,H3 .152485126,n9 .41684088; n15 new+H3 .610739894; n21 new+n9
.875095648; all positive; no universal/all-n proof. **Rphi≤0 no candidate; all
positive; would require factor/coupled crystal≤0.** Guidance: best lever improve
n12new factor (k× gain across k copies); better additive factors n6/H3 weak
per-symbol; non-product shears/twists only route below sum; n24 new²
Rphi1.118176561,D153²,per-symbol.046590690. n12 below n9 .429682791149 needs
−.12940548914 (23.15%) from .559088, per-symbol<.035806899 vs .046590690; no
theorem forbids; no evidence. w3 docs present.

## 5. Audit/status/open
w5 semi-audit **pass:true,audit_complete:true** updated: n15/n18/n21 new additive
records independently verified by w4/w1/w2; predicted .711578943244/.855935684636/
.988771071439 match; all above n12 .559088/n9 .429682791149; no Rphi≤0; factor
scan no better additive variant; non-product n15 all2401 shears/n18 twists80 no
beat; order invariance; semi-audit only no full independent recompute of all
products (see w5 outputs for final). w1/w2/w3/w4 docs present. **Open:** three new additive records; Rphi still
positive; no Rphi≤0; still above n12 .559088/n9 .429683; best lever n12 factor;
non-product couplings beyond n15 all2401/n18 twists80 not exhaustively explored;
no all-n proof/universal bound; float64 only; no exact/interval cert; no finite-
only Θ claim; corridor unchanged.

## 6. Files
`PHASE63_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_products/`,
`w2_product_variants/`, `w3_product_theory/`, `w4_independent_products/`,
`w5_phase63_audit/`.
