# Pod S — PHASE 68 RESULTS (timeline solve-phase68, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase68/pod_s_spectral/`. **Status:** Phase-68 complete, CORRECTED
using final verified Phase67 n15 D563 `.6874849560509868` (not stale intermediate
D451 `.7000072712166161`). **No corridor movement:** `3.2588407547461085 ≤ Θ(C7)
≤ 3.3176672073940954`; no finite-only Θ.

**Task:** independently construct/verify n15new⊕K6min n21 and n15new⊕n9C1 n24;
check other additive variants.

# HEADLINE: TWO NEW ADDITIVE Rphi RECORDS from FINAL n15 D563 `.6874849560509868`:
# **n21 = n15final⊕K6min: Rphi `.9843323603923446`, D6193, rank7, hitting all
# 823542 bad0; beats prior n21 `.9887710714387765` by `.0044387110464`.**
# **n24 = n15final⊕n9C1: Rphi `1.1171677472001178`, D23083, rank8, hitting all
# 5764800 bad0; beats prior n24 `1.1181765605792329` by `.0010088133791`.**
# Both independently constructed/verified w1,w2,w4,w5 (corrected); still above
# n12/n9; Rphi positive/no Rphi≤0. All stale D451/D4961/D18491 results RETRACTED.

**FINAL n15 factor (canonical ordered RREF K15 rows, pivots[0,1,2,5,9], identity
order; from PodV pode_n15_candidate_687484956051_ordered.json):**
```
[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],
 [0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],
 [0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],
 [0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],
 [0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]]
```
**rank5; hitting all16806 nonzero bad0; D563**,Z4.349988393135243. **Rphi
.6874849560509868 (w4 .6874849560509886;w5 .6874849560509886;w2
.687484956042697 rounding;w1 .6874849560509886),R2 .425035448063415 (w4
.42503544806341464;w5 .42503544806341376),RJ .30796384157477 (w4 .3079638415747765),
Rfull−.27497497505775 (w4 −.2749749750577499),Ea5.228641366336081,target
3.078951379573974,Cfull.0605687373390242.** EC identity
[.5332012186611785,.5596792489068706,.5398994533271629,.5956155192032652,
.8593722286910588,.5458812892008774,.7689543745458984,.9767694820072778,
1,1,1,1,1,1,1]. rankA9=4,rankB6=5,MI4ln7,b* margin .542727519317685,Iq
14.909976934126897,ratio21.6877137497989. Stale D451 record superseded.

**Factors:** K6min K [[0,0,0,1,2,3],[3,1,2,0,0,1]],D11,rank2,hitting48 bad0,
Z1.8005087623960394,Rphi.2968474043413578,R2.17195478994956304,RJ
.14589101945006377,Rfull.04817111107854677,Ea1.7703915576058786,target
1.0425173858302763,Cfull.33598508935985066. n9C1 K [[6,4,4,4,2,1,3,6,0],
[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],D41,rank3,hitting2400 bad0,Z
2.4159773526158603,Rphi.429682791149131,R2.2614514876514813,RJ
.2026295731376715,Rfull−.047144442520557606,Ea2.9012878582537067,target
1.7084599282760002,Cfull.18988901942754208.

## 1. CORRECTED n21 = n15final(D563) ⊕ K6min — NEW n21 RECORD
Full K21 rows = first5 final K15 rows padded6 zeros + K6min rows (2 rows padded15
zeros); full K in w4 outputs/02_final_D563_verify.json and w1
outputs/02_final_n15D563_products.json. **rank7; hitting all823542 nonzero bad0
(w1/w2 full enumeration;w4 direct); D=563×11=6193; Z=7.832192218161072.** **Rphi
.9843323603923446 (lead additive sum; w4 direct .9843323603923722; w1 direct
.9843323603923553; w2 direct .9843323603892946; w5 predicted/verified
.9843323603974852; rounding ~1e−14–e−11), R2 .5969902380129781 (w1 .0129799,
w2 .0132792), RJ .4538548610244 (w1 .02438133;w2 .0249018), Rfull
−.22680386397920405, Ea6.99903292394196, target4.12146876540425, Cfull
.020350192627265378.** EC concat [K15 EC..., .5567064338430963,.5918465348337768,
.9247949246536828,1,1,1]. Additivity direct diffs ≤4.54e−13 (w1), w2 matches;
w4 diff Rphi2.55e−14. **Beats prior n21 `.9887710714387765` by
`.0044387110464`; new record.** Still above n15final .687485/n12 .559088/n9
.429682791149; Rphi positive/no Rphi≤0.

## 2. CORRECTED n24 = n15final(D563) ⊕ n9C1 — NEW n24 RECORD
Full K24 rows = first5 final K15 rows padded9 zeros + n9C1 3 rows padded15 zeros;
full K in w4/w1 outputs. **rank8; hitting all5764800 nonzero bad0 (w1 direct/w4
direct; w2 derived by direct-sum theorem); D=563×41=23083; Z
10.509473441956604.** **Rphi1.1171677472001178 (lead additive; w4 direct
1.1171677472000816; w1 direct 1.1171677472001136; w2 additive 1.1171677471816202;
w5 .1.1171677472001176; rounding), R2 .6864869357148963 (w1 .9157;w2 .9026;w4
.9246), RJ .5105934147135223 (w1 .7136226;w2 .7124651;w4 .7135223), Rfull
−.32211941757830775, Ea8.129929224589787, target4.787411307849974, Cfull
.01150133814127166.** EC concat [K15 EC..., n9C1 EC...]. Additivity diffs
≤1.18e−12 (w1); w4 Rphi diff3.66e−14. **Beats prior n24 `1.1181765605792329`
by `.0010088133791`; new record.** (Earlier lead prediction `1.129690063365747`
was for stale D451; corrected D563 prediction is `1.1171677472001178`, matching
direct products.) Still above n15final/n12/n9; Rphi positive/no Rphi≤0.

## 3. Corrected additive variants/landscape (final D563)
w1/w2/w3/w4 all corrected. **n18 = n15final⊕L3: D1689,rank6,hitting117648 bad0,
Rphi .8399756190046381–.0046421 (w1 direct .8399756190046421:w2
.8399756189954268:w3 .8399756190046378:w4 .8399756190046391),R2
.506286659152066–.952102,Cfull.0356051616092349; current n18 record
`.8399756190046381` ordered (Phase67 synthesis); beats old n18 .852497195049.**
- n21 n15final⊕2L3 D5067 Rphi `.9924662819582896` > new n21 record; not better.
- n27 n15final⊕n12new D86139 Rphi `1.246573236341` (w1 .236341;w2 .2363323;w3
  .2363406;w4 .236340605) improves prior n27 1.261034453193; additive reference.
- n30 n15final² D316969 Rphi `1.374969912102` (w1 .102;w2 .085394;w3
  .1019772;w4 .1019772) improves prior n30 1.403892345807; additive reference.
- n30 n12new²⊕K6min `1.415023964921` higher; all8 hitting L3 lines equal D3,
  rank1,Z1.3418303776543588,Rphi.1524906629536505. **No further additive
  improvement beyond new n21/n24 and current n15/n18/n27/n30 records; w2 DP
  n15..30 finds n21 new, n24 new, n27/n30 new additive bests.**
- w3 final landscape: B=n15final per-symbol .045832330403 (best), A=n12new
  .046590690, C=n9C1 .047742532, F=n6min .049474567, L=H3 .050830221. Per-symbol
  new n21 .98433236/21=.0468729695?; n24 1.1171677472/24=.0465486561? (both
  improved vs prior n21 .047084,n24 .04659069); Rphi≥R2 strict; b* margin
  final D563 .542727519; Iq ratio21.68771375; no Rphi≤0/all-n; docs updated.

## 4. Audit/status/open
w5 final corrected **pass:true,audit_complete:true**: final n15 D563 independently
verified MITM rank5,hitting16806 bad0,D563,Z4.349988393135243,Rphi
.6874849560509886,R2.42503544806341376,RJ.3079638415747703,Rfull
−.2749749750577499; corrected n21/n24 predictions new records; earlier D451
results retracted. w1/w2/w4 direct products corrected; w3 landscape updated D563.
Semi-audit only; no full independent recompute of all huge coefficients beyond
w1/w2/w4 checks; stale D451 outputs renamed STALE_D451/SUPERSEDED_D451 and are
not current. **Open:** new n21 `.9843323603923446`,D6193 and n24
`1.1171677472001178`,D23083 verified; n18 current `.8399756190046381`; all still
above n9 .429682791149; global minimum not proven; w2/w4 n24/w1 direct all match;
w2 n24 direct int64 overflow but additive/direct-sum theorem; no global proof;
Rphi positivity/all-n absent; float64 only;no exact/interval cert;no finite-only
Θ claim;corridor unchanged.

## 5. Files
`PHASE68_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_products/` (corrected final +
STALE_D451 marked), `w2_independent_products/` (FINAL corrected),
`w3_landscape_theory/` (updated D563), `w4_product_audit/` (final D563 +
SUPERSEDED_D451 marked), `w5_phase68_audit/` (corrected).
