# Pod S — PHASE 70 RESULTS (timeline solve-phase70, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase70/pod_s_spectral/`. **Status:** Phase-70 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** independently construct/verify n18new(D2069)⊕line n21 and
n18new(D2069)⊕K6min n24; check other additive variants.

# HEADLINE: TWO NEW ADDITIVE Rphi RECORDS from CURRENT n18new D2069
# `.8201487036600299` (Phase69 PodE w2, w5 verified):
# **n21 = n18new(D2069)⊕L3: Rphi `.9726393666136804`, D6207, rank7, hitting all
# 823542 nonzero bad0; beats prior n21 `.9843323603923446` by `.011692993778664`.**
# **n24 = n18new(D2069)⊕K6min: Rphi `1.1169961080013877`, D22759, rank8, hitting
# all5764800 nonzero bad0; beats prior n24 `1.1171677472001178` by
# `.0001716391987301`.**
# Both independently constructed/verified w1,w2,w4,w3,w5; still above n12/n9;
# Rphi positive/no Rphi≤0. Other additive variants from n18new worse than
# current n27/n30.

**n18new D2069 current n18 record K18 RREF identity rows, pivots[0,1,2,3,5,9]:**
```
[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],
 [0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],
 [0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],
 [0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],
 [0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],
 [0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
```
**rank6; hitting all117648 nonzero bad0; D2069**,Z5.836946568352741; rankA9=5,
rankB6? last9=6,MI=(5+6−6)ln7=5ln7;zero columns0;column counts[1,1,1,1,1,1,2,1,
1,1,1,3,2,2,2,3,1,2]; hist{0:1,3:2,4:4,5:12,6:16,7:38,8:68,9:100,10:152,11:184,
12:274,13:412,14:414,15:262,16:104,17:24,18:2}. **Rphi .8201487036600299 (w5
.8201487036600312;w1 .8201487036600317;w4 .8201487036600312;w2
.8201487036631887 diff3.2e−12 rounding),R2 .5210083565049737,RJ
.3715502260715797,Rfull−.3661345472349429,Ea6.359843424194515,target
3.7450739710074648,Cfull.03408358381113028,gap.2991403471550562,per-symbol
.045563816870 (best factor).** Iq17.841640005434,ratio21.75415254 (highest
known uniform-crystal ratio; no universal proof). Beats old n18
.8399756190046381 by .019826915345; still above n9 .429682791149; positive/no≤0.
PodE w5 exact Decimal70 Rphi .8201487036600281658577678895733808781464077347795
47047446448609530270.

**Factors:** L3=(1,2,3) rank1,D3,Z1.3418303776543588,Rphi.1524906629536505,R2
.08125121108865302,RJ.08125121108865235,Rfull.08125121108865258,Ea
.7642479631112007,target.4500370470057176,Cfull.5878471827791364. K6min
[[0,0,0,1,2,3],[3,1,2,0,0,1]] rank2,D11,Z1.8005087623960394,Rphi
.2968474043413578,R2.17195478994956304,RJ.14589101945006377,Rfull
.04817111107854677,Ea1.7703915576058786,target1.0425173858302763,Cfull
.33598508935985066.

## 1. NEW n21 = n18new(D2069)⊕L3 — record `.9726393666136804`, D6207
Full K21 rows = first6 K18 rows padded3 zeros + line row `[0^18|1,2,3]`, in w4
outputs/01_n21_n24_D2069.json,w1 outputs/01_n21_n24_from_n18new.json,w2 outputs.
**rank7; hitting all823542 nonzero bad0; D=2069×3=6207; Z7.8321922181610715.**
**Rphi .9726393666136804 (w4 direct .9726393666137092;w1 .9726393666137012;
w2 .9726393666160051 rounding;w5/w1 verified),R2 .6022595675936267 (w1
.5936255;w2 .5939515;w4 .5936193),RJ .4528014371602320 (w1 .15970844;w4
.1596836;w2 .1602831 rounding),Rfull−.2848833361462903,Ea7.124091387305716,
target4.195111018013183,Cfull.020035938722389516.** EC concat K18 EC+line EC
[.533201219,.559679249,.539899453,.595615519,.859372229,.545881289
,.768954375,.976769482,1,1,1,1,1,1,1,1,1,1,.587847183,1,1]. Additivity diff
≤2.71e−13 (w1),w2 diff8.66e−14,w4≤~1e−13. **Beats prior n21
.9843323603923446 by .011692993778664; NEW record.** Still above n9
.429682791149; Rphi positive/no≤0.

## 2. NEW n24 = n18new(D2069)⊕K6min — record `1.1169961080013877`, D22759
Full K24 rows = first6 K18 rows padded6 zeros + K6min 2 rows padded18 zeros, in
w4/w1/w2 outputs. **rank8; hitting all5764800 nonzero bad0 (w1/w4 direct;w2
direct-sum theorem); D=2069×11=22759; Z10.509473441956603.** **Rphi
1.1169961080013877 (w4 direct1.1169961080013744;w1 1.1169961080013922;w2
additive1.1169961080096842 rounding;w5 1.1169961080013922),R2
.6929631464545368 (w1 .5283;w2 .5953;w4 .5203),RJ .5174412455216435 (w1
.522277;w4 .5223338 rounding),Rfull−.31796343615639613,Ea8.130234981800394,
target4.787591356837741,Cfull.011451575952486567.** EC concat K18 EC+K6min EC.
Additivity diff≤8.87e−13 (w1),w2 diff; w4 direct stats. **Beats prior n24
1.1171677472001178 by .0001716391987301; NEW record.** Still above n12/n9;
Rphi positive/no≤0.

## 3. Other additive variants/final lattice
From n18new D2069: n27=n18new⊕n9C1 D84829,Rphi1.2498314948091608 > current n27
1.246573236341 (worse by .003258258468); n30=n18new⊕n12new D316557,Rphi
1.379236983950 > current n30 1.374969912102 (worse by .004267071848); n30=
n18new⊕2K6min D250349,Rphi1.413843512343 worse; n24=n18new⊕2L3 D18621,Rphi
1.125130029567>new n24; n36=n18new² Rphi1.640297407320; n21=n18new⊕2L3? length
24; all8 hitting lines L equal D3,rank1,Z1.3418303776543588,Rphi
.1524906629536505,R2.08125121108865302,RJ/Rfull same. **Final lattice n18..30:**
n18 N .8201487036600299,D2069; n21 N+L .9726393666136804,D6207 NEW; n24 N+F
1.1169961080013877,D22759 NEW; n27 current B+A=n15final⊕n12new1.246573236341,
D86139 stays (N+C1.249831495 worse); n30 current B²=n15final²1.374969912102,
D316969 stays (N+A1.379236984 worse). No further additive improvement.

## 4. w3 final landscape/theory (complete; docs present)
n18new D2069 rank6,pivots[0,1,2,3,5,9],rankA9=5,last9=6,MI5ln7,zero cols0,
column counts above; hitting117648 bad0; D2069,Z5.836946568352741,hist above; Rphi
.8201487036600299,R2 .5210083565049737,RJ.3715502260715797,Rfull
−.3661345472349429,Ea6.359843424194515,target3.7450739710074648,Cfull
.03408358381113028,gap .2991403471550562. vs old n18 D1689 B⊗L: Rphi
−.019826915345,R2 +.014721697353,target+.216085544428,Ephi sum+.196258629083 ⇒
target gain>Ephi gain ⇒ Rphi lower; Elog sum+.230807241781>target gain ⇒ R2
higher; gap shrinks .034548613; D2069>1689;Z same. **Per-symbol factors:** N
n18new .045563816870 best < B n15final .045832330403 < A n12new .046590690024 <
C n9C1 .047742532350 < F n6min .049474567390 < L H3 .050830220985. New n21
N+L per .046316160315 < B+F .046872970 < A+C .047084337; new n24 N+F per
.046541504500 < B+C .046548656 < A² .046590690; n24 improvement tiny
.0001716. n27/n30 stay B-based: B+A per .046169379 <.046290055 N+C; B² per
.04583233 <.045974566 N+A. Other variants n21 B+F .984332360392,D6193;A+C
.988771071439; B+2L .992466281958; n24 B+C1.117167747200;A²1.118176560579;N+2L
1.125130029567;B+F+L1.136823023346; n27 N+C1.249831494809,D84829;N+F+L
1.269486770955; n30 N+A1.379236983950,D316557;B+A+L1.399063899294;N+2F
1.413843512343;A²+F1.415023964921. Bounds Rphi≥R2 strict; N gap.299140347155;
product gaps n21 N+L .370379799020,n24 N+F .424032961547. b* known factors B
.542727519318,A .458254768046,C .4168408796,L .152485126292 positive; **N b*
margin not recomputed from PodE outputs (requires per-level E[C²])—not claimed**;
products B+A/B² positive. Iq N17.841640005434,ratio21.75415254 highest known;no
universal. Rphi≤0 no candidate; all positive;n18 N .820149>n9 .429683; n15 B
.687485,n12 A .559088; no n12 below n9. Guidance: focus deep anneal from N D2069
best per-symbol; nonproduct/lattice crossovers; partner quality; no theorem
forbids lower; finite evidence only;no all-n. docs present.

## 5. Audit/status/open
w5 semi-audit final **pass:true,audit_complete:true**: baseline n18new D2069
independently MITM verified rank6,pivots[0,1,2,3,5,9],hitting117648 bad0,D2069,
Z5.83694656835274,Rphi .8201487036600312(target .8201487036600299),R2
.5210083565049715,RJ.3715502260713084,Rfull−.3661345472349442,Ea
6.3598434241945165,target3.745073971007466,Cfull.03408358381113028. w1/w2/w4
products verified: n21 .9726393666136804,D6207,rank7,hitting823542 bad0,R2
.6022595675936267,RJ.4528014371602320,Rfull−.2848833361462903 — NEW record beats
.9843323603923446 by .011692993778664; n24 1.1169961080013877,D22759,rank8,
hitting5764800 bad0,R2.6929631464545368,RJ.5174412455216435,Rfull
−.31796343615639613 — NEW record beats1.1171677472001178 by .0001716391987301.
w2 n24 direct int64 overflow but additive/direct-sum theorem;w1/w4 direct full
counts. Other variants worse n27/n30;w3 landscape verified; semi-audit only no
huge full independent recompute beyond w1/w4; no Rphi≤0. **Open:** new n21
.9726393666136804,D6207 and new n24 1.1169961080013877,D22759 verified corrected
w1/w2/w4/w5; n18 current .8201487036600299,D2069; all above n12/n9; global min
not proven; w2 n24 direct omitted int64 overflow but additive/direct-sum theorem,
w1/w4 direct; n18new EC/b* not recomputed by w3; no global proof; Rphi
positivity/all-n proof absent; float64 only; no exact/interval cert; no finite-
only Θ; corridor unchanged.

## 6. Files
`PHASE70_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_products/`,
`w2_independent_products/`, `w3_landscape_theory/`, `w4_product_audit/`,
`w5_phase70_audit/`.
