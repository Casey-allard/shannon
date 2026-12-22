# Pod S — PHASE 66 RESULTS (timeline solve-phase66, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase66/pod_s_spectral/`. **Status:** Phase-66 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** independently construct/verify n15new⊕line n18 record ~.854436835858;
verify additivity,rank/hitting/D; check other additive products.

# HEADLINE: NEW n18 ADDITIVE R_phi RECORD .8544368358573374 from n15new⊕L3(1,2,3)
# (w1 .8544368358573391; w4 .8544368358573444; w2 .854436835850136 float diff
# ~7e−12; w3 .8544368358573348; w5 independently verified; predicted additive
# .8573374). Improves Phase63 n18 .8559356846309822 by .00149884877364.

**New n15 factor (late Phase65 w1 state b, w5 verified; supersedes old product
n15 .7115789432432673):** K15 rows identity:
```
[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],
 [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],
 [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],
 [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],
 [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]
```
**rank5; hitting all16806 nonzero bad0; D=539**,Z4.349988393135243. **Rphi
.7019461729036869 (w5 .7019461729036856;w4 .7019461729036856;w2
.7019461728973959;w3 .701946172904; rounding),R2 .4291714627587324,RJ
.3182126942523338,Rfull−.1876798872364409,Ea5.026707944855289,target
2.9600403388104226,Cfull .06251426854509566.** EC identity
[.533201219,.559679249,.595346567,.859303957,.546201483,.968896465,1,.562937539,
1,1,.828772511,1,1,1,1]. Improvements: vs Phase63 product n15 .7115789432432673
−.009632770339580; vs old D141⊗H3 .7217439711627707 −.0197977982590. `R2` rises
+.013853884691 vs product; target rises .137454134 > Ephi rises .127821364 ⇒
Rphi lowers; rank first9=5,last6=4,MI=4ln7; b* margin .571280043658; Iq
15.028887974890,ratio21.410314.

**New n18 record full K18 rows (RREF, identity order):**
```
[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5,0,0,0],
 [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0,0,0,0],
 [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0,0,0,0],
 [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0,0,0,0],
 [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
```
= n15new rows padded3 zeros + line row[0^15|1,2,3]. **rank6; hitting all
117648 nonzero bad0; D=539×3=1617; Z=4.349988393135243×1.3418303776543588=
5.83694656835274. Rphi .8544368358573374; R2 .5104226738473852; RJ
.3994639053409452; Rfull−.1064286761477891; Ea5.79095590796649; target
3.4100773858161406; Cfull .036748836647732874.** EC identity
[.533201219,.559679249,.595346567,.859303957,.546201483,.968896465,1,.562937539,
1,1,.828772511,1,1,1,1,.587847183,1,1]. Additivity checked to ≤4.1e−14 (w1),
diff1.02e−14(w2),~1e−14(w4). **w5 early predicted target3.719847112 was WRONG
typo; corrected target3.41007738581614 matches actual; use correct target.**
Improves Phase63 n18 .8559356846309822/.9791 by .00149884877364; beats old n9²
.8593655822778619 by .0049287464205; beats old n15product⊕H3 .864069606197 by
.009632770340. Still above n15new .701946/n12 .559088/n9 .429682791149; Rphi
positive,no Rphi≤0.

## 1. w1 independent n18 construction (complete; docs/output present)
Direct product D=539×3=1617; rank6,hitting117648 bad0,Z5.83694656835274; direct
product stats vs factor sums differ≤4.1e−14 (Rphi diff1.78e−15,R2−2.2e−16,RJ
−4.1e−14,Rfull−7.2e−16,Ea0,target4.4e−16,Cfull−1e−17). Rphi direct
.8544368358573391; w1 reports improvement Phase63 n18 .8559356846309791 by
.00149884877364. Other additive candidates: n21 n15new⊕n6min D5929 .998793577245
> current n21 .988771071439; n21 n15new⊕2L3 D4851 1.006927498811>current; n24
n15new⊕n9bestRphi D22099 1.131628964053>current n24 1.118176560579; n27
n15new⊕n12new D82467 1.261034453193; n30 n15new² D290521 1.403892345807. No
better additive product; n18new best n18. docs present.

## 2. w2 independent n18 verify/orders/landscape (docs/output present)
Own MITM D15=539 then D18=D15×3=1617; rank6,hitting117648/0bad; Rphi
.854436835850136 (float~7e−12 below additive),R2 .5104226738474202,RJ
.3994639053409968,Rfull−.10642867614778834,Ea5.79095590796649,target
3.41007738581614,Cfull .03674883664773286; EC baseline product; additivity diff
1.02e−14; improves Phase63 n18 .8559356846330468 by .001498848783. Other products:
n21 n15new⊕n6min .9987935772498595,R2 .6011262527086076>n21 record .988771;n21
+2L3 1.0069274988087868,R2 .5916738849362466;n24 pred Rphi1.131628964036319,R2
.6906229504102182,D22099>old1.118176561 (direct n24 omitted int64 overflow at
7^24);n30 pred1.4038923457947918,R2.8583429255174755,D290521 (no direct);n27
pred1.2610344531870123,R2.763237829737704,D82467. **All8 hitting lines equal
Rphi .1524906629527299,R2 .08125121108865302,RJ/Rfull same; n6min/n9best remain
best factors.** 5 factor-preserving interleavings invariant ΔRphi≤8.88e−16; all
153 single swaps+100 random full18 perms no Rphi improve,best Rphi identity. Best
R2 order .33838757806283626 perm[7,0,11,3,17,5,9,4,12,2,16,14,6,10,1,8,13,15],
Rphi .9892749896575475 tradeoff. Total3.0s. docs present.

## 3. w4 independent product audit (docs/output present)
Independent MITM D15=539,lineD3,productD18=1617; full K18 in outputs; rank6,
hitting117648 bad0; Rphi .8544368358573444 (predicted additive .8544368358573360);
R2 .5104226738473847,RJ .3994639053409448,Rfull−.10642867614778861,E
5.79095590796649,target3.4100773858161406,Cfull .03674883664773286. Factor values
independently match lead: n15new D539,Rphi .7019461729036856,R2 .42917146275873286,
Z4.349988393135243,Cfull .06251426854509566;L3 D3,Rphi .1524906629536505,R2
.08125121108865302,Z1.3418303776543588,Cfull .5878471827791364; additivity ~1e−14.
**New n18 best improves Phase63 n12new⊕K6min .8559356846309742 by
.00149884877363; below old n9² .8593655822982615,D141+n6 .8661007125504785.**
Landscape from n15new: n21 .998793577245>n21 best .988771071439;n24 1.131628964053>
ref1.118176561;n21 2L3 1.006927498811;n27 1.261034453193;n30 1.403892345807; no
further additive improvement; all8 L3 lines equal;n6min/n9best/n12new smallest
factors. docs present.

## 4. w3 n15new structure/theory (docs present)
D539,Z4.349988393135242,hist{0:1,3:4,4:2,5:8,6:18,7:16,8:42,9:82,10:78,11:88,
12:110,13:68,14:20,15:2}; rank5,first9=5,last6=4,MI=4ln7,zero columns0,column
nonzero counts[1,1,1,1,1,1,3,3,1,3,1,4,1,3,1]; hitting16806 bad0. EC identity
[.533201219,.559679249,.595346567,.859303957,.546201483,.968896465,1,.562937539,
1,1,.828772511,1,1,1,1]; levels1–6,8,11 nondegenerate;7,9,10,12–15 deterministic;
near-det levels6 .968896,11 .828773,4 .859304. Elog sum3.389211801569;Ephi sum
3.661986511714;gap.272774710145;h=[.481944520,.467678798,.369844966,−.024758035,
.475165185,−.105860844,−.150012349,.469659046,−.199766608,−.150012349,
−.014477126,−.204848834,−.217954102,−.235280787,−.259375308] sumRphi; positive
1–3,5,8 offset negatives. **Mechanism vs old product:** target+.137454134>Ephi
+.127821364⇒Rphi−.009632770; Elog+.151308019>target⇒R2+.013853885; gap−.023486655;
vs D141⊗H3 Rphi−.019797798259,R2+.006331016. n18 new .8544368358573348,D1617,
R2.510422673847386,per-symbol .047468713103185; vs old n12new+n6min improves
.0014988487783; old n9² improves .0049287464205; old n15product+H3 improves
.009632770340; per-symbol < old .047551982/.047742532 but >n12new .046590690. b*
margin new n15 .571280043658+n18 .723765169950>0; Iq new n15 15.028887974890,
ratio21.410314; n18 Iq additive. n15 below n9 needs .272263379765(38.79%) cut;
no theorem forbids/no evidence. **Landscape:** n21/n24/n27/n30 alternatives worse
than n12new-based current (n21 .988771,n24 1.118176561); best factors n12new
.046590690,new n15 .046796411 second. **Bounds:** Rphi≥R2 strict gap.272774710;
no universal/all-n;Rphi≤0 no candidate/all positive;no all-n positivity. 60 random
full15 perms all Rphi worse identity .701946;best random .794959477,R2.490187160;
min random R2 .398365467 at Rphi.857184821 tradeoff. docs present.

## 5. Audit/status/open
w5 semi-audit final **pass:true,audit_complete:true**: w1/w2/w4/w3 outputs
present; new n18 record independently verified; semi-audit only no full 3^18
enumeration beyond factor product; other n15new combos worse than current n21/n24
(.998793577>.988771;1.131628964>1.118176561) not global improvements. **w5 early
predicted target3.719847112 corrected; actual3.41007738581614 (n15 2.960040339+
line .450037047); use correct.** w1/w2/w3/w4 docs present. **Open:** new n18
record .8544368358573374,D1617 verified;n15new .7019461729036869,D539 latest
Phase65 w1 record; additive rounding differences ~7e−12;other n15new combos not
records;n24 direct eval omitted int64 overflow(w2 pred only);n27/n30 pred only;
no n18 local edits/shears;full18 order exhaustive not done;no better additive
found;global min not proven;Rphi positivity/all-n proof absent;float64 only;no
exact/interval cert;no finite-only Θ claim;corridor unchanged.

## 6. Files
`PHASE66_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n18_product/`,
`w2_independent_n18/`, `w3_n15new_structure/`, `w4_product_audit/`,
`w5_phase66_audit/`.
