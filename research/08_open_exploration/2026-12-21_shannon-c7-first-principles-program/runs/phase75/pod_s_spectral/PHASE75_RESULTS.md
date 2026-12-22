# Pod S — PHASE 75 RESULTS (timeline solve-phase75, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + `c7-s-w1..w5`). **Write scope only**
`runs/phase75/pod_s_spectral/`. **Status:** Phase-75 complete. **No corridor
movement:** 3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954; no finite-only Θ.

**Task:** independently construct/verify n21new(D7633)⊕line n24 ~1.113170394695;
check other additive variants. **All Phase75 D counts full-kernel MITM/direct
enumeration; no D-slicing (Phase72 lesson).**

# HEADLINE: NEW n24 RECORD = n21new(D7633 .9606797317418057)⊕L3, Rphi
# `.1.11317039469546` (w1 direct `.1.113170394695472`; w5 independent
# `.1.1131703946954623`; w4 `.4827`; w3 `.4552`), D22899, rank8, hitting all
# 5764800 nonzero bad0 (w1/w4 direct full), Z10.509473441956604; R2
# `.7010905112052273` (w5 `.7010905112052095`),RJ `.5174854656284005` (w5
# `.6284653`),Rfull−.412892279045729,Ea8.303733947128453,target
# 4.8897584096577775,Cfull.011368986302899894. Beats previous n24 record
# `1.1169961080013877` by `.003825713306`; beats B+C `1.117167747200` by
# `.003997352505`, A² `1.118176560579` by `.005006165884`. Still above n9
# `.429682791149`/n12; Rphi positive/no Rphi≤0. ONLY n24 improves among tested
# additive variants; n27/n30 stay current old-based records.

## 1. NEW n24 witness and verification
**K24 identity order = first7 K21new(D7633) rows padded3 zeros + line row [0^21|1,2,3].** K21new K rows:
```
[[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],
 [0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],
 [0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],
 [0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]]
```
K21new rank7,pivots[0,1,2,3,4,5,13],hitting823542bad0,D7633,Z7.832192218161072; Rphi .9606797317418057 (w5 .7418199),R2 .6198393001165323 (w5 .5217),RJ .43623425454101294,Rfull−.4941434901343822,Ea7.539485984017253,target4.43972136265206,Cfull.01934003706397179. K24 full rows in w1 `outputs/01_n24_from_n21new.json`, w4 `outputs/01_n24_verify_D7633.json`. **rank8; w1 direct factor-exact full hitting5764800 good_all,bad_nonzero0,bad_all_incl_zero1; w4 independently direct full hitting bad0. D=22899=7633×3; w1 MITM12+12=22899,MITM13+11=22899,cartesian22899,expected22899 all match; Z10.509473441956603/.604/.604/expected.601; w4 Z10.509473441956604; w5 Z10.509473441956604 (lead guess ~9.873 was wrong; actual product Z21×Zline).** Rphi w1 direct `1.113170394695472`; independent split13+11 `1.1131703946954712`; cartesian `.695481`; w5 independent `1.1131703946954623`; w4 `.6954827`; w3 `.6954552`; w2 compact `.6941842` (float/phi rounding ~1e−12). **R2 .7010905112052273 (w5 .2052095;w4 .2052228;w3 .2051855;w2 .2046713),RJ .5174854656284005 (w5 .6284653;w4 .6283356;w3 .6296652;w2 .62954),Rfull−.412892279045729,Ea8.303733947128453,target4.8897584096577775,Cfull.011368986302899894.** Additivity diff Rphi≤7.1e−15(w1),R2≤5.08e−14,RJ≤4.15e−13; w2 diff Rphi−2.79e−13,R2−8.88e−13,w3 diff −4.4e−16. Previous n24 1.1169961080013877→improvement `.0038257133059156`. w1 validation23.14s; w4 wall22.63s; w5 pass true; w2/w3 docs present.

## 2. All8 hitting lines / order
All8 projective F7^3 hitting lines D3 equal: Rphi `.1524906629536505` (w2 .9527299 rounding),R2 .08125121108865302,RJ .08125121108865235,Rfull .08125121108865258,Z1.3418303776543588. Partner line choice no effect; w4 all8 identical Rphi1.1131703946954827. w4 15 random permutations within first21 factor no improvement; identity block order best; product interleavings preserving factor order invariant. w3 MI(21|3)=0 product,rankA7,rankB1,sign orbit?; EC n24=M EC21+[.587847183,1,1],Elog/Ephi/h concatenate. Docs present.

## 3. Other additive variants — only n24 improves
**w2 additive lattice / variants (w3 independent additive values in parentheses where differ ~1e−12):**
- **n24 N⊕L3 D22899,Rphi `1.1131703946941842` (w3 .6954552; w1 direct .695472) NEW record; current old n24 superseded.**
- **n27=N⊕K6min D83963,Rphi `1.2575271360882292` (w3 .0831635),R2 .7917940900664697,RJ .5821252739911515,Rfull−.4459723790558363,Ea9.309877541623132,target5.482238748482337,Cfull.35532512642382247 — worse than current n27 `1.2465732363406032` (n15final+n12new) by .010953899742.** Current stays.
- **n30=N⊕n9C1 D312953,Rphi `1.3903625228806569` (w3 .8909366),R2 .8812907877683867,RJ .6388638276787562,Rfull−.5412879326549407,Ea10.44077384227096,target6.148181290928061,Cfull.20922905649151388 — worse than current n30 `1.3749699121019736` (n15final²) by .015392610789.** Current stays.
- n33=N⊕n12new D1,167,849,Rphi `1.5197680120313501` > additive min n33 n18new+n15final `1.5076336597110167`; n36=N⊕n15final D4,297,379,Rphi `1.6481646877927205` > lattice min n36 n18new² `1.6402974073200598`; n39 additive min N+n18new `1.7808284354017636`; n42=N² D58,262,689,Rphi `1.9213594634834674`,R2 1.2396786002338125,RJ .8724685090821751,Rfull−.9882869802687662,Ea15.078971968034507,target8.879442725304122,Cfull.03868007412794359.
- **Additive lattice n15..42 minima:** n15 n15final .6874849560509868; n18 n18new .8201487036600299; n21 N .9606797317417337; **n24 N+L3 1.1131703946941842 NEW record**; n27 n15final+n12new 1.2465732363406032 current; n30 n15final² 1.3749699121019736 current; n33 n18new+n15final1.5076336597110167; n36 n18new²1.6402974073200598; n39 N+n18new1.7808284354017636; n42 N²1.9213594634834674. **No further additive improvement beyond n24.** w2 script2.5s,N full MITM2.1s,n24 direct compact eval; docs present.

## 4. Structure/bounds (w3)
New n24 D22899,Z10.509473441956604,Rphi1.1131703946954552,R2 .7010905112051855,RJ.5174854656296652,Rfull−.412892279045729,Ea8.303733947128453,target4.889758409657778,Cfull.011368986302899892 = M Cfull .01934003706397179×L .5878471827791364; gap `.412079883490270`; per-symbol `.046382099778977`; **b* margin additive n24 `1.055315879176`>0** (M .902830752884 + L .152485126292). M n21new D7633: Rphi.9606797317418057,R2.6198393001165323,gap.340840431625273,b* margin.902830752884,Iq20.744778276529 ratio21.593854425259; n24 Iq≈23.892526892268 ratio≈21.46. EC n24=M EC21+[.587847183,1,1]; Elog/Ephi/h concat; negative h levels8,10–21,23,24; positives1–7,9,22. Rphi≥R2 strict; no Rphi≤0 candidate; n24 below n9 needs `.683487603546`(~61.4%) cut; per-symbol factor ranking N .045563816870 < M .045746653892 < B .045832330403 < A .046590690024 < C .047742532350 < F .049474567390 < L .050830220985. No theorem/no evidence;no all-n proof;docs present.

## 5. Audit/status/open
w5 final **pass:true,audit_complete:true**: n21new baseline full-kernel verified rank7,hitting823542bad0,D7633,Z7.832192218161072,Rphi .9606797317418199,R2 .6198393001165217,Rfull−.4941434901343831; **new n24 independently verified rank8,hitting all5764800 bad0 direct-sum proof (w1/w4 direct full),D22899,Z10.509473441956604,Rphi `1.1131703946954623`,R2 `.7010905112052095`,RJ `.5174854656284653`,Rfull−.412892279045729,Ea8.303733947128453,target4.8897584096577775,Cfull.011368986302899894; beats current n24 1.1169961080013877 by .003825713306; Rphi positive,R2 positive,no Rphi≤0.** w1/w4/w2/w3 all confirm new n24 within ~1e−12 rounding; other variants worse than current minima; Z corrected actual10.50947. Semi-audit caveat: no full independent huge enumeration beyond n21/n24; n27/n30 etc additive only, not direct full enumeration; no all-n proof.

**Open:** NEW n24 record `.1.11317039469546` (w5 `.4623`),D22899,rank8,hitting5764800bad0; beats previous n24 `1.1169961080013877` by `.003825713306`; still above n9 `.429682791149`/n12; Rphi/R2 positive,no Rphi≤0; only n24 improves additive lattice; n27 current `1.2465732363406032` stays (N+K6min worse),n30 current `1.3749699121019736` stays (N+n9C1 worse); n33/n36/n39/n42 additive minima as above; all8 lines equal; w4 order15 no improve; global min not proven;no all-n proof;Rphi positivity proof absent;float64 only;no exact/interval cert;no finite-only Θ;corridor unchanged.

## 6. Files
`PHASE75_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n24_build/`,
`w2_additive_lattice/`, `w3_structure_guidance/`, `w4_independent_n24/`,
`w5_phase75_audit/`.
