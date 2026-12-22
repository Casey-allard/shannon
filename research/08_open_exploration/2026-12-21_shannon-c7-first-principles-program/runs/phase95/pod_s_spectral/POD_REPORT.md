# Pod S — POD_REPORT Phase 95

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / timeline | `tree-6be26c8968d658d3` / timeline solve-phase95 |
| Phase | 95 — F2 coset-mixing search: full coset spectra n15 (16807), n12 (2401), n18 (117649); mix with n9Kopt and other factors; seek lower n24/n21/n27/n30 etc. |
| Write scope | `runs/phase95/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-95 complete: full exact spectra done; **NO lower n24<1.099388473121, NO lower n21<.856? exact .9468978101681191, NO lower n27<1.2391139908767391443, NO lower n30<Phase94 new1.365633219567450054; POSITIVE validated genuine lower n33 record1.5042213188829896 via F2 mix n12×n21, Δ.001764771574762; n54 candidate2.4511191290511087 improves.** w5 semi-audit final pass:true,audit_complete:true; all w1–w5 real docs present. |

## 1. Full exact coset spectra
**n15 D563 rank5 (w1):** all7^5=16,807 cosets complete (FFT0.11s, direct validation diffs≤2.8e−14). Baseline t=0 **unique global min Rphi `.6874849560509864`** (direct .6874849560509917; task .9868 rounding),multiplicity1, **zero cosets below baseline**;next nonbaseline ±[0,0,0,0,5]/±[...2] `.6925543012321791`;max1.4275840527125538 at code4314 t[2,0,4,5,1];mean1.2610061195442246,std.1006629406292385;Z constant4.349988393135242; sign symmetry diff2.66e−15,8403 pairs+1 fixed; full arrays npz saved.
**n12 D153 rank4 (w2):** all7^4=2,401 cosets complete2.5s. Baseline t0 size153 Rphi .5590882802865407,R2.33406636697897385,RJ.25179456745295094; **Rphi_min `.5555363850365973` at ±[0,0,0,2] (size149)**;max1.1464277177750062 size240;mean1.0016441611245082,std.09420110441086438;size range149–252;597 hist signatures,1201 Rphi classes;sign symmetry2399 equal; full spectrum saved.
**n18 D2069 rank6 (w3):** all7^6=117,649 cosets complete1.57s. Baseline Rphi .8201487036600246,R2.5210083565049657; **min same at code0 unique, below_baseline_count0**, next best .835343210348>baseline;Z5.83694656835274 constant rel4.56e−16; arrays saved.

## 2. F2 mixing — no lower n24/n21/n27/n30
**n15+n9→n24 (w1):** K24=[[U,K15],[K9,0]],Rphi24(U)=R9base+Σ p9(y)R15(−Uy),R9base.41896528721671067. Unique R15 min at0 ⇒ **ANY U Rphi≥.41896528721671067+.6874849560509864=1.106450243267697 > current n24 record1.0993884731214152 by margin.007061770146282; NO F2 n15+n9 candidate can beat current n24.** U0 additive D26461,rank8,hit5764800bad0,Rphi1.106450243267263,R2.5677920138551871;nontrivial single j5 D26341,hitbad0,Rphi1.1078735688113763,R2.5761885106289384;1000 random U minformula1.3621876619. Other partners would need partner Rphi<.411903<current n9 .418965.
**n12+n9→n21 (w2,w4):** exhaustive single-column U[:,j]=c·t all9×6×2401=129,654 targets best `.9766820704488646` at j4,c1,t[0,0,0,2] (equiv U[3,4]=5); general random2500+SA~12000 (14507 evals) best same; zero below current n21 `.9468978101681191`. w4 independent:54 single-column uniform candidates+30,000 random multi-column U; best formula `.9766820704484918`; full validated candidate D7047,rank7,hitting823542bad0,Rphi `.9766820704486339`,R2.48608495389469564,RJ.3466153247276962,Rfull−.3770850390823077,Ea7.290664530786364,target4.293199713333111,Cfull.019918333812978736; genuine_below_current_n21 false (above current by+.02978426).
**n27 (w3 01_f2_n27_analysis):** n18 unique baseline min/no coset below and Z constant ⇒ F2 n18+n9 anyU≥product baseline1.2391139908767395,strict lower impossible; F2 n15+n12≥1.246573236341>target; F2 n12+n15≥R15(0)+R12cosetmin=.687484956+.555536385=1.243021341>target;F2 n9+n18≥product;F2 n21+n6≥R6(0).296847404+.946302473908=1.243149878>target by.004035887;n24+n3 and n6+n21 untested (no coset spectra). **No strict lower n27 found; untested pairs not ruled out.** n30 Phase94 benchmark new1.365633219567450054 (D355543,rank10,piv[0,2,4,5,9,10,11,12,13,20]); no Phase95 candidate lower n30.

## 3. POSITIVE NEW n33 RECORD — validated full-kernel
w2 optional search F2 n12+n21→n33 K33=[[U,K12],[K21,0]] B-first. **Best single-column U4×21 only col10=[0,0,0,2] (j10,c1,tcode686).** w1 full validation:
**rank11, full direct triangular D=1,158,705, Z25.39064982368501, all D rows satisfy K33z=0 residual0; Rphi `1.5042213188829896`** (formula1.5042213188874203,diff−4.43e−12;U0 safe calibration−3.76e−12), **R2 `.9495632645230083`, RJ `.6797316305371233`, Rfull−.7444920496566771, Ea11.805426540549668, target6.951774234796168, Cfull.002014705626869371**, EC length33 saved.
**Genuine improvement vs current n33 record `1.5059860904577516`: Δ=.001764771574762.** Hitting all7^11−1=1,977,326,742 nonzero bad0 by triangular factor theorem (K12 full2400bad0,K21 full823542bad0 verified; a=0→bK21 hits,a≠0→aK12 hits); direct rank11 bitmask/p36 on1.16M×33 not run; full D vectorized stats/EC. **Preliminary general candidate U row3 col13=5 also genuine lower Rphi1.5043293827860715,R2.9488334852307956,RJ.6784962671081622,Rfull−.7368213754363389,Δ=.001656707671680; best single beats prelim by.0001080639.**

## 4. Propagation candidate n54
**n54=n21D7721⊕new n33: rank18 (7+11), D=8,946,361,305, Z198.86444996311857, Rphi=.9468978101681191+1.5042213188829896=`2.4511191290511087`; vs current n54=n21²⊕n12 record2.4528839006258534 lower byΔ=.001764771574745.** Hitting direct-sum factor theorem n21 full823542bad0,new n33 triangular theorem fullbad0. w1 closing wrote rank32; blockdiag has18 rows/rank additive18. Periodic n33+21k,k≥1 (n54,n75,n96,...) lower byΔ conditional current records additive n21^k⊕n12; other n33/n12-mix records conditional; n24/n21/n27/n30 no lower; other M/N/B/C records unaffected unless partners improve. No Rphi≤0.

## 5. Audit/open
w5 semi-audit final **pass:true,audit_complete:true**:baselines incl n30 Phase94 new;w1 real n15 exact spectrum+F2 n24 bound+followon n33 full validation;w2 real n12 spectrum+F2 n21 no lower+prelim n33;w3 real n18 spectrum/F2 n27 bounds;w4 independent n21 mix no lower; **validated genuine lower n33 Rphi1.5042213188829896,Δ.001764771574762;n54 candidate2.4511191290511087 improves;no lower n24/n21/n27/n30;no Rphi≤0**; all real docs present. Semi-audit caveat: n33 direct bitmask/p36 not run but triangular theorem+full D stats done;n27 untested pairs;random/general U not exhaustive;no global/all-n/exact cert;no finite-only Θ;corridor unchanged.

**Open:** NEW n33 record1.5042213188829896 (D1,158,705,rank11) via F2 n12×n21; n54 candidate2.4511191290511087 lowers n54 from2.4528839006258534 byΔ; periodic n33+21k conditional. n24 F2 bound no lower;n21 F2 no lower;n27 tested F2 pairs bounded, n24+n3/n6+n21 untested;n30 Phase94 record holds;no Rphi≤0;no global proof;no all-n;no exact cert;no finite-only Θ;corridor unchanged.

Files: PHASE95_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json, POD_REPORT.md/json, README.md, lead/, w1_n15_coset_spectrum/, w2_n12_coset_spectrum/, w3_n27_coset_mixing/, w4_independent_mix_search/, w5_phase95_audit/.
