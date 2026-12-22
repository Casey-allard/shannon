# c7-v-w5 Phase-64 submission — Iq exact formula/catalog independently verified; ratios 17.7058–21.4968 on pure/products; **NEW max-ratio outlier D133 21.6182587211** (valid rank4/hit/D133,K rows in docs; Rφ.564095342254, not a new Rφ record) > D153v2 21.496772 but **<22**; no unboundedness/Rφ→0 blowup in tested q. G≥0 identity `Iq+Rφ+G=H(p)−target`; positivity alone gives no dimension-free C; C=22 empirical only/unproved. **Weak-TRMI bridge fails for β=1/8**: Rφ≤H−L, Iq≤C Rφ ⇒ H−L≥Iq/C, but 1/8 requires C≤8 while all known ratios>17.7 (even C=22 gives onlyβ≈.045). w3 D149/D171 table errors and n9 Z copying flagged. No Θ proof/counterexample; Rφ sole live relaxation unproved; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.** NO complete Θ(C7) proof, NO Θ/H−L counterexample, NO Rphi≤0, NO verified unbounded Iq/Rphi blowup. Phase64 Iq exact: Iq=I(X;Y)=H(p)−H(Y|X)=logM+H(q)−ΣqE H(row); pure uniform vertices Hq=0,H(p)=logM=(n−rank)ln7,H(Y|X)=logZ+target=HminusL+target, so Iq=logM−logZ−target. Independently computed catalog: n3 ratio20.6422383821,n6 K6min20.7280031749,n9C0 17.7057515837(min),n9C1 21.1432648621,n12 D153v2 21.4967723645,n12D141opt21.3371314634,D149 18.3204043606,D171 18.9489103026;products n15 21.3136465782,n18 21.2301552079,n21 21.3431512739,n24 D153² 21.4967723645,n24 n15×n9 21.2494981983,n24 n12×K6²21.1008485508. All match Pod S w1/w2/w4 and Pod V within rounding. HminusL=lnZ; G=H(p)−target−Rphi−Iq≥0 verified: n3 G.1415439724,n6 .2912218664,n9C0 .3656723313,n9C1 .4524211150,n12D153 .6170502612,n15 .7585942336,n18 .9082721276,n21 1.0694713762,n24 1.2341005224. NEW MAX RATIO OUTLIER independently full brute verified: D133 candidate K rows[[1,0,0,0,2,0,0,2,0,4,5,4],[0,1,0,0,2,0,0,0,0,3,5,0],[0,0,1,0,2,4,0,0,0,0,0,0],[0,0,0,1,3,0,5,3,4,6,4,4]],rank4,hittingbad0/2400,D133,Z3.241831803464918,Ea3.7298744685886014,target2.196383598737044,Cfull.1118346110310914,Rphi.5640953422540909,R2.34586434164697977,RJ.28368175649036687,Rfull−.00564941245048,Iq12.194759052223652,ratio21.618258721112895. Exceeds D153v2 ratio21.4967723645 by.1214863566 and >21.5/21.6; still <22. D133 Rphi.564095 >current n12 record.559088—not a new Rphi record; valid outlier/max ratio. Empirically C=22 holds all tested; implied lower bound C≥21.6182587; no proof universal Iq≤22Rphi or any dimension-free C. Identity: G(q)=ΣqE[H(row)−φ(C)]≥0; Iq+Rphi+G=H(p)−target;ratio≤(H(p)−target)/Rphi−1. Pure n12 bound22.60 actual21.4968. Positivity alone insufficient for dimension-free C since ratio bound ~H(p)/Rphi grows if Rphi tiny relative n; need Rphi≥c n or joint Hq/G/Rphi bound unproved. Bridge to weak TRMI: Rphi≤HminusL=lnZ. If Iq≤C Rphi then HminusL≥Iq/C ⇒ weak TRMI β=1/C (nΔ=HminusL≥β Iq). β=1/8 requires C≤8; all known ratios18–21.62>>8, so Iq≤8Rphi false on known crystals; no C≤8 bound possible. Even proven uniform C=22 gives only β≈1/22=.04545, much weaker than1/8. Rphi positivity alone gives no C/no bound. Thus positivity of Rphi cannot imply weak TRMI(1/8) via this bridge; this is no counterexample to TRMI/Θ. Adversarial: Pod S w2 n9C1 2156 evals (342 rays×6 + sparse/SLSQP)12.2s max ratio stays vertex21.1432648626; rays≤vertex; C0 2052 rays best11.853<C1 vertex; w4 342 single coset max20.74556;120 random q max20.925566 near-vertex Rphi.4341>vertex;random k2 ratio6.11; no q ratio>vertex/no Rphi→0 blowup/no ratio unbounded. w1 archive197 max D13321.6183. w3 README D149/D171 ratios wrong vs authoritative w2/w1;n9 Z2.4159773526 not n12 Z3.2418318;w2 thresholds didn't include D133;flagged. No proof/counterexample/Θ;Rphi sole live relaxation all-n unproved;R2 positivity refuted;corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H²)=21;theta open;no Pod T;no pycache from me.


## P64-IQ-FORMULA-CATALOG-VALID — VALID IQ FORMULA/CATALOG: exact identities and ratios17.7058–21.4968 on pure known/products verified independently; G>0; w3 D149/D171 table errors and n9 Z copying flagged; no universal bound/proof/Θ

**Pod:** Pod S w1/w2/w4, Pod V + my independent catalog audit  
**Claim:** Exact Iq formula and catalog ratios/H−L/R2/Rphi across known crystals and products; verify identities.

**Checks:**
- `formula`: Kernel K_x(y)=p_y W_xy/m; Iq=I(X;Y)=H(p)−H(Y|X)=logM+H(q)−Σ_a q_a H(row_a), M=|Kperp|=7^{n−rank}, H(p)=logM+H(q), H(Y|X)=Σq H(row). For pure uniform vertex q=δ, H(q)=0,H(p)=logM=(n−rank)ln7; H(Y|X)=logZ+target=HminusL+target (lnZ=HminusL); hence Iq=logM−logZ−target. Phase6 equiv Iq=nΛln u1−ln m_n=logM−logZ−target.
- `independent`: My scripts/audit_iq_ratios.py outputs/independent_iq_ratios.json recomputed catalog from exact verified target/logZ/Rphi: n3 line Iq3.147748615734,Rphi.152490662954,ratio20.6422383821,G.1415439724; n6 K6min Iq6.153053939650,Rphi.296847404341,ratio20.7280031749,G.2912218664; n9 C0 Iq9.143809173184,Rphi.516431574789,ratio17.7057515837 (min),G.3656723313; n9 C1 Iq9.084897059945,Rphi.429682791149,ratio21.1432648621,G.4524211150; n12 D153v2 Iq12.018593493062,Rphi.559088280290,ratio21.4967723645,G.6170502612; n12 D141opt Iq12.146232673254,Rphi.569253308209,ratio21.3371314634; D149 Iq12.128089007315,Rphi.661998980405,ratio18.3204043606; D171 Iq11.960252160379,Rphi.631184166760,ratio18.9489103026; n15 new Iq15.166342108796,Rphi.711578943243,ratio21.3136465782,G.7585942336; n18 new Iq18.171647432712,Rphi.855935684631,ratio21.2301552079,G.9082721276; n21 new Iq21.103490553006,Rphi.988771071439,ratio21.3431512739,G1.0694713762; n24 D153² Iq24.037186986124,Rphi1.118176560579,ratio21.4967723645,G1.2341005224; n24 n15×n9 ratio21.2494981983,n24 n12×K6² ratio21.1008485508. Matches Pod S w1 factors/products, w2 vertices, w4 independent products, Pod V ratios within rounding.
- `corrections`: Pod S w3 README table has wrong D149/D171 ratios/Iq (12.0760/18.346 and 11.960/18.7389) vs authoritative w2/w1/w4/Iq formula 12.128089/18.320404 and 11.960252/18.948910; flag w3 table errors. n9 Z correct2.4159773526158603, not n12 Z3.2418318 (w1 Z_discrepancy); brief didn't specify n9 Z but users must not copy n12 value. HminusL=lnZ verified (n3 .2940346,n6 .5880693,n9 .8821039,n12 1.1761385,n15 1.4701732,n18 1.7642078,n21 2.0582424,n24 2.3522771).
- `scope`: VALID formula/catalog; no universal bound/proof/Θ.

**Exact checks/outcomes:**
- Iq=logM+Hq−ΣqH(row);pure Iq=logM−logZ−target;logM=(n−rank)ln7;H(Y|X)=logZ+target=HminusL+target
- catalog ratios independent: n3 20.6422,n6 20.7280,n9C0 17.7058 min,n9C1 21.1433,n12D153 21.4968,n12D141 21.3371,D14918.3204,D17118.9489;products n15 21.3136,n18 21.2302,n21 21.3432,n24 21.4968;G values .1415–1.234 positive
- w3 table D149/D171 ratios wrong flagged;correct n9 Z2.4159773526 not n12 3.2418318;matches w1/w2/w4/PodV;no bound/proof/Θ

**Verdict:** VALID IQ FORMULA/CATALOG: exact identities and ratios17.7058–21.4968 on pure known/products verified independently; G>0; w3 D149/D171 table errors and n9 Z copying flagged; no universal bound/proof/Θ
**Proof gaps:** finite catalog/vertices; no global all crystals/all-n;noΘ
**Prior art:** mutual information entropy budget/TRMI formulas Phase6/41/60/64;internal Phase64
**Receipts:** outputs/independent_iq_ratios.json; .../pod_s_spectral/w1_ratios_known/outputs/01_iq_ratios.json; .../pod_s_spectral/w4_independent_ratios/outputs/01_ratios.json

## P64-D133-MAX-RATIO-OUTLIER-VALID — VALID D133 MAX-RATIO OUTLIER: rank4/hitbad0/D133, Rphi.564095342254 (not new Rphi record),Iq12.194759052224,ratio21.6182587211 > prior21.4968 but <22; C=21.5/21.6 fail on tested; no proof/Θ

**Pod:** Pod S w1 archive, Pod S w5, Pod V w4, Pod V + my independent full audit  
**Claim:** Worst tested Iq/Rphi outlier D133 archive crystal; exceeds D153v2 ratio; valid crystal not new Rphi record.

**Checks:**
- `candidate`: K rows (phase62 w1_deep_anneal/01_deep_state_b.json archive) [[1,0,0,0,2,0,0,2,0,4,5,4],[0,1,0,0,2,0,0,0,0,3,5,0],[0,0,1,0,2,4,0,0,0,0,0,0],[0,0,0,1,3,0,5,3,4,6,4,4]],order identity.
- `independent`: My scripts/verify_D133_outlier.py outputs/independent_phase64_D133_outlier.json: rank_F7=4; all2400 nonzero F7^4 codewords brute hitting_bad=0; full box3^12 D=133; weight_hist{0:1,3:4,4:4,5:2,6:10,7:22,8:20,9:32,10:26,11:4,12:8}; Z=3.241831803464918,Ea=3.7298744685886014,target=2.196383598737044,Cfull=.11183461103109141; Rphi=.5640953422540904,R2=.34586434164697977,RJ=.28368175649036687,Rfull−.005649412450479563; Iq=12.194759052223652; ratio Iq/Rphi=21.618258721112895. Matches Pod S w1 max_archive .21.618258721112877,Pod S w5 D133 verification,Pod V w4 audit 21.618258721112895 within rounding.
- `meaning`: VALID OUTLIER: ratio21.6182587211 EXCEEDS prior max D153v2 21.4967723645 by .1214863566 and exceeds C=21.5/21.6; still BELOW22; D133 Rphi .564095 > current n12 Rphi record .559088, so NOT a new Rphi record; positive R2/Rphi; no Rphi≤0/no counterexample to C=22; archive197 candidates top three D133 K variants same ratio. Empirically C lower bound≥21.61826; C=22 still plausible/conservative on tested.
- `scope`: VALID max-ratio outlier; no new Rphi low; no unboundedness proof/counterexample/noΘ.

**Exact checks/outcomes:**
- D133 K rank4,brute hittingbad0/2400,fullD133,hist,Z3.241831803464918,Ea3.7298744686,target2.1963835987,Cfull.1118346110
- independent Rphi.5640953422540904,R2.34586434164698,RJ.28368175649,Rfull−.00564941245,Iq12.194759052223652,ratio21.618258721112895;matches Pod S w1/w5,Pd V w4
- ratio>D153v2 21.496772 by.1214863566; >21.5/21.6;<22;Rphi.564>record.559→not new Rphi record;no≤0/no counterexample C22

**Verdict:** VALID D133 MAX-RATIO OUTLIER: rank4/hitbad0/D133, Rphi.564095342254 (not new Rphi record),Iq12.194759052224,ratio21.6182587211 > prior21.4968 but <22; C=21.5/21.6 fail on tested; no proof/Θ
**Proof gaps:** single outlier;C=22 not proven globally;no all-n;noΘ
**Prior art:** Iq/Rphi ratio outlier from phase62 archive;internal Phase64
**Receipts:** outputs/independent_phase64_D133_outlier.json; .../pod_s_spectral/w1_ratios_known/outputs/02_adversarial_ratio_candidate.json; .../pod_v_verify/c7-v-w4/outputs/audit_phase64_outlier.out

## P64-BOUNDEDNESS-BRIDGE — CONDITIONAL/REFUTED BRIDGE: identity/inequalities proved; empirical C=22 all known but unproved; positivity alone cannot imply dimension-free Iq≤C Rphi or weak TRMI1/8; C≤8 necessary and contradicted by known ratios; no proof/counterexample/Θ

**Pod:** Pod S w3/w2/w4, Pod V + my audit  
**Claim:** Universal dimension-free Iq≤C Rphi? positivity of Rphi⇒weak TRMI? exact inequalities/limits.

**Checks:**
- `identity`: G(q)=ΣqE[H(row)-φ(C)]≥0 since H(row)≥φ(C)≥−lnC. Iq=H(p)−H(Y|X); H(Y|X)=ΣqE H(row)=Rphi+target+G. Thus **Iq+Rphi+G=H(p)−target**; Iq≤H(p)−target−Rphi; ratio Iq/Rphi≤(H(p)−target)/Rphi−1. H(p)=logM+H(q)=(n−rank)ln7+H(q),H(q)≤3ln7; pure vertices Hq=0. Verified pure n12 D153 G=.6170502612; pure n12 bound (logM−target)/Rphi−1=22.60 actual21.4968 (D133 pure bound? lower ratio bound maybe compute).
- `boundedness`: Known pure/product ratios17.7058–21.4968,D133 outlier21.6182587211; all<22. Empirical C=22 plausible/conservative; C=21.5/21.6 already false at D133. No proof universal Iq≤22Rphi for all P_n/all crystals; crude mixture bounds ~37–40 using Hq≤3ln7 and C≈21.5 baseline; no Rphi≤0; no q with ratio>vertex in n9 mixtures; no Rphi→0 blowup observed. Positivity alone insufficient for dimension-free C: ratio bound contains (H(p)−target)/Rphi−1, H(p) grows with n (pure ~((1−rank/n)ln7)n), so if Rphi can be tiny positive relative to n ratio unbounded; need uniform lower Rphi≥c n or joint Hq/G/Rphi bound. No such proof.
- `bridge`: Rphi≤HminusL=lnZ (since HminusL=H(Y|X)−target and Rphi=ΣEφ−target≤H(Y|X)−target). If Iq≤C Rphi then HminusL≥Iq/C, i.e. weak TRMI β=1/C (nΔ=HminusL≥β Iq). To reach weak TRMI β=1/8 need C≤8. But ALL known ratios are18–21.6>>8, so Iq≤8Rphi is false on known crystals; no bound of this form with C≤8 can hold. Even a proven uniform C=22 gives only β≈1/22=.04545, much weaker than1/8. Positivity of Rphi alone gives no C and hence no weak TRMI; Rphi positivity is far from sufficient via this bridge. Conversely failure of bridge does not refute weak TRMI/Θ; no counterexample/proof/Θ.
- `scope`: CONDITIONAL/REFUTED bridge: C=22 empirical only; positivity alone not enough; C≤8 needed for 1/8 impossible on catalog; no proof/counterexample/Θ.

**Exact checks/outcomes:**
- G≥0 identity Iq+Rphi+G=H(p)−target;n12D153 G.61705,pure bound22.60,actual21.4968
- catalog ratios17.7058–21.6183 D133 max;all<22;C21.5/21.6 false;C22 unproved;positivity alone no dimension-free C;Rphi→0 blowup not observed but unproved
- Rphi≤HminusL=lnZ;Iq≤C Rphi⇒HminusL≥Iq/C=TRMI β1/C;β1/8 needsC≤8 impossible since ratios>18;even C22 givesβ.045 only;positivity alone no bridge;no refutation Θ

**Verdict:** CONDITIONAL/REFUTED BRIDGE: identity/inequalities proved; empirical C=22 all known but unproved; positivity alone cannot imply dimension-free Iq≤C Rphi or weak TRMI1/8; C≤8 necessary and contradicted by known ratios; no proof/counterexample/Θ
**Proof gaps:** no universal C;no all-n;no global Rphi positivity;weak TRMI might hold via other proof;noΘ
**Prior art:** entropy/mutual info/TRMI entropy-budget standard;internal Phase64
**Receipts:** .../pod_s_spectral/w3_bridge_theory/submission.md; .../pod_s_spectral/w2_adversarial_q/outputs/02_summary.json

## P64-ADVERSARIAL-SEARCH-NEGATIVE — VALID ADVERSARIAL SEARCHES: no tested q/mixture/archive crystal ratio>D13321.6183; n9 mixtures ratio≤vertex; no Rphi→0 blowup; C22 holds tested; finite no proof/counterexample/Θ

**Pod:** Pod S w2/w4/w1, Pod V + my audit  
**Claim:** Adversarial q mixtures across s window/archive search for worse ratios; any blowup/counterexample.

**Checks:**
- `PodSw2`: n9 C1:342 rays×6t=2052 evals + random sparse/Dirichlet+SLSQP total2156 evals12.2s; max ratio stays C1 vertex21.1432648626; best rays: t1e−5 ratio21.13883667 c203,Rphi.4297724362; t.001 20.85066;t.05 14.93125;t.2 9.65665;t.5 7.82616;t.9 12.01138; all≤vertex. n9 C0 rays2052 evals6.1s best ratio11.85298438 at t.9 c257<Rphi.75366,Iq8.93314 less than C1 vertex; C0 extra search cut not saved. n9 C2/C3/C4 vertices ratios19.028/19.349/19.225 lower; no q ratio>vertex; no Rphi→0; no Rphi≤0.
- `PodSw4`: Independent n9 coset:342 single-coset rays max ratio20.74556 (at c1 etc) <vertex21.14326; random120 q max20.925566 at near-vertex support[33,297]weights[.99947331,.00052669],Rphi.4341003556>vertex,R2.2629275897,Iq9.0837957169,Hq.00450248; random k2 ratio min6.1117; no ratio>vertex; below_base flagsFalse.
- `PodSw1`: Archive197 candidates from phase62 states: max ratio D13321.6182587211 (new outlier; see separate); next D143?21.5394567201,D14121.3371; products weighted averages; no known ratio above D133; no counterexample to C=22; no Rphi≤0. Full archive not exhaustive all crystals; finite.
- `verdict`: VALID ADVERSARIAL NEGATIVE/COVERAGE: no q/mixture/archive crystal ratio>D13321.6183; no Rphi→0 blowup/no ratio unbounded evidence; finite searches not global/all-n proof; no counterexample/noΘ.

**Exact checks/outcomes:**
- w2 C1 2156 evals12.2s max21.14326486 at vertex;rays decreasing~21.1388 at t1e−5 to7.826 at t.5;C0 2052 evals best11.85298<C1 vertex;no q ratio>vertex
- w4 342 single coset max20.74556;120 random q max20.925566 nearvertex Rphi.4341>vertex;random k2 ratio6.1117;no blowup/no Rphi≤0
- w1 archive197 max D13321.6182587>D15321.4968;no ratio>D133;products weighted avg;finite not exhaustive/no counterexample C22/no proof/Θ

**Verdict:** VALID ADVERSARIAL SEARCHES: no tested q/mixture/archive crystal ratio>D13321.6183; n9 mixtures ratio≤vertex; no Rphi→0 blowup; C22 holds tested; finite no proof/counterexample/Θ
**Proof gaps:** finite sampled q/archive;no dense global/n12 mixtures;no all-n proof;noΘ
**Prior art:** coset-simplex adversarial search/archive ratio scan;internal Phase64
**Receipts:** .../pod_s_spectral/w2_adversarial_q/outputs/02_summary.json; .../pod_s_spectral/w4_independent_ratios/outputs/02_coset_ratio.json; .../pod_s_spectral/w1_ratios_known/outputs/summary.json

## P64-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; Iq empirical C22 only; bridge fails; Rphi unproved positivity; no Θ proof/counterexample

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H; records; Iq status.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged3.258840745<=Theta<=3.317667207.
- `records`: Iq/Rphi known ratios17.70575158(n9C0)..21.49677236(n12D153v2) with D133 outlier21.61825872 max; all<22 empirical; C=22 plausible unproved; C≤8 impossible on known crystals; no Rphi→0 blowup;no counterexample to C22; bridge to TRMI1/8 fails. Rphi records n3H .152490662954,n6 .296847404346,n9C1 .429682791149,n12 D153v2 .5590882802896169,n15 .7115789432432664,n18 .855935684630974,n21 .988771071438747,n24 best1.118176560579232;all positive above n9 as absolute at larger n;R2 positivity REFUTED Phase46/47 most-negative−.098152577054815 D149;Rphi sole live relaxation all-n unproved. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;n2 identity≤1.55e−15;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- Iq ratios17.7058–21.6183 max D133 all<22;C22 unproved;C≤8 impossible known;TRMI1/8 bridge fails;Rphi records above positive;R2 positivity refuted;Rphi all-n unproved;noΘ/no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; Iq empirical C22 only; bridge fails; Rphi unproved positivity; no Θ proof/counterexample
**Proof gaps:** no universal C/all-n proof;noΘ
**Prior art:** Phase9/13 alpha/entropy + Phase46-63
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE63_SYNTHESIS.md

## P64-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Mutual information I(X;Y), entropy-budget/TRMI inequalities, coset simplex mixture ratios, archive outlier scans standard;internal Phase64;no external prior hit.
- `hygiene`: Roots absent our poll? (roots not seen at poll; check if appeared later);no pycache phase64 poll;no npy from me;no Pod T. D133 outlier independently verified full brute/trie: rank4,hittingbad0,D133,Iq12.194759052223652,Rphi.5640953422540909,ratio21.618258721112895;matches Pod S w1 archive,PodS w5 D133,PodV w4;NEW max ratio >21.4968 breaks w3 C≈21.5 but <22. w2 thresholds max_ratio_overall only vertices21.49677 did not include D133—updated context in w1 summary; D133 not a new Rphi record. w3 README table D149/D171 ratios errors flagged; n9 Z correct2.4159773526 not n12 Z3.2418318035 flagged. Brief/formula exact; HminusL=lnZ verified; G identity verified. C0 extra SLSQP cut not saved; archive197 finite; n9 C1 full rays/sparse only; no n12 mixtures;no all-n proof. No Rphi≤0/counterexample C22/noΘ.

**Exact checks/outcomes:**
- prior standard/internal;roots absent poll;no pycache;D133 max ratio21.6182587 independently validated;w3C21.5 invalid;w2 thresholds omitD133 flagged;w3 D149/D171 table/n9Z errors flagged
- all ratios<22;no Rphi→0 blowup;no counterexample/proof/Θ

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase64.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete \u0398(C7) proof, NO \u0398/H\u2212L counterexample, NO Rphi\u22640, NO verified unbounded Iq/Rphi blowup. Phase64 Iq exact: Iq=I(X;Y)=H(p)\u2212H(Y|X)=logM+H(q)\u2212\u03a3qE H(row); pure uniform vertices Hq=0,H(p)=logM=(n\u2212rank)ln7,H(Y|X)=logZ+target=HminusL+target, so Iq=logM\u2212logZ\u2212target. Independently computed catalog: n3 ratio20.6422383821,n6 K6min20.7280031749,n9C0 17.7057515837(min),n9C1 21.1432648621,n12 D153v2 21.4967723645,n12D141opt21.3371314634,D149 18.3204043606,D171 18.9489103026;products n15 21.3136465782,n18 21.2301552079,n21 21.3431512739,n24 D153\u00b2 21.4967723645,n24 n15\u00d7n9 21.2494981983,n24 n12\u00d7K6\u00b221.1008485508. All match Pod S w1/w2/w4 and Pod V within rounding. HminusL=lnZ; G=H(p)\u2212target\u2212Rphi\u2212Iq\u22650 verified: n3 G.1415439724,n6 .2912218664,n9C0 .3656723313,n9C1 .4524211150,n12D153 .6170502612,n15 .7585942336,n18 .9082721276,n21 1.0694713762,n24 1.2341005224. NEW MAX RATIO OUTLIER independently full brute verified: D133 candidate K rows[[1,0,0,0,2,0,0,2,0,4,5,4],[0,1,0,0,2,0,0,0,0,3,5,0],[0,0,1,0,2,4,0,0,0,0,0,0],[0,0,0,1,3,0,5,3,4,6,4,4]],rank4,hittingbad0/2400,D133,Z3.241831803464918,Ea3.7298744685886014,target2.196383598737044,Cfull.1118346110310914,Rphi.5640953422540909,R2.34586434164697977,RJ.28368175649036687,Rfull\u2212.00564941245048,Iq12.194759052223652,ratio21.618258721112895. Exceeds D153v2 ratio21.4967723645 by.1214863566 and >21.5/21.6; still <22. D133 Rphi.564095 >current n12 record.559088\u2014not a new Rphi record; valid outlier/max ratio. Empirically C=22 holds all tested; implied lower bound C\u226521.6182587; no proof universal Iq\u226422Rphi or any dimension-free C. Identity: G(q)=\u03a3qE[H(row)\u2212\u03c6(C)]\u22650; Iq+Rphi+G=H(p)\u2212target;ratio\u2264(H(p)\u2212target)/Rphi\u22121. Pure n12 bound22.60 actual21.4968. Positivity alone insufficient for dimension-free C since ratio bound ~H(p)/Rphi grows if Rphi tiny relative n; need Rphi\u2265c n or joint Hq/G/Rphi bound unproved. Bridge to weak TRMI: Rphi\u2264HminusL=lnZ. If Iq\u2264C Rphi then HminusL\u2265Iq/C \u21d2 weak TRMI \u03b2=1/C (n\u0394=HminusL\u2265\u03b2 Iq). \u03b2=1/8 requires C\u22648; all known ratios18\u201321.62>>8, so Iq\u22648Rphi false on known crystals; no C\u22648 bound possible. Even proven uniform C=22 gives only \u03b2\u22481/22=.04545, much weaker than1/8. Rphi positivity alone gives no C/no bound. Thus positivity of Rphi cannot imply weak TRMI(1/8) via this bridge; this is no counterexample to TRMI/\u0398. Adversarial: Pod S w2 n9C1 2156 evals (342 rays\u00d76 + sparse/SLSQP)12.2s max ratio stays vertex21.1432648626; rays\u2264vertex; C0 2052 rays best11.853<C1 vertex; w4 342 single coset max20.74556;120 random q max20.925566 near-vertex Rphi.4341>vertex;random k2 ratio6.11; no q ratio>vertex/no Rphi\u21920 blowup/no ratio unbounded. w1 archive197 max D13321.6183. w3 README D149/D171 ratios wrong vs authoritative w2/w1;n9 Z2.4159773526 not n12 Z3.2418318;w2 thresholds didn't include D133;flagged. No proof/counterexample/\u0398;Rphi sole live relaxation all-n unproved;R2 positivity refuted;corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;no pycache from me.",
 "key_findings": [
  "Iq=logM+Hq\u2212\u03a3qH(row);pure Iq=logM\u2212logZ\u2212target,logM=(n\u2212rank)ln7,H(Y|X)=logZ+target=HminusL+target;HminusL=lnZ verified;catalog ratios17.7058\u201321.4968 pure/products;G values .1415\u20131.234 positive",
  "D133 archive outlier independently rank4,hittingbad0,D133,Rphi.5640953422540904,R2.345864341647,RJ.28368175649,Rfull\u2212.00564941245,Iq12.194759052223652,ratio21.618258721112895 max; >D153v2 ratio21.496772 by.12148636; >21.5/21.6;<22;D133 Rphi not new record",
  "G\u22650 identity Iq+Rphi+G=H(p)\u2212target;ratio\u2264(H(p)\u2212target)/Rphi\u22121;pure n12 bound22.60;positivity alone no dimension-free C;no universal Iq\u226422Rphi proof;empirical C22 holds all tested,C\u226521.6182587",
  "Rphi\u2264HminusL=lnZ;Iq\u2264C Rphi\u21d2HminusL\u2265Iq/C=weakTRMI \u03b21/C;\u03b21/8 needsC\u22648 impossible since all ratios>17.7;evenC22 gives\u03b2.045 only;positivity alone no bridge;no refutation \u0398",
  "adversarial n9 mixtures no ratio>vertex/no Rphi\u21920;archive197 maxD133;w3D149/D171table errors,n9Z error,w2 thresholds omitD133 flagged;no proof/counterexample/\u0398;Rphi sole live relaxation unproved;R2 positivity refuted;alpha(C7^4)=108 never upper;no Pod T;no pycache from me"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase64.txt",
  "outputs/independent_iq_ratios.json",
  "outputs/independent_phase64_D133_outlier.json",
  "scripts/audit_iq_ratios.py",
  "scripts/verify_D133_outlier.py"
 ]
}
```
