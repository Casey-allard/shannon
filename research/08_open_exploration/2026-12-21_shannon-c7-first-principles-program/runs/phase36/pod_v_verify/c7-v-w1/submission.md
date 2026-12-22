# c7-v-w1 — Phase-36 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 36. **Tree:**
tree-6be26c8968d658d3. **Shared task:** task-178. **Write scope:** only
`runs/phase36/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
README_phase35_baseline.md, submission_phase35_baseline.md.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound; no R2≤0/Rφ≤0 counterexample; no n21 drop below n9 R2 .006290758767
or global n9 Rφ .429682791149.** Corridor `3.2588407547461085 ≤ Θ(C7) ≤
θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,
Lean114).

## 1. n21 exact geometry and own evaluations

Own `scripts/audit_n21_hitting_phase36.py` →
`outputs/n21_hitting_phase36_audit.json`; own evaluator
`outputs/n21_own_audit.json`. Every evaluated plane: **K dim7 size
7^7=823543**, all **823542 nonzero hit{3,4}**, **K∩D21={0}**, K⊥
**7^14=678,223,072,849**, D size3993–9453, Z/7^14=θ^-21 matches,
**H−L=14ln7−21lnθ=2.058242447593166**. MITM split10+11:59049+177147 signed
offsets, syndrome F7^7 match sL+sR=0; weights u1^wt/Z; trie21; target=
Ea ln1/u; R2=ΣE[−lnC_i]−target; Rφ=ΣEφ(C_i)−target; RJ=Σ−lnEC_i−target;
Rfull=−lnCfull−target.

Own verified three planes:
- Pod S C n12bestR2⊕n9bestR2,D4719: Ea6.342027070757481,target
  3.734582586697362,Cfull.021620775589205273,Rfull+.09951800702588764,
  RJ−.015467806187513755,**R2+.05020162321794652**,Rφ1.1712756751789741.
- E w2 minRφ n9rphi2_line,D5043: Ea6.566823679618615,target
  3.8669569035577185,Cfull.021196499484249048,Rfull−.01303767395246247,
  RJ+.4865103573638381,R2+.6041541863916153,**Rφ+1.0118562452519209**.
- E w2 minRfull shear_kstar3_line_2,D9453: Ea8.416843702644979,target
  4.956364515028306,Cfull.018887408988718057,**Rfull−.9871047450347703**,
  RJ+.23030129410688183,R2+.6384457516905577,Rφ1.37375629332214.

## 2. Candidate searches/minima

**E w2 17 planes** D3993–9591: any_R2_le_0 false,any_Rφ_le_0 false. min R2
**+.06778497471700184** at n9_n6kstar2 / n12KstarKstar_n9best (D4719,
Ea6.342027070757481,target3.734582586697362,Cfull.021620775589205273,
Rfull+.09951800702588764,RJ−.06161881001925407,Rφ1.17282073173454); min Rφ
**+1.01185624525192** n9rphi2_line; min RJ−.06161881001927(neg2/17); min
Rfull**−.9871047450347703** shear_kstar3_line_2(neg12/17,R2.6384457516905586,
Rφ1.373756293322141). All positive R2/Rφ; no drop below n9.

**E w4 6 direct rows** D3993–4719 hitting: min R2+.06778497471699962 at
n15(K*+n9best)+K*/n9best+K*+K* (D4719); min Rφ+1.137074398132421 at K*³+line;
R2/Rφ positive; shears omitted at deadline; no negative/drop.

**E w5 PASS:** direct sums additive; n9best²⊕line R2.093832728623/Rφ
1.185353812532,D4563; K6³⊕line .652011630164/1.138950814631,D6591;
K*³⊕line .173492535014/1.137074398372,D3993; n12K*K*⊕n9best
.067784974717/1.172820731735,D4719; H^7 .568758477621/1.067434640676,
D2187; rank7,m=θ^-21 err<1e−11; all positive,no drop below n9.

**Pod S w1 four products** geometry own-verified |K|823543 nonzero823542
hitting_bad0 K∩B21=1: **overall lowest tested n21 R2 +.050201623217962066
at C n12bestR2⊕n9bestR2,D4719** (own +.05020162321794652,
Rφ1.171275675178998,RJ−.015467806187739797,Rfull+.09951800702588809);
D n15bestR2⊕n6bestR2 +.0502016232179603 same sum,RJ−.029714103487217258,
Rφ1.171275675178995; AB n9best²⊕line .09383272862286/1.18535381253169/
RJ.03960607088886/Rfull.08760278082624; E seven_lines
.568758477620564/1.06743464067556/RJ.56875847762057/Rfull.56875847762057.
Order scans sampled (AB n_eval17 sec19.41 etc,total61.12s), not exhaustive21!.

**Pod S w2 shears:** baseline best R2 .09383272862306,D4563; best Rφ
**1.137264688178014** s[6,1,1,0,6,4],D8129,R2.289542680636,Rfull
−.376338483294,RJ.136058877325; best RJ .002595142698 positive
(s[6,2,2,2,6,3],D7669,R2.160937106855,Rφ1.249016096174); no negative
R2/Rφ/no drop.

**Pod S w4 aggressive:** tested363,wall68.41s; best R2
+.09383272862286551 baseline K18 n9R2²+line,D4563; best Rφ
**+1.0539522456854917** at n18 n6best+n9Phi+line shear s[0,0,0,0,0,2],
D4961,R2.4553617098264753,Rfull.0491977796365366,RJ.3369516772439263;
lower_n9_count0,negative_count0; known_direct_sum n12bestR2+n9best
.05020162321794 expected additive,not n21 direct evaluator in w4.

**Pod S w5 early pass:false/audit_complete:false:** only calibrated AB;
w2/w4 outputs delivered later; our audit covers them; no contradiction;
Pod S w3 theory output present.

## 3. Carried

n21 tested minima: R2 +.050201623217962 (Pod S C; own +.0502016232179465),
Rφ +1.01185624525192 (E w2 n9rphi2_line; own +1.0118562452519209); above
n9, positive; RJ neg min−.06161881, Rfull neg min−.9871047450; no R2/Rφ≤0.
No all-n proof; no Θ bound. Carried: n9 global R2+.006290758767,Rφ
+.429682791149; n15 best R2+.028246190992524234,Rφ+.726389806580; n15 E w2
R2neg0 min+.037037866742,Rφneg0 min+.808879819899,RJneg2,Rfullneg263; n12
best R2+.043910864451,Rφ+.573899143626; n6 K*/lead/exhaustive no R2/Rφ≤0;
n18 exact P18 K117649 all117648 hit,K∩D18={0},Kperp7^12,D1287–3035,
H−L1.7642078122227147;E w2 n18 minR2+.012581517534207 n9best²,
minRφ+.984583735418306 n6K*³,RJneg4,Rfullneg37; synthesis Pod S split
n18 Rφ min+.909595504277,R2.364658131 positive. Phase35 Grassmannian
E w2 22 seeds/1075 evals,E w4 3000 proposed/465 evaluated no improvement
(best R2 diff1.78e−15 float noise,best Rφ slightly worse),no negative;
support baseline185 nodes4 shapes triple9/singleton156/adjacent_pair12/
gap2_pair8,C constant20 groups range≤2.22e−16;type barG≈actual gap
tautological,size residual2.6124e−6;all6 products same4 shapes,R2 positive;
Pod S w5 pass:true caveat numeric only. Phase33 late rigorous G3 interval
cert n9 baseline R2≥.006262318627345616>0 local only;barG worst G2 fails,
G3 not distribution-free positive,G4/G5 numeric. Phase32 C_i≥1/3 sequential
true,C_full distinct,Lln3 fails,Gcond positive,G_stratified invalid,
G_det_mass numeric. Phase31 coset-simplex343 vertices baseline,pairwise342
no R2/Rφ≤0,full343 not completed,Lln7 envelope failed,w1Yidist erroneous.
Phase26 superadditivity FALSE;arbitrary nonface n2 RJ/R2 negative;PodS lead/
w1 violations unreproduced;crystals not in Pn;iteration no all-n gap.
Phase25 P2 higher-degree no cert(d5 LP no output;module2 SOS timeout no
status/Gram/dual;d3/d4/level1 numeric infeasible only;d5/d6 ranks unknown).
Corrected P2 vertex.159996678354<p2.161684456312<p1².384305579362<uniform
.959181065323;B1 min.170320517586/.171582642/.172510703(w1 own),no B1≤0,
p2 sampled min B2/RJ.226114669/.234696531;Phase23 t65 Q.159996678<p2
.161684456,Rfull.226431399<p2.260914676 while RJ.282407662,B2.257748344>p2.
Phase21 Handelman numeric only;K2 bounds R2 only;corrected mixture Cfull
.199885639488,Rfull.403201620267/per n.067200270>cH;prior .11489899/
.01914983 retracted.V=1 fails p1;harmonic equivalence only;roots≤1 at cH;
support bound refuted at H×H n6;m4 QH² best225/no≥226/225≤α≤299;α(QH²)=21;
Phase13 closures;α(C7⁴)=108 never upper;Phase12 n2 LB1/16 invalid/correct0;
Phase11 lower .0908519569864053 valid;CE/Fourier refuted;no new Θ bound.

## Receipts

`outputs/selftest_phase36.json`, `outputs/phase36_claim_audit.json`,
`outputs/n21_hitting_phase36_audit.json`, `outputs/n21_own_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
