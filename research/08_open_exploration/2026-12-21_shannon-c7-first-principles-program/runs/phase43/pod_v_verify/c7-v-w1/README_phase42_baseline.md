# c7-v-w1 — Phase-42 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 42 (goal round 41), shared
task-196, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase42/pod_v_verify/c7-v-w1/`; phase0–41 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Baseline docs
`README_phase41_baseline.md`, `submission_phase41_baseline.md`; phase41 hash
baseline `outputs/phase41_hashes_baseline.json`.

## Answer

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound; no R2≤0/R_phi≤0 counterexample; no drop below prior minima n9 R2
.006290758767/R_phi .429682791149, n3 H .0812512111/.152490662, or n6
.021955432225/.296847404341 from P4/P5 LP vertices.** Corridor
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108 NEVER
upper** (authority108–112,Lean114). **P4 LP vertices genuinely sampled/
optimal/feasible; all have R2~.90–1.04, R_phi~1.11–1.23, far above minima;
no P5 LP vertex returned.** **E w4 raw P4 R2/R_phi values (.215/.412 etc)
are FALSIFIED under-estimates due missing u factor in D1; corrected values
are ~.9887/1.1858 etc, matching own recompute.** No all-n proof.

Own `scripts/audit_p45_lp_phase42.py` → `outputs/p45_lp_phase42_audit.json`;
own corrected P4 recompute `outputs/p4_corrected_own_audit.json`.

## 1. P4/P5 formulation verified

P_n={p≥0: W1^⊗n p=θ^-n 1}; R=W1[:5,:] rank5, A=R^⊗n shape5^n×7^n full row
rank5^n; b=θ^-n 1; sum p=1 implied by1^TW=(7/θ)^n1^T; uniform p feasible.
- **P4:** vars2401, constraints625, affine dim1776, A625×2401, nnz
  50,625=625·3^4, b_m=.008254080867570467, rank625, uniform residual
  3.469e−18,sum1. Known crystals feasible residual~e−18: line L1230/L1240
  support343 R2 .7848506218736011,Rphi .892423554034596,RJ/Rfull
  .78485062187361/.7848506218736078; p1^4 support625 R2
  **1.0558521048306277**,Rphi **1.311827728785369**,RJ/Rfull
  .8199996135999985/.8199996136000005,Ea.936452722455577,target
  .55144199031781,Cfull.253740901882848; H×p1 support245 R2
  .3452142372963104,Rphi .480447595149993,RJ/Rfull
  .2862511144886524,Ea.9983611437250949,target.5878975445851701,
  Cfull.4172170624862221. **E w3 known p1^4 R2 .8199996 is wrong (that is
  R_J/Rfull); use E w1 corrected R2/Rphi above.** H n3 R2 .0812512111/Rphi
  .15249066 matches.
- **P5:** vars16807, constraints3125, affine dim13682, A3125×16807, nnz
  759,375=3125·3^5, b_m=.0024879170669000715, rank3125, uniform residual
  2.602e−18,sum1. Known line L[1,2,3,0,0] support2401 residual2.6e−18,sum1:
  R2 **1.488450032658642**,Rphi **1.6323564451156616**,RJ/Rfull
  1.48845003265848. All positive/far above minima.

## 2. P4 LP vertices — feasible/optimal; genuine values ~.90–1.04/1.11–1.23

**Pod S w1 saved two npy P4 vertices** (gaussian,sparse): shape2401,min0,
sum1,support625,A-resid2.45e−15/6.90e−16; w5 reports status optimal.
**Own independent corrected evaluator** (D1=u·Amat, see bug below):
- gaussian: Ea1.552975443377245,m.008254080867570464,target
  .9144891662710242,Eneg1.862584280597028,Ephi2.075463260558374,
  **R2 .9480951143260039,R_phi 1.1609740942873494,R_J .7909109565917349**.
- sparse: Ea1.4647500959579012,target .86253655829544,Eneg
  1.7668641318808371,Ephi1.980698096597712,**R2 .9043275735853972,
  R_phi1.1181615383022718,R_J .7394967575009049**.
- Matches Pod S w2/w5 exactly; Pod S w5 Rfull .719440520557/.581212110204.

**Pod S w2 24 P4 attempts all status0/success, support625, A_resid≤
3.75e−13, sum≈1, all 625 basic:** min R2 **.9066738747201755** trial19
sparse_max (Rphi1.1278837375164423,RJ.7181849674431375,Rfull
.5618810681343329); min R_phi **1.1167810152488906** trial18 sparse_min
(R2 .9074255694688302,RJ.7146490572064608,Rfull.5313135321499292); max R2
1.042005556131186,max Rphi1.225357495389916; no negative R2/Rphi.
**E w1 30 solves/30 success status0 optimal**, supports623–625; min R2
**.9062110349778972**, min R_phi **1.119468084007547**, min RJ
.7325805652749114 at k22 sparse200 (support625,A_resid4.13e−15,minp0,
Ea1.4430861005570346,target.8497794415124765,EC
[.5146600643,.6137030774,.7545983652,.8621744521],Cfull
.23933318505469012,Rfull.5801191766383865,HminusL1.2469684153769416);
solve wall71.82s,eval26.8s,total100.51s.

**E w4 P4 raw values FALSIFIED (missing u factor in D1).** E w4 reported
sample0 R2 .21518875/Rphi .41225443 etc (and our initial copy reproduced
.21473/.42761 on saved vertices). Cause: E_a=Σsite p^T(D1_site⊗W_others)p/m
requires **D1=u·Amat** (derivative of W=I+uAdj wrt ln u), not Amat; missing
u overestimated E_a/target by1/u and artificially lowered R2/Rphi.
**Pod S w5 independent audit of same LP objectives corrects them:**
sample0 fun−1.131959,maxres1.266e−14,minp0,sum1.0000000000000755,support625,
Ea1.6380701539589544,m.008254080867570467,target.9645982592807055,
Eneg1.953334755458781,Ephi2.150400435989231,**R2 .9887364961782178,
R_phi1.185802176708691,RJ.8459440379363045,Rfull.7495172818453412**,
Cfull.18012296163352837,EC[.4647765991,.5450928470,.7280106034,
.8868272500]; sample1 fun−1.12055826,target.9582245377983505,**R2
.9906797226120976,R_phi1.191857275989091,RJ.8404017907596653,Rfull
.7922379021708394**. Corrected own D1=uAmat reproduces PodS saved values.
**Best P4 vertex overall: R2 .9043275735853972 (saved sparse), R_phi
1.1167810152488906 (PodS trial18).** All far above n9/n3/n6 minima; **no
Rphi .412 below n9 — that was evaluator bug**; no R2/R_phi≤0.

## 3. P5 LP status — no vertex returned

**Pod S w1** P5 Gaussian did not return before SIGTERM status −9; sparse
not started (w5). **E w4** P5 two attempts both **Time limit reached
(HiGHS Status13; primal_status Infeasible), success:false,status1**, times
26.20/51.42s, no p/fun/residual/support/R2/Rphi. Pod S w2 n5 has only
known_line; no attempts. P5 known feasible line values above; **no P5
vertex R2/Rphi exists to audit.**

## 4. Verdict / carried

P4 LP vertices are legitimate P4 u1 face densities (Ap=b residual~e−15,
p≥0 tolerance0/negative~e−8 at few solver-tolerance entries, sum1), not
generally uniform crystals; vertices genuine status optimal (PodS w1/w2,
E w1); E w4 same LP vertices valid but its R2/Rphi computation wrong; no
P5 vertex. LP random-objective sampling heuristic/not uniform; no global
min proof; nonlinear R2/Rphi not guaranteed vertex-minimized. No P4/P5
vertex drop below prior minima; no R2/Rphi≤0; no counterexample/proof; no
all-n proof; no Θ bound; corridor unchanged.

Carried: no R2≤0/Rφ≤0 counterexample; n9 global R2+.006290758767,Rφ
+.429682791149; n15 best R2+.028246190992524234,Rφ+.726389806580; n15 E w2
R2neg0 min+.037037866742,Rφneg0 min+.808879819899,RJneg2,Rfullneg263; n12
best R2+.043910864451,Rφ+.573899143626; n6 K*/lead/exhaustive no R2/Rφ≤0;
n18 exact P18 K117649/all117648 hit/K∩D18={0}/Kperp7^12/D1287–3035/H−L
1.7642078122227147; E w2 n18 minR2+.012581517534207 n9best²,minRφ
+.984583735418306 n6K*³,RJneg4,Rfullneg37; synthesis Pod S split n18 Rφ
min+.909595504277,R2.364658131. n21 exact P21 own-verified three baselines
K823543/all823542 hit/K∩D21={0}/Kperp7^14=678223072849,D3993–9453,m=θ^-21,
H−L2.058242447593166; overall n21 minR2+.0502016232179465 own
(n12bestR2⊕n9bestR2,D4719),minRφ+1.0118562452519209 own(n9rphi2_line,D5043).
Phase40 general G seed rank7/all823542 hit/D9533/R2 1.082317860029/Rφ
1.594580738673/RJ.786685063193/Rfull−.927891573025; local improvements vs
seed only: E w2 colperm_0 R2 .917220074911179/Rφ1.5648695686282537, E w1
reverse-perm Rφ1.3993805454649122/R2.9805108967167833; Pod S w4 new alt
cover D8609 R2 1.0352919622439/Rφ1.5555065450925; all far above n21 direct
R2 .050201623218/Rφ1.011856245252 and n9 minima; no R2/Rφ≤0/no drop toward
n9. Phase39 covering expected uncovered703.0674689,m*40.4829. Phase38 M≥3
mixtures valid P9 face,m=θ^-9 constant,H−L concave≥.882103906111;
independent evaluators~1e−12; E w1 exact triple endpoints
.0062907587671055/.5164315747890067,.261451487651482/.429682791149131,
.13676212017765743/.46407611506135793; pair mids pair01 .939978155607974/
1.256519525907691,pair02 .8924122647926249/1.2288211743040578,pair12
1.006450260102079/1.2738565267707531; uniform3 R2 1.380745966/Rφ1.6946899;
no drop below n9/no negatives. E w5 PASS independent exact triple K3
[[1,0,6,2,3,2,0,6,3],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]] endpoints
.006290758767/.516431574789,.261451487651/.429682791149,.383500767848/
.660584614714; pair slices match; uniform3 1.333360593110/1.636345882000;
15-grid mins endpoints only. E w2 triple n9best+n9Rphimin+greedy100
cosets7057 only7 weights minR2 1.105033601774,minRφ1.464866039325; pair
check .9399781556079723/1.256519525907689; optimizer incomplete. E w4 zero
M≥3 evals; E w3 hull pairs66 rank5=8/rank6=58,triples220 rS{7:9,8:91,9:120},
cosets min7057/max351919,quads495 rS{8:4,9:491},cosets65197–468595;
Carathéodory no vertex-min for non-quasiconcave,no convexity/quasiconcavity
theorem. Pod S w1 validates C0/C1 midpoint .9399781556079734/
1.2565195259076891,C0/C4 .6554035656037518/1.0667116505219953; familyC
same-K huge; w2 FamilyB49 singles bestR2 baseline.006290758767,minRφ
.477095115(worse global); w4 tested21 best mixture R2.308651380494/
Rφ.555618999402 worse baseline,no_lower true,no negative. Pod S w5 early
false/incomplete. Phase37 mixtures valid P9 face,m=θ^-9 constant,H−L concave
≥.882103906111; E w1 3 pairs/E w2 2 pairs/E w5 coset grid above endpoints/
E w4 endpoints only; Pod S w4 other-P9 single-coset3078/random2652 lower
counts0. Phase35 Grassmannian no improvement;support baseline185 nodes4
shapes triple9/singleton156/adjacent_pair12/gap2_pair8,C constant20 groups
range≤2.22e−16;type barG≈actual gap tautological,size residual2.6124e−6;
all6 products same4 shapes,R2 positive;Pod S w5 pass:true caveat numeric
only. Phase33 late rigorous G3 interval cert n9 baseline R2≥
.006262318627345616>0 local only;barG worst G2 fails,G3 not distribution-free
positive,G4/G5 numeric. Phase32 C_i≥1/3 sequential true,C_full distinct
.191527553<1/3,Y_full>ln3,Lln3 fails,Gcond positive,G_stratified invalid,
G_det_mass numeric. Phase31 coset-simplex343 vertices baseline,pairwise342
no R2/Rφ≤0,full343 not completed,Lln7 failed,w1Yidist erroneous. Phase26
superadditivity FALSE;arbitrary nonface n2 RJ/R2 negative;PodS lead/w1
violations unreproduced;crystals not in Pn;iteration no all-n gap. Phase25
P2 higher-degree no cert(d5 LP no output;module2 SOS timeout no status/Gram/
dual;d3/d4/level1 numeric infeasible only;d5/d6 ranks unknown). Corrected
P2 vertex.159996678354<p2.161684456312<p1².384305579362<uniform.959181065323;
B1 min.170320517586/.171582642/.172510703(w1 own),no B1≤0,p2 min B2/RJ
.226114669/.234696531;Phase23 t65 Q.159996678<p2.161684456,Rfull.226431399
<p2.260914676 while RJ.282407662,B2.257748344>p2.Phase21 Handelman numeric
only;K2 bounds R2 only;corrected mixture Cfull.199885639488,Rfull.403201620267/
per n.067200270>cH;prior .11489899/.01914983 retracted.V=1 fails p1;harmonic
equivalence only;roots≤1 at cH;support bound refuted at H×H n6;m4 QH² best
225/no≥226/225≤α≤299;α(QH²)=21;Phase13 closures;α(C7⁴)=108 never upper;
Phase12 n2 LB1/16 invalid/correct0;Phase11 lower .0908519569864053 valid;
CE/Fourier refuted;no new Θ bound.

## Receipts

`outputs/selftest_phase42.json`, `outputs/phase42_claim_audit.json`,
`outputs/p45_lp_phase42_audit.json`,
`outputs/p4_corrected_own_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
