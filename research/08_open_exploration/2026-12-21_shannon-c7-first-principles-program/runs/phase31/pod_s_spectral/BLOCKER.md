# Pod S — Phase 31 BLOCKER (task-162, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: compute per-coordinate distributions of Y_i=−ln C_i at
n9 R2 shear (means/variances/cumulants/Jensen gaps); compute sharp
bounded-variable envelope G(mu,var); test sum_i G≥−RJ+cn; try flattening
perturbations. No finite-only Θ claim.

## VERIFIED RESULTS

1. **Baseline K9** rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],
   [0,0,0,0,0,0,1,2,3]]: |K|343,342 nonzero,hitting0 bad,D39,K⊥117649;
   E[a]2.801243955545724,target1.6495478150368095,C_full.1915275531742883,
   R_full+.003175784868794,R_J−.020822570099730,R2.006290758767102833,
   R_phi.516431574789006,H−L9.8821039061113574.
2. **Correct per-coordinate Y_i moments/cumulants/EC/gaps** (w2,w3,w5;
   **w1_Yidist output INVALID/not used**): μ=[.430449407248,.201015804015,
   .510114940819,.200706920045,0,.313551501677,0,0,0];
   v=[0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0];
   κ3=[0,.000480695426,−.012927569734,.000012313453,0,−.002744899079,0,0,0];
   κ4=[0,7.117974386e−5,.006827278139,2.411157663e−6,0,.001013902158,0,0,0];
   EC=[.650216816902,.819798773254,.610892988374,.818746807189,1,
   .735823056298,1,1,1]; g=[0,.002319436706,.017281463891,.000726528389,0,
   .006785899881,0,0,0]. Σμ1.6558385738039125,Σ−lnEC1.628725244937079,
   **Σg=.0271133288668336=R2−R_J**; excess kurtosis i1 .0911,i2 4.6253,
   i3 −1.8649,i5 3.3730. Cdist: i0{.650216817:1}; i1{.847369:.792959,
   .714206:.207041}; i2{1:.100206,.576242:.728516,.530629:.171278};
   i3{.780327:.299345,.795573:.164649,.847322:.536006}; i4{1:1};
   i5{1:.100206,.719232:.754173,.639961:.145621}; i6–i8{1:1}. **No C atom at
   1/7.** w1 reported negative Y means/EC>1 for i≥1 (erroneous indexing); not
   corrected before finalization; flagged by lead/w5; DO NOT USE w1_Yidist.
3. **Sharp envelope G:** Y∈[0,L=ln7=1.945910149055313], g=EY+lnE e^{−Y}≥0,
   R2=R_J+Σg. μ=EY,v=VarY,d=L−μ: **G(μ,v)=ln[(d²e^{v/d}+v e^{−d})/(d²+v)]**
   for0≤v≤μd. Extremizer two-point {a=μ−v/d,L}, P(L)=v/(d²+v); extended
   Chebyshev {1,y,y²,e^{−y}}, dual quadratic; G≥0,G≤actual gap; equality iff
   actual law exactly two-point. G not jointly convex in (μ,v) (Hessian
   indefinite;332/1000 midpoint violations). w5 earlier G used wrong
   L=.5888626 (ln1/u1) giving wrong ΣG=.025096188 and retracted; correct
   L=ln7 matches w2/w3. G values [0,.001449770685,.009806298213,
   .000440203380,0,.003922265174,0,0,0]; **ΣG=.015618537452138882**; loss
   Σ(g−G)=.011494791414697 (42.40% of actual gap).
4. **Envelope tests at baseline:** −R_J=.0208225700997304;
   **ΣG−(−R_J)=−.005204032648<0 ⇒ FAIL c=0** (cannot certify R_J≤R2).
   c0=R2/9=.0006989731963448; −R_J+c0·9=.0271133288668;
   **ΣG−threshold=−.0114947914147<0 ⇒ FAIL baseline c0.**
   **c_env=(ΣG+R_J)/9=−.000578225850<0**; R_J+ΣG=−.005204032648<0 negative/
   trivial lower bound on R2 (actual R2 .006290759). Mean+variance marginals
   alone insufficient; higher moments/support/full EC distributions needed.
5. **Flattening (w4,w5):** 14,042 evaluations (162 single edits/41 hitting;
   5000 random perms;3000 perm gap swaps;1000 random shears;2500 shear gap SA;
   2500 full gap SA). Best R2 baseline .006290758767; R2_lower_than_baseline_
   count0; negative_R2_count0; gap_lower_than_baseline_count1. **Best gap
   .017078442202** at shear φ=[[1,5],[3,3],[4,1]] rows [[4,5,0,2,5,1,1,3,4],
   [5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],A/D33,E2.534639520717,
   target1.492554432836,C_full.197507888236,EC[.665230240,.835271315,
   .617637758,1,1,1,.587847183,1,1],gaps[0,.002328932,.014749511,0,0,0,0,
   0,0],gap_sum.017078442202; **but R_J+.108207721679,R2+.125286163881,
   R_phi+.483797849567,Rfull+.129422322167** — gap lowered .010035 but R2
   much worse. Baseline remains best R2. Known Rphi-min perm[6,1,0,2,3,4,5,
   7,8]: R2.261294197,RJ.169364809,Rphi.464045191,gap.091929389 (high gap).
   w5 independently verified best gap candidate hitting/K343/D33/values.
6. **w5 final audit:**pass:true,audit_complete:true; discrepancies: its own
   earlier G L-error retracted/corrected; w1_Yidist erroneous uncorrected,
   do not use. Verified baseline moments, correct G/sharpness,ΣG
   .015618537452,both tests fail,w4 candidate. Float64 finite sums; no exact
   interval/rational certificate.

## REMAINING BLOCKERS

### B1. Marginal mean+variance envelope fails
ΣG=.015618537452 is below −R_J=.0208225700997 by .00520403 and below
−R_J+c0n=.027113328867 by .01149479; c_env=−.00057822585<0. The envelope
proves only R2≥−.005204<0 (trivial), not positive c. Fails c=0 and c0.

### B2. Envelope loss from higher moments/support
Actual Σg=.027113328867 vs ΣG=.015618537452; loss .011494791415 (42.4%).
Actual C_i laws interior 2–3 atoms no C=1/7 endpoint mass; variance extremizer
uses tiny mass at endpoint Y=L, overestimating E[e^{−Y}]? Envelope lower
min; two moments miss skewness/kurtosis/support; gaps actual larger than G.
Need higher-moment/support-aware envelopes; G not jointly convex so no
marginal convexity shortcut.

### B3. Flattening gap reduction does not lower R2
Best gap .017078442202 (<baseline .027113329) achieved with R_J+.108207722,
R2+.125286164 (worse); target drops to1.492554433. No R2-lowering move;
baseline best R2 across14,042 evaluations. No R2≤0.

### B4. Worker/data issues/exactness
w1_Yidist invalid output (negative Y means, EC>1) not corrected; correct
distributions from w2/w3/w5 only. w5 earlier G used wrong L and was retracted/
corrected. All float64 finite sums; no exact interval/rational certificate;
no exhaustive proof R2>0 or higher-moment bound all-n. No finite-only Θ
claim; corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker to carry forward
> **Sharp mean+variance Jensen-gap envelope FAILS at n9 R2 shear: ΣG=
> .015618537452 < −R_J=.020822570100 (margin −.00520403) and far below
> −R_J+c0n=.027113328867 (margin −.01149479); c_env=−.00057823<0; lower
> bound R_J+ΣG=−.005204<0 trivial. Actual gaps .02711333 exceed envelope
> due to higher moments/support (loss42.4%). Flattening lowers gap to
> .01707844 but R2 rises to .12528616; baseline remains best R2. w1_Yidist
> output invalid; w5 L-error corrected. Mean+variance marginals insufficient
> to certify positive c; need higher-moment/support bounds.**
