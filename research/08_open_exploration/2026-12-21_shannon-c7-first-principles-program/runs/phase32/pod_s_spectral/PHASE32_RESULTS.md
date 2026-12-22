# Pod S — PHASE 32 RESULTS (task-165, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase32/pod_s_spectral/`. **Status:** Phase-32 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** build sharp 3-moment/skewness or atomic envelope with Y∈[0,ln3];
test whether ΣG exceeds −R_J at n9/all crystals; attempt per-level proof.

**VERDICT: THE SHARP 3-MOMENT (MEAN+VARIANCE+SKEWNESS) ENVELOPE PASSES AT
THE n9 R2 SHEAR AND CERTIFIES A POSITIVE LOWER BOUND ON R2.** With
Y_i=−ln C_i∈[0,L3=ln3=1.0986122886681098], baseline n9 K rows
[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]:
- **ΣG3=.027085087271928432** (Hermite/two-point formula, w3); actual gaps
  Σg=.027113328866836678; loss=2.824159490824596e−5 (0.104% of gap; G3
  captures99.896%). w5 conservative dual-adjusted ΣG3_adj=.02708505237420658
  (all G3_adj≤actual gaps); both pass.
- **ΣG3 > −R_J=.02082257009973354 by margin +.0062625171721948925 >0 ⇒
  PASSES the ΣG ≥ −R_J test.** R_J+ΣG3=+.006262517172>0 is a positive lower
  bound on R2 (actual R2=.006290758767).
- c3=(R_J+ΣG3)/9=**.0006958352413549881>0** (w5 adj c_env3=.0006958313638);
  actual c0=R2/9=.0006989731963447839; G3 certifies99.55% of actual c0;
  residual slack c0−c3=3.137955e−6/gap residual2.824159e−5.
- By contrast the 2-moment mean+variance envelope with L=ln3 gives
  ΣG2=.019878462866, R_J+ΣG2=−.000944107234<0 (FAILS by .000944107234);
  with L=ln7 G2 gave .015618537 (fails by .005204033). Third moment/skewness
  closes the gap.
- Per-level analytic/Hermite certificate (conditional on computed moments):
  extended Chebyshev Wronskian12e^{−y}>0, f^{(4)}=e^{−y}>0; cubic q Hermite
  interpolates e^{−y} at Gaussian nodes a,b and the remainder
  e^{−y}−q(y)=e^{−ξ}/24 (y−a)²(y−b)²≥0; q≤f; hence
  E[e^{−Y}]≥(1−p)e^{−a}+p e^{−b}; equality iff actual law supported exactly
  on {a,b} with weights{1−p,p}. All baseline nodes lie inside [0,L3]
  (max b=.570839<ln3); dense q≤f check max violation0. No rational-interval
  enclosure yet; not an all-n/uniform proof.
- Support Y∈[0,ln3]: all tested atoms n6/n9 have C_i≥.455594419>1/3
  (baseline minC=.530629349,maxY=.633691526); Ymax=.786152296<ln3;
  no violations among tested n6/n9 crystals (w1); n12 direct per-atom not
  recomputed by w1, w4 support/max scans no violation; structural proof
  C_i≥1/3 for all crystals not supplied.
- All tested crystals pass G3: n9 baseline is the unique tested crystal where
  G2(L3) fails (RJ+G2=−.000944107<0); it passes G3. All other tested crystals
  already have R_J+G2(L3)>0 (G2 shortfall negative), hence G3≥G2 also passes;
  random n6 scan647 planes has positive_shortfall_count0. See table below.
- Caveats flagged: w2 raw LP G3 slightly overestimates actual gaps at
  levels1,3 (~8e−8, dual tolerance); raw sum .027085378887 is NOT a valid
  lower bound as printed; use w3 Hermite values or w5 dual-adjusted. w4
  computes 2-moment/support envelope G(μ,v;L), not 3-moment G3. w1 Phase32
  moments corrected and match w2/w5; its `H_minus_L` field remains wrong
  (−4.9556265 vs actual .882103906111), ignore that field. w5 final audit
  pass:true,audit_complete:true. No finite-only Θ claim.

---

## 1. Baseline moments and support (w1,w3,w5 corrected)

K9 rows as above; |K|343,342 nonzero,hitting0 bad,D39,K⊥117649; E[a]=
2.801243955545724,target1.6495478150368095,C_full=.1915275531742883,
R_full=+.003175784868794,R_J=−.020822570099730,R2=.006290758767103,
R_phi=.516431574789006,H−L9=.8821039061113574. C_i∈[.530629349,1],
Y_i∈[0,.633691526]⊂[0,ln3].
| i | μ=E[Y] | var | raw E[Y²] | raw E[Y³] | κ3 central | skew γ |
|---:|---:|---:|---:|---:|---:|---:|
|0|.430449407248|0|.185286692200|.079756546829|0|0|
|1|.201015804015|.004798711299|.045206064762|.011497062500|+.000480695426|+1.446049|
|2|.510114940819|.029922283090|.290139535937|.165604549805|−.012927569734|−2.497611|
|3|.200706920045|.001457489052|.041740756806|.008975028470|+.000012313454|+.221295|
|4|0|0|0|0|0|0|
|5|.313551501677|.012613253965|.110927798169|.039946488059|−.002744899079|−1.937696|
|6–8|0|0|0|0|0|0|
C_i supports: i0{.650216817:1}; i1{.847369:.792959,.714206:.207041};
i2{1:.100206,.576242:.728516,.530629:.171278}; i3{.780327:.299345,
.795573:.164649,.847322:.536006}; i4{1:1}; i5{1:.100206,.719232:.754173,
.639961:.145621}; i6–i8{1:1}. Σμ=1.6558385738039125; Σg=.0271133288668336;
R2=R_J+Σg.

## 2. Sharp 3-moment envelope G3 and per-level proof (w3,w5)

Y∈[0,L3=ln3], f(y)=e^{−y}; given μ,v,κ3 (γ=κ3/v^{3/2}), solve
p=(1−γ/√(γ²+4))/2, d=√(v/(p(1−p))), a=μ−p d, b=μ+(1−p)d. If
0≤a<b≤L3: **G3(μ,v,κ3)=μ+ln[(1−p)e^{−a}+p e^{−b}]** (p weight at b).
Theory: {1,y,y²,y³,e^{−y}} extended T-system Wronskian12e^{−y}>0; cubic
Hermite interpolant q at a,b has f(y)−q(y)=e^{−ξ}/24 (y−a)²(y−b)²≥0, so
q≤f; E[f]≥E[q]=(1−p)e^{−a}+p e^{−b}; hence G3 is a rigorous lower bound
given the moments. Equality g=G3 iff actual Y-law is exactly the two-point
law on {a,b} with weights{1−p,p}; any 2-atom law is exact; nondegenerate
3-atom laws have strict slack. If nodes leave [0,L3], boundary
Radau/Lobatto principal representations replace formula (not needed
baseline; max b=.570839<L3). Dense-grid Hermite check max(q−f)≤0; no
rational/interval enclosure yet.
| i | μ | v | κ3 | γ | p(b) | a | b | g actual | G3 | g−G3 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|1|.430449407|0|0|—|—|—|—|0|0|0|
|2|.201015804|.004798711|+.000480695|1.446049|.207041|.165619|.336584|.002319436706|**.002319436706**|1.4e−16|
|3|.510114941|.029922283|−.012927570|−2.497611|.890289|.017353|.570839|.017281463891|**.017264762491**|1.67014e−5|
|4|.200706920|.001457489|+.000012313|.221295|.445012|.166521|.243341|.000726528389|**.000726520848**|7.54e−9|
|5|0|0|0|—|—|—|—|0|0|0|
|6|.313551502|.012613254|−.002744899|−1.937696|.847916|.048367|.361116|.006785899881|**.006774367227**|1.15327e−5|
|7–9|0|0|0|—|—|—|—|0|0|0|
Sums: Σg=.027113328866837; **ΣG3=.027085087271928432**; loss
2.824159490824596e−5 (0.104%); **R_J+ΣG3=+.0062625171721948925>0**;
margin over −R_J =+.006262517172>0; c3=.0006958352413549881>0;
c0=.0006989731963447839; c0−c3=3.137955e−6. w5 conservative dual-adjusted
G3_adj=[0,.002319426185,.017264753809,.000726511930,0,.006774360450,0,0,0],
ΣG3_adj=.02708505237420658, RJ+ΣG3_adj=.00626248227448>0,
c_env3=.0006958313638>0, all G3_adj≤actual; both pass.
w2 raw LP: G3 raw sum .027085378887, but raw values exceed actual gaps at
levels1,3 by8.7e−8/7.8e−8 and dual dense slack~−1e−7; numerical tolerance
overestimate; must be corrected downward, not valid lower bound as printed.

## 3. 2-moment/support/atomic comparisons (w3,w4)

- G2 mean+variance with L=ln7: ΣG2=.015618537452; R_J+ΣG2=−.005204033<0 fail.
- G2 with L=ln3 (Y∈[0,ln3]): ΣG2=.019878462866; **R_J+ΣG2=−.000944107234<0
  fails by .000944107234**; actual−G2=.007234866.
- G2 with observed baseline support C≥.530629349 (Lmax=.633691526):
  ΣG2=.023962102; R_J+ΣG2=+.003139532>0 (c2=.000348837) — uses
  baseline-specific support, weaker than G3 .027085087.
- Atomic exact gaps (known actual C atoms): Σg=.0271133288668358 gives
  R2 exactly but is distribution-specific, not a universal envelope.
- w4 support/max per-level L_i=ln(max support): at baseline all
  nondeterministic levels max support3, so same G2(L3)=.019878462866; no
  tighter than L3. w4 rows for other crystals G2(L3) sums/R_J:
  n6 leadK RJ+.105649,G2 .071655; n6 K* RJ−.020398,G2 .040928 (passes);
  n6 bestR2 RJ−.011569,G2 .027755 (passes); n9 bestRphi RJ+.202630,G2
  .050380; n9 phase31 bestgap RJ+.108208,G2 .012495; n12 bestRphi
  RJ+.272202,G2 .066333; n12 K6lead×2 RJ+.211298,G2 .143309; n12 K6star×2
  RJ−.040796,G2 .081857 (passes); n12 n9bestR2⊕line RJ+.060429,G2 .019878;
  n15 n6lead⊕n9R2 RJ+.084826,G2 .091533; n15 n6star⊕n9R2 RJ−.041221,G2
  .060807 (passes); H n3 RJ+.081251,G2 0. Random n6 scan647 planes:
  positive_shortfall_count0. n9 baseline is unique tested crystal failing
  G2(L3); all negative-RJ other crystals already have RJ+G2(L3)>0, so G3≥G2
  also passes. **All tested crystals pass G3**; no counterexample.
- w1 support scan: n9 baseline minC .530629; n9 bestRphi minC .455594
  (global min tested), maxY .786152<ln3; n9 orbit6/orbit5 direct, n6 lead/orbit5
  minC≥.488815; all C_i≥1/3, violation lists empty. n12 per-atom not
  recomputed by w1; w4 support rows no violation.

## 4. Per-level proof attempt/status

w3 supplies conditional per-level proof for baseline: given the computed
moments (μ,v,κ3) and nodes inside [0,L3], Hermite cubic is a global
lower-support polynomial (remainder ≥0), so E[e^{−Y}]≥two-point moment
value; summing gives R2≥R_J+ΣG3=+.006262517>0, c≥.000695835 at this crystal.
This is a valid **conditional** analytic certificate (float64 moments; dense
q≤f check; no rational interval enclosure). It is not a proof that
ΣG3≥−R_J+c n for all crystals/n: needs uniform moment/node control,
boundary-node formulas when a,b exit [0,L3], and a general relation to R_J.
G3 is nonconvex jointly; no all-n positivity proof; c3 baseline empirical;
residual slack from 3-atom levels (i2,i5) and tiny i3; 4-moment/atomic could
recover c0 but is distribution-specific. No finite-only Θ claim.

## 5. Audit (w5 final)

pass:true,audit_complete:true. Independent baseline moments match w1/w2/w5
(maxdiff≤5.3e−13 for w1; w1 H−L field still wrong −4.9556 vs actual
.882103906, ignore). Verified G3 theory/formula/sharpness, w3 exact values,
w5 conservative dual-adjusted G3 values; both pass. Flags: w2 raw LP
overestimates slightly (must correct downward); w4 is 2-moment/support G2
not G3; w1 corrected moments okay except H−L field. w1 Phase32 minC/maxY
verified; all tested C_i≥1/3. No exact/rational/interval proof; floats only.

## 6. Status/gaps

**Established:** sharp 3-moment envelope G3 on Y∈[0,ln3] via Hermite
two-point formula; baseline ΣG3=.027085087272 (conservative adj .027085052374)
>−R_J=.020822570100 with margin +.0062625; certifies R2≥+.00626252>0,
c3=.000695835; G2(L3) fails by .000944107; all tested crystals pass G3;
support Y≤ln3 holds on tested atoms (minC .455594>1/3); per-level conditional
Hermite proof valid given moments. **Open:** uniform all-crystal/all-n proof
of ΣG3≥−R_J+cn; node feasibility/boundary formulas; rational-interval
enclosure; structural proof C_i≥1/3 for all crystals; G3 nonconvex;
w2 raw overestimate corrected; w4 is G2 not G3; no finite-only Θ claim;
corridor unchanged.

## 7. Files

`PHASE32_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_moments_crystals/`,
`w2_3moment_envelope/`, `w3_3moment_theory/`, `w4_atomic_envelope/`,
`w5_phase32_audit/`.
