# Pod S — PHASE 23 RESULTS (task-137, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase23/pod_s_spectral/`. **Status:** Phase-23 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..22 inputs read-only.

**Task:** build an exact/rational SOS/Handelman/SDP certificate for Q_{C0*}≥0
on n=2 u1 face P2 (dim24,49 vars); verify; if possible examine lift to P3; if
not extract dual/separation.

**Verdict:** **NO certificate was obtained.** P2 symmetry-reduced orbit-sum
Handelman LP is **infeasible at degree3 and degree4** (w1): d3 85 cols,
rank12, Farkas b·y=−.1651191083, max slack −.2008263638; d4 893 cols,
rank81, Farkas b·y=−.001371775247, max slack −.0128443783, with
**rational-rounded y/1000** giving b·y=−.000182585974<0 and
minAᵀy=+1.25660713e−8>0 on stored floating A,b (A,b saved; exact interval
certification not done). d5+ not attempted. w2 quadratic-module SOS SDP was
assembled (50 blocks25×25,16,250 Gram vars,2,925 constraints,nnz391,950) but
not solved; **its parametrization is INVALID for P2** (uses u=uniform with
B=null_space(W₂), so W₂p=θ²/49·1=.22463·1 instead of θ^-2·1=.090852·1;
w2 reported L values differ from true P2: uniform1.2349 vs .95918; p1² .5070
vs .38431; p2 .2634 vs .16168). w2 gives no certificate/dual and its A_sos
is for the wrong affine subspace—do not use. P2 sampled minimum is **NOT p2**:
w4/w5 support23 LP vertex gives **Q=.159996678354** (C0 w4; .159996699828
at C0 w3), below p2 .161684456/.161684483; R_full=.226431399>0. p2 is strict
first-order local min on P2 boundary (feasible tangent LP min∇Q·d=+1.697155891).
No Q<0/R_full≤0 point found. w5 audit pass true,audit_complete true with
baseline correction and numerical-only/no-certificate gaps (w5 audit predates
w2's final invalid JSON; w2 flagged here). **P2 proof cannot lift to nonproduct
P3/P6**: only products P2⊗P1 (dim2+24=26) vs P3 dim218; H, p1⊗p2, p1³,
p_outer are non-products; P2 margins much larger; active P3 H margin
.00222476 untouched. No finite-only Θ claim.

---

## 1. True P2 face and values

P2: W^{⊗2}p=θ^-2 1, p≥0, sum1; 49 vars, rank W^{⊗2}=25, affine dim24;
symmetry G2=F7²⋊(C2²⋊S2) order392; orbit counts degree0..3 [1,1,10,73]
(degree4 808; cumulative d3=85,d4=893).
- C0*=.404881748688 (w1/w4) or .404881769889 (w3); normalized
  L=1−lnC0−C_full/C0−target.
- Known values (w3 C0*): p2 Q=.161684483225, C=.612973525,T=.228518858,
  R_full=.260914676,support21; p1² Q=.384305592146,C=.503727011,
  T=.275720995,R_full=.409999807,support25; uniform2 Q=.959181030001,
  C=.131764601,T=.619539452,R_full=1.407198822,support49.
- **w4/w5 lower vertex (support23):** Q_C0*=.159996678354 (w4 C0;
  .159996699828 w3 C0), C=.570917272561,T=.334079562499,
  R_full=.226431399003>0, p≥0,sum1,support23, W²p−θ^-2 1 residual1.25e−16;
  saved w5 `outputs/w4_min_vertex_p.npy`. **p2 is not sampled minimum.**
- w4 300 random LP vertices supports23:14,24:47,25:239; min Q=.159996678
  (support23), max .482186946; all positive. w3 300 vertices Q range
  .181451642–.441192047 (different sample; min support23 Q=.223077114);
  300 mixtures .195562616–.959163825; 9 SLSQP starts (p2,p1²,uniform and
  six random vertices) finals .20833341,.34637188,.27702062,.19417568,
  .18467789,.22576004; none below p2. No Q<0/R_full≤0.
- p2 boundary local: feasible tangent-cone LP min∇Q(p2)·d=**+1.697155891>0**
  (HiGHS optimal), strict first-order local min; unrestricted tangent Hessian
  has 24 negative eigenvalues (boundary blocks negative directions needing
  p_i<0 outside support). p1²/uniform stationary in SLSQP.
- Phase0 n2 nonlinear u1 vertex p2/candidate; exact rational/algebraic p2
  value not established (numeric vertex).

## 2. Handelman LP results (w1)

Orbit data G2 order392: degree0..4 counts [1,1,10,73,808];
raw members deg2 1225,deg3 20825,deg4 270725.
- **Degree3:** 85 orbit columns; M_train300 (+120 held-out positive face
  samples); rank_train=12; svmax24.6845,svmin3.09e−18; HiGHS status2
  **Infeasible**. Farkas min b·y=−.165119108289<0, minAᵀy=−3.64e−17,
  ||y||2=17.15337; max slack `max t, Ac+t·1=b` = **−.200826363833**.
- **Degree4:** 893 orbit columns; M_train300+120; rank_train=81;
  svmax24.684536,svmin4.77e−19; HiGHS status2 **Infeasible**. Farkas
  b·y=−.00137177524748<0,minAᵀy=−1.0842e−18,||y||2=15.920124; max slack
  **−.0128443782701**. **Rational-rounded y/1000:** b·y=−.000182585974041<0,
  minAᵀy=+1.25660712593e−8>0 on stored floating A,b (rounding diff ≤.000477);
  A,b saved `n2_d4_data.npz`; y_num in JSON. This certifies sampled
  infeasibility on stored A,b; no exact interval certification.
- Thus no degree≤4 orbit-sum Handelman certificate (nonnegative c on orbit
  monomial restrictions) on these sample points; degree5+ not attempted.
  Necessary conditions for exact identity; not a Q<0 point.

## 3. w2 SOS SDP — INVALID face / no result

w2 built p=u+Bz with u=uniform(1/49), B=null_space(W2) (NOT affine solver for
W2p=θ^-2 1). Hence W2p=W2u=θ²/49·1=.224629...1, not θ^-2 1=.090852...1.
w2's reported numeric P2 samples (uniform L=1.23490206,p1²=.50701297,
n2min=.26338492,random range[.34812,.61847]) therefore do not match true P2
(w1/w3/w4/w5: uniform .95918107,p1² .38430558,p2 .16168448); its SDP is for
the wrong affine subspace. SDP assembled 50 PSD blocks25×25,16,250 Gram vars,
2,925 identity constraints, A_sos shape2925×16250,nnz391,950; CLARABEL/SCS
had not returned after ~45s and was stopped; **no solver status/objective/
gap/Gram matrix/eigenvalue/residual/rational certificate/Farkas dual.**
No certificate claim from w2; A_sos/Lcoeff not usable for P2.

## 4. Lift assessment (w4)

Exact tensor identities C_full(p⊗q)=C_full(p)C_full(q), T additive, R_full
additive, R_J/R2/Rφ additive. A P2 proof extends to products P2⊗P1 (dim2+24
=26) within P3 and tensor powers P2⊗P2, etc; **not** to nonproduct P3/P6
points. H n3 (support49, L=.002224737), p1⊗p2(support105,L=.4633), p1³
(support125,L=.6076), p_outer n6(support16807,L=.0022248) are not products
of P2/P1 points; P3 dim218 vs product locus dim26. P2 margins (.16–.96) are
much larger than active H/p_outer .0022247; P2 proof bypasses bottleneck and
cannot settle it. Need nonproduct P3 Handelman/SOS or cross-coordinate
inequality controlling C_full/T on nonproduct points. No P2 lift/certificate.

## 5. w5 audit

Pass:true, audit_complete:true. **Baseline correction:** p2 not sampled P2
minimum; w4 random LP vertex support23 independently reproduced
(Q=.159996678354 C0 w4/.159996699828 w3; C_full=.570917272561,
target=.334079562499,R_full=.226431399003>0; residual1.25e−16). Known p2/
p1²/uniform values verified; w1 d3/d4 infeasible (d4 rank81; Farkas
b·y=-.001371775, Aᵀy≈−1.08e−18; rational y/1000 strict reported by w1);
w2 had only preparation artifacts at audit time—no result/Gram/status; now
w2 JSON exists but invalid face as flagged above; w3 300-vertex min .181452
missed lower w4 vertex; w4 300 vertices min .159996678; no Q<0 candidate.
No actual P2 certificate; numerical only except w1 rational rounded Farkas on
stored floating A,b; no finite-only Θ claim.

## 6. Status / gaps

**Established:** no degree3/4 Handelman certificate (infeasible with dual);
no solved SOS SDP (w2 invalid face/no result); P2 sampled min support23 vertex
.159996678 below p2 .161684, all positive; p2 strict first-order local min
(+1.6972) but unrestricted Hessian indefinite; no Q<0/R_full≤0; P2 proof
would not lift to nonproduct P3/P6. **Open:** actual certificate degree5+
Handelman or valid P2 SOS SDP; exact rational/algebraic certificate; global
P2/P3 nonproduct proof; lift; no finite-only Θ claim; corridor unchanged.

## 7. Files

`PHASE23_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_p2_handelman/`,
`w2_p2_sos_sdp/`, `w3_p2_global/`, `w4_p2_lift_theory/`,
`w5_phase23_audit/`.
