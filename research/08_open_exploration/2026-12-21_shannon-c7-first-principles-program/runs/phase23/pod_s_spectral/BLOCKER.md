# Pod S — Phase 23 BLOCKER (task-137, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: build exact/rational SOS/Handelman/SDP certificate for
Q_C0*≥0 on P2 (dim24,49 vars); verify; examine lift to P3; if not extract
dual/separation. No finite-only Θ claim.

## VERIFIED in Phase 23

1. P2: W²p=θ^-2 1,p≥0,sum1; N49,rank W²=25,face dim24; G2 order392;
   orbits degree0..4 [1,1,10,73,808] (cum d3=85,d4=893). Known C0*=
   .404881748688(w1/w4) or .404881769889(w3). Values: p2 Q .161684483225
   (C .612973525,T.228518858,Rfull.260914676,support21); p1² Q.384305592146
   (C.503727011,T.275720995,Rfull.409999807,support25); uniform2 Q
   .959181030001 (C.131764601,T.619539452,Rfull1.407198822,support49).
2. **Correction: p2 not sampled minimum.** w4/w5 support23 LP vertex:
   Q=.159996678354 (C0 w4)/.159996699828(w3); C=.570917272561,
   T=.334079562499,Rfull=.226431399003>0; p≥0,sum1,support23,W²p−θ^-2 1
   residual1.25e−16; saved w5 w4_min_vertex_p.npy. w4 300 random vertices:
   supports23:14,24:47,25:239,minQ.159996678,max.482186946 all positive.
   w3 300 vertices different sample range.181451642–.441192047,300 mixtures
   .195562616–.959163825,9 SLSQP starts finals .18467789–.34637188≥p2,
   missed lower w4 vertex.
3. p2 strict first-order local min on P2 boundary: feasible tangent-cone LP
   min∇Q(p2)·d=+1.697155891>0 HiGHS optimal; unrestricted tangent Hessian
   24 negative eigenvalues (directions need negative mass outside support,
   infeasible). p1²/uniform stationary SLSQP. No Q<0/R_full≤0.
4. **Handelman d3/d4 INFEASIBLE (w1):** d3 85 cols,M300+120,rank12,
   svmax24.6845,svmin3.09e−18; HiGHS status2; Farkas b·y=−.165119108289,
   minAᵀy=−3.64e−17,||y||2=17.15337,max_t=−.200826363833.
   d4 893 cols,M300+120,rank81,svmax24.684536,svmin4.77e−19; status2;
   Farkas b·y=−.00137177524748,minAᵀy=−1.0842e−18,||y||2=15.920124,
   max_t=−.0128443782701. **Rational y/1000:** b·y=−.000182585974041<0,
   minAᵀy=+1.25660712593e−8>0 on stored A,b (A,b saved n2_d4_data.npz;
   rounding diff≤.000477); sampled-infeasibility cert on stored floating
   A,b, no exact interval certification. No degree≤4 orbit-sum Handelman
   certificate; d5+ not attempted.
5. **w2 SOS SDP invalid face/no result:** p=u+Bz, u=uniform1/49,
   B=null_space(W2) ⇒ W2p=θ²/49·1=.224629...1, NOT θ^-2·1=.090852...1.
   w2 numeric samples (uniform L1.23490206,p1².50701297,n2min.26338492,
   random[.34812,.61847]) inconsistent with true P2; its A_sos not usable.
   SDP assembled50 blocks25×25,16250 Gram vars,2925 constraints,A shape
   2925×16250,nnz391,950; CLARABEL/SCS not returned after~45s stopped;
   no status/objective/gap/Gram matrix/eigenvalue/residual/rational cert/
   Farkas dual. No certificate claim from w2.
6. **Lift (w4):** C_full multiplicative,T/R_full additive; P2 proof extends
   only to products P2⊗P1 (dim26) within P3 and tensor powers; NOT to
   nonproduct P3/P6 (H support49 L.002224737,p1⊗p2 support105 L.4633,p1³
   support125 L.6076,p_outer n6 support16807 L.0022248). P3 dim218 vs product
   locus26; P2 margins .16–.96 much larger than active H/p_outer .0022247;
   P2 proof cannot settle obstacle. Need nonproduct P3 Handelman/SOS or
   cross-coordinate inequality.
7. **w5 audit:** pass true,audit_complete true. Baseline correction p2 not
   sampled min; w4 support23 vertex independently reproduced Q=.159996678354/
   .159996699828,Rfull.226431399>0. Known values verified; w1 d3/d4 infeasible
   (d4 rank81; rational y strict reported); w2 at audit only prep artifacts
   no result/Gram; now w2 JSON exists but invalid face flagged here; w3 missed
   lower vertex; w4 min .159996678; no Q<0 candidate. No actual P2 cert;
   numeric only except w1 rational rounded Farkas on stored A,b.

## REMAINING BLOCKERS

### B1. No actual P2 certificate
Handelman degree≤4 orbit-sum infeasible on samples (dual/Farkas); degree5+
not attempted. Valid P2 SOS SDP not solved: w2 assembled but wrong affine
face (B=null_space(W2) around uniform) and no solver result; must redo with
B nullspace of W² on affine constraint p0+Bz solving W²p0=θ^-2 1 (or use
B=nullspace(W²) and shift p0). No PSD/rational/exact certificate.

### B2. P2 global proof / sampled min
p2 not minimum; w4 support23 vertex Q=.159996678 (R_full=.226431399>0) is
lowest sampled; all known/random/SLSQP positive, no Q<0. No global proof
Q≥0 on P2; no exhaustive vertices; p2 local tangent min +1.6972 but Hessian
indefinite unrestricted; vertex lower. No exact p2/vertex algebraic value.

### B3. Exact/rational/interval certification
w1 rational y/1000 strict on stored floating A,b proves sampled
infeasibility robustly, but A,b from float sample computations; no exact
interval/rational algebraic certificate. d4 A,b saved; independent w5 exact
sign recheck could not use (audit predates/matrix not read); need interval
error bounds/algebraic u1 handling.

### B4. Lift to P3/P6 fails
P2 proof extends only products P2⊗P1/tensor powers; nonproduct H/p1⊗p2/
p1³/p_outer not covered; margins P2 large vs active .0022247; need
nonproduct P3 certificate/cross-coordinate inequality.

### B5. No Θ claim
Corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; no finite-only
Θ claim.

## Single most important blocker to carry forward

> **P2 Handelman degree≤4 is infeasible on samples (d3 rank12 Farkas
> b·y=−.1651; d4 rank81 Farkas b·y=−.001372, rational y/1000 strict
> b·y=−.0001826,minAᵀy=+1.257e−8 on stored A,b); valid P2 SOS SDP was not
> solved (w2 used wrong affine face B=nullspace(W²) around uniform; values
> inconsistent) so no actual certificate exists. P2 sampled min is w4
> support23 vertex Q=.159996678 (<p2 .161684), all positive; p2 local
> tangent min+1.6972. P2 proof lifts only to products, not active nonproduct
> H/P3/P6. Need degree5+/valid SOS or explicit counterexample; no Q<0 found.**
