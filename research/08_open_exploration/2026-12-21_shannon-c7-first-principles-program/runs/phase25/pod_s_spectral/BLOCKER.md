# Pod S — Phase 25 BLOCKER (task-143, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: higher-level/module-degree SOS, degree≥5 Handelman,
denominator/multiplier, or other rigorous P2 certificate for Q_C0*≥0; report
solver status/certificate or exact obstruction. No finite-only Θ claim.

## VERIFIED / STATUS

1. Corrected P2 base (w3,w4,w5): C0=.404881748688; uniform u=1/49 satisfies
   Wu=θ^-2 1 residual≤3.9e−16; values p2 Q.161684456312
   (C.612973525,T.228518858,Rfull.260914676); p1² .384305579362
   (C.503727011,T.275720995,Rfull.409999807); uniform .959181065323
   (C.131764601,T.619539452,Rfull1.407198822); w4 support23 vertex
   .159996678354 (C.570917272561,T.334079562499,Rfull.226431399>0). All
   positive, w4 vertex<p2, no Q<0. w3 A_w1=A_w4 exact; L maxdiff2.06e−11;
   random poly error1.79e−13.
2. **No certificate obtained.** w1 d5: generated 7,639 orbits,2,869,685 raw
   members (deg5; sizes sum verified, saved npz/meta), but by finalization
   no assembled 80+20 sample LP matrix/solver status/objective/Farkas/dual/
   certificate; assembly heavy/pending/timeout. No feasibility claim.
   w2 level2 extension L=σ0+Σp_iσ_i+Σ_{i<j}c_ij p_i p_j (c≥0,50 blocks25×25):
   17,426 vars,2,925 constraints,A_aug2925×17426,nnz764070; SCS
   eps1e−7 max_iters100000 **timed out ~120s killed; no status/objective/
   gap/Gram/min eig/residual/rational cert/Farkas**. No feasibility claim.
   Denominator Q*D SOS/G2 symmetry blocks/higher module not attempted.
3. **Concavity evidence (w3):** corrected cubic L tangent Hessian
   BᵀH_L(p)B at 104 sampled true-P2 points: uniform [−36.731,−22.109],
   p2 [−59.906,−5.940], p1² [−66.514,−4.173], w4 [−63.226,−4.219],100
   random vertices min −66.280,max −3.765,0/100 positive. Hessian affine in p;
   if NSD at all vertices then concave and global min at vertex. **Not a
   proof**: no all-vertex Hessian certificate/exhaustive vertex list. Route:
   certify −BᵀH(p)B≽0 for all p∈P2 or enumerate all vertices and use
   affineness; exact vertex lower bound.
4. w4 degree/field: G2 orbits exact d0..6 [1,1,10,73,808,7639,67224];
   cumulative cols d5=8532,d6=75,756; raw5=2,869,685,raw6=25,827,165. u1
   minpoly u³−2u²−u+1=0,discr49; coefficients in cubic field but ln terms
   need interval enclosures; margin .16 vs coeff range[−59.691,65.949]
   demands fine denominator/PSD margin. No feasible Gram/c to reconstruct.
5. w5 re-audit **pass:true,audit_complete:true** (early false superseded),
   discrepancies empty with no-cert/timeout/concavity-evidence caveats:
   corrected base verified; w1 d5 orbit data consistent but no LP matrix/
   status; w2 level2 sizes/timeout no result; w3 negative Hessian at104
   sampled points evidence only; w4 counts/minpoly. **No Phase25 certificate,
   no solved identity, no exact Farkas/obstruction, no Q<0 candidate.**

## REMAINING BLOCKERS

### B1. No higher-degree certificate solved
d5 Handelman orbit data ready (7639 cols; total7,639+893=8,532 columns) but
LP assembly/solver not completed/no status; d6 67,224 cols planned not
attempted. Level2 SOS assembled but SCS timed out~120s no result; no
solver status/objective/Gram/dual. Need bounded-efficient assembly/solver,
symmetry reduction/G2-invariant Gram blocks, warm starts/other solver, or
column generation.

### B2. No exact/rational/interval certificate or dual
No feasible Gram/c to rationalize/round; no exact rational/algebraic/interval
certificate; no Farkas dual for Phase25 extensions; u1 cubic field + ln
intervals; coefficient cancellation range59.7 vs margin.16 → reconstruction
needs fine denominator/PSD margin. Exact obstruction not extracted.

### B3. Concavity route unproved
All104 sampled tangent Hessians strictly negative → strong evidence L
concave on P2; to prove need NSD of affine Hessian at all vertices (or
all-p SDP/interval bound); vertices not exhaustively enumerated. If proved,
global min at a vertex; still need exact/rigorous lower bound at vertices
(sampled min w4 vertex .159996678354>0). No Q<0 found.

### B4. Denominator/multiplier/other variants
Q*D SOS, denominator SOS, G2 symmetry-reduced blocks, higher module degree,
other rigorous P2 certificates not attempted/completed.

### B5. Lift/Θ
Any P2 certificate lifts only products P2⊗P1/tensor powers, not active
nonproduct H/P3/P6 (margins .0022247); no finite-only Θ claim. Corridor
unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker to carry forward

> **No Phase25 certificate: level2 SOS extension (17,426 vars) SCS timed out
> ~120s no status/Gram; degree5 Handelman orbits ready (7,639 orbits/
> 2.87M members) but LP assembly/solver not completed/no status. Strong new
> concavity evidence: tangent Hessian strictly negative at all104 sampled P2
> points (random vertices 0/100 positive). Proving all-vertex NSD would make
> global min at a vertex; exact vertex bound still needed. No Q<0; all
> sampled positive min .159996678. Need efficient solve/symmetry reduction
> or concavity proof; no finite-only Θ claim.**
