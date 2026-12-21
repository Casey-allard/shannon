# Pod S — Phase 20 BLOCKER (task-130, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: actual symmetry-reduced SOS/Handelman certificate for
Q_{C0*}≥0 on P3 (pH+Bz,p≥0); sparse truncated Gram/constraints, exact rational
reconstruction or rigorous dual gap; if no cert, explicit separating
direction/counterexample. No finite-only Θ claim.

## VERIFIED in Phase 20

1. Normalized Q_C0=1−lnC0−C_full/C0−target; correct C_full, target=Ea ln.
   C0*=.404881769889 (w3) / .404881748688 (w4). Values at w3 C0*: H
   .002224761133, p_outer .002224761133 tie, H×H .150591718695, uniform3
   .856718363490,p1 .013350214758,p2 .161684483225,p1³ .607570691353,
   p1⊗p2 .463269210799. w4 C0*: H .002224737484(min),p_outer .002224811201,
   H×H .150591726362,uniform3 .856718409642,uniform6 .039891620638,
   p1³ .607570697476,p1⊗p2 .463269206900. At C0=C_H: H .081251211089,
   H×H .043366981304,uniform3 .520614818150,p_outer −.357164874894
   (C0 choice; R_full>0). C0=1: H −.03788423,H×H−.2456384,p_outer−.87615665.
   w1 correction: earlier "no fixed C0 works globally" based on C_H/arbitrary
   Cstar; wrong—C0* makes known five positive (H min,p_outer near active).
   Lead p_t n6 L at C0*: .001 .1506874,.01 .1514915,.1 .1542393,.5 .0884482,
   1 .002224808 positive; H×H .150591726.
2. w3 H first-order LP: feasible tangent cone {d∈kerA:d_out≥0}, sum outside=1;
   analytic grad; **min ∇Q(H)·d=+2.514626657775>0** HiGHS optimal, max|Ad|
   7.3e-13; H first-order optimal all feasible P3 directions. Along
   minimizer d_H (saved, residual≤3.6e-14): t1e-4 Q .00247618/Rfull .08138961;
   .001 .00473492/.08263568;.003 .00972845/.08540803;.01 .02692572/.09514436;
   .02 .05074341/.10912875;.03 .07368885/.12317768;.05 .11700703/.15135701
   increasing. w4 H→uniform L rises:1e-5 .00224629,1e-4 .00244026,.001
   .00437839,.01 .02360440,.1 .200738,1 .856718.
3. w1 SLSQP at C0*: uniform .8567184096; from .99H+.01uniform .002224737469
   at H status4 boundary; random starts .23220255,.24845841,.27072820;
   30 random vertices L∈[.4456905733,.5542702565]; one infeasible ignored;
   no valid P3 negative. w2 39 candidates at C0*=.40488175 all positive; min
   H .00222473893476; uniform .856718406810;p1³ .607570697100; no negative.
   w3 Phase19 samples all positive at C0*; no SLSQP/multistart/Hessian at C0*,
   no B&B, no separating direction; n6 nonproduct mixtures C_full not
   recomputed (lead p_t from stored values positive).
4. **No actual SOS/Handelman certificate**, no rigorous dual gap, no
   separating/counterexample Q<0:
   - w1 prospective Handelman LP (not assembled/solved): p=pH+Bz,z∈R218;
     g_i=p_i≥0; degree3 ansatz Q(z)=Σ_{|α|≤3}c_α g(z)^α,c≥0; G=F7³⋊
     (sign flips×S3) order16464; Burnside monomial orbit counts degree0..3
     [1,1,20,564], cumulative **586 nonnegative orbit variables** vs~6.8M
     nonsymmetric. Not done: expanding orbit sums in invariant z basis/
     matching Q; no LP/SDP run; no objective/status/gap/dual.
   - w2 sparse Gram/SDP not run: P3 dim218,rank125,343 ineq; Q cubic→quartic
     homogenize; degree2 monomials in343 vars 59,340; dense Gram symmetric
     entries1,760,647,470; translation F7³:174 monomial orbits=1 trivial+173
     regular copies ⇒ invariant Gram342 blocks173+1 block174=5,162,667
     invariant quadratic variables; hyperoctahedral blocks not built; no
     sparse SDP run. Handelman degree3 LP monomials C(346,3)=6,843,880 not
     attempted; p_i≥0 multipliers not built; primal/dual None,gap None,no
     PSD/rational cert,no infeasibility proof.
   - w4 symmetry counts: G order16464; ambient monomial orbits d0..6
     1,1,20,564,38276,2,501,992,143,834,916; cumulative≤4=38,862 (before
     affine ideal reduction, smaller not computed). Symmetry alone
     insufficient; no invariant SOS/Handelman SDP built; near-tight H/p_outer
     margins force affine ideal/face/KKT reduction.
5. w5 audit pass true discrepancies empty with SOS/p_t gaps flagged; no
   certificate outputs from w1/w2 to audit at audit time; no w3/w4
   counterexample at audit time; known values verified; no proof claim.

## REMAINING BLOCKERS

### B1. Actual certificate not built
No assembled/solved 586-variable Handelman LP or sparse Gram SDP; no
objective/status/gap/PSD/rational certificate/infeasibility proof. Need:
assemble invariant orbit sums in z basis and match Q; solve LP/SDP with
psd/rational verification; or sparse block Gram with p≥0 multipliers.
Symmetry reductions known but not implemented to a solver.

### B2. No rigorous dual/separation/counterexample
No Q_C0*<0 point found (known/random/coset/p_t/ray positive; H first-order
min +2.5146; min .00222476 at H/p_outer). No explicit separating direction
or dual certificate. If Handelman/SDP infeasible, extract dual/separation;
if feasible, verify exact identity/nonnegativity. Actual R_full remains
positive tested; Q<0 would refute tangent route only.

### B3. Global/second-order/n6 gaps
No SLSQP/multistart/full Hessian at C0* on P3; no interval B&B global lower
bound; no n6 nonproduct C_full/target recompute for mixtures/p_t (lead
stored p_t values positive); narrow H/p_outer margins .00222476 force
near-tight certificate. H first-order only, not second-order/global proof.

### B4. Known-benchmark correction/C0
C0=C_H fails n6 p_outer/uniform known; C0=1 fails H; C0* makes known five
positive (H min, p_outer near tie). C0* only known maximin, not global;
w1 earlier global-no-C0 statement corrected.

### B5. No Θ claim
Corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; no global
Q≥0/R_full≥0 proof; no uniform c n bound; no finite-only Θ claim.

## Single most important blocker to carry forward

> **Actual SOS/Handelman certificate for Q_{C0*}≥0 on P3 is still unbuilt:
> only a 586-orbit-variable degree-3 Handelman LP (assemble/match in z basis,
> solve) or sparse Gram SDP (invariant Gram 5,162,667 vars before further
> hyperoctahedral blocks) is formulated; no SDP/LP run, no dual gap. No Q<0
> counterexample either: H is first-order optimal with min derivative
> +2.5146; known/random/p_t samples positive, min +.00222476 at H/p_outer
> tie. Need actual solver certificate or explicit separating direction.**
