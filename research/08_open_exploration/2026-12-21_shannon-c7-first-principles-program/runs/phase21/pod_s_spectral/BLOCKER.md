# Pod S — Phase 21 BLOCKER (task-132, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: actually assemble/solve 586-orbit degree-3 Handelman LP
(or sparse Gram SDP) for Q_{C0*}≥0 on P3; verify exact/rational certificate or
extract rigorous dual/separation; if infeasible report max feasible/dual.
No finite-only Θ claim.

## VERIFIED in Phase 21

1. Orbit data (w4,w1,w2,w5): G=F7³⋊(C2³⋊S3) order16464; all monomial
   orbits degree≤3 counts **[1,1,20,564]=586**; orbit-size sums
   [1,343,58996,6784540]=raw monomial counts; nonconstant total6,843,879.
   All reps/sizes/members saved w4.
2. Rank of orbit-sum restrictions on P3 affine face = **137** (w4 600pts
   tol1e−10,svmax34.79262,svmin1.71e−19; w1 train180 rank137,sv19.0567/
   1.676e−17; w2 A140×586 rank137). 449 dependencies. Coeffs nonunique;
   w4 least squares residual7.3e−14 with296 neg/290 pos coeffs not cert.
3. **w1 full586 LP INFEASIBLE**: M_train180(+40 heldout); HiGHS status2;
   Farkas b·y=−.002835554826845<0,minAᵀy=−1.7347e−18(float zero),
   ||y||₂=11.825858,||y||₁=149.4145,entries∈[−1,1]. A,b not persisted so
   exact re-verification not done. Restricted41-var(rank21) also infeasible
   (superseded).
4. **w2 independent full586 LP INFEASIBLE**: A140×586,q range[1.2514463018,
   1.2658222974]; rank137; raw q·y=−.001307884884198529,minAᵀy=−8.6736e−19,
   ||y||₂=9.8982,||y||₁=108.2677424. **Rounded y/1000 rational dual**:
   max|y|=1,||y||₁=108.266; **q·y=−.0012239837042946622<0**,
   **minAᵀy=+1.1843951790732696e−9>0**. Interval tolerance:
   eps_q<1.13053378e−5, eps_A<1.09396780e−11 suffices for exact sampled
   infeasibility; double expected~1e−12. sign(y) fails minAᵀy=−4.
5. **Max feasible/dual** (w2/lead): exact uniform slack max t for
   A c+t·1=q,c≥0 is **t*=−.36149809548683476** (no t≥0); underfit
   A c+t1≤q t*=1.2514463 trivial c0; overfit Ac−t1≥q unbounded.
   **Minimax residual** min_{c≥0}||Ac−q||∞ = **s*=2.18155502236e−5**
   (lead independently same from saved A140,q140). Degree2 orbit LP
   infeasible Farkas q·y≈−.86952696 (superseded).
6. **w3 no Q<0**: known Q min .002224761133 at H/p_outer tie; H tangent LP
   min∇Q(H)·d=+2.514626657775>0,max|Ad|7.3e−13; H first-order optimal all
   feasible P3 directions; d_H ray increases .002476(t1e−4)→.117007(t.05).
   SLSQP H=.002224761,uniform=.856718,random vertex1→.270833(>>H); 3 other
   starts not completed. Phase19 samples/p_t positive. No negative Q point
   or explicit separating direction.
7. **w4 rank/orbit**: 600 positive affine face points, rank137(tol1e−10;
   121 at1e−7),svmax34.79262,svmin1.71e−19; 449 dependencies due face
   ideal W3p=M1+degree≤3 relations. Coeffs nonunique mixed signs not cert.
8. **w5 re-audit pass true,audit_complete true,discrepancies empty**
   (numerical-only caveat): independently recomputed w2 raw/rounded Farkas
   signs and rank137 on saved A140×586,q; w1 signs consistent (matrix not
   persisted); w4 orbit data consistent; w3 no negative. Strong independent
   numerical evidence degree≤3 586-orbit Handelman LP infeasible; not
   rigor-exact; absence of Handelman proof not Q<0; global Q_C0*/R_full≥0 open.

## REMAINING BLOCKERS

### B1. Exact rational/interval proof of sampled infeasibility not completed
A,q are float64 sample evaluations; rounded y/1000 strict sign margins
(q·y=−.001224,minAᵀy=+1.184e−9) plus sufficient tolerances
eps_q<1.1305e−5,eps_A<1.094e−11 make it robust but not a formal
rational/algebraic/interval certificate. Need rigorous entrywise error bounds
or exact algebraic/rational sample system (u1 algebraic) to certify Farkas
vector; w1 matrix not persisted. Still strong numerical obstruction.

### B2. Degree≤3 Handelman ansatz fails; higher degree/SDP not tried
Full586 orbit-sum representation with c≥0 impossible on sampled P3 points
(rank137). Degree4+ Handelman, coordinate-symmetry block Gram SDP, nonlinear/
non-invariant/other certificates not attempted. No proof Q_C0*≥0 or R_full≥0.

### B3. No explicit counterexample/separating direction p∈P3 with Q<0
Farkas dual separates sampled LP value cone (Aᵀy≥0,b·y<0), not a point in P3
with Q<0. w3 no negative Q (min H/p_outer .002224761133; H first-order min
+2.5146; partial SLSQP multistart all≥H; full Hessian/global not done).
Absence of Handelman certificate is not Q<0.

### B4. Maximin C0*/known margins
C0*=.404881748688(w4)/.404881769889(w3) known-benchmark maximin; H/p_outer
margins only .00222476. Other C0 or higher level not certified; C0=C_H fails
n6 p_outer/uniform known.

### B5. No Θ claim
Corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; no global
R_full≥0 proof; no finite-only Θ claim.

## Single most important blocker to carry forward

> **Full 586-orbit degree-3 Handelman LP is numerically INFEASIBLE (rank137;
> Farkas b·y<0,minAᵀy≈0; rounded rational y/1000 strict margins
> q·y=−.001224,minAᵀy=+1.184e−9; minimax residual2.18e−5; uniform slack
> t*=−.3615). No exact rational/interval proof yet (float samples), and no
> Q<0 counterexample (min +.00222476 at H/p_outer). Degree≤3 orbit-sum
> Handelman certificate ruled out numerically; need exact Farkas certification
> or higher-degree/other certificate/counterexample.**
