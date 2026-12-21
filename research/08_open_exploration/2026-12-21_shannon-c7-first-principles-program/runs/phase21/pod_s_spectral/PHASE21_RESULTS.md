# Pod S — PHASE 21 RESULTS (task-132, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase21/pod_s_spectral/`. **Status:** Phase-21 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..20 inputs read-only.

**Task:** actually assemble and solve the 586-orbit degree-3 Handelman LP (or
sparse Gram SDP) for Q_{C0*}≥0 on P3; solve; verify exact/rational certificate
or extract rigorous dual/separation; if infeasible, report max feasible/dual.

**Verdict:** **The full 586-orbit degree-3 orbit-sum Handelman LP is
INFEASIBLE** on sampled P3 face points, independently w1 and w2; **rank of the
586 orbit-sum restrictions is 137** (449 dependencies), with HiGHS status
Infeasible and explicit **Farkas dual/separation**: w1 b·y=−.002835554827<0,
min Aᵀy≈−1.7e−18; w2 independent q·y=−.001307884884<0, min Aᵀy≈−8.7e−19.
w2 rounded rational dual y/1000 has **q·y=−.001223983704<0** and
**min Aᵀy=+1.184395e−9>0** (strict sign pattern), with interval-error
sufficient bounds eps_q<1.13053378e−5, eps_A<1.09396780e−11; w5 independently
recomputed the sign pattern on saved A140×586,q,y. **Max feasible uniform
slack t*=−.361498095487** for A c+t·1=q,c≥0; **minimax residual
s*=2.181555022×10−5**; sign(y) fails (min Aᵀy=−4). **No exact
rational/algebraic/interval proof** of infeasibility yet (A,q are float64
sample evaluations; w5 flags numerical-only caveat), but robust independent
numerical obstruction. **No Q_{C0*}<0 counterexample found** (w3 min
+.002224761133 at H/p_outer; H first-order min +2.5146266578; SLSQP no
negative). Thus degree≤3 symmetry-reduced Handelman certificate does not
exist; higher degree/nonlinear or other certificate needed. No proof of
R_full≥0; no finite-only Θ claim.

---

## 1. Full586 orbit data and rank (w4, w1, w2, w5)

- G=F7³⋊(C2³⋊S3), order16464. All monomial orbits degree≤3 generated:
  counts **[1,1,20,564] = 586**; orbit-size sums **[1,343,58996,6784540]**
  equal raw monomial counts (nonconstant total6,843,879). Full reps/sizes and
  member lists saved by w4 (`orbits_degree0123_reps_sizes.json`,
  `orbits_degree0123_members.json.gz`).
- Orbit-sum evaluation matrix on random P3 face points: **rank 137** (w4 at
  600 points tol1e−10; svmax34.79262, svmin1.71e−19; 121 at tol1e−7);
  w1 train180 rank137 (svmax19.0567,svmin1.676e−17); w2 A140×586 rank137.
  ⇒ 449 dependencies among 586 orbit sums on P3 affine face (dim218), from
  face ideal W3p=M1 and degree≤3 relations. Coeffs of L_{C0*} nonunique;
  w4 least-squares residual7.3e−14 with 296 negative/290 positive coeffs is
  NOT a certificate.
- w1 full586: M_train180 (+40 held-out); HiGHS LP c≥0, Ac=b status2
  Infeasible. Farkas y length180: **b·y=−.002835554826845<0**,
  min Aᵀy=−1.7347e−18 (float zero), ||y||₂=11.825858, ||y||₁=149.4145,
  entries∈[−1,1]. w1 A,b not persisted; exact re-verification not done.
  Restricted41-var attempt (rank21) also infeasible; superseded.
- w2 independent full586: A140×586, q range [1.2514463017588375,
  1.2658222974420497] (boundary-near random positive samples; normalized L
  much larger than near-H points). LP rank137, HiGHS infeasible. Farkas raw:
  q·y=−.001307884884198529, min Aᵀy=−8.673617e−19, ||y||₂? w5=9.8982,
  ||y||₁=108.2677424. **Rounded y/1000** (`03_farkas_round.json`,
  max|y|=1, ||y||₁=108.266): q·y=**−.0012239837042946622<0**,
  min Aᵀy=**+1.1843951790732696e−9>0**. Interval bound: if exact
  Ã,q̃ entrywise errors eps_A,eps_q satisfy
  eps_q<|q·y|/||y||₁=1.13053378e−5 and
  eps_A<min(Aᵀy)/||y||₁=1.09396780e−11, same y certifies exact sampled
  infeasibility. Double precision expected well within (~1e−12); sample
  points/q floating, so robust numerical not formal exact certificate.
  sign(y) fails min Aᵀy=−4.
- w5 re-audit **pass:true, audit_complete:true, discrepancies empty**
  (numerical-only caveat): independently recomputed w2 raw/rounded Farkas
  signs and rank137; w1 signs consistent but matrix not persisted; w4 orbit
  data consistent; w3 no negative Q.

## 2. Infeasibility, max feasible and duals (w2 + lead)

- Exact equality `A c+t·1=q`, c≥0, max t: **t*=−.36149809548683476**
  (finite optimum; infeasible for t≥0). Underfit `A c+t1≤q`: t*=1.2514463018
  (trivial c=0). Overfit `A c−t1≥q`: unbounded.
- **Minimax residual** min_{c≥0} max_i |(Ac)_i−q_i|: **s*=2.18155502236e−5**.
  Lead independently recomputed same s* from saved w2 A140,q140. No exact
  nonnegative fit; best uniform error2.18e−5>0.
- Degree2 orbit LP (22 vars) also infeasible (Farkas q·y≈−.86952696);
  superseded.
- Farkas dual is a dual/separation certificate for the sampled LP: Aᵀy≥0,
  b·y<0 (sign convention) proves no c≥0 matches sample values; it is NOT
  an explicit p∈P3 with Q<0. No such point found (below).

## 3. Counterexample / local search (w3, w4, lead)

- Q_{C0*} known values: H **.002224761133**, p_outer **.002224761133** tie,
  H×H .150591718695, uniform3 .856718363490, p1³ .607570691353,
  p1⊗p2 .463269210799; p1 .013350214758,p2 .161684483225; w4 C0* values
  consistent (H .002224737484,p_outer .002224811201).
- w3 H tangent LP min∇Q(H)·d=**+2.514626657775>0** (HiGHS, max|Ad|7.3e−13);
  H first-order optimal all feasible P3 tangent directions; along d_H Q
  increases .002476(t1e−4)→.117007(t.05).
- w3 SLSQP multistart: H stays .002224761; uniform stays .856718; random
  vertex1 descends to .270833254 (>>H); 3 remaining starts not completed.
- Phase19 random vertices/mixtures/coset lines all positive at C0*; lead
  p_t n6 ray L positive (.150687,.151492,.154239,.088448,.002224808).
- **No Q_C0*<0 point, no explicit separating direction/counterexample.**
  Absence of degree≤3 Handelman certificate is not a Q<0 counterexample;
  Q_C0*/R_full positivity remains open.

## 4. Status / gaps

**Established/verified:** full586 orbit data; rank137; degree≤3 invariant
orbit-sum Handelman LP infeasible numerically with Farkas dual and rounded
rational strict sign pattern on saved w2 samples; minimax residual
s*=2.181555e−5; max uniform slack t*=−.3614981; degree2 also infeasible;
no Q<0 counterexample; H first-order min.
**Not established:** exact rational/algebraic/interval proof of the sampled
infeasibility (floating A,q; error tolerances given but not rigorously
bounded); degree4+ Handelman / sparse Gram SDP not attempted; no proof
Q_C0*≥0 or R_full≥0; no global bound; no finite-only Θ claim. Corridor
unchanged.

## 5. Files

`PHASE21_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_handelman_assemble/`,
`w2_gram_or_dual/`, `w3_counterexample_check/`, `w4_orbit_assembly/`,
`w5_phase21_audit/`.
