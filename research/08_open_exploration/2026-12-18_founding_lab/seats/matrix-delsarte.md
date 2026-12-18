# Matrix- and operator-valued Delsarte for C7: state-reduction no-go and escape tests

**Seat:** matrix-delsarte · **Task:** task-1 · **Tree:** tree-e66fae5b61591497 · **Date:** 2026-12-17
**Corridor (unchanged):** 3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= theta := vartheta(C7) = 7cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954.
**Scope:** formalize operator-/matrix-valued Delsarte candidates, test trace and scalar-direction reductions, and locate a variant that escapes a reduction. No change of the corridor is claimed.

## Answer in one paragraph

**PROVED (no-go for the operator-system Delsarte class).** For any unital operator system S, a two-point kernel F:G->S with \hat F(chi)>=0 in the operator-system order and F(x)<=-1 on all allowed nonzero differences satisfies, for every state phi on S, the scalar Delsarte inequality |A| <= 1+phi(F(0)). Hence the operator-valued dual optimum is >= the scalar Delsarte optimum; the scalar lift F=f*1 attains it. For S=M_d(C) the best bound from a feasible kernel is |A| <= 1+lambda_min(F(0)), and optimizing the trace functional gives exactly theta(G). So **no matrix-/operator-valued Delsarte relaxation of this class can give an all-n bound below vartheta(C7)** (and none over-kills C5: it returns sqrt5). This is a reduction, not a numerical guess: every scalar compression is a feasible scalar Delsarte kernel, so the scalar LP bound is the ceiling. The same statement holds for the matrix autocorrelation primal with W(0)=I_d, W|_D=0, W>=0 and \hat W>=0: its trace is a feasible scalar primitive distribution.
**NUMERICAL (escapes, but in the wrong direction).** The block-PSD theta-SDP variant (keeping a d-dimensional block at every vertex) does escape the state collapse, but its value is d*vartheta(G) on all four calibration graphs (C5, C7, C7^2, G27; d=1,2,3). Dividing by the block dimension returns theta. This is a weaker bound, not a new spectral point.
**REFUTED (as an improvement).** Partial vanishing / entrywise sign variants either still collapse by trace or scalar directions, or weaken the forbidden-box constraints and therefore cannot have a value below the full-vanishing matrix LP, whose optimum is already theta. A genuine escape would have to leave the cone/state-testable class; no such variant produced a valid all-n bound.

## 1. Scalar Delsarte calibration

Let G=Z_7^n, N=|G|=7^n, D={0,+-1}^n\{0}; a set A subset G is independent iff (A-A) intersect D = empty (equivalently x-y in G\({0} union D) for distinct x,y in A). Write \hat f(chi)=sum_x f(x) chi(x).

**Primal weight LP.** Maximise sum_x w(x) over w:G->R subject to
  w(0)=1, w(x)=0 (x in D), w(x)>=0 (x notin D union {0}), \hat w(chi)>=0 for all chi.        (P)

**Dual kernel LP.** Minimise 1+f(0) over f:G->R subject to
  \hat f(chi)>=0 for all chi, and f(x)<=-1 for every x in G\({0} union D).                  (D)

The direct inequality behind (D): if A is independent, then
  sum_{x,y in A} f(x-y) = |A|f(0)+sum_{x!=y} f(x-y) <= |A|(f(0)-|A|+1).
Also sum_{x,y in A} f(x-y) = (1/N) sum_chi \hat f(chi)|hat 1_A(chi)|^2 >= \hat f(0)|A|^2/N.
Hence |A|(1+\hat f(0)/N) <= f(0)+1, in particular |A| <= 1+f(0). LP strong duality gives (P)=(D);
numerically all equal the standard Lovasz/Delsarte theta (table below). The sign condition is on the
**allowed** differences, not on the forbidden box: this is the dual of the box-vanishing primal.

| graph | group / SRG parameter | vartheta | scalar primal LP | scalar dual LP |
|---|---:|---:|---:|---:|
| C5 | Z5, D={+-1} | sqrt5 = 2.23606797749979 | 2.23606797749979 | 2.236067977499789 |
| C7 | Z7, D={+-1} | 3.3176672073940954 | 3.3176672073940945 | 3.3176672073940954 |
| C7^2 | Z7^2, D={0,+-1}^2\{0} | 11.006915699018139 | 11.006915699018167 | 11.006915699018142 |
| G27 | SRG(27,10,1,5), alpha=6, Theta<=7 | 9 | 9 (dual LP) | 9 |

The G27 row uses the rank-3 association scheme (eigenvalues of A: 10,1,-5; those of A2=J-I-A: 16,-2,4).
All four are calibrated: they give vartheta, not a strict improvement; G27 retains its known gap
Theta(G27)<=7<9=vartheta(G27), which none of the theta-type candidates below sees.

## 2. Candidate M1: matrix-valued positive-definite Delsarte kernel (Loewner form)

**Formalisation.** Fix d>=1. A matrix kernel F:G->S^d (Hermitian d x d; symmetric real is enough) is
feasible for the dual Delsarte relaxation if
  (A1) \hat F(chi) = sum_x F(x)chi(x) >= 0 (PSD) for all chi,
  (A2) F(x) <= -I_d (Loewner) for all allowed nonzero differences x in G\({0} union D).

**Theorem 1 (state/scalar-direction reduction) [PROVED].** For every feasible F and every independent A,
  |A| <= 1 + lambda_min(F(0)) <= 1 + Tr(F(0))/d,
and the two right-hand sides are >= the scalar Delsarte optimum theta_D(G). Consequently
  inf_F (1+lambda_min(F(0))) = inf_F (1+Tr(F(0))/d) = theta_D(G),
the scalar lift F=f I_d attaining both. The same statement holds with S^d replaced by arbitrary matrix
algebras and, more generally, by any unital operator system after replacing F(x)<=-I_d by F(x)<=-1 and
lambda_min/trace by the infimum over states.

**Proof.** For a unit vector u set f_u(x)=u*F(x)u. Then \hat f_u(chi)=u*\hat F(chi)u>=0 and
f_u(x)<=-1 on allowed nonzero x, so f_u is a feasible scalar dual kernel and by the scalar optimum
1+f_u(0) >= theta_D(G). Taking the infimum over u gives |A| <= 1+lambda_min(F(0)) and
1+lambda_min(F(0)) >= theta_D(G). Taking the trace state u-index average gives
1+Tr(F(0))/d >= theta_D(G). Conversely, if f is scalar optimal then F=f I_d satisfies (A1)-(A2)
and attains equality. QED.
In particular F(0) is forced to be positive definite: F(0) >= (theta_D(G)-1) I_d. No matrix kernel
can make the right-hand side smaller than theta. This is exactly the trace/scalar-direction collapse
asked for.

**Operator systems.** If S is a unital operator system and the sign condition is written 1+F(x)<=0
(i.e. F(x)<=-1 in the unit order), then for every state phi (phi(1)=1) the scalar function phi o F is
a feasible Delsarte dual kernel. Hence |A| <= inf_{phi state} (1+phi(F(0))), and this infimum is
>= theta after optimising over F because the scalar lift is available. Complete positivity is not an escape: in Choi
form a CP constraint is a block-PSD constraint and vector states give the same scalar compressions.

## 3. Candidate M2: matrix autocorrelation primal with vanishing on the forbidden box

**Formalisation.** Let W:G->S^d satisfy
  W(0)=I_d, W(x)=0 for x in D, W(x)>=0 for allowed nonzero x, and \hat W(chi)>=0 for all chi.   (M2)
The scalar primitive distribution is w(x)=Tr(W(x))/d.

**Theorem 2 (trace reduction) [PROVED].** w(0)=1, w|_D=0, w(x)>=0 and \hat w(chi)=Tr(\hat W(chi))/d>=0,
so w is feasible for (P) and sum_x w(x) <= theta_D(G). The matrix per-dimension objective
(1/d)Tr(\hat W(0)) = sum_x w(x) is therefore <= theta_D(G), with equality for the scalar lift
W(x)=w(x)I_d. Hence the matrix autocorrelation LP with forbidden-box vanishing has the same optimum
theta_D(G) for every d. (The additional constraint W(x)>=0 for x!=0 is a restriction; it is where the
trace proof uses positivity beyond the scalar lift.)

The numerical table below confirms this on C5, C7, C7^2. In particular the matrix-valued kernel
language does not create a value below the scalar Delsarte LP theta.

## 4. Escape tests

### 4.1 Block-PSD theta SDP: escapes the collapse, but goes the wrong way (NUMERICAL)

Take the standard Lovasz theta SDP on a graph G on N vertices, replace the scalar PSD matrix X by a
d-block matrix X on C^N tensor C^d, keep the edge blocks zero, and keep Tr X=1:
  B_d(G) := max <J,X> s.t. X>=0 (block PSD), Tr X=1, X_{ij}=0 (d x d block) for every edge ij.    (B)
This is the theta SDP of the d-fold independent blow-up G[\bar K_d], not of G itself. It does not
collapse by the state argument: a vector state of the second register sees only the diagonal-a part
sum_{ij} X_{ia,ja}, not the cross terms X_{ia,jb}. Numerically B_d(G)=d*vartheta(G) on every tested
graph:
  C5: d=2 gives 4.472135961 = 2sqrt5; d=3 gives 6.708203942 = 3sqrt5.
  C7: d=2 gives 6.635334422 = 2theta; d=3 gives 9.953001633 = 3theta.
  G27: d=2 gives 18.000000095 = 2*9.
  C7^2: d=2 gives 22.013831450 = 2theta^2.
Dividing by d gives back theta (to 1e-7). So the only variant in this report that literally escapes the
state-reduction collapse is a weaker (larger) bound: it certifies d*alpha(G), not alpha(G), and gives
no all-n improvement after the mandatory normalization. This is the requested block-PSD test.

### 4.2 Trace, entrywise sign, partial vanishing, and non-conic constraints

- **Trace reduction:** If only an entrywise sign condition F(x)<=-1 (entrywise) is imposed together
  with \hat F>=0, then f=Tr(F)/d is still scalar feasible (Tr F(x)<=-d), so 1+Tr(F(0))/d is a valid
  scalar Delsarte bound and hence >= theta (again cannot beat theta). More generally any condition that implies Tr(F(x))<=0 for allowed x is
  automatically scalar-feasible through the trace.
- **Weakening the vanishing constraint:** Enlarging the matrix primal (M2) by dropping some W(x)=0 or
  W(x)>=0 constraints, or allowing "partial vanishing" of only some blocks/diagonal entries, cannot
  lower its maximum: the full-vanishing scalar/matrix lift already attains theta, so the relaxed
  maximum is >=theta (and, without W>=0, the trace w need not be nonnegative and no Delsarte bound
  follows at all). "Partial vanishing" in a PSD matrix is equivalent to row/column vanishing when a
  diagonal entry is zero, so it does not provide a new convex cone.
- **Partial sign constraints in the dual:** If F(x)<=-I_d is imposed only on a subspace of directions
  (e.g. F(x)v_x=0 for some v_x), then a scalar compression f_u sees the sign constraint only for u in
  that subspace and the Fourier-sandwich proof of (D) fails. Such a variant has no inherited bound;
  we found no replacement proof. The state reduction theorem is precisely the obstruction: to beat
  theta, one has to leave the cone of kernels for which every state pulls back to a scalar feasible
  kernel.
- **Noncommutative/twisted Fourier:** a non-trivial 2-cocycle sigma changes the Fourier decomposition,
  but the pair sum over a classical independent set has phases sigma(x,y); the scalar quadratic form
  \sum_{x,y in A} f(x-y) underlying (D) is no longer available. For Z_7^n the cocycle is cohomologically
  a 1/7-lattice (Weyl-Heisenberg) twist; the prior-art computation in Thm S29-A1.4 quantises all
  covariant projections to (1/7)Z and caps the twisted quantisations strictly below alpha for n=2,3,4
  (<=7<10, <=21<33, <=98<108). Trivial cocycle reduces to Theorem 1. So the noncommutative variant
  does not escape.

## 5. Numerical calibration table (all solver values; 11 s total, max abs error 1.1e-7)

| graph | scalar theta | matrix dual d=1 | d=2 | d=3 | matrix primal d=2 | block theta d=2 |
|---|---:|---:|---:|---:|---:|---:|
| C5 | 2.2360679775 | 2.2360679773 | 2.2360679773 | 2.2360679779 | 2.2360679781 | 4.4721359609 = 2theta |
| C7 | 3.3176672074 | 3.3176672073 | 3.3176672103 | 3.3176672140 | 3.3176672072 | 6.6353344219 = 2theta |
| C7^2 | 11.0069156990 | -- | 11.0069157018 | 11.0069157075 | 11.0069155898 | 22.0138314505 = 2theta^2 |
| G27 | 9 | 8.9999999867 | 8.9999999994 | 8.9999999986 | -- | 18.0000000955 = 2*9 |

Here "matrix dual d" is min 1+Tr(F(0))/d with constraints (A1)-(A2); in every tested case the printed
value also equals 1+lambda_min(F(0)) of the solver output. "matrix primal
d=2" is the maximum of (1/d)Tr(\hat W(0)) under (M2). "block theta d=2" is B_2 from (B). All scalar
calibrations are exact LP duals (HiGHS); all SDP values are CLARABEL 0.11.1 floating point and are
labelled NUMERICAL, not certified.

## 6. Prior art (all searched in the local SQLite FTS index; terms: matrix-valued, operator-valued,
noncommutative, block PSD, operator system, complete positivity, twisted group algebra, Delsarte)

- **Cycle 16, Thm S16.1 (Thm S16.2)** — [cycle16_sift.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/sift/cycle16_sift.md>):
  any feasible 2-point SDP matrix is Haar-averaged to theta^n on (D7 wr Sn,S_n); the
  Choi-Jamiolkowski moving-subspace map gives D/d_E >= theta unconditionally. This is the closest
  repo antecedent of the scalar-state collapse proved here; the present Theorem 1 is the kernel-level
  operator-valued statement (and covers arbitrary d and operator systems, not only the wreath pair).
- **Socratic Step 7 (spin-b Hermitian inertia)** — [memory/WORKING_STATE.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/memory/WORKING_STATE.md>): block b x b fitting matrices
  give alpha(G) <= inf_b n_+(M)/b; b=2 chiral beats scalar on C5^3 (15<16), but on C7^2 gives 14>theta^2.
  This is an inertia (rank/signature) relaxation, not a Delsarte kernel; no all-n gain.
- **Tracial NC / operator-valued Lovasz (Steps 12,16,21,22)** — [STEP12_TRIAD_SYNTHESIS.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/06_socratic_steps/socratic_step12_triad/STEP12_TRIAD_SYNTHESIS.md>),
  [memory/WORKING_STATE.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/memory/WORKING_STATE.md>),
  [S29_A_TRACIAL_SPECTRUM.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md>):
  Tracial_NC(C7^n) = 3.0, 10.30137, 35.24366 (n=1,2,3); n=4 valid point 121.148858 = 99.9972% of
  theta^4 (theta^4=121.152193), with Tracial_NC(C7^4)<=theta^4 not proved; the sequence climbs toward theta.
  Twisted C*_theta(Z7^n) quantises to (1/7)Z and caps below alpha at n=2,3,4; no all-n <theta point.
- **3-point / fixed-level hierarchies** — the fixed-level Lasserre/theta-ceiling data are theta-tight
  through the tested finite levels ([REASSESSMENT](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/docs/REASSESSMENT_2026-12-17.md>) §2); they are outside the two-point operator-valued
  class and do not supply an all-n strict bound.
- **External:** "Quantizing Delsarte Theory", [arXiv:2610.09900](https://arxiv.org/abs/2610.09900), develops Delsarte theory for quantum
  association schemes with noncommutative Schur product; it is a quantum-scheme extension, not a
  two-point operator-valued Delsarte bound for classical C7. No competing all-n <theta bound was found.

## 7. Verdict, obstruction, and what would have to change

1. **PROVED no-go (two-point operator-system Delsarte).** All kernels satisfying order positivity and
   F(x)<=-1 on allowed differences reduce to scalar Delsarte through states; their optimum is theta(G)
   for every d and every graph (for non-group graphs use the primitive-idempotent Fourier transform of
   the association scheme). They cannot move the corridor and do not separate G27 (all return 9).
2. **NUMERICAL escape (block-PSD theta SDP).** It escapes reduction but is d*vartheta(G), i.e. worse
   after normalization; no new spectral point.
3. **Precise surviving condition.** A strict improvement must leave the class where every remaining
   dual functional is a state (cone-compatible positivity) and must not be merely a weakening of (M2).
   Candidate mechanisms are genuine higher-order (>=3-point / Lasserre / tracial NC) constraints or
   nonconic integrality information; the operator-valued two-point Delsarte LP itself is closed at theta.
4. Because every candidate gives exactly theta(C7), none is a multiplicative Phi with Phi(C7)<theta;
   the W32.3 window and the C5 gate are not triggered. The corridor remains unchanged.

## Files and reproducibility

- Script: [verify_matrix_delsarte.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-18_founding_lab/checks/matrix/verify_matrix_delsarte.py>)
- Output: [results.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-18_founding_lab/checks/matrix/results.json>)
- Run: python3 -m venv /tmp/mds_venv && /tmp/mds_venv/bin/pip install numpy scipy cvxpy clarabel && cd research/08_open_exploration/2026-12-18_founding_lab/checks/matrix && /tmp/mds_venv/bin/python -B verify_matrix_delsarte.py --json results.json
  (the script prints all values, asserts max abs error <= 2e-5 against the closed forms, and exits 0;
  observed run: exit 0, 10.9 s, max abs error 1.09e-7).
