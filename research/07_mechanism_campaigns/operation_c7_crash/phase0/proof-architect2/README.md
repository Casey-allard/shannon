# OPERATION C7 CRASH — Phase 0 · seat proof-architect2 (task-41)

**Seat:** proof-architect2 · 2026-12-16 · anchor origin/main `a6a46ea` · wick CPU only, no commits.
**Read:** CHARTER, SEED_BUBBLE, WORKING_STATE tail, STEP23_SYNTHESIS + all 8 Step-23 seat memos, STEP23_BRIEF, HYPOTHESIS/KILL/ASSUMPTION ledgers, ROUND7_TRAcial, Stage-37 Yinan-Li/O_p dossier, r10_integral_lasserre, S30_1_COUPLING_LAMBDA, phase0/fresh-eyes-generalist memo, phase0/red-team probes.
**Corridor:** 3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= theta := 3.3176672073940954. Tags: [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].

## 0. One screen (what this seat adds)

1. **OQR obligation ledger** (S3): every live lead is reduced to ONE exact quantified obligation + the literal statement a missing lemma must have. The three closure shapes are **W** (finite witness), **S** (all-n sequence with exponential rate), **D** (theta-rank dichotomy); an identity (I) or finite datum (F) never closes Theta by itself.
2. **New / corrected facts:** [Proved] D_int is supermultiplicative => L_ID := lim D_int(7,n)^{1/n} exists = sup_n D_int^{1/n}; [Proved] d_orth(C7)=4 (elementary 3-dim impossibility) so the PSD rank-one stratum is closed; [Numerical] no theta-beating low-inertia Li witness (signatures (2,1),(1,2),(1,1)); [Audit] the Step-23 proof of 'ILas2 <= D_int' silently uses sum_d N(d)=M^2, which PSD does NOT imply for level-2 pseudo-moments (only E|S|^2 >= M^2). The >=-relaxation still gives D_int^>=(7,2)=10 (red-team probe), so the n=2 number survives; n=3 must be redone.
3. **New template** (S4): the OQR-DAG + RWD normal form, plus a new **R (rigidity/equality)** column: assume Theta=theta, use a stability theorem for the theta bound, derive a contradiction. The entire decision tree is written in the upper-bound (contrapositive) direction only; no R-node exists in the record.
4. **Ranking** (S3.4): no live lead is near a proof. Architectural completeness: theta-rank > IDel > coupling-constant > mixed-LM > Li O. Most likely to create new mathematics: IDel.

## 1. Wild-idea cards (9)

- **W1 — Inertia stratification of Li's O (the '4+3 split').** [Idea] A theta-beating Li pair needs ||S||_1 < theta; PSD gives >=theta (O_1^PSD=theta_2>=theta) so S must be indefinite. Classify by inertia: the seed's '4 positive + 3 negative bubbles' is literally an inertia stratum. *First test:* done for rank-one Q_g at inertia (2,1),(1,2),(1,1): no witness (residual >=0.43). See S2A.
- **W2 — Equality-case rigidity for theta.** [Idea] Assume Theta=theta -> codes with |C_n|=theta^{n-o(n)} -> a stability theorem forces the empirical difference measure into the theta-optimal face -> contradict 3-point/integrality consistency. *First test:* dual-slack budget at d=2,3 and distance of exact optima from the theta-face. See S2B.
- **W3 — Local limit / exchangeable process.** [Idea] Sample k random coordinates of near-optimal codes; any subsequential limit measure on Z_7^N has consistent k-marginals and no Lee-distance<=1 pair; a finite local inequality could contradict it. *First test:* k<=3 marginals of the 980 exact optima at d=2 and of the d=5 witnesses.
- **W4 — Algebraic norm-square cuts for IDel.** [Idea] Nhat(xi)=|Shat(xi)|^2 is a totally nonnegative algebraic integer in Q(zeta_7)^+ whose Galois conjugates are Nhat(a xi). Orbit-trace identities are automatic, but 'it is a norm-square' and |Shat|<=M are extra. *First test:* enumerate admissible algebraic integers at n=3 against the LP face.
- **W5 — MPS / tensor-train ansatz for the coupling-constant minimiser.** [Idea] p in Delta(Z_7^n) is an order-n tensor with local dim 7; minimise p^T W_s^{tensor n} p over a tensor train of bond dim 2-8 for n=10..40 to probe whether Lambda_n(s) settles above a positive floor. *First test:* bond dim 1 reproduces product laws; bond dim 2 vs record values at n=3..5.
- **W6 — Seed: 'magnetic moment' = phase-locked bispectrum / response at freezing.** [Idea] Lambda_n(s) is literally the response -d_s log free energy; the 'signal phase' is the freezing onset s_c in [0.59,0.61]. A complex order parameter (the C7-exclusive 3-wave bispectrum) is the one asymmetry the record has seen. *First test:* does the bispectrum jump at s_c and vanish on C5^{2m}?
- **W7 — Character-conditional (Bragg) relaxation.** [Idea x representation_theorist R5] the type LP averages the linear characters l where exact optima put a spike |Shat(l)|/|S| <= .674; condition on the top l and build the 7-slice type LP with the measured slice densities. *First test:* d=4,5: does the conditional LP cut theta^d?
- **W8 — Uncertainty / support inequality for the difference measure.** [Idea] N=C-C has N(0)=M, N=0 on B\{0}, Nhat>=0, and |supp Nhat|=|supp Shat|; Donoho-Stark gives |supp N| |supp Shat| >= 7^n. Combine with M<=theta^n. *First test:* is the uncertainty bound attained by known optima; does it cut at d=2,3?
- **W9 — 'Inside-out' joint-spectrum window.** [Idea] Delta(C7, C7bar) is compact connected in {x>=Theta, y>=Thetabar, xy>=7}; W32.3 says any point with x<theta has y>7/theta. Try to pin the set by its two endpoints (theta,7/theta),(3.5,7/3); a curve point left of x=theta settles it. *First test:* test any convexity/connectedness strengthening against the known spectral points.

## 2. Top two developed cards

### 2A. Inertia stratification of Li's O — the '4+3 split'  [Idea + Numerical]

**Exact claim.** Let O=O_1 as in Li (2612.15316, Eq. 22): inf ||S||_1 over Hermitian S and projections Q_g with Q_g S Q_g'=0 (g non-adjacent), ||Q_g S Q_g||_1>=1. Then Theta(C7) <= Theta* <= O(C7). In the rank-one stratum Q_g=u_g u_g^T, feasibility is u_g^dagger S u_g'=0 for non-adjacent pairs. (i) [Proved] if S>=0 then rank(S)>=d_orth(C7)=4 (v0=e1 => v2||v3 and v4||v5 in e1^perp, v1||e1, then v6=0); with O_1^PSD=theta_2>=theta (Step 37) the PSD stratum cannot beat theta. (ii) A theta-beating witness has ||S||_1<theta, hence is indefinite; the low-inertia strata (1,1),(2,1),(1,2) are the sharpest first tests (at most 3 eigenvalues of modulus >=1 can occur, but higher-inertia mixtures with tiny eigenvalues are not excluded by this argument).
**Hidden assumption broken.** 'The only useful Krein metric is the 4-dimensional orthonormal-rep witness (or high rank).' The seed's 4+3 split is a concrete inertia stratum; a signature-(2,1) pair would prove Theta<theta outright with a 3x3 S.
**Nearest prior.** Li 2612.15316; Stage-37 O_p sweep (r<=4, d<=21, p in [.1,15], locks O_p(C7)=3.5); AG's O(C7)<=4; W6-1. archive_search 'inertia signature Hermitian fitting' -> only unrelated inertia-bounds (Stage 29/30/41).
**Path to Theta.** Any feasible 3-dim indefinite pair (or any S with ||S||_1<theta) gives Theta <= Theta* <= O < theta by Li Thm 7.
**First test (executed).** Normalise ||S||_1=3<theta; unit u_g in R^3; S=diag(sign*w), sum w=3; equations u_g^dagger S u_g'=0 (14) and u_g^dagger S u_g=1 (7): 21 equations, 16 unknowns. Best residual over >=200 multistarts: (2,1) 0.4335; (1,2) 0.6667; (1,1) 1.0; PSD (3,0) 0.2316 (which must be infeasible by d_orth=4). [Numerical] no low-inertia rank-one witness. (A min-nuclear-norm fitting SDP returns 7=Tr trivially: ||M||_1>=|Tr M|=7 for a diag-1 Hermitian fitting matrix — this is why the block trace-norm ansatz equals |V|=7.)
**Calibration.** C5: same equations must stay infeasible (O(C5)=2.5>sqrt5); d_orth(C5)=3; G1: a C5 witness <sqrt5 would be a bug. G27 control: alpha=6, theta=9.
**Kill criterion.** A feasible signature (2,1)/(1,2) witness with ||S||_1<theta is a proof (verify exactly); O_1(C7)>=theta (e.g. 37-C1: O_p(C7)=3.5=H_f^C(C7)) closes the lead; a failed higher-rank search is not a negative result.

### 2B. Equality-case rigidity (the R column) for the theta bound  [Idea]

**Exact claim (template).** Assume Theta=theta. Then there are codes C_n with |C_n|>=theta^{n-o(n)}. A stability theorem for the Delsarte / theta inequality would force one of: (a) the empirical pair-difference law lies in the theta-optimal LP face; (b) a level-2 pseudo-moment has a flat extension (AG-2); (c) the 3-point count function is 0/1 in the exponent-scarce regime (average 3-point count (theta^3/49)^n=0.7453^n -> 0, r10 S2); (d) an affine character spike is macroscopically present (Bragg). Any one of (a)-(d) plus a finite consistency identity gives a contradiction. Formally: (Theta=theta) => P => not P.
**R0 (received from fresh-eyes-generalist; NEW, the first explicit R-instance).** Complementary slackness of the theta SDP gives the exact identity theta^n - M = theta^n (1/(7^n M)) sum_{k in Z_n^c} lambda^{tensor n}(k) |Shat(k)|^2, with Z_n={0} u {k : some k_i in {+3,-3}} the theta-face Fourier kernel. Hence a theta-tight sequence must put vanishing out-of-Z_n Fourier mass. Corrected out-of-Z_n mass (fresh-eyes-generalist msg 2; identity matches Q=1-M/theta^d to 1e-9): d=2 min .06746 / avg .07229 / max .08954 over the 980 optima; d=4 .06617; d=5 .05862; d=6 .03832 (seed 1109), .04394 (wa6 1109); d=7 .02037; d=1 {0,2,4} .09058, {0,1,3} .38095. (An earlier message's .276/.111/... mistakenly included the k=0 trivial mode — ignore.) This is the quantitative stability statement the R-column needs; an n-uniform lower bound on that mass (>=c>0) would prove Theta<theta, while the empirical decay warns that any such bound must be delicate.
**Hidden assumption broken.** 'Every proof of Theta<theta must be an upper-bound inequality.' The record never writes the contrapositive; a rigidity contradiction is the same statement but a different proof object, with a different first test (a stability computation, not a new bound).
**Nearest prior.** Classical Delsarte/Lovasz equality conditions; AG-2 flat extension (n=1 only); CA-3 4-point energy; r10 S2 exponent counting; Bragg/hyperplane condensation. No archive hit writes an 'assume Theta=theta => ...' chain.
**Path to Theta.** A contradiction to Theta=theta proves Theta<theta; a stability theorem alone is not a bound — it must end in contradiction.
**First test.** (i) d=2,3: compute the Delsarte LP dual slack on exact optima (are they near-complementary?); use the R0 identity to measure out-of-Z_n mass; (ii) measure the flatness defect rank M_2 - rank M_1 for the level-2 optimizer (AG-2) and for exact optimal codes (n=2: 10); (iii) test whether the Bragg character l is forced roughly constant across near-optimal codes; (iv) check whether any 3-point statistic separates all exact optima from the theta-optimal pseudo-moment.
**Calibration.** C5^{2m}: perfect codes at theta, so any argument must be consistent with Theta(C5)=sqrt5; G27: alpha=6<theta=9. If the argument 'proves' Theta(C5)<sqrt5 it is wrong.
**Kill criterion.** If exact optima at d=2,3,5 sit strictly inside the LP face with no leading-order near-equality, no stability theorem of this form exists; abandon or find the right near-extremal structure.

## 3. Proof-obligation ledger (exact statements, quantifiers)

### 3.1 The only closure principles on the board
- **S (sequence).** If U_n >= alpha(C7^n) for all n and U is submultiplicative with limsup U_n^{1/n}<theta, then Theta<theta. Fekete: for supermultiplicative V_n, lim V_n^{1/n}=sup_n V_n^{1/n}; an upper bound needs all n (a finite n never bounds Theta from above).
- **W (witness).** An explicit finite object with a proved value <theta (e.g. a spectral point f with f(C7)<theta). No finite numerical optimum is a lower bound on an infimum over unbounded dimension.
- **D (dichotomy, AG-1).** If tau(C7^n)<=T on an infinite subsequence then Theta=L_T:=lim_n Las_T(C7^n)^{1/n}. Then L_T<theta => Theta<theta; a uniform tau<=T plus L_T=theta for all T => Theta=theta.
- **I (identity) and F (finite datum) are NOT closure principles.** Affineness, a finite-n gap, a fixed-d certificate — none can bound Theta without an S/W/D amplifier.

### 3.2 Obligation table (post-Step-23 live board)

| id | exact obligation | quantifier | status at a6a46ea | closes? |
|---|---|---|---|---|
| IDel-Delta | exists eps>0 forall n>=n0: D_int(7,n) <= (theta-eps)^n | all-n, uniform | D_int=3,10,in{33,34}; L_ID exists [new] | YES (Theta <= lim D_int^{1/n}) |
| IDel-3 | D_int(7,3) in {33,34}; same for D_int^>= | finite | open; n=2 >=-version also 10 | no, diagnostic |
| TR-A | exists T forall n: tau(C7^n)<=T | all-n | tau=(2,3,>=3,>=3) num. | with L_T: Theta=L_T |
| TR-B | exists T: L_T<theta | all-n limit | L_2 in [3.2721, theta] | YES |
| TR-C | forall T L_T=theta (Lasserre theta-ceiling) | all-d | open | no-go; TR-A+TR-C => Theta=theta |
| LM-1 | (L_int): lambda_{d,k}^2 >= lambda_{d,k-1} lambda_{d,k+1}, forall d>=2, 1<=k<=d-2 | all-d | d<=6; d=7 cliff Psi_76>=4026.3 vs 3786.6 | affineness (I) only |
| LM-2 | (UB): exists theta0 lim_d h_d(theta0) < log theta | all-d | ABSENT, no mechanism | with LM-1 => Theta<theta |
| CC-1 | exists delta,c>0 forall n forall s in [u1,u1+delta]: Lambda_n(s)>=c | all-n interval | Lambda1=.2341, Lambda2=.1940; no monotonicity | YES (via R30-1) |
| LO-1 | exists finite d,S,Q: ||S||_1/max_g ||Q_g S Q_g||_1 < theta | exists finite | O(C7)<=4; numerics 3.5 | YES (W) |
| LO-2 | forall d,S,Q ratio>=theta | forall | equivalent to 37-C1 | no-go |
| M2 | exists finite F7 rep, d/s <= 35966/2937 | exists finite | open; equivariant no-go | n=2 diagnostic only |
| TN-4 | TN(C7^4) vs theta^4; and limsup TN_n^{1/n}<theta | finite / all-n | [121.148858,?], theta^4=121.152193 | only all-n bound closes |
| theta-ceil d4 | (*_4) forall q>=0 | fixed d | certified [Num] | no-go only |

### 3.3 What each missing lemma must literally say
- **IDel-Delta (exponential integrality gap).** *For every N:Z_7^n -> Z>=0 with N(0)=M, N(d)=0 on B\{0}, N(d)=N(-d), sum_d N(d)=M^2, Nhat(xi)>=0 forall xi, one has M<=(theta-eps)^n for all large n.* Equivalently: an n-uniform family of valid integer inequalities (Chvatal-Gomory / rounding) whose bound is (theta-eps)^n. Today the LP dual is exactly theta^n and no such family exists.
- **TR-A / TR-B.** *There exist T and an explicit S_n wreath D7-invariant degree-T SOS identity for STAB(C7^n) valid for all n* (TR-A), or *lim_n Las_T(C7^n)^{1/n}<=c<theta* (TR-B). The lemma must be n-uniform (a formula in n); finite n=3,4 values do not count.
- **LM-1.** *At fixed d, lambda_{d,k}=min_{p in Delta} p^T M_{d,k} p is log-concave in k for the specific pair L=I+u1 A, Q=I+A:* lambda_{d,k}^2 >= lambda_{d,k-1} lambda_{d,k+1}. Pointwise log-concavity is FALSE (157/200 random p at d=2); the lemma must be minimiser-level / coordinate surgery / copositive certificate.
- **LM-2.** exists theta0 in (0,1) with lim_d (1/d) log Psi_{d,floor(theta0 d)} < log theta.
- **CC-1.** A uniform-in-n lower bound on the equilibrium conflict rate on an interval. Fixed-p convexity holds but the infimum is non-convex (Thm 30-1C-1): need e.g. Lambda_n(s)>=Lambda_n(u1^+) - chi_n(s-u1) with Lambda_n(u1^+)>=c, chi_n<=C and freezing s_c(n)>=u1+delta.
- **LO-1.** A finite Hermitian S and projections Q_g (any d) with Q_g S Q_g'=0 on non-edges and ||S||_1 < theta max_g ||Q_g S Q_g||_1. Pure exhibit.
- **M2.** exists s<d over F7 with A_x B_x=I_s, A_x B_y=0 for y-x not in {0,+-1}^2, d/s<=12.245829. Finite; must BREAK translation covariance (the equivariant optimum is exactly 12.25).

### 3.4 Which live lead could actually become a proof
Order by architectural completeness (a complete implication chain once one lemma is supplied), not by probability.
1. **theta-rank** — the only D-schema; AG-1 is proved. Missing: one n-uniform degree theorem (TR-A) or one limit bound (TR-B). Any finite T with L_T<theta settles Theta<theta at once.
2. **IDel** — the only fresh arithmetic S-schema; the only constraint class convexity cannot see; canonical uniform form for its missing lemma; D_int now known supermultiplicative so L_ID exists.
3. **coupling-constant** — exact identity R30-1; missing CC-1. No cheap monotonicity (30-1C-1), but the only exact quantitative two-sided identity.
4. **mixed-LM** — needs LM-1 AND LM-2; (L_int) alone is only an identity; hardest all-d pair.
5. **Li O** — only W-schema; numerically locked at 3.5 (Stage 37); still the only one-shot finite certificate.
**Verdict:** none is near a proof. Most likely to BECOME a proof from one new idea: **theta-rank** (only one all-d theorem is missing, and a level-T limit could in principle be computed). Most likely to CREATE new mathematics: **IDel** (integrality is the one tooth no conic hierarchy has). I would not invest in char-7 M2 (cannot rise), theta-ceiling d=5 (no-go) or alpha(U_lowe_K6) (lower bound only).

## 4. New proof-architecture template: OQR-DAG + the R (rigidity) column

**OQR-DAG.** Nodes = fully quantified statements. Every node carries Q (quantifier signature: exists-finite / forall n / forall d forall k / limsup / i.o.), R (rate: exponential margin, limit identity, finite datum), and type in {W,S,D,I,F,N}. Edges = proved implications. Hard rules: (i) only W,S,D can be final; (ii) I/F nodes cannot terminate a path — any use must name the missing amplifier; (iii) every node has a finite first test and a kill condition before work starts; (iv) a finite-n computation can only create F/D evidence.
**Amplification slot.** For any candidate closing route write the 4-tuple (base object; amplifier; limit functional; margin). Across all live leads each has a base object and a limit functional and NO amplifier (except AG-1). The board is stalled not for want of inequalities but for want of amplifications.
**New R (rigidity) column.** Add a fourth closing shape: assume Theta=theta -> near-extremal sequence -> stability theorem -> forbidden structure -> contradiction. No R-node exists in the record; all the soft evidence (Bragg condensation, flat-extension defect, 3-point sparsity, near-theta tracial) is naturally an R-node. First R-instantiation: S2B.
**Two-column rule.** For every candidate U_n upper bound, write its complementary rigidity statement (what a theta-tight code would have to look like). If no such object can be named, the upper-bound lead has no dual formulation.

## 5. Hidden-assumption audit of the current decision tree

1. **Three different ceilings share the name 'theta-ceiling'.** Scalar-profile/type-LP (d<=4 certified), DNN/mixed-LM (CT-A, all d), Lasserre level-T (L_T=theta forall T, UNKNOWN). Only the last feeds theta-rank. 'theta-ceiling d=4 certified' is a no-go for one finite family, not evidence about Theta.
2. **'Any Theta<theta proof forces tau(n)->infinity'** holds only if L_T=theta forall T. Unconditionally: tau(C7^n)<=T i.o. => Theta=L_T; if Theta<theta then L_T=Theta<theta is a WIN. The corrected corollary must carry the hypothesis.
3. **[Load-bearing gap] 'ILas2 <= D_int [Proved]' uses sum_d N(d)=M^2.** For a translation-invariant level-2 pseudo-moment PSD gives only E|S|^2 >= (E|S|)^2, i.e. sum_d N(d) >= M^2. The >=-relaxation is a different integer programme D_int^>=; at n=2 it still equals 10 (red-team probe: C=11 infeasible in the >= version), so the n=2 number survives, but the n=3 statement and the reduction must be restated. (Red-team probe_idel_iv: EX2/M^2=0.99998518 for the ADMM iterate; theory says feasible y has EX2>=M^2, so that iterate is not a feasible point — the inequality direction, not the number, is the point.)
4. **IDel finite -> asymptotic.** D_int(7,2)=10<11 is a finite gap; it has no corridor implication. Need limsup. [New: D_int supermultiplicative => L_ID exists = sup_n D_int^{1/n}; alpha_n<=D_int => Theta<=L_ID.]
5. **ILas2(C7^3) in {33,34} is diagnostic only:** 33^{1/3}=3.2075 and 34^{1/3}=3.2396 are both < Theta_lo=3.25884. What would matter is the all-n L_inf(ILas2)<theta. ILas2 is translation-only (A12 fails for integrality); B3-averaging destroys integrality. Its variables are orbit counts, not D_int's difference classes.
6. **mixed-LM.** (L_int) alone gives only the identity f=chord_Theta; need (UB)=LM-2. (E') is proved. 'd=6 endpoint outside (L_int)' is no safety: d=7 re-imposes the same inequality. The '3.278704 razor' wording is invalid (already corrected).
7. **Coupling-constant.** Lambda_n(u1^+)>0 does NOT imply Theta<theta. Thm 30-1C-1 proves no global s-monotonicity/convexity (fixed-p convex, infimum non-convex). Need chi_n and s_c(n) control. P1/P2 are conjectures with falsifiers, not inputs (otherwise the 0.194 initial slope would already be a proof).
8. **Li O quantifiers.** O=inf over unbounded d: a finite numeric value gives only an upper bound on O (the witness direction). O(C7)<=4 is valid but 20% above theta. The Stage-37 sweep (r<=4,d<=21,p in [.1,15]) is evidence only (locks 3.5); a failed search is not a negative. The 'F-O conflict' is not a contradiction — Stage 37 already explored the 'untested full SDP'; resolve by citing it.
9. **Tracial.** TN4<theta^4 is not a theorem; TN4>theta^4 => L_NC>=a4>theta only (tracial then cannot prove Theta<theta); if TN4<=theta^4 still need the all-n limsup<theta. '99.9972% of theta^4' is not a proof in either direction. TN4 in [121.148858,?] vs theta^4=121.152193.
10. **char-7 M2.** Finite n=2 statement only: with M2, O_idem^{F7}(C7^3)<=36.7375 => H_f^{F7}(Cbar7^3)>=9.33651<thetabar^3=9.39281: no rise. Needs an all-n char-7 rate; the equivariant ansatz is rigid => must break translation covariance. Not yet a door to Theta.
11. **theta-rank definitions.** tau via body equality vs optimum-value equality; Fekete for Las_T quoted from W30.1(a); tau(2)=3 is [Numerical]; L_2 in [3.2721,theta] needs Las_2(C7^4)>=114.63044. 'Infinitely often' is the right quantifier, not 'all n'.
12. **'All known spectral points >=theta'** is not a theorem about unknown points (Li), and 'the list is exhaustive' (A5) is false; 'only a spectral point or n-uniform SDP can prove Theta<theta' (A8) is also not a theorem (it excludes all-d sequence/rational/compactness proofs, e.g. IDel itself).
13. **'Numerically certified' != proved.** The d=4 DNN certificate (P eigmin -2.8e-12, N min 0, residual 2.7e-12) and LP=theta^4 (ratio 1-4.7e-15) are [Numerical]; exact rational P,N open.
14. **Finite-n upper bounds.** A finite-n bound (alpha_4<=114) never bounds Theta; only all-n U_n or a spectral point can. Everything labelled 'diagnostic only' on the board is exactly this.
15. **Symmetry.** A12 is false for nonconvex objects (mixed-LM, ILas integrality); ILas2 is translation-only by definition (r10); do not compare ILas2 with D_int computed under extra symmetries. B3-orbit and translation-orbit variable counts differ (22,671 vs 19,437 etc., optimization_architect M2).
16. **Norms/limits.** limsup vs lim; sup_n for supermultiplicative; liminf for tracial; infimum over unbounded d => no finite certificate of a lower bound; floor(theta^n) is not a bound unless an integer feasible point exists.

## 6. If I had 100 hours and no fear

Run the R-column: (a) compute the Delsarte-dual slack budget at d=2,3 and test whether near-theta codes are forced into the theta-face; (b) classify the 980 exact optima at d=2 (20 orbits) and the theta-optimal face, looking for a 3-point relation every exact optimum violates but a theta-tight pseudo-moment must satisfy; (c) in parallel exact work: the Q2 optimality certificate (SOS on the 21-point p2*), Psi_76, and the >=-version D_int(7,3) MILP. Rebuild the OQR-DAG as a machine-checkable ledger so the next memo cannot silently re-use (L_int) as an inequality or N(0)+sum N=M^2 as a PSD identity.

## 7. Cross-pollination

- Read `phase0/fresh-eyes-generalist/PHASE_A_DIVERGENCE.md` in full and the red-team IDel probes (`probe_idel_iv.py`, `probe_idel_relax.py`, `probe_idel_n3_ge.py`). FE-1 (theta-rigidity/equality algebra) is my S2B: I add the exact template and the first stability test. FE-2/FE-4 map to my W3/W9; FE-7 (slice DP) is effectively the missing amplifier for a potential. Fresh-eyes-generalist also sent the complementary-slackness identity now recorded as R0 in S2B: a theta-tight sequence needs vanishing out-of-Z_n Fourier mass (corrected min mass .0675 at d=2 -> .0204 at d=7, identity verified to 1e-9); this is the sharpest available R-column quantity and I would make it the first stability test.
- The red-team `probe_idel_iv` output (EX2/M^2=0.99998518) triggered my audit item 3; their >=-version n=2 probe shows C=11 is still infeasible => D_int^>=(7,2)=10 (same as equality version).
- Back-corrections: number_theorist 'ILas2<=D_int [Proved]' -> '<= D_int^>=' (same value n=2); every 'Theta<theta forces tau(n)->infinity' sentence needs the L_T=theta-forall-T hypothesis; 'theta-ceiling d=4 certified' must not be used as the Lasserre ceiling; 'IDel is a projection of ILas2' should say 'of level-2 Lasserre moments only after the >= correction'.
- Pairing: optimization_architect (>=IDel MILP n=3; Psi_76), algebraic_geometer (flat-extension defect = R-column measurement), combinatorics_architect (Bragg spike = R-column structure), probabilist (CC-1).

## 8. Files (all in this seat dir; CPU only; no commits)

- `sig_sdp_probe.py` — min nuclear-norm / trace / lambda-max fitting SDPs: values 7, 7, 1 (why the block trace-norm ansatz is 7).
- `sig_orthrep_search.py`, `sig_orthrep_search2.py`, `sig_orthrep_search3.py` — low-inertia (2,1)/(1,2)/(1,1)/PSD searches; numbers in S2A.
- `redteam_probe2.log` — copy of the red-team >=-IDel n=2 probe (C=11 infeasible).
- No file outside `research/07_mechanism_campaigns/operation_c7_crash/phase0/proof-architect2/` was written. Source anchors: STEP23_SYNTHESIS S0-1; AG README S2-4; NT README S2-3; proof_architect README S1; probabilist S2; representation_theorist S2; Stage-37 dossier S2.2, S4.4; r10 S3; S30_1 S4.1.
