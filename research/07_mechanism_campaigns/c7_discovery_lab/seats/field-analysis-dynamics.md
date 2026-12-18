# C7 DISCOVERY LAB — FIELD SCOUT: ANALYSIS / HARMONIC ANALYSIS / DYNAMICS / OPERATOR THEORY

**Seat:** field-analysis · 2026-12-17 · anchor `dd2e436` (working tree) · **corridor unchanged:**
3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954.

**Read:** SEAT_BRIEF; docs/REASSESSMENT_2026-12-17.md; PHASE5_SYNTHESIS.md; phase5/lc-proof README;
phase5/mechanism-hunter; phase3/4 m1-lc; geometry_fourier ROUND5_NOTE; Wigderson–Zuiddam survey §9;
stage37 `new_processes` §6.1 and `reverse_engineering` Process IV; seat memos fresh-eyes-a, fresh-eyes-b,
cartographer, field-probability, field-number-theory.  **Tags:** [Proved] / [Numerical] / [Idea] / [Conjecture] / [Refuted].

## 0. One screen

Three cards and three first-check results. No corridor move; no all-n bound claimed.

| card | shape | claim | status |
|---|---|---|---|
| **FS-1** | R | connectedness of the graph asymptotic spectrum (Vrana) + a *non-monotone* polynomial cohomomorphism (Wigderson–Zuiddam §9) can confine {f(C₇)} to a component that isolates ϑ; the archive names this route but has no C₇ instance. | [Idea] |
| **FS-2** | S | annealed / Prékopa–Leindler lift of m_n(s): joint convexity of (p,s)↦pᵀW_s^{⊗n}p would give LC via β→∞. | [Refuted at first gate: n=1 tangent Hessian < 0] |
| **FS-3** | A | non-stationary (S-adic) substitution / joint spectral radius escape of the NonPerron barrier: a finite *set* of integer matrices can have non-Perron JSR. | [Idea] (prior C₅ JSR probe saturated at 3.0) |

**New negative first-checks (secure, used below):**

- **C₁ is not a distributional inequality.** Θ_n = 2Var_p(h)+E_q[a]−Var_q(a) = C₁−Dirichlet(h). For an explicit
  two-state symmetric joint q (equal marginals, supported inside supp(W_s)) one gets C₁ = 4t²−2t = −0.24 at s=.5.
  So **C₁≥0 needs the KKT complementarity** (Wp ≥ m, equality on the support); no purely marginal argument can prove LC.
  Full witness in §3.1.
- **The a-distribution is not log-concave.** n=2, s=.56: a-distribution [0.7070, 0.2192, 0.0738]; 0.2192² = .0480
  < .7070·.0738 = .0522.  So “variance ≤ mean via log-concavity of the distance law” is dead. (a-dist from the saved
  n=2 KKT minimisers; lc-proof `adist.py`.)
- The scalar Cauchy–Schwarz criterion 2Vh² ≥ (Var−E)·⟨u,Ku⟩ is satisfied at n=2,.60 by 22× (Vh=.09367157, Kuu=.04886033,
  need (Var−E)/2=.00816924, Vh²/Kuu=.17958). A vector-valued (Schur-complement) variant with features
  F=(u₁,u₂) or (u,h²) gave no new margin beyond the scalar CS: F=(u,h²) gives .23243 vs the same need .008169;
  so no matrix-CS mechanism here.

## 1. Ledger scan (analysis side): the field is combed

| analysis family | representative archive hit | verdict |
|---|---|---|
| Fourier uncertainty, Cohn–Elkies, sign-uncertainty, Hirschman, Hausdorff–Young, restriction, Bochner | `socratic_step22_grand_blackboard/wave1/geometry_fourier/ROUND5_NOTE.md:55–65` (“Harmonic-analysis imports — assessment (none left)”) | closed to Delsarte/ϑ |
| log-concavity | `operation_c7_crash/phase5/lc-proof/README.md:91–100` | live (LC), the only quantified obligation |
| transfer operators, thermodynamic formalism, Lee–Yang, 1RSB, RG | `PHASE5_SYNTHESIS.md:32–33`; c7_frontier_v2 field_fluid pos1 | closed at named assumptions; a re-open must name a new object |
| operator inequalities, tracial, operator systems, CB/Haagerup | `socratic_step21_breakthrough/spectral_synth/LEAD_SUMMARY.md`; c7_new_math cycle30 critic_banach | all ≥ϑ; operator-system ranks collapse |
| variational principles, entropy power, SDPI, Donsker–Varadhan | `stage31_nonconic_linear_pfr/beat1/BEAT1_T31_1_NONCONIC_TENSOR_DUAL.md:15` (DV formula); lc-proof §4.7 | closed / tautological at the product bound |
| spectral: Delsarte LP, Lasserre, Schrijver | REASSESSMENT §2 | θ-tight; L₂≥3.272085 unconditional |
| dynamics: NonPerron, quasicrystal, cut-and-project, Bohr sets | `ShannonC7/NonPerronBarrier.lean`; step22 geometry_fourier | finite-state blocked; nonstationary untested |

The only analysis item explicitly named as *not executed* is the **non-monotone polynomial cohomomorphism** route:
`socratic_step21_breakthrough/lit_scout/README.md:173` — “named in the survey and Stage 37 … but the archive has
no C₇ inequality of that kind.” Plus the S-adic/JSR construction side.

## 2. Mechanism cards

### FS-1 — Non-monotone polynomial cohomomorphism on the connected graph spectrum  [Idea]

**One-sentence claim.** Since Δ(𝒢) is connected (Vrana) and its image K = {f(C₇): f∈Δ} is a compact interval
containing ϑ, a *proven non-monotone* polynomial inequality p(C₇) ≤_{Pe} q(C₇) confines K to the connected
component of S(p≤q)={x≥0: p(x)≤q(x)} containing ϑ; if that component meets ℝ≥0 only at ϑ, then Θ(C₇)=ϑ —
with **no new spectral point**.  This is the Wigderson–Zuiddam §9 / Vrana–Zuiddam §7.1 route, flagged but
never instantiated on C₇.

**Field / source.** Spectral geometry of the asymptotic spectrum; real-algebraic connectedness; Vrana 2021,
Vrana–Zuiddam arXiv:2611.34664 §7.1, Wigderson–Zuiddam survey §9 Thms 9.2–9.3,
`stage37_first_principles_reset/new_processes/01_YINAN_LI_OP_AND_SPECTRUM_INTERPOLATION.md:288–300`,
`reverse_engineering/01_FIRST_PRINCIPLES_REVERSE_ENGINEERING.md:334–339` (Process IV).

**Exact claim and quantifiers.**  Let Δ(𝒢) be the graph asymptotic spectrum (additive under ⊔, multiplicative
under ⊠, normalised, monotone).  Put K := {f(C₇): f∈Δ(𝒢)}; Vrana's connectedness gives K a compact interval
which contains ϑ (the Lovász point) and has min K = Θ(C₇) (Strassen–Zuiddam duality).
Let p,q ∈ ℕ[x].  A valid asymptotic polynomial cohomomorphism p(C₇) ≤_{Pe} q(C₇) means a proof in the graph
preorder (disjoint unions and strong powers of C₇ on both sides) that for every f∈Δ, p(f(C₇)) ≤ q(f(C₇)).
Then K ⊆ S(p≤q), connectedness gives K ⊆ C_ϑ, the connected component of S(p≤q) containing ϑ.  Consequences:
  - (i) [R-shape] if C_ϑ ∩ [0,ϑ) = ∅, then Θ(C₇)=ϑ;
  - (ii) in general Θ(C₇) ≥ min C_ϑ (a lower bound); a point x<ϑ in K remains the only way to prove Θ<ϑ;
  - (iii) the method can only prove *equality*, never strictness, because ϑ∈K is a known point.

**Ledger caveat stated honestly.** Wigderson–Zuiddam §9 states Thms 9.2–9.3 for the **asymptotic rank**
(max of the spectrum); for graphs the Shannon capacity is the **min** (Strassen subrank).  The min-side dual
statement (as used in `stage37 … §6.1`, Cor 1.2/7.6) is not in the survey's §9 and has to be written before
the test below is meaningful.  The record's formulation is: “Θ(C₇)<3.317667 iff there exists a point inside
K(C₇,C̄₇) to the left of x=3.317667 … any asymptotic polynomial cohomomorphism p(C₇)≲q(C₇) with
p(x₀)>q(x₀) on an interior point cuts Δ(C₇) into a single side”.  That is an [Idea], not a theorem.

**Old no-go escaped / hidden assumption broken.**  Every upper-bound certificate in the record
(Delsarte LP, Schrijver/θ, Lasserre, spectral point f) is **monotone in the scalar x=f(C₇)**: it is a pointwise
inequality at one spectral point.  The hidden assumption is that a spectral proof needs a point f with
f(C₇)<ϑ (Face I).  Connectedness is the only known *global* device that can use a non-monotone inequality;
the archive has never used it on C₇ (lit_scout:173).

**Nearest prior.** Vrana 2021 connectedness; Vrana–Zuiddam 2611.34664 §7.1 (via the stage-37 note above);
Wigderson–Zuiddam survey lines 4475–4506 (§9.3: “the asymptotic spectrum of graphs is known to be connected
[Vra21] … the approach may thus be used”); stage37 Process IV; lit_scout:173 (no C₇ instance).

**First decisive test (cheap).**  (a) Recover the exact k=2 “Probe CS-4 Part C” cohomomorphisms (the stage-37
note says they give 3.000), lift to k=4,5,6 by SAT/ILP over the graph-preorder relation, convert each proof
to its scalar polynomial p,q∈ℤ[x].  (b) For each, compute the component C_ϑ of S(p≤q) exactly (real-root
isolation).  (c) If any C_ϑ∩[0,ϑ)=∅ while the relation is sound, Θ=ϑ is proved.  The whole test is two
SAT instances and a degree-≤6 univariate root isolation — minutes on CPU.
**Kill criterion.**  If every sound low-degree (k≤6) cohomomorphism gives a component containing the whole
already-known corridor [3.25884,ϑ], or if the min-side version turns out to be equivalent to Face I, the route
adds nothing.  **Tags.** [Idea]; nearest thing to a new type of all-n argument in analysis.

### FS-2 — Annealed / Prékopa–Leindler lift of m_n(s)  [Refuted at first gate]

**Claim.** Put Z_n(β,s) := ∫_{Δ_{7^n}} exp(−β pᵀW_s^{⊗n}p) dp (Lebesgue on the simplex), G_n=log Z_n.
If F(p,s)=pᵀW_s^{⊗n}p were jointly convex on Δ×[u₁,.60], then e^{−βF} is log-concave jointly,
Prékopa–Leindler gives s↦G_n(β,s) log-concave, and Laplace's method, −(1/β)log Z_n ↓ m_n(s) as β→∞,
gives LC for m_n for every n (no KKT needed, no minimiser).  Equivalently, the *min* would inherit
log-concavity from an *integral* statement, i.e. convex analysis replaces the envelope/KKT argument.

**First check (kills the stated route).**  n=1.  The tangent Hessian of F on the product
(simplex in p)×(s-interval) has a negative eigenvalue at every s∈[u₁,.60]: minimum over 2 000 random p is
−2.11 (s=u₁), −2.07 (.56), −2.09 (.58), −2.35 (.60).  Reason: for s>u₁, W_s is indefinite and the
negative eigenvector has coordinate sum 0, so it is *tangent to the simplex*.  Hence joint convexity
fails already at n=1, although m₁ is log-concave (proved).  A Monte-Carlo check of the marginal
log-concavity of G_n(β,s) at β=.1,1,10 was at noise level (second differences ~1e-4) and is inconclusive;
do not claim either way.
**What would revive it.**  A coordinate change (Fisher–Rao softmax coordinates, or the “Hellinger”
coordinates p=φ²) in which F is geodesically convex.  Only the Euclidean-tangent joint convexity is refuted.
**Old no-go / assumption.**  All LC work is a local (envelope, first/second variation at the minimiser)
argument.  This route tried to avoid minimisers entirely.  **Closure shape:** S.
**Nearest prior:** lc-proof §4.7 (`Brascamp–Lieb / log-Sobolev — no route found`); no archive hit for the
annealed / Prékopa lift of m_n.  **Tags.** [Idea] → [Refuted] at first check.

### FS-3 — Non-stationary (S-adic) substitution and joint spectral radius: escaping NonPerron  [Idea]

**Claim.** `NonPerronBarrier.lean` excludes a *single* finite nonnegative integer matrix with spectral
radius ϑ (θ is not Perron: conjugates 1.2741, −11.5918).  It does **not** exclude a finite *set* of
nonnegative integer matrices with joint spectral radius (JSR) ϑ (JSR of a matrix set can be any computable
non-Perron number), nor a non-stationary S-adic substitution sequence whose growth exponents converge to
log ϑ.  Concretely: the paper's lower-bound engine is a 7-letter substitution S:Σ₇→𝒫(Σ₇^k) of “separated
codes” (papers/arxiv_paper_c7_lower_v2/main.tex §Separated Codes and Substitutions); its growth rate is a single
Perron root.  Replacing it by a *sequence* S_{i}, or by a finite set of substitution matrices (arbitrary
switching products), is the non-Perron escape that the whole record (assumption A14, fresh-eyes-b #12) names
as permitted but has never turned into a construction.

**Exact claim and quantifiers.**  Let M_1,…,M_r be nonneg. integer 7×7 substitution matrices (row sums
weighted by |S(a)| in the separated-code calculus).  If for the aperiodic sequence of matrices an “extendable
separated-code substitution family” exists with growth rate limsup (∏ weights)^{1/n} = ϑ, then Θ(C₇)=ϑ.
Testable proxy: compute the JSR of candidate matrix sets derived from the published C₂,C₂₁,C₃b, C₄a
tables and see whether it can exceed the Perron root 3.2588… .  (Prior: the one recorded JSR probe,
`stage22/cycle1/wedge_d_c1.md:101–103`, for C₅ at k=1 saturated at JSR=3.000000=α(C₇) because the C₅
constraint caps every entry: JSR ≠ magic.)

**Hidden assumption broken.**  “A finite construction must be a single Perron matrix” — the record's A14
notes the boundary; no working instance exists.  Also: a stationary substitution is only the “u=1”
diagonal of a non-stationary one.
**Old no-go escaped.**  NonPerronBarrier is only about a single matrix; finite-state periodicity
(REASSESSMENT §1: “no finite-state/periodic construction reaches θ”) is the special case M_i=M.
**Closure shape:** A (construction).  Cannot give an upper bound.
**Nearest prior:** stage22 wedge_d_c1 JSR probe (C₅, k=1); NonPerronBarrier; fresh-eyes-b #12 (Bratteli
diagram); papers/arxiv_paper_c7_lower_v2 §Separated Codes and Substitutions (the stationary substitution).
**First decisive test.**  Take the 7×7 substitution weight matrix of the published S_{3b} (or C₄a).
Enumerate small pairs of nonnegative integer matrices obtained by perturbing its two-row/three-row
blocks; compute the JSR (branch-and-bound / ellipsoidal norm; r ≤ 4, 7×7, cheap) and see if any exceeds
the current 3.25884 while satisfying the separated-code compatibility.  Expected: exceeds it only if the
compatibility constraint is dropped (the C₅ probe is the warning).
**Kill criterion.**  Every compatible family gives JSR ≤ current lower bound; or the compatible sets are
only the stationary one.  **Tags.** [Idea] (construction only; no upper bound; do not promote without a
verified code).

## 3. First checks and their details

### 3.1 C₁≥0 is not a distributional inequality (explicit witness)  [Numerical, proved algebra]

Take n=2 and two states u=(0,0), v=(1,1): a(u,u)=a(v,v)=0, a(u,v)=a(v,u)=2.  Let p=(½,½)
(so h=2t, Vh=0) and let q be the symmetric joint with q(u,u)=q(v,v)=(1−t)/2, q(u,v)=q(v,u)=t/2.
Then E=2t, h(X)=2t, h(Y)=2t, r=a−h(X)−h(Y)+E has r=−2t on the diagonal and 2−2t off it, so
  Var_q(r) = 4t(1−t), hence C₁ = 2Vh + E − Var_q(r) = 2t − 4t(1−t) = 4t²−2t.
At t=¼, **C₁=−¼**.  This q is exactly the Gibbs law q_xy = p_x p_y W_s(x,y)/m of this p for
W_s=I+sA, s=.5: q_xy = s²/(2(1+s²)) ⇒ **C₁=−.24**.  So the KKT/optimality condition is essential
(this p is not a KKT point: for z=(0,1), (Wp)_z=.5 < m=(1+s²)/2=.625).  This also explains why
field-probability's pointwise CSB is a *conditional* (per-x) strengthening: the averaged C₁ can fail.

### 3.2 a-distribution is not log-concave  [Numerical — from the saved n=2 KKT points]

s=.56 (support 21): a-dist [0.7070, .2192, .0738] → .2192²<.7070·.0738.  So “a has a log-concave /
ultra-log-concave law ⇒ Var ≤ E ⇒ LC” (Newton/Poisson-binomial route) is dead at n=2.  (The probability
seat's conditional-pgf / conditional-log-concavity refutations are the pointwise version.)

### 3.3 Other analytic shortcuts screened

- scalar CS (2Vh² ≥ (Var−E)⟨u,Ku⟩) holds with 22×–38× margin (n=2): not a bottleneck but not proved.
- vector-valued (Schur complement) Cauchy–Schwarz with F=(u₁,u₂) or (u,h²): value ≤ the scalar CS one
  that is already known; no new lever.
- a “spectral gap” proof: the smallest nontrivial eigenvalue of the p-reversible K is 0.0391 at n=2 .60
  (and .9886 is the largest <1): no gap, and the response c_j² sits on the small eigenvalue.  lc-proof §4.1.
- “C₁−Dirichlet” with the KKT slack η=Wp−m: Ση = .2704 at n=2 .60 (η has 29 positive entries; max
  .01581) and .0274 at .56.  η is large exactly where P1 dies (33-code branch).  Nothing linear in ⟨1,η⟩
  matched C₁ (tested only |0.60, .56|: no relation claimed).

## 4. Falsifier I would run first

Run the **n=2→3 projection of FS-2** (a change-of-coordinates test) in parallel with the **SAT lift of
FS-1** (k=4..6 cohomomorphism).  But the single cheapest falsifier is the **C₁ witness** above: it
permanently prevents any future seat from proving LC from symmetric-joint data alone.  It is a one-line
algebra check and should be in the ledger.

## 5. Fusion / adversarial notes (two named seats + two more)

- **Adversarial to field-probability FP-1/FP-3 (read in full).**  I independently confirm their CNA
  refutation and add the stronger guard: the *averaged* C₁ is also not a consequence of symmetric
  marginals (my §3.1, −0.24 witness).  So FS-2's “no KKT” plan cannot work, and their CSB (pointwise
  conditional) is the logically right strength.  Fusion: my §3.2 kills the a-distribution log-concavity
  complement to their conditional-pgf kill.
- **Fusion with field-number-theory NT-1 (Hasse norm relaxation).**  NT-1 is the only other place where a
  *non-inequality* arithmetic condition is imposed on the Delsarte orbit values.  A spectral point route
  remains Face I: my FS-1 is exactly its “global” complement (if NT-1 yields a cohomomorphism inequality).
- **Fusion with fresh-eyes-b #12 (Bratteli diagram / infinite-state) and #11 (non-Perron).**  FS-3 is the
  finite-description version: a finite set of matrices with non-Perron JSR.  The one recorded C₅ JSR probe
  (stage22) saturated at 3.0 and should be treated as a warning, not a theorem.
- **Adversarial to fresh-eyes-a #5 / #18 (stability; equality duality).**  no new analytic object there; the
  spectral connectedness in FS-1 is the only place where the equality case (no gap) could become a proof.

## 6. Why this is not a re-run

FS-1 is explicitly listed in the archive as *not executed* (lit_scout:173) and has no C₇ instance;
FS-2 is a new (annealed / integral) formulation of the LC problem and it is *killed by its own first gate*
(joint convexity at n=1); FS-3 is the nonstationary JSR/S-adic shape named but never built, with the
stage22 C₅ saturation as the known warning.  The three first checks (C₁ witness, a-dist log-concavity,
vector CS) are new negative facts not in the record.  I do not resurrect any closed family; all citations
to closed lines say which assumption was used.

## 7. Archive search log (all via wick `scripts/archive_search.py`, 2026-12-17)

`Fourier uncertainty principle`; `log-concavity log concave`; `transfer operator`; `operator inequality`;
`variational principle`; `Brunn-Minkowski`; `Prékopa` (0 hits); `entropy power`; `thermodynamic formalism`;
`ergodic optimization`; `Hausdorff-Young`; `Donsker-Varadhan large deviations`; `Ruelle transfer`;
`Dirichlet form`; `spectral gap`; `sign uncertainty Cohn Elkies`; `harmonic analysis restriction`;
`Cohn-Elkies`; `sign uncertainty`; `Kakeya`; `Fourier restriction`; `Bochner positivity`;
`positive definite function`; `uncertainty entropic`; `Hirschman Beckner`; `additive energy`; `Freiman`;
`Bohr set`; `large spectrum`; `asymptotic spectrum spectral point`; `new spectral point`;
`W32.3 complement sacrifice`; `graph entropy`; `Körner` (0 hits); `subadditive variational`;
`topological entropy`; `nonlinear Perron`; `Perron Frobenius eigenvalue`; `free probability`;
`random matrix`; `Toeplitz Szegő determinant`; `Weyl law`; `Bergman kernel reproducing`; `Gaussian process`;
`Ruelle zeta`; `Selberg trace`; `operator monotone`; `matrix convexity`; `heat kernel`; `Brownian`;
`variational free energy Gibbs`; `joint spectral radius`; `substitution subshift code`;
`S-adic sequence entropy`; `beta shift entropy theta`; `cohomomorphism polynomial inequality`;
`spectrum connectedness polynomial`; `non-monotone polynomial inequality asymptotic spectrum`;
`convex corner Vrana spectral point`; `operator system Haagerup tensor norm Shannon capacity`;
`quantum graph parameter new spectral point`; `entropy uncertainty Delsarte`;
`maximum entropy Fourier support independent set`; `Rényi entropy uncertainty`; `Hirschman Delsarte entropy bound`;
`entropy Delsarte bound`; `probabilistic refinement asymptotic spectrum`; `quantum asymptotic spectrum`;
`graph parameter multiplicative strong product`; `Vrana`; `Rényi theta`; `theta alpha`; plus the scan of
§1 (representative hits only, lines cited above).

## 8. Reproduction

All numerical checks were run on wick (CPU only, CUDA_VISIBLE_DEVICES=''); ephemeral scripts only.
1. **C₁ witness:** n=2, u=(0,0),v=(1,1), p=(½,½), s=.5: W_s, m=(1+s²)/2, q as above, a(u,v)=2.
   Arithmetic: t=s²/(1+s²)=.2, C₁=4t²−2t=−.24 (exact).
2. **a-distribution:** recompute with the saved n=2 .56 KKT support (21 points, lc-proof `adist.py`).
   n=1 minimizers and the W_s-formula support were also checked by the same script.
3. **n=1 joint-convexity witness:** H=[2W_s, 2A p; 2A p, 0] restricted to the 6-dim tangent of the simplex
   × the s-direction has min eigenvalue −2.11/−2.07/−2.09/−2.35 at s=u₁/.56/.58/.60 over 2000 random p.
4. **n=2 quantities reproduced to 1e−10:** m=.09325707017, E=.2998087542, Var−E=.0163384787,
   Vh=.0936715720, Kuu=.0488603340, Θ=.1710046653, C₁=.26062714 (lc-proof §6 row .60).
5. **Vector CS:** F=(u₁,u₂): .06310; F=(u,h²): .23243 (vs scalar Vh²/Kuu=.17958; need .008169).
6. **η stats:** s=.60: Ση=.2704036, max η=.0158087, 29 positive entries; s=.56: Ση=.0274131.
7. **JSR probe prior:** stage22 wedge_d_c1:101–103 (C₅, k=1): JSR=3.000000=α(C₇).
