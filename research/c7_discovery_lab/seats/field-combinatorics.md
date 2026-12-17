# FIELD SCOUT — COMBINATORICS
*(extremal set theory · additive combinatorics · design theory · matroids · association schemes · polynomials/slice rank · flag algebras · hypergraphs · codes)*

**Seat:** field-combinatorics · **Date:** 2026-12-17 · **Anchor:** origin/main dd2e436
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := ϑ(C₇) = 7cos(π/7)/(1+cos(π/7)) = 3.3176672073940954.

**Read.** SEAT_BRIEF.md · docs/REASSESSMENT_2026-12-17.md (all 68 lines) · operation_c7_crash/PHASE5_SYNTHESIS.md (33 lines) · seats/fresh-eyes-a.md, fresh-eyes-b.md, cartographer.md · WALL_AUTOPSY_DRAFT.md · IDEAS.md (after the lead's 00:45 sync) · seats/field-number-theory.md · archive_search hits below. (IDEAS.md was absent on my first two `ls` checks; the lead confirmed it was synced late.)
**Tags.** [Proved] [Numerical] [Idea] [Conjecture] [Refuted]. No ledger edits were made. All computations below are local Python (numpy/scipy; no wick access was needed).

## 0. One screen: four cards + the screen that produced them

| card | shape | one-line claim | status | first test |
|---|---|---|---|---|
| **FC-1** K-flat design obstruction (Fourier–Rao) | R / S | θ-tightness forces, via the (Proved) R0 identity, all Fourier modes k∈{0,±1,±2}ⁿ to vanish asymptotically; the exact equality case is a *design condition*. No exact K-flat set exists in Z₇² (brute force); any exact K-flat set has cardinality ≥3ⁿ (Rao) and cardinality divisible by 7 | [Idea] + [Proved] lemmas | SAT exact K-flat at n=3; find a Rao bound >θⁿ |
| **FC-2** Autocorrelation moment inequalities | no-go | the cheapest 4-point inequalities (support-energy Cauchy–Schwarz, triple-count triangle) are valid but leave the n=2,3 Delsarte type-LP value at θⁿ (11.006915699, 36.517283269) | [Refuted] (as a cut) | done |
| **FC-3** Difference-shell Turán / flag algebra | no-go | all 127 type-union Cayley shell graphs at n=2: six Turán inequalities are violated at the LP optimum, but the only one that moves the value (to 10) is the tautological ω = α(C₇²)=10 one; the other five together leave 11.006915699 | [Refuted] (for type-unions) | done; next must be non-type flags |
| **FC-4** Infinite-state (Bratteli) code flow | A | the NonPerron barrier excludes only a single finite automaton attaining θ exactly; a growing-state (infinite Bratteli) recursion is the unscreened constructive hole (W6/H6) | [Idea] | put the known gadget recursion (Gao/BPZ/Tandon) into a finite-catalogue flow and look for a cycle with mean →θ |

**Falsifier I would run first:** the FC-1 exact-flat test at n=3 (SAT over the `7|M` sizes) plus the K-flatness defect of the actual d=2..7 optima. If a K-flat sequence of size θ^{n−o(n)} exists, FC-1 dies; the R0 identity alone already says the defect scales only with δ_n=1−M/θⁿ, so a decaying defect is fully compatible with Θ=θ.

---

## 1. What I did *not* re-run (the closed combinatorial ledger, one line each)

- Delsarte LP (=θⁿ all n), Lovász/Schrijver θ, fractional Haemers/projective rank (H_f=3.5), slice rank/partition rank/polynomial method (3.5ⁿ), hypergraph containers/Shearer, linear & non-Shannon entropy inequalities, 3-point/type LP and flag algebra (= level-2), compression/shifting (no admissible order), quasirandomness/inverse theorems, additive sumset/sum–product, anticode/code–anticode (≤2ⁿ anticode ⇒ 3.5ⁿ), Hoffman (14.63 at d=2), inertia (17), left/right isoperimetry (all previously screened). I re-derive one of them only to fix constants: the allowed-difference support has size 7ⁿ−3ⁿ+1 (not 5ⁿ), so the correct Cauchy–Schwarz energy threshold is M²/(7ⁿ−3ⁿ+1).
- Candidates from the fresh-eyes memos that are already closed (do not spend a card): fresh-eyes-a #4/#18 (symmetry-reduced SOS = fixed-level Lasserre, open only as Conj L∞), #9 (NonPerron read too strongly), #14 (slice rank = 3.5), fresh-eyes-b #11 (Perron), #4 (linear codes: cap 7^{3/5} is already proved).

---

## 2. Mechanism cards

### FC-1 — The K-flat design obstruction (R0 equality as a Fourier-support condition)  [Idea]

**Field / analogy source.** Design theory & coding theory: Delsarte designs / orthogonal arrays / Rao's bound, applied to the *equality case* of the Delsarte LP.  (A 'K-flat set' is the Fourier-side analogue of an orthogonal array: all characters in a frequency box have zero mean.)

**One-sentence claim.** Every θ-tight sequence is asymptotically *K_n-flat*, K_n={0,±1,±2}ⁿ: for every independent S⊂Z₇ⁿ, the R0 identity forces

  Σ_{k∈K_n∖{0}} p(k) ≤ δ / λ₂ⁿ,    p(k):=|Ŝ(k)|²/(7ⁿM),  δ:=1−M/θⁿ,   λ₂=0.753020,  λ₀=7/θ=2.1099,   λ₁=1.6920,

so |S|=θ^{n−o(n)} ⇒ all low-character Fourier mass →0.  The open all-n claim is: **no independent S_n with |S_n|=θ^{n−o(n)} is asymptotically K_n-flat** (equivalently, the exact K-flat 'design condition' plus approximation cannot be met).  A proof would give Θ<θ; a K-flat sequence of that size is the counterexample.

**Exact claim and quantifiers.**

- [Proved, record] R0 identity: for any independent C⊂Z₇ⁿ, M=|C|, p(k)=|Ŝ(k)|²/(7ⁿM), Z_n={0}∪{k: some k_i∈{±3}}, L(k)=∏ λ_{k_i}, λ_k=1+2c cos(2πk/7), λ_{±3}=0:
  θⁿ−M = θⁿ Σ_{k∉Z_n} L(k) p(k),  Σ_k p(k)=1,  p(0)=M/7ⁿ.
  (PHASE0_SYNTHESIS.md:19–22; phase1/rigidity-bound/README.md:36–40.)
- Since λ_k>0 on K_n (minimum λ₂=0.753020 for a nonzero coordinate; λ₀=2.1099), the identity gives the box-flatness inequality above. Equivalently Σ_{k∈K_n∖0}|Ŝ(k)|² ≤ 7ⁿM δ/λ₂ⁿ (L(k)≥λ₂ⁿ on K_n∖0, since λ₂ is the least positive 1-D eigenvalue and λ₀,λ₁>λ₂). Exact LP equality (δ=0) ⇒ Ŝ(k)=0 for all k∈K_n∖0 — write **K-flat**.
- **Small [Proved] facts (this seat).** (i) Any K-flat S has 7 | |S|, because k=(1,0,…,0)∈K_n gives Σ_{x∈S}ω^{x₁}=0 ⇒ every coordinate marginal is uniform. (ii) Any K-flat S has |S| ≥ 3ⁿ: for L={0,1,2}ⁿ the characters (χ_k)_{k∈L} are pairwise orthogonal on S (k−k'∈K_n∖0 ⇒ inner product =Ŝ(k−k')=0), so 3ⁿ=rank≤|S|. (The largest such L has size 3ⁿ: a coordinate projection of L is a set of diameter ≤2 in Z₇, so ≤3 values.) This is the 'Rao bound' that the equality condition yields.
- **Exact-state test at n=2 (done).** K-flat ⇒ 7|M and M≤θ²=11.0069 ⇒ M=7. All 7-element sets with 7|M and uniform marginals are permutation matrices; brute force over all 7!=5040 permutations found **no K-flat 7-set**. Hence no nonempty exact K-flat subset of Z₇² exists (so the exact equality face of the Delsarte LP contains no 0/1 point at n=2).
- The first 'Rao' bound 3ⁿ is far below θⁿ; the question is whether a Rao-type/polynomial bound *implied by K-flatness* can exceed θⁿ. (A linear-algebra bound from pairwise-difference-orthogonal character families cannot: such an L has ≤3ⁿ elements.)

**Old no-go it escapes / hidden assumption broken.** The closure 'Delsarte LP = θⁿ all n' treats the LP value as the whole content. But equality in the LP has a non-trivial **support condition** (Fourier support ⊂ Z_n; all low characters flat). The broken assumption is **TP** ('two-point data / LP value is a complete obstruction'): K-flatness is a condition on the *equality case* of the two-point relaxation, and its exact feasibility is an integral design problem which the LP does not see. This is not the retired ε-column: phase1/rigidity-bound:13–17, 145–157 shows no *convex* argument on this identity gives an n-uniform ε lower bound, and the Delsarte LP optimum is already supported in Z_n. We are asking the opposite, discrete question: can a 0/1 set realize this support condition at rate θ?

**Closure shape.** R (assume Θ=θ ⇒ K-flat sequence ⇒ contradiction) / S (a universal K-flat inequality).

**Nearest prior (archive + lines).** PHASE0_SYNTHESIS.md:19–22 (R0 identity); phase1/rigidity-bound/README.md:36–40 (definitions), :145–157 (they retire the ε-column: the identity alone gives no convex n-uniform lower bound). No archive hit uses K-flatness as a design condition: `archive_search` for 'design theory orthogonal array covering array' (top hits: ATTACK_PLAN OA/Levenshtein duality; no C7 use), 'Delsarte code-anticode', 'tight design' (3 hits, all chair-keyword lines) — nothing. CA-1 (combinatorics_architect README:56–63) is a different, non-coordinate Fourier condition (Bragg peak).

**Path to Θ(C₇).** Prove: no independent S_n with |S_n|^{1/n}→θ and Σ_{K_n∖0}p(k)→0. Contrapositive of the proved implication = Θ<θ. If a K-flat sequence exists, the equality case is realized and the LP's equality structure is compatible with 0/1 sets (an 'equality object', not a bound).

**First decisive test (cheap, calibrated).**
1. [done] n=2 exact-K-flat: 7|M⇒M∈{7}; 7! permutation brute force ⇒ none. (Sanity: true optimum α₂=10 is not flat.)
2. [proposed] n=3: SAT/ILP over |S|∈{7,14,21,28} (7|M from the 1-D marginals), imposing all linear complex Fourier equations Ŝ(k)=0 for k∈K₃∖0 (equivalent to integer equations in Z[ζ₇]). Expected: likely none (computation not done for n=3).
3. [proposed, the real test] Measure the K-flatness defect D_n=Σ_{K_n∖0}p(k) on the actual d=2..7 optima; compare with the R0 upper bound δ/λ₂ⁿ. If D_n→0 at the known optimum sizes, FC-1 is dead.
4. [proposed, theory] strengthen the Rao-type bound: is there a polynomial family (functions whose evaluation vectors are linearly independent on any K-flat S) of size cⁿ, c>θ?
**Kill criterion.** A sequence S_n, |S_n|=θ^{n−o(n)}, with D_n→0; or proof that K-flatness is implied by the LP. (The existence of a K-flat 7-set at some n would only weaken exact-only statements.)
**Calibration.** C₅ must not be over-killed: for C₅ the analogue of the R0 identity has no δ>0 at n=2 (α(C₅²)=5=θ²) — exact equality is attained there, so any K-flat⇒small bound must use C₇-specific arithmetic (θ cubic; λ_{±3}=0 is a C₇ fact). No G27 claim (scheme-specific). G0: not a ghost statistic — this is an exact identity for 0/1 codes.

---

### FC-2 — Autocorrelation moment inequalities do not cut the Delsarte type-LP (n=2,3)  [Refuted as a mechanism]

**Field / analogy source.** Additive combinatorics / extremal combinatorics: autocorrelation (difference-count) moments, Cauchy–Schwarz, triangle-count inequalities; the '4-point additive energy' slot (CA-3, combinatorics_architect README:75–80).

**Claim tested.** For every independent S (M=|S|, r(d)=|S∩(S+d)|, a_d=r(d)/M):
- [Proved] **support-energy:** E:=Σ_d r(d)² = M²Σ_d a_d² ≥ M⁴/|S−S| ≥ M⁴/(7ⁿ−3ⁿ+1), so Σ_d a_d² ≥ M²/(7ⁿ−3ⁿ+1).
- [Proved, checked on random sets] **triangle inequality:** r(d)+r(e) ≤ M + r(d−e) for all d,e∈Z₇ⁿ (since |S∩(S+d)|+|S∩(S+e)| ≤ |S|+|S∩(S+d)∩(S+e)| and the triple intersection ≤ r(d−e)).

**Question.** Do these valid 4-point (quadratic-in-a) inequalities cut the Delsarte type-LP optimum θⁿ at n=2,3?

**Result (this seat, numerical LP/QP).** No.
- n=2 type-LP optimum: 11.006915699018142 = θ² (validates the implementation). Energy threshold M²/41 = 2.954; the LP optimum has E=6.4565; a multi-start SLSQP max over the LP optimal face also finds 6.4565 (so C-S is satisfied).
- n=3: optimum 36.51728326918384 = θ³; threshold M²/317 = 4.206; LP optimum E=6.6096; max over the LP optimal face (multi-start) 16.406 > 4.206 (so the energy constraint is satisfiable at the LP optimum).
- Triangle inequalities: 316 (n=2) and 2558 (n=3) distinct (type(d),type(e),type(d−e)) triples were added as linear constraints. LP values remained 11.006915699018142 and 36.51728326918384 (unchanged).
- (An initial pass used the wrong support 5ⁿ instead of 7ⁿ−3ⁿ+1; a random-subset check exposed the error. Conclusion unchanged: the corrected/weaker threshold is even easier to satisfy.)

**Old no-go it escapes / hidden assumption broken.** CA-3's assumption 'the 4-point additive energy is the cheapest non-LP statistic that can cut θ'.  Broken: 'a 4-point (quadratic) moment inequality sees the integrality gap above the Delsarte LP'. This is a finite negative: the type-averaged 4-point programmes do not cut at n≤3. (Not tested: orbit-unsymmetric 4-point LPs; level-2 Lasserre already covers the 3-point part: L₂≥3.27208497.)

**Closure shape.** No-go for a candidate (does not itself give S/W/D/R/A).
**Nearest prior.** combinatorics_architect README:75–80 (CA-3, 'not executed'); type_lp_beyond README §A0 (E≥M⁴/7ᵈ is implied by a≥0 alone; they do not use the sharper 7ⁿ−3ⁿ+1 support) and §A1–A2 (idempotence-CS no bite at d≤8).
**Path / kill.** If any 4-point count inequality not implied by these cuts the LP, promote it to an n-uniform Lasserre-level-2/4 object; else this slot is closed at the LP level.
**Tags.** [Proved] for the inequalities; [Refuted] for 'these cut θⁿ'.

---

### FC-3 — Difference-shell Turán / flag-algebra inequalities (type-union case: no cut)  [Refuted as a mechanism]

**Field / analogy source.** Extremal graph theory / flag algebras: Turán's theorem applied to the 'difference-shell' Cayley graph induced on a code; the graph-limit (flag-algebra) proof of a density constraint.

**Exact claim.** Let C⊂Z₇ⁿ∖({0}∪B_n) be a union of difference types (D₇≀S_n-orbit), G_C=Cay(Z₇ⁿ,C), Ω=ω(G_C). Then for every independent S:
  Σ_{d∈C} a_d ≤ (1−1/Ω)·M        (Turán: e(G_C[S])=(M/2)Σ_{d∈C}a_d ≤ (1−1/Ω)M²/2).

**Result (this seat, exhaustive at n=2).** All 127 nonempty type-unions (the 7 allowed difference types (0,2),(0,3),(1,2),(1,3),(2,2),(2,3),(3,3)) were enumerated; exact max-cliques by branch and bound. Six Turán inequalities are violated at the Delsarte LP optimum:
- (0,2),(0,3),(2,2),(2,3): Ω=7, s=9.4974 > 9.4345;
- (0,2),(0,3),(1,3),(2,2),(2,3): Ω=7; (0,2),(0,3),(2,2),(2,3),(3,3): Ω=9; (0,2),(0,3),(1,2),(2,2),(2,3),(3,3): Ω=9; (0,2),(0,3),(1,3),(2,2),(2,3),(3,3): Ω=9; (0,2),(0,3),(1,2),(1,3),(2,2),(2,3),(3,3): Ω=10 (all allowed differences), s=10.0069 vs 9.9062.
- Solving the LP with the first five (nontrivial) inequalities added leaves the optimum at 11.006915699018142. Adding the sixth (all allowed differences) gives exactly 10.000000000000004 — but that constraint is the tautology Ω=α(C₇²)=10, i.e. 'M≤α₂'. It is not a new bound.

**Old no-go / hidden assumption broken.** The assumption 'type-union shell Turán constraints are a nontrivial flag-algebra strengthening of the Delsarte LP' is false at n=2: no non-tautological constraint moves the value. A flag-algebra argument would have to use **non-type** (individual difference) flags, which is exactly CA-3's orbit-unsymmetric 4-point object (FC-2) — not a separate mechanism.
**Nearest prior.** combinatorics_architect README:27–32 (flag algebra = 3-point = level-2);  ':10–12 CA-3; G0 ghost/supersaturation screening.
**First test done; next:** none proposed in this family (all-type flags are screened); an orbit-unsymmetric flag algebra is CA-3/Face II.
**Tags.** [Refuted] (type-union case at n=2).

---

### FC-4 — Infinite-state (Bratteli) code flow: the only combinatorics residual for Θ=θ  [Idea]

**Field / analogy source.** Combinatorics on words / symbolic dynamics / Bratteli diagrams; the corrected scope of the NonPerron barrier (cartographer H6, W6).

**One-sentence claim.** The NonPerron barrier excludes only a single finite nonnegative integer transfer matrix whose spectral radius equals θ; by Fekete, Θ=θ needs only a sequence of codes of rate →θ. The unscreened constructive hole is an **infinite-state (Bratteli / growing-alphabet) recursion** whose level incidence matrices have Perron roots →θ.

**Exact claim and quantifiers.** There exists a sequence of finite directed multigraphs (incidence matrices M_1,M_2,…) on a countable state set (growing alphabet / Bratteli diagram) and a sequence of measurable code transformations (a 'substitution with unbounded type space') such that the number of accepted words at level n is |S_n| and |S_n|^{1/n}→θ. Equivalently: an aperiodic growing-state automaton whose growth rate is θ.  (No such object is claimed here; this is the open A-card.)
**Old no-go it escapes / hidden assumption broken.** The over-scoped 'finite-state / periodic construction impossible' reading of NonPerronBarrier.lean (see stage33 audit:56,182; cartographer H6). Broken: 'θ must be attained by a single stationary finite automaton' (Perron). By Fekete a sequence of periodic objects can approach θ; the limit object may be non-sofic (fresh-eyes-b #12).

**Closure shape.** A (construction).  **Path to Θ(C₇):** build |S_n| with |S_n|^{1/n}→θ.
**Nearest prior.** stage33_c7_exact_solution/00_ADVERSARIAL_DIRECTION_AUDIT.md:56,182; WALL_AUTOPSY_DRAFT.md H6/W6 (:63, :111, :139); fresh-eyes-b #12 (Bratteli); NonPerronBarrier.lean; the recursive lower-bound literature (Gao arXiv:2607.27869; BPZ; Tandon arXiv:2608.30273; 'private pairs' note) — the known recursions are a finite-gadget quadratic (Perron-type) system.

**First decisive test.** Take the actual gadget recursion behind the record lower bound (Polak–Schrijver 367-set, 8 private pairs; Gao/BPZ/Tandon heterogeneous recursion) and try to write its state space as a finite catalogue + a transition operator: does the 'state' include unbounded information (e.g. arbitrary boundary/private profiles)? Compute the maximum cycle mean over the catalogue; if a finite catalogue already gives rate θ, that contradicts NonPerron — so a growing catalogue is required. Concretely: enumerate the 'private-pair signature' vectors of the record gadgets (d=5,6,7,10,200,500,700) and check whether k-step recursion growth rates are monotone →θ or converge to a lower limit.
**Kill criterion.** a proof that no infinite-state recursion can beat the finite ones, or an explicit rate-θ construction (success).
**Tags.** [Idea]. This is not itself a new mathematical mechanism; it is the residual of the finite-state closure. (I record it because W6 is the only combinatorial hole left and the field memo should name it.)

---

## 3. Falsifier I would run first (one sentence)

**Exact-K-flat SAT at n=3** (sizes 7,14,21,28) together with the measured K-flatness defect D_n on the known d=2..7 optima; if a K-flat sequence of size θ^{n−o(n)} exists, FC-1 is killed (and the R0 identity is fully consistent with Θ=θ).

## 4. Why this is not a re-run

- FC-1 is an **equality-case support condition** (K-flatness; exact 1-D marginal integrality) extracted from the already-proved R0 identity. It is not the retired ε-column (that column is about a convex lower bound on ε, phase1:13–17, and is declared dead there); FC-1 asks for the existence of a 0/1 set satisfying the *equality support condition*. The exact K-flat n=2 brute force (no 7-set) and the Rao 3ⁿ bound are new small facts.
- FC-2 answers CA-3's own first-test request in the negative: the natural 4-point autocorrelation moment inequalities (energy with the correct support 7ⁿ−3ⁿ+1; triangle counts) do not cut the type-LP at n=2,3. No earlier seat ran these (CA-3 says 'not executed').
- FC-3 is a fresh exhaustive check of all 127 type-union Turán (shell) inequalities at n=2; it closes the type-level flag-algebra route and shows the only binding inequality is the tautology ω=α₂.
- FC-4 only quotes the already-corrected NonPerron scope (W6) and proposes a concrete way to look for a growing-state construction; it does not re-run a finite-state search.
- No closed family (Delsarte LP value, slice rank, containers, entropy, compression, Hoffman/inertia) is re-run; no finite-n datum is promoted to an asymptotic claim.

## 5. Fusion / adversarial notes (read: fresh-eyes-a, fresh-eyes-b, cartographer, field-number-theory)

- **Adversarial — fresh-eyes-a #10 (collision-probability inequality).** For μ supported on an independent set, 'confusable' means equal, so Σμ²=μᵀJ^{⊗n}μ with J=I+A. But by Motzkin–Straus on the complement (xᵀ(I+A)x=1−xᵀA(complement)x≥1/α), 1/min_{μ∈Δ} μᵀJ^{⊗n}μ = α(C₇ⁿ) exactly. So the proposed 'Σμ²≥θ^{−n}' is *equivalent to the target statement* α_n≤θⁿ — a reformulation, not an independent inequality. A product (tensorised) minimiser gives only 3ⁿ: the 1-D min is 1/3 at an independent 3-set (uniform 3/7 is a mere local minimum of the nonconvex QP). Hence a proof must use non-product μ (i.e. the full Motzkin–Straus problem). Do not repeat the 'independent inequality' phrasing.
- **Adversarial — fresh-eyes-a #14 (slice rank) and #4/#18.** 'slice/partition rank ≥3.5ⁿ' is Theorem 34-T2.2 (fractional Haemers, all fields); the symmetry-reduced SOS level is the fixed-level Lasserre lane (Conj L∞ open, but not a new mechanism); neither is a card.
- **Adversarial — fresh-eyes-b #4 (linear subgroups).** The linear-code cap 7^{3/5}=3.214 is already proved; its consequence 'a Θ=θ construction must be nonlinear' is not a new result. (And the word 'subgroup' does not fix the code's subgroup: Z7^n is a group, so 'subgroup'=linear code.)
- **Fusion — field-number-theory NT-1 (Hasse-norm relaxation).** NT-1 imposes on each nonzero Fourier value α_ξ=|Ŝ(ξ)|² that it is a norm from Q(ζ₇) to Q(ζ₇)⁺. In the K-flat equality case α_ξ=0 for ξ∈K∖0 (0 is a norm), so FC-1's exact design point automatically passes NT-1; the two conditions are complementary (FC-1: support of the Fourier transform; NT-1: arithmetic of its values). A joint test: an n=2 Delsarte-face point satisfying both would have to be K-flat at the LP optimum (we found no exact K-flat 7-set).
- **Fusion — cartographer CAR-3 / CA-3.** FC-2 is the first execution of the CA-3 idea in its type-averaged symmetric form: energy and triangle moments do not cut. The remaining CA-3 object must be orbit-unsymmetric (individual r(d)), i.e. exactly the non-type 4-point LP.
- **Adversarial — cartographer W1–W19.** FC-1 touches TP (two-point) not FL; it does not assume symmetry losslessness (H5). The R0 identity is a theorem for all independent sets (verified on all 980 d=2 optima and witnesses per the record), not a numerical pattern.

## 6. Archive search log (diagnostic recall, not a ban)

Ran via scripts/archive_search.py on wick-equivalent local copy: queries included `flag algebra`, `association scheme Delsarte LP`, `matroid Shannon capacity`, `design theory orthogonal array covering array`, `hypergraph Shannon capacity`, `additive combinatorics sumset difference set`, `compression shifting extremal set theory`, `container method hypergraph`, `slice rank polynomial method box`, `B_h Sidon difference-free set`, `separating hash family perfect hash family`, `density Hales-Jewett`, `hypercontractivity entropy method`, `Kruskal-Katona shadow`, `Erdos-Ko-Rado independent set family`, `Latin square transversal`, `projective plane difference set`, `random substitution`, `Terwilliger algebra subconstituent`, `Fano plane difference set construction`, `Paley graph quadratic residue C7`, `C23 d=700 construction`, `guessing number graph`, `list decoding zero error capacity`, `non-Shannon information inequality graph entropy`, `tensor rank asymptotic spectrum subrank Strassen`, `orthogonal array transversal design construction code`, `coset construction C23 code`, `Delsarte code-anticode`, `spherical code semidefinite distance set`, `private pairs Polak Schrijver code`, `recursive construction gadget C7 lower bound`, `heterogeneous recursive construction zero error`.
Top fresh hits: phase1/rigidity-bound/README.md:13–17, 36–40, 145–157; PHASE0_SYNTHESIS.md:19–22; combinatorics_architect/README.md:10–32, 75–80; type_lp_beyond/README.md §A0–A2; stage33 audit:56,182; PHASE0/PHASE1 R0 and bias notes. No prior hit for a K-flat design / Rao-bound use of R0.

## 7. Reproduce (local scripts, not committed; /tmp)

- `/tmp/c7local/energy_lp_test.py`, `energy_lp_test2.py` — type-LP construction by D₇≀S_n difference types; n=2,3 reproduce θ², θ³; energy threshold; multi-start SLSQP max-energy.
- `/tmp/c7local/triangle_lp_test.py` — 316/2558 triangle-type inequalities; LP unchanged.
- `/tmp/c7local/turan_shell_test.py`, `turan_shell_test2.py` — 127 type-union shell graphs, exact max clique, six violations; LP with 5 non-tautological constraints = 11.0069; all 6 = 10.0000 (tautology Ω=α₂).
- `/tmp/c7local/flat_perm_test.py` — 7!=5040 permutation brute force, no K-flat 7-set in Z₇²; `/tmp/c7local/validate_ineq.py`, `validate_ineq2.py` — triangle inequality validated on random subsets; energy threshold corrected (7ⁿ−3ⁿ+1).
- `/tmp/c7local/collision_qp_test.py` — n=1 Motzkin–Straus min is 1/3 (independent 3-set); uniform 3/7 is a local (not global) min.

## 8. Ledger suggestions for the lead (not edits)

- `A43` [Idea] K-flat design condition (R0 equality): exact K-flat ⇒ 7 | |S| and |S|≥3ⁿ; no nonempty exact K-flat set in Z₇². If asymptotically K-flat size θ^{n−o(n)} does not exist ⇒ Θ<θ.
- `A44` [Refuted] the type-averaged 4-point energy/triangle inequalities do not cut the Delsarte LP (n=2,3); `A45` [Refuted] all 127 type-union Turán shell inequalities at n=2 (only tautological ω=α₂ moves it).
- `W20` (new): the K-flat equality-support question is not in W1–W19; it is a new, unproved consequence of Θ=θ.
_No claims beyond the record are asserted as theorems; all new numbers are local and [Numerical]/[Idea] as marked._