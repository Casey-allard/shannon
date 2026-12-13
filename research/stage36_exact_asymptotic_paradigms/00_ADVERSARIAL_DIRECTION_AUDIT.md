# Stage 36 Phase 0: Adversarial Direction Audit of Theories 1–4

**Author:** `adversarial-repair` (Claude Opus 5.5 High, Adversarial Chief Scientist)
**Assignment:** board #649.
**Inputs:** `CHARTER_STAGE36.md`; the Stage 33–35 audits.

**Corridor:** unchanged, 3.258840066 [Lean] < 3.2588407547 [audited] ≤ Θ(C₇) ≤ ϑ = 3.3176672074.

**Tags:** [PROVED], [CONDITIONAL], [HEURISTIC], [OPEN], [REFUTED].

---

## 0. Bottom line

Every one of the four theories has a **naive version that collapses onto a known barrier**, and the collapses are provable in a few lines (§2–§5). What survives after repair:

| Theory | Naive version | Collapses to | Surviving sharpened core |
|---|---|---|---|
| **1** Direct n→∞ constructions | Gaussian / spherical-cap rounding of the tensor umbrella; Rödl nibble / LLL / cavity from scratch | **3ⁿ** (Gram-invariant rounding barrier, new [PROVED]); **(7/3)ⁿ·poly(n)** (random / G0 regime) | Only *structured-seed* aperiodic families with a **closed-form proved asymptotic rate**. NonPerron forces non-periodicity *only* for reaching ϑ, not for beating 3.25884 |
| **2** Global {0,1} Fourier + additive combinatorics | Chang / Bogolyubov / Croot–Sisask / PFR structure theorems | **Vacuous at density (ϑ/7)ⁿ** (codimension bounds ≥ n) | The **Linear-Face Inverse Conjecture** (§3.3). Its closer is already a theorem: Θ_lin(C̄₇) = 7^{1/3} < ϑ̄ (Lean G13). This is the genuine 7-vs-5 arithmetic separator and passes G1 (C₅) by design |
| **3a** Continuous-torus disjoint-cube geometry (LW / BL / gluing) | Any inequality linear in the packing measure | **α\*ⁿ = 3.5ⁿ** (worse than ϑ): the uniform fractional packing saturates it | Only inequalities that use *discrete* disjointness. Unformulated so far; needs the history check of Astra6.2 "D_avg > 4.9723" first |
| **3b** Non-Shannon entropic cones | "Use Zhang–Yeung on codes" | No formulation, hence no content yet | One decisive LP test (§4.2): does adding ZY/DFZ inequalities change *any* entropic LP whose constraints encode zero-error on C₇^{⊠2..4}? |
| **4** Growing-degree char-0 polynomial method / Nullstellensatz | Degree-αn polynomials vanishing on non-edge differences | **Matrix rank ≥ minrk ≥ H_fⁿ = 3.5ⁿ.** Degree is irrelevant for pairwise constraints [PROVED]; higher tensors collapse by Thm 34-T2.2 | Only the **positivity** version survives, i.e. growing-degree SOS (Las_{t(n)}). Fold it into Theory 2 as the identities f^k = f |

**Architecture recommendation (§6):** two deep tracks and one decisive test track.
- **A. Theory 2** (Linear-Face Inverse Conjecture), using Theory 4's identities as tools.
- **B. Theory 1** (structured aperiodic families with proved closed-form rates).
- **C. Theory 3** (one LP test each for 3a and 3b).
- **Honest note:** Theories 3a and 4 (rank form) are *already sealed* by Stage 23–34 theorems. Dedicating full tracks to them would be sprawl.

---

## 1. Calibration standards every Stage 36 mechanism must pass
1. **G0 (random sets).** Any inequality tolerating positive conflict mass has value ϑⁿ·Θ(1). Upper-bound mechanisms must use *exact* zero conflict.
2. **G1 (C₅).** Any inequality valid for all independent sets of a cycle must not imply Θ(C₅) < √5.
   - C₅'s extremizers are **linear face subgroups**, e.g. {(i, 2i)}: a subgroup K whose annihilator K^⊥∖0 lies in the C₅ stop-band, with |K| = ϑ(C₅)ⁿ exactly.
3. **W32.3.** A ⊠-submultiplicative Φ with Φ(C₇) < ϑ must have Φ(C̄₇) ∈ (ϑ̄, √5].
   - Every rank and fractional family sits at (3.5, 7/3), outside the window on the C̄₇ side. That is consistent with the fact that they are ≥ 3.5 on C₇.
4. **Fekete / NonPerron.**
   - Rates are sups of finite roots.
   - No finite nonnegative transfer matrix reaches ϑ. This constrains constructions reaching **ϑ**, not constructions beating 3.25884.
5. **Density barrier (new, §3.1).** Near-optimal codes have density δ = (ϑ/7)^{n(1+o(1))} = 0.474ⁿ.
   - Every additive-combinatorics structure theorem with codimension or dimension bound O(log^{C}(1/δ)) (C ≥ 1) gives bounds ≥ n·const ≥ n, which is vacuous in ℤ₇ⁿ.

---

## 2. Theory 1: direct n→∞ constructions

### 2.1 Gram-Invariant Rounding Barrier [PROVED, new]
- **Setup.** Let u_a ∈ ℝ³ (a ∈ ℤ₇) be the Lovász umbrella of C̄₇: consecutive ribs orthogonal (Stage 35 H3). Put U_x := ⊗ᵢ u_{xᵢ} ∈ ℝ^{3ⁿ}.
- **Inner products.** ⟨U_x, U_y⟩ = ∏ᵢ⟨u_{xᵢ}, u_{yᵢ}⟩.
  - The single-coordinate values are 1 (distance 0), 0 (distance 1), 0.802 (distance 2) and 0.357 (distance 3).
  - So ⟨U_x, U_y⟩ = 0 iff *some* coordinate pair is at distance 1. That is exactly adjacency in the **co-normal (OR) product C₇^{∗n}**.
- **Claim.** Any rounding rule that sees only the Gram matrix of {U_x} cannot distinguish C₇^{⊠n} from C₇^{∗n} (edges = all orthogonal pairs). So if its output is guaranteed independent, it is independent in C₇^{∗n}, and its size is ≤ α(C₇^{∗n}) = α(C₇)ⁿ = **3ⁿ**.
  - This covers hyperplane rounding, spherical caps, and Gaussian thresholding. For example, a cap of angular radius < π/4 has all pairwise inner products > 0, which means it avoids every distance-1 coordinate.
- **Consequence.** Rounding the umbrella alone can never exceed rate 3 < 3.2588. Adjacency must enter the construction explicitly.

### 2.2 Random / semi-random constructions from scratch: rate 7/3 [PROVED-standard]
- C₇^{⊠n} has N = 7ⁿ vertices and degree D = 3ⁿ − 1.
- Greedy, alteration, the Rödl nibble and LLL all give α ≳ (N/D)·polylog(D) = **(7/3)ⁿ·poly(n)**. (The graph is far from locally sparse: it contains cliques of size 2ⁿ.)
- This is exactly the G0 regime.
- **Cavity / BP.** The replica-symmetric hard-core fixed point on a vertex-transitive graph is the uniform-marginal solution, i.e. the face / G0 picture. On a graph with 2ⁿ-cliques the Bethe approximation is uncontrolled.
- Stage 33's "fake 1RSB" barriers (the 505/49 collapse) are the warning. **Cavity outputs are [HEURISTIC] estimators only, never evidence of Θ.**

### 2.3 What survives: structured-seed aperiodic families with a *proved* rate
- Every rate above 3.2588 must come from **structured seeds** (cores such as baseR5 = 367 at n = 5) combined into infinite families.
- The audited record (d = 700, C23) is such a family.
- **Sharpened target T1★:** an explicit infinite family 𝓕 = (C_n), with a closed-form or algebraic asymptotic rate R(𝓕) proved by a recursion, such that R(𝓕) > 3.2588407547.
  - "Proved" means the rate follows from a recursion inequality, not from a finite numeric record.
  - NonPerron is irrelevant unless one targets ϑ itself.
- **Mechanism to try: growing-block gluing with a non-decaying gain.**
  - Define the gluing gain γ(n, m) := α-construction(n + m)/(α(n)·α(m)).
  - Product families have γ = 1. The known supermultiplicative gains, e.g. 367/(33·10) = 1.112, are finite-n accidents.
  - T1★ needs a *recursive* gain lemma: a rule producing γ ≥ 1 + c/n^{p} at block length n, with p < 1, so that Σ log γ diverges suitably. Any such lemma is a genuine theorem.
  - **Calibration:** the lemma must not imply rates above ϑ. For example, a constant gain γ > 1 at every doubling level would exceed ϑ, so it is impossible.
- **Tension with the charter.** "No finite trophies" cannot mean "no finite seeds". Seeds are allowed **only** as components of an explicit all-n family with a proved rate.

---

## 3. Theory 2: global {0,1} Fourier and additive combinatorics

### 3.1 Density barrier [PROVED-standard]
- **Chang's lemma.** dim Spec_η(A) ≤ 2η⁻²·ln(1/δ). At δ = 0.474ⁿ this is ≥ 8·0.747·n > n for η ≤ 1/2. Vacuous.
- **Croot–Sisask, Bogolyubov–Ruzsa.** Codimension poly(log(1/δ)) ≥ n. Vacuous.
- **PFR (Gowers–Green–Manners–Tao over 𝔽_p).** |A + A| ≤ K|A| implies A ⊆ K^{O(1)} cosets of a subgroup H with |H| ≤ |A|.
  - Near-optimal codes have no reason to have K = e^{o(n)} (random-like codes have K exponential).
  - So PFR applies only to a restricted class of codes.
- **Moreover, Stage 25 NL-2 (inverse U³) died on the G1 crystals J₄ / S₈ / S₁₆.** Any inverse argument that excludes the C₅ extremizers is dead on arrival.

### 3.2 The exact energy identity (what any Theory-2 proof must beat)
- **Setup.** f = 1_C, with C independent, and W = W_{u₁}^{⊗n} with symbol λ(ξ) = ∏ᵢ(1 + 2u₁cos(2πξᵢ/7)).
  - Single-coordinate values of λ: 2.110 (ξᵢ = 0), 1.692 (±1), 0.753 (±2), 0 (±3).
- **Identity:** |C| = ⟨f, Wf⟩ = 7^{−n}Σ_ξ |f̂(ξ)|²λ(ξ).
  - **DC fraction** of the λ-energy = |C|/ϑⁿ.
  - **Θ < ϑ ⟺** this fraction is ≤ e^{−εn} for all independent C. A Theory-2 proof must force the "visible" energy (ξ ≠ 0, no ±3 coordinate) to be essentially all of the energy.
- **Exact face codes (fraction 1) exist for C₅ (|C| = 5^{n/2}) but never for C₇.**
  - ϑ(C₇)ⁿ ∉ ℤ, because ϑ is a cubic irrational in ℚ(cos π/7).
  - This finite-n integrality is real, but it is asymptotically invisible: rates can approach irrationals.

### 3.3 Surviving sharpened core: the Linear-Face Inverse Conjecture (LFIC)
**The closer is already a theorem.** For C₅, the extremizers are linear face subgroups. For C₇, linear face sets are *provably* far from independent:
- LinearPrimeCayley.lean (Thm G13): α_lin(C̄₇^{⊠n}) = 7^{⌊n/3⌋}.
- Hence every linear face set K (K^⊥∖0 ⊆ 𝒵ₙ) has |K| ≥ 7^{⌈2n/3⌉} = 3.659ⁿ ≫ ϑⁿ.
- Its exact cleaning ratio is ≤ 0.9066ⁿ (Thm T34-3.1(4); R33-1: 1 + d̄_W(K) = ϑ̄ⁿ/|K^⊥|).
- **This is the genuine C₇-vs-C₅ arithmetic separator:** Θ_lin(C̄₇) = 7^{1/3} = 1.913 < ϑ̄ = 2.110, whereas Θ_lin(C̄₅) = √5 = ϑ(C̄₅).

**LFIC (stated so that G1 holds by design).** For every ε > 0 there is η(ε) → 0 such that every independent C ⊂ C₇^{⊠n} with |C| ≥ (ϑe^{−η})ⁿ has a coset a + K of a linear subgroup K satisfying both:
- |C ∩ (a + K)| ≥ e^{−εn}|C|, and
- the λ-energy of K^⊥ is face-concentrated: Σ_{ξ∈K^⊥∖0} λ(ξ) ≤ e^{εn}|K^⊥|.

**Consequences.**
- C₅'s extremizers satisfy the C₅-analogue of LFIC trivially.
- For C₇, LFIC combined with a *robust* G13 would give Θ < ϑ.

**Adversarial check, found while writing (§3.4):** the face-concentration clause is satisfied by **random** subgroups. So LFIC as stated is too weak, and the closer must use *cleaning* integrality, not only the Lovász bound.

### 3.4 Repairing LFIC: the random-subgroup obstruction [PROVED]
- **The computation.** For K = D^⊥ with D a random linear code of size ϑ̄ⁿ:
  - E[λ(ξ)] over uniform ξ is ∏(average of the per-coordinate values) = (7.000/7)ⁿ = 1;
  - so Σ_{ξ∈D} λ ≈ ϑ̄ⁿ + |D| ≈ 2|D|;
  - and T35-3.1 gives ϑ(C₇ⁿ[K]) ≈ |K|/2 with |K| ≈ ϑⁿ.
- **Consequence.** Lovász inside subgroups of size ϑⁿ is *weak*, and random subgroups pass the face-concentration clause. LFIC must therefore be closed by **exact cleaning bounds inside subgroups**.
- The tools now in hand:
  - Lemma R34-1: α(C₇ⁿ[K]) = |K′|·α(C₇ⁿ[L_K]);
  - S34-Q49 and T34-3.4: rigid small-quotient spectra;
  - T34-3.1: the 3/7 line ceiling and the clique ceiling 1/ω.
- **Repaired target (LFIC′):** prove that for *every* linear subgroup K with |K| ≤ ϑⁿe^{o(n)}, α(C₇^{⊠n}[K]) ≤ (ϑe^{−ε})ⁿ.
  - This is a **"Θ inside subgroups" statement**, strictly weaker than Θ < ϑ but strictly stronger than Θ_lin < ϑ.
  - Combined with an inverse step "near-optimal C correlates with a small subgroup coset", it closes the problem.
- **Two decisive sub-questions:**
  - (a) Is LFIC′ true for **random** K? The conflict graph inside K has degree ≈ (3ϑ/7)ⁿ = 1.42ⁿ, mostly from high-k conflicts. This connects to Stage 33's HOC object, now in a *linear* setting where R34-1 and Fourier tools apply.
  - (b) **Do the record codes correlate with small subgroup cosets?** Test on 367, 1118 and 3686: max_{K,a} |C ∩ (a + K)|/|C| against |K|/|C|. This is cheap, empirical evidence for or against the inverse step.
- **Calibration:**
  - G0: passes (only exact independent sets).
  - G1: passes. The C₅ extremizers *are* small face subgroups, so the C₅ analogue of LFIC′ must hold with equality, and it does.

---

## 4. Theory 3

### 4.1 3a: measure-linear torus inequalities are capped at α* = 3.5 [PROVED]
- **The barrier.** BMRRST identifies α(C₇ⁿ) with the maximum packing of unit cubes in (ℝ/3.5ℤ)ⁿ.
  - Any inequality valid for every **fractional** packing (a measure μ with μ ∗ 1_cube ≤ 1) is saturated by the uniform measure, of density 3.5ⁿ.
  - Loomis–Whitney, Brascamp–Lieb (Gaussian extremizers), Shearer-type projection inequalities and gluing averages are all linear or log-concave in μ.
- **Consequence.** Their best possible bound is 3.5ⁿ, which is weaker than ϑⁿ.
- **What survives.** Only inequalities that use **discrete disjointness**: the support is a union of disjoint cubes, and sets rather than measures.
- **The "odd circumference 3.5" effect** is already priced in. In 1-D it gives 3 instead of 3.5. Asymptotically the 1-D slack is exactly what α* to ϑ captures.
- **Requirement for Phase 1.** Before any 3a work, theory-integrator's history check must state precisely what Astra6.2's "D_avg > 4.9723 gluing" and "(45/49)^t Hall matchings" *prove*, and whether either is non-linear in μ. If both are linear, 3a is closed.

### 4.2 3b: non-Shannon cones need a formulation. One decisive test [OPEN → testable]
- **Why Shannon-type bounds are fractional.** Entropic bounds on log|C| for X uniform on C use constraints H(X_S | X_{S^c}) ≤ log α(C₇^{|S|}) together with polymatroid axioms. These give "fractional" bounds (Stages 15/26 sealed the polymatroid versions).
- **When non-Shannon could help.** Non-Shannon inequalities matter only if the optimum of the Shannon LP is attained at a *non-entropic* polymatroid.
- **Decisive test.** For n = 2, 3, 4 coordinates (4 variables for the ZY inequality and the DFZ list), solve:
  - **max H(X₁…X_n)** subject to Shannon inequalities, the zero-error conditional-support constraints, and C₇ symmetry; then
  - add ZY / DFZ.
  - If the optimum does not move, or moves only where it was already above log α, then 3b is closed for that formulation.
- **If it moves below a known upper bound:** that is a genuinely new phenomenon. Then generalize the constraint family to all n.
- **Honest prior: low.** Nothing in the literature uses non-Shannon inequalities for a single graph's Θ. But the test is cheap and binary.

---

## 5. Theory 4: growing-degree char-0 polynomial method

### 5.1 For a pairwise constraint, degree is irrelevant: it is matrix rank [PROVED]
- **Setup.** Any polynomial-method certificate for "C is independent" uses a function P on ℤ₇ⁿ with P(0) ≠ 0 and P(d) = 0 for every non-edge difference d. (This is the Haemers / CLP mechanism in Cayley form.) Then the matrix [P(x − y)]_{x,y∈C} is diagonal and nonsingular, so |C| ≤ rank[P(x − y)].
- **Over ℂ or ℚ(ζ₇):** that rank is |supp P̂|. Over ℝ: the same, with symmetric P.
- **Degree of P as a polynomial is irrelevant.** Only rank matters. min rank = minrk_F(C₇^{⊠n}) ≥ H_f^F(C₇)ⁿ = **3.5ⁿ** over every field and division ring (StructuralBounds.lean; Thm 34-T2.2).
- **Higher-order tensors** (k-wise polynomial identities, slice and partition rank) collapse to minrk by Thm 34-T2.2: universal ⊠-sound slice-rank collapse for all s.
- **Consequence.** "Degree-αn polynomials over ℚ(cos π/7)" cannot beat 3.5 in rank form.

### 5.2 The surviving form is positivity (SOS at growing degree)
- The only polynomial-method object that beats 3.5 is **positivity**: Lovász = degree-2 SOS = ϑ.
- Growing-degree SOS is Las_{t(n)}.
- It is open whether t = O(n) beats ϑ asymptotically, and no tool exists for all-n duals of growing degree.
- **Recommendation.** Fold Theory 4 into Theory 2. The idempotence identities f^k = f (equivalently f̂^{∗k} = 7^{n(k−1)} f̂) are exactly the degree-k relations an SOS or inverse argument would use. They are an ingredient of LFIC′, not a separate track.

---

## 6. Recommended Stage 36 architecture

| Track | Owner suggestion | Core object | Phase-1 deliverables | Calibration |
|---|---|---|---|---|
| **A. Theory 2 (+4)** | harmonic-physicist | **LFIC′** ("Θ inside small subgroups" < ϑ) plus the inverse step | (1) Precise statements of LFIC, LFIC′ and the inverse step, with the random-subgroup obstruction made explicit. (2) Proof of LFIC′ in a restricted regime, e.g. subgroups K with bounded conflict-span codimension, via R34-1 + T34-3.1 + S34-Q49-type rigidity, or random K w.h.p. (3) Empirical correlation test of records 367 / 1118 / 3686 with small subgroup cosets | G0 ✓ (exact independence); G1 ✓ (C₅ extremizers are face subgroups); density barrier stated |
| **B. Theory 1** | infdim-geometer | **T1★**: an explicit aperiodic family with a closed-form proved rate > 3.2588407547 | (1) A Lean-grade write-up of the Gram-Invariant Rounding Barrier. (2) A recursive gain lemma γ(n) ≥ 1 + c/n^{p} (p < 1), or a proof that the known gluing mechanisms have γ − 1 = O(1/n) (which caps them). (3) Structural analysis of the C23 family: what limits its rate, and which component a better core would improve | Fekete (no finite-n inference); must not imply rates > ϑ; seeds only as components |
| **C. Theory 3 tests** | exact-value-theorist | Two binary LP tests | (3a) After the history check: are the Astra6.2 gluing/Hall inequalities measure-linear? If yes, 3a is closed (α* barrier). (3b) The entropic LP with Shannon vs Shannon+ZY/DFZ on C₇^{⊠2..4} zero-error constraints | α* = 3.5 barrier; W32.3 for any derived functional |

**Stop list (Stage 36 additions):**
- umbrella or Gram-only rounding;
- from-scratch random / nibble / LLL constructions;
- cavity or BP "estimates" presented as evidence;
- additive-combinatorics structure theorems used at density (ϑ/7)ⁿ without a sparsity mechanism;
- measure-linear torus inequalities;
- rank-type polynomial methods of any degree.

---

## 7. Three Beat-1 think-tank challenges

1. **Challenge A (Theory 2): "Θ inside small subgroups."**
   - Prove or refute LFIC′ for random K = D^⊥, with |D| = ϑ̄ⁿe^{−o(n)}: is α(C₇ⁿ[K]) ≤ (ϑe^{−ε})ⁿ w.h.p.?
   - Tools: R34-1 (conflict span), the conflict degree 1.42ⁿ (mostly high-k), and Fourier on K.
   - Then state the inverse step that would reduce general C to this case, and test it on the records.
2. **Challenge B (Theory 1): "A gluing gain that does not die."**
   - Either construct a recursive gluing with γ(n) − 1 ≫ 1/n (giving a proved asymptotic improvement over the core rate), or prove that all "port / pocket / book" gluings have γ − 1 = O(1/n), which caps such families at core rate + O(1/n₀).
   - Calibrate against the C23 family's actual growth.
3. **Challenge C (Theory 3): two binary tests.**
   - (i) Classify the Astra6.2 gluing inequalities as measure-linear or set-nonlinear.
   - (ii) Run the Shannon vs non-Shannon entropic LP on C₇^{⊠2..4}.
   - Report the exact LP optima. Either outcome closes or opens Theory 3 cleanly.

---

**Hygiene:**
- **Compute:** none. This is a pure analysis document.
- **Scratch:** empty.
- **Edits:** nothing outside this file.
- **Facts used:**
  - the umbrella inner products (Stage 35 H3);
  - the mean of the single-coordinate λ is exactly 1, since (2.1099 + 2·1.6920 + 2·0.7530 + 0)/7 = 1.000;
  - G13 and T34-3.1 from the repo.

---

## 8. Addendum: reconciliation with the history check (#650)

1. **Theory 3b: my proposed LP test is already done.** Gen 19 Thm W27.2(a) sealed all Shannon, Zhang–Yeung, Ingleton and Copy-Lemma inequalities on the standard word/coordinate entropies: h_MDS satisfies all of them at ϑ and at 3.5.
   - **3b is closed for standard formulations.** It reopens only for an explicitly specified *non-standard* coupling, i.e. variables beyond the coordinates of one uniform codeword (e.g. pairs (X, X + b) with b ∈ B*, or multi-codeword configurations).
   - Any such proposal must state its variables and pass the W27.2(a) check first.
   - **Track C drops test (ii).**
2. **Theory 4: Thm G37 is consistent with §5.1.** Multiplicity-CLP over every field, char 0 included, is ≥ 3.5ⁿ.
   - The only unsealed piece, "adaptive (I-dependent) degree-Θ(n) Nullstellensatz/Positivstellensatz coupled to Lovász positivity", is exactly §5.2's positivity form.
   - **Adaptivity check:** an I-dependent certificate that is not a fixed polynomial identity is a *proof system*, not a bound. To be useful it must still produce a uniform inequality. It is Theory 2 (LFIC′) in algebraic language, so keep it inside Track A.
3. **Theory 1: history confirms §2.1 and §2.2.** Umbrella rounding gives ≤ 1.5275ⁿ (≤ 3ⁿ by my barrier). Nibble and random give 2.333ⁿ; stationary fields ≤ 2.4715ⁿ; Gaussian fields ≤ 2.4339ⁿ.
   - The "unjammed templates + positive-gain defect-polymer absorption" is exactly T1★'s "recursive gain lemma". The multi-island windows (C19–C23) are the natural seeds.
   - **Make T1★'s gain lemma the Track B core.**
4. **Theory 3a: caution on Astra6.2 "Directed Hall Routing 53/16 = 3.3125 < ϑ".** Stage 33 Phase 0 downgraded this to a statement about *synchronized products* (Γ ≤ D/a), not about general codes. Before any 3a work, the precise scope must be re-stated, and the D_avg > 4.972337 gluing classified as measure-linear or set-nonlinear (§4.1).
   - If the scope is synchronized products only, it is a structured-class result, not an upper bound on Θ.
