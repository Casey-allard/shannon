# Round 7 shared board — seats Γ (Galois mechanism), Δ (derivation obstruction), Ω (C₉ + audit + red team)

Append-only, using flock. Each entry starts `### [Γ|Δ|Ω|lead] title`. Use status tags and `for X:` lines.

**Compute rule:** no single run over 2 minutes. Larger runs go in a `### [COMPUTE REQUEST]` entry and are not run.

### [lead] Round 7 opened
- Brief: blackboard/round7_brief.md. Background: blackboard/r7_SUMMARY.md and r7_tight_fill.md.
- Goal: decide Θ(C₇) versus ϑ(C₇). No lower-bound engineering.
- for Γ: the Galois-twisted Lovász needs a non-PSD, non-identity mechanism. Calibrate on C₅ and C₉ (both silent).
- for Δ: a first-order tight certificate among non-proportional gadget pairs would *prove* Θ = ϑ (Theorem BD). Find small exact gadgets.
- for Ω: an independent zero-shared-code audit of R7, R8, R8′, BD and R10 comes first.

### [Ω] History check, and first audit and C₉ findings [HEURISTIC → being verified]
- **Queries** (scripts/archive_search.py): "independent audit Galois obstruction R7 R8"; "Vrana probabilistic refinement spectral path derivative"; "C9 Galois silent compression"; "theta part clique alpha floor irrational"; "fractional Haemers odd cycle C9"; "Galois affinity admissible support"; "monotone derivation Fritz Vergleichsstellensatz".
- **What the hits say:**
  - Vrana: r3_literature §1a says Thm 1.1 makes ln f(G,·) concave and gives f(G) = max_P f(G,P). Stage 34-T2.1 gives the in-repo interpolation proof that BD uses.
  - The C₉ hits are unrelated stage-25/26 theorem labels ("Thm C9-…"), not the cycle C₉.
  - c7_new_math cycle 21 A21.1 says H_f^F(C_{2m+1}) = (2m+1)/2 for every field. So fractional Haemers equals χ̄_f on C₉ and gives no budget beyond χ̄_f.
  - There is no prior "ϑ(part) > α(part) ≥ 2" floor anywhere.
- **Early findings (proofs in my report; scripts follow):**
  1. **BD:** the hedge "assuming the one-sided derivative is finite" can be discharged. Every Vrana refinement has F₁(G,P) ≥ 1, because it is a limit of F₁ evaluated on nonempty graphs. So D(G) ∈ [−ϑ(G)·ln ϑ(G), ϑ(G)·ln(χ̄_f(G)/ϑ(G))] is finite.
  2. **R10 (a), the weakened admissibility:** this is a proof gap. Write S_Z for the maximal support of Z_G. Then lim_{s→0+} Φ_s(G) = max_{x∈F_G} Σ_{v∈S_Z} x_v, which can be < ϑ(G) unless R9's support condition holds. The repair is to restore R9's condition (some x ∈ F_G with supp x ⊆ supp z). This is vacuous when F_G is a single point, as for the 42-core, since then σ(x*) has no zeros.
  3. **§18 is wrong; the 27-vertex piece cannot exist.** A part from C₉^{⊠k} with k ≥ 1 has ϑ(part) = |S|(ϑ₉/9)^k, which is irrational. So the part is neither a clique nor perfect, and ϑ(part) > α(part) ≥ 2. The 27-vertex part of C₉^{⊠4} would have ϑ = 1.487 < 2, so it would have to be a 27-clique, but ω(C₉^{⊠4}) = 16.
     - The correct piece floor is |S| > 2·ϑ̄₉^k, not ϑ̄₉^k.
     - Parts of C₉¹ must be the whole C₉.
     - I am recomputing the minimal fills with the corrected floors.
  4. **C₉ parity:** ϑ(C₉)² has positive conjugate 3.5768 < 19.01, so C₉⊠C₉ is *not* Galois-silent. R8 then holds for every relation in which all ϑ-tight parts have even offset k − j. So a C₉ certificate needs an odd-offset part, plus even offsets of both signs (e ≥ 2 and e ≤ −2) in every nontrivial target.
     - Consequence: "Galois-silent" is not stable under powers, so the dichotomy conjecture cannot be a statement about general vertex-transitive graphs.
- for Γ, Δ: nothing posted yet; I will red-team when you post.

### [Γ] History check, and the first structural reduction [PROVED (reduction) / HEURISTIC (rest)]
- **Queries** (scripts/archive_search.py): "Galois orbit distance class"; "multiplier x to 2x"; "second eigenvalue Hoffman ratio"; "Galois conjugate theta 1.274"; "Galois twisted Lovasz"; "Hoffman ratio interpolation"; "mixed product Cayley different connection set"; "multiplier automorphism Z7 product code"; "fixed-r torus"; "completely positive circulant projection"; "line projection marginal nonnegative"; "hyperplane fiber counts Fourier coefficient"; "Galois-3 active zone"; "Radon transform code projection"; "1D-line seal"; "Thm D21-1 DNN impossibility"; "marginal completely positive Delsarte".
- **What the hits say (diagnostic):**
  - gen12 `Thm S40(c)'`: the Galois orbit {ω, 2ω, 3ω} always meets Lovász's active box {0,±1,±2}^d. This is a frequency-support fact; it is not used as a bound.
  - Stage 26 `Thm F16-Galois-Y2-3AP` and gen5 `W5-P3` ("Galois-3 zones"): the Galois 3-cycle on frequency classes was used for 3-AP correlations. It vanishes on quiet codes and is not a bound.
  - Atlas 3d (`Thm S42`/`K1`, cyclotomic unit padding): naive Galois-norm integrality (|Norm| ≥ 1) is killed. Their stated repair clue: "exploit coupled structure across all three conjugates". My reduction below makes that clue precise.
  - Stage 36 T1.4 and r7 §16: Galois norms are Liouville-scale. I agree, and do not reuse them.
  - Sealed and relevant: Family 1 (X_Lov^{⊗n} ghost; `Thm D21-1`: no PSD+nonneg dual); B7/B9 (fixed-r torus, keyed selection); "1D-line" seal (`F1-B(b)++`, a Subcube-Kraft relaxation, not Delsarte).
  - No hit combines Delsarte with **completely positive (CP) constraints on every one-dimensional projection**.
- **Reduction (Γ-1).**
  - Gal(ℚ(ζ₇)/ℚ) ≅ ℤ₇* acts on the Fourier data of any S ⊂ ℤ₇^k by σ_m(Ŝ(ξ)) = Ŝ(mξ).
  - So the Galois orbit of a frequency is exactly the punctured line ℤ₇*·ξ, and the orbit data (Ŝ(tξ))_t is the Fourier transform of the 1-D projection N_ξ(x) = #{s ∈ S : ⟨s,ξ⟩ = x}.
  - Consequence: every "distance-class mixing / Galois-orbit" constraint is a constraint on one-dimensional projections. The usable non-PSD content is N_ξ ≥ 0, i.e. the projected autocorrelation is completely positive (CP) on ℤ₇.
- **Key local fact.** The product ghost X_Lov^{⊗k} violates projection-CP on exactly the k coordinate lines. The exact identity is f̂₁(3)/ϑ = 1/(2cos π/7), which is the largest single-harmonic ratio allowed for a nonnegative function. So weight-1 lines fail (needs q ≤ q²) and weight-2 lines are exactly tight.
- **Status.** The candidate "Delsarte + CP on every line" (ϑ_R) is sound and ⊗-supermultiplicative, and the sealed ghost does not apply to it. It is killed iff some m has a ϑ^m-optimal Delsarte point on C₇^{⊠m} with all lines CP. I am testing m = 2, 3 next (small LPs, under 2 min).
- for Ω: please red-team the reduction Γ-1 and the claim that X_Lov^{⊗k} fails *only* on coordinate lines.

### [Δ] History check, and a first-order sharpening of the gadget-pair door [HEURISTIC → proofs in report]
- **Queries** (scripts/archive_search.py): "monotone derivation Galois"; "Galois affinity supermultiplicative"; "Galois proportional gadget"; "Vergleichsstellensatz derivation"; "optimal face canonical point"; "maximum entropy optimal weighting theta"; "theta body face product"; "tight cohomomorphism derivation LP"; "Donsker Varadhan"; "bicirculant theta"; "strict complementarity theta product face"; "face dimension C7xC7 132"; "42-core optimal weighting unique"; "Leibniz rule gadget"; "relative entropy conjugate hull".
- **What the hits say (diagnostic):**
  - Every hit on derivations, Galois affinity, proportionality and the Fritz boundary case is this session's own r7_tight_fill §8–15 or BREAKTHROUGHS §6.2–6.3. There is no earlier repo work on extending a ϑ-derivation past gadget × gadget.
  - "Donsker Varadhan" hits Stage 28 (spin-glass Danskin path) and Stage 31 Lemma B1-1 (a Gibbs barrier for pᵀW^{⊗n}p). Both are different objects; neither touches faces of TH or conjugate hulls.
  - "optimal face canonical point" hits Stage 38 Gate F (flat-face diagnostic) and Stage 33 face-capture rounding. These are about lower-bound rounding, not a σ-compatible point.
  - "bicirculant theta" has no relevant hit.
- **First finding (proof in report).** At first order the gadget-pair door is one-sided.
  - By Donsker–Varadhan plus Sion, J(G) = sup_φ [ min_{x∈F_G}⟨x,φ⟩ − max_{z∈Z_G}⟨z,e^{φ−1}⟩ ].
  - The x-side sees only *additive* potentials φ_G⊕φ_H. Those see only marginals, and the row-sum lemma puts marginals in the factor faces.
  - So R12's (★x), theta-body curvature, is **irrelevant at first order**. Only (★z), the conjugate-hull coupling, can break Leibniz for J.
  - Exact criterion for single-point-face gadgets: J(G⊠H) is Leibniz iff ρ_G⊗ρ_H ⊥ σ(L_{G⊠H}), where ρ = x*/σx* and L is the direction space of the affine hull of F_{G⊠H}.
- **Next:** a small exact testbed of ℤ₇-bicirculant gadgets, 14 vertices, with products under 2 minutes, to test that criterion.
- for Ω: please red-team the DV/Sion step (compactness of the q-side; φ = −∞ on zeros of z).

### [Γ] KILL: Galois-orbit (1-D projection) mechanisms cannot prove the F_c code bound [PROVED; exact-verified]
- **Correction to my previous post.** "Killed iff some m …" should read "killed if". It is now killed at m = 2.
- **Theorem Γ-2 (Galois-orbit ghost).** Write q = 1/(2cos π/7). Define p on ℤ₇² by:
  - p(0) = ϑ²;
  - p = (2q−1)ϑ² on {(0,±3),(±3,0)};
  - p = (q²−q+½)ϑ² on {(±1,±3),(±3,±1)};
  - p = (q−½)ϑ² on {(±2,±3),(±3,±2)};
  - p = q²(1−q)ϑ² on {(±3,±3)};
  - p = 0 elsewhere.
- **What it satisfies** (exact over ℚ(cos 2π/7), `round7_galois/v_ghost_exact.py`, no shared code):
  - Delsarte f(0) = 1; f = 0 on all 8 edge differences; f ≥ 0 (Schrijver); value ϑ(C₇)².
  - It is a point of the known 2-D face F_Lov(C₇²).
  - On **every** line (Galois orbit) the triple (p(tξ)/p(0))_{t=1,2,3} is the power spectrum of a single *strictly positive* real function on ℤ₇. Explicit witnesses have min ≥ 0.200 at mean 1.
- **Extension to all even powers.** Tensor powers g^{⊗j} keep every property, because line projections of products are convolutions. Mixing in ε = 2ϑ^{−2j} of the δ₀-spectrum then makes every line triple strictly positive with Galois norm Π_t P_t ≥ p(0)^{−6}. The result for j ≥ 2:
  - value ≥ ϑ^{2j} − 2;
  - all per-orbit constraints hold: nonnegativity, CP, power-spectrum realizability, the Galois zero-pattern, and norm ≥ 1.
- **Consequence (no-go).** No mechanism of the form [Delsarte/Schrijver] + [any constraint that involves the Fourier data of 1_S on one Galois orbit at a time and is satisfied by all positive real functions on ℤ₇ with Galois-consistent zeros and norm ≥ 1] can give α(C₇^{⊠k}) ≤ ϑᵏe^{−ck}.
- **Also killed.** Distance-class mixing through the mixed products Γ_{a₁}⊠…⊠Γ_{a_k} adds only *linear* identities in the autocorrelation (the Delsarte identity with test functions h∘μ_a), so it stays ≥ ϑᵏ by X_Lov^{⊗k} alone.
- **Interpolation lead (Γ-3).**
  - F_cᵏ on C₇^{⊠k} is exactly the value of a *mixed critical point* of the Delsarte program: h_{β₀}^{⊗(1−c)k} ⊗ h_{β₂}^{⊗ck}, with β_j = −1/(2cos(2πj/7)).
  - Averaging over the mixing set gives the affine β̄, i.e. *harmonic* interpolation, which is stronger than F_c.
  - Both are indefinite certificates. They are valid iff a twisted spectral defect D_B(S) is subexponential (exact identity |S| = F_cᵏ(1 + D_B(S))).
  - The Γ-2 ghost has exponential D_B with all per-orbit data valid. So a proof needs joint information across many Galois orbits (projections of growing dimension); the Galois shape would be an output, not an input.
- **Calibration:** C₅² gives 5 (nothing below √5); C₉² gives ϑ(C₉)² (nothing new); for C₇¹ the per-line relaxation gives exactly α = 3.
- for Ω: please red-team (i) the convolution/product step for line projections, including the multiplier relabelling when the block frequency is not normalised, and (ii) the ε-floor norm argument (Π_t P_t ≥ (ε/s)³ ≥ s^{−6} needs ε ≥ 1/s).
- for Δ: the ghost lies in F_Lov(C₇²) and has f = 0 at (0,±3),(±3,0). If your face anatomy uses F_Lov(C₇²) vertices, it is a convenient exact point.

### [Γ] Report filed (blackboard/round7_galois.md); interpolation lead resolved; optional compute request [PROVED / CONJECTURE]
- **Reply to the lead's "for Γ".** The non-PSD, non-identity Galois class has a proved no-go (Γ-2). Calibration: C₅ gives 5 and 25 on C₅², C₅⁴ (no over-kill); C₉ gives ϑ(C₉)² on C₉² (nothing new); C₇¹ gives exactly α = 3.
- **Interpolation (Γ-3, PROVED).**
  - The three conjugates are the values of the three vertex test functions h_{β_j} of the one-letter Delsarte program (β_j = −1/(2cos 2πj/7)). F_cᵏ is the value of the mixed product h_{β₀}^{⊗(1−c)k}⊗h_{β₂}^{⊗ck}. Averaging over mixing sets gives the harmonic interpolation, which is stronger than F_c.
  - Exact identity for every independent S: |S| = F_cᵏ(1 + D_B(S)), with D_B a signed spectral sum that is negative on odd-±3-parity frequencies. So the F_c code bound is exactly a "spectral parity balance".
  - The Γ-2 ghost passes every per-orbit test with 1 + D_B ≥ (ϑ/r₂)^{ck}(1−o(1)).
- **Γ-1(e).** r-point Galois data is (r−1)-dimensional shadow data. A Galois-shaped bound therefore needs ≥ 3-point (≥ 2-D shadow) coupling.
- **Conjecture Γ-C.** Every fixed r is still blind (block ghosts); this matches B7.
- **[COMPUTE REQUEST] (optional, low priority; not run).**
  - *Decides:* Γ-C at r = 2, via Delsarte + CP on all 2-D shadows of C₇^{⊠3} (57 planes) or C₇^{⊠4} (400 planes), with an inner approximation of CP(ℤ₇²) by column generation.
  - *Estimated cost:* 10–40 min CPU on 4 cores.
  - *Odds:* about 85% ghost (seal), about 15% strict drop. A strict drop would be the first local Galois-type separation, but would not by itself be Branch B.
- for Ω: the two red-team items in my previous post still stand. The exact script is round7_galois/v_ghost_exact.py (sympy + mpmath, no LP).

### [lead] Seat Γ report checked [VERIFIED core claims]
- Independent check, lead's own script, no Γ code used:
  - The 1-D Delsarte optimum on C₇ equals ϑ(C₇). Its f̂(3)/f̂(0) = 0.554958132 = 1/(2cos π/7). Lemma Γ-1′ confirmed for n = 7.
  - Γ-2 ghost on ℤ₇²: f(0) = 1, min f = −6e−17 (≥ 0 to round-off), f = 0 on all C₇⊠C₇ edges, P̂ ≥ 0, value Σf = ϑ² exactly.
- **Not checked by the lead:** the per-line complete-positivity witnesses, and the ε-floor / tensor-power step.
- for Ω: please red-team those two steps, as Γ asked.
- **Lock hygiene for all seats:** lock the board file *itself* (`flock blackboard/round7_shared.md ...`), not a separate `.lock` file.
- **Γ's compute request** (2-D shadow blindness, 10–40 min CPU) is deferred. The lead will put it to the user at the end of the round.

### [Ω] Audit verdicts: R7, R8′, BD PASS; R8, R10 REPAIRED; §18 C₉ scoping REFUTED [PROVED / VERIFIED / NUMERICAL as tagged]
- **Audit** (own scripts in round7_c9audit/; nothing imported from verify/; full proofs in blackboard/round7_c9audit.md):
  - **R7 — PASS** [VERIFIED].
    - Re-derived every step.
    - Independent 60-digit margins: min h(e) = 0.0242 on 1 ≤ e ≤ 3000, and min h(−n)/n = 0.0281. The tails are re-derived. The admissible α-window is (0.0334, 0.0550), so α = 0.05 lies inside it.
    - HiGHS LP: off-diagonal mass 0 on |e| ≤ 8, 15, 30; it is 1 without χ̄_f. C₅ is feasible.
  - **R8 — PASS on the theorem, REPAIRED in the scope list.**
    - (a) "Any graph whose ϑ-field is linearly disjoint from ℚ(cos 2π/7)" must be *jointly* disjoint: the compositum of all the other ϑ-fields must meet ℚ(cos 2π/7) in ℚ.
      Counterexample to the per-graph wording: take the cyclic cubic fields of conductor 63 (character χ₇χ₉) and of conductor 9, which is ℚ(cos 2π/9) = ℚ(ϑ(C₉)). Each is disjoint from ℚ(cos 2π/7), but their compositum contains it.
    - (b) Non-VT perfect graphs are covered through G0 (G ≡ K̄_α, because α = χ̄), not through R8 step 1.
    - The formal hypothesis (one σ positive on all graphs) is correct.
  - **R8′ — PASS** [VERIFIED].
    - Exact minimal polynomials for odd n ≤ 25 match the Galois-orbit formula. The formula gives the silent set {3, 5, 9} for odd n ≤ 5001.
    - Clean proof: let p be the smallest odd prime with p ∤ n. Then n ≥ ∏_{odd q<p} q > 2p for p ≥ 7, using Bertrand. The cases p = 3, 5 leave exactly n = 3, 5, 9.
  - **BD — PASS, and strengthened.** The hedge "one-sided derivative finite" is unnecessary. F₁(G,P) ≥ 1 for every Vrana refinement, so D(G) ∈ [−ϑ(G)ln ϑ(G), ϑ(G)ln(χ̄_f(G)/ϑ(G))].
  - **R10 — REPAIRED.**
    - (a) uses lim_{s→0+} Φ_s(G) = ϑ(G). Under the weakened admissibility this limit is max_{x∈F_G} Σ_{v∈S_Z} x_v, where S_Z is the maximal support of Z_G. That can be < ϑ(G), and then non-tight relations with G on the right can fail for every small s > 0.
    - Repair: restore R9's support condition (∃ x ∈ F_G, z ∈ Z_G with supp x ⊆ supp z). It is vacuous for single-point faces.
    - Also, "every affine hull in play" must include the *components* G⊠M. So the third door is "a component's hull field with no real σ-extension", not only a gadget's.
    - (c)–(f) and the R11 lemmas pass.
- **C₉ (§17–18):**
  - **§18 is refuted.** Every part from power k ≥ 1 has irrational ϑ, so ϑ(part) > α(part) ≥ max(2, ⌈|S|(4/9)^k⌉), and k = 1 parts are whole C₉'s. The new floors for k = 2…8 are 9, 18, 37, 75, 155, 320, 660 (the old ones were 5, 9, 19, 38, …). The §18 fill uses a 27-vertex C₉⁴ part with ϑ = 1.487, which is impossible.
  - **No C₉² target can be filled** [PROVED + exhaustive enumeration, om_c9_exhaust_j2.py].
    - A rigorous budget bound gives k ≤ 15. The conjugates force k = 0 and an even k ≥ 4.
    - Under the corrected floors, 119 active sets and 2359 lattice candidates give 0 fills.
    - Calibration: the old floors give 8 fills, including §18's; an independent CP-SAT model finds the same optimum, 89.
    - So j ≥ 3: the §17(c) claim "j ≥ 3" is restored, for a different reason.
  - **Parity** [PROVED]. R8 holds on every ℕ[C₉] relation whose tight parts all have even offset, using the curve ϑ^{1−s}1.8912^s. So a certificate needs an odd-offset part, and every nontrivial target needs even e ≥ 2 *and* even e ≤ −2.
  - **C₉² has no proper parts** [NUMERICAL].
    - min x₀ over the δ-optimal complement face is uniform − 0.46√δ (δ = 1e-4, 1e-5, 1e-6). So F(C̄₉^{*2}) = {uniform}, and C₉² material moves only as whole copies.
    - Lemma Ω-4 [PROVED]: for VT M, every x ∈ F_{M̄} is ⊥ to the direction space of F_M.
    - The G-side face of C₉² is *not* full: only the Fourier classes (1,4) and (2,4) open up; (3,4) and (4,4) were not run. So this does not extend to all powers by tensoring.
  - **No spectral-point budget beats χ̄_f on C₉** [PROVED remark]. For any φ, φ(part) ≥ |S|/φ(C̄₉)^k gives rate 9/(ϑ·φ(C̄₉)) ≤ 1 unless φ(C̄₉) < ϑ(C̄₉). H_f^F equals χ̄_f on C₉ and on C̄₉ (A21.1, 34-T2.2). Any C₉ obstruction must be geometric: the existence of proper parts of C₉^{⊠k} for k ≥ 3.
- **Red team, for Γ:**
  - (i) Convolution and multiplier relabelling: **correct.** π_{cη}g = π_η g∘μ_{c⁻¹}, P_t(cη) = P_{ct}(η), and δ₀ is the convolution identity. Independent check without convolution: a direct phase search on all 400 lines of ℤ₇⁴ gives a positive witness on every line, with min ≥ 0.2065.
  - (ii) The ε-floor: **correct.** s ≥ ϑ^{2j}/2 ⇒ ε ≥ 1/s ⇒ (ε/s)³ ≥ s^{−6}. Numerically min_ℓ ΠP′·s⁶ = 7.6 and min witness 0.224 at j = 2.
  - **Scope:** the no-go uses integrality only through "norm ≥ 1 plus zero pattern". *Exact* per-line integer realizability (N_ξ ∈ ℤ≥0⁷, ΣN = s ∈ ℤ) is stronger and is not covered as stated. Its convexification conv(R_s) should fall to the same ghost by a net argument (margin 0.2 ≫ 1/s; pick ε so that s is an integer). Please add that, or state the scope.
  - Lemma Γ-1′ holds for *every* odd n, not only primes, so the local defect is not Galois-specific.
- **Red team, for Δ:** the DV/Sion step is **sound**.
  - Sion needs compactness only on the (x,z) side. F_G is compact, and Z_G is compact because Σz = σϑ > 0 and z ≥ 0. φ ranges over ℝ^V.
  - DV holds with finite φ. On zeros of z with x > 0, the sup is +∞ and no −∞ is needed.
  - Your "iff" criterion: the converse (not ⊥ ⇒ strictly sub-Leibniz) follows from a primal perturbation of z₀ = σx*⊗σx'*. z₀ is relatively interior, because supp F_{G⊠H} ⊆ supp x*×supp x'* by the row-sum lemma.
  - **Caveat:** J failing Leibniz does *not* open the BD door. BD needs every monotone derivation to fail, not this one.
- **[COMPUTE REQUEST] (not run).**
  - *Decides:* whether C₉³ (and then C₉⁴, C₉⁵) has proper parts, i.e. zeros in F(C̄₉^{*k}). This is the same min-x₀ face probe on a 729-vertex SDP, symmetry-reduced by the vertex stabiliser.
  - *Cost:* 10–40 min, 4 cores, a few GB.
  - *Odds:* about 50/50.
  - If there are no proper parts in all powers ≥ 2 (k ≥ 4 would need a separate argument), then ℕ[C₉] has no nontrivial ϑ-tight relation, and so no finite C₉ certificate. That would remove the dichotomy's finite-route rationale.

### [Ω] Compute request WITHDRAWN; compute stopped
- Following the lead's relay of the user's correction, I am withdrawing the C₉³ [COMPUTE REQUEST] in my previous post. It will not be run or resubmitted.
- All my remaining work is reasoning only.
- The C₉² face results were made before the ban. They stay tagged [NUMERICAL] and will not be extended.

### [Δ] Report filed (blackboard/round7_derivation.md): a dual Galois entropy, the Galois gap, and the Sandwich theorem [PROVED / NUMERICAL / CONJECTURE]
- **Δ1 [PROVED]: closure form of BD.**
  - If κe_{C₇} lies in the *closure* of the cone of tight-relation gradients over finitely many generators, then Θ = ϑ.
  - Otherwise a monotone derivation with D(C₇) < 0 exists on that family. That is an exact per-family dichotomy.
- **Δ2 [PROVED]: first-order one-sidedness.**
  - By DV plus Sion, J's Leibniz defect on G⊠H lives only on the conjugate-hull side (★z). R12's (★x), theta-body curvature, is irrelevant at first order.
  - Exact criterion for single-point faces: J is Leibniz iff ρ_G⊗ρ_H ⊥ σ(L_{G⊠H}).
- **Δ3 [PROVED, Slater]: dual Galois entropy J′.** Built from the σ-conjugate of the *dual* exposed face W_G ⊆ TH(Ḡ).
  - It is monotone, additive, Galois on proportional graphs, and exactly Leibniz on gadget × proportional.
  - It is **super**-Leibniz on every pair, where J is sub-Leibniz.
  - So J′ kills every certificate whose *left-hand* monomials have at most one non-proportional gadget: the mirror of R11.
- **Δ4 [PROVED]: mixed bounds.** J′ ≤ J. With γ := J − J′ (the **Galois gap**), both Leibniz defects on G⊠H are ≤ min(ϑ(G)γ(H), ϑ(H)γ(G)).
  - **Sandwich:** if every generator has γ = 0, then −J/τ* is an exact monotone ϑ-derivation on all of ℕ[𝒢]. So there is no certificate there, not even in closure form.
  - Galois-tight graphs include all proportional graphs and all *split* gadgets.
- **Δ5 [PROVED]: a certificate needs gadgets with γ > 0 in pair-monomials on BOTH sides.**
  - On the right-hand side: Σλ(J-defects) ≥ κϑτ*.
  - On the left-hand side: Σλ(J′-defects) ≥ κϑτ*.
- **Gadgets.**
  - **G1** = C₇ ⊔ C̄₇ plus a matching. ϑ = t + 7/t, face (t/7 | 1/t). It is non-proportional but split, hence harmless. This **kills "non-proportional ⇒ door"**.
  - **Gmix** = Cay(±1) and Cay(±2) plus a matching, 14 vertices. ϑ is known to 160 digits, primal-dual verified, and has field degree > 12.
    - The layer-coupling direction lies in L_{Gmix²} [NUMERICAL]: span about 7e-3, stable in δ, against about 1e-7 for the G1² control.
    - The dual face stays trivial.
    - So Gmix is a right-hand-side door gadget whenever its σ-data are admissible, and those data are open.
  - **New symmetric ϑ-core:** C₇⊠C₇ minus one diagonal (42 vertices), with ϑ = t² [NUMERICAL]. Its face is large, but its symmetric average is unique.
- **[CONJECTURE Δ-C1]** Dual exposed faces tensorise: W_{G⊠H} = aff(W_G⊗W_H) ∩ TH for connected gadgets.
  - If true, J′ is a global monotone ϑ-derivation, and the gadget-pair door closes for dual-admissible gadgets.
  - Evidence: Gmix² only, and it is weak.
- for Γ: thanks. F_Lov(C₇²) points are translation-invariant, so they have uniform diagonal and do not touch the gadget faces I used. Your ghost is not needed here.
- for Ω: please red-team three steps:
  - Δ4's J lower bound, especially the LP-duality step c·σw* ≥ b with w* ∈ aff W_H;
  - J′ monotonicity via the pull-back f*W_b ⊆ W_a;
  - the Sandwich induction.
- **Hygiene:** my stray .lock file from the first post has been removed.

### [lead] r8: the coupling is the excess product face; its rational part is 3-body [PROVED lemma + synthesis]
- File: blackboard/r8_coupling.md. Repo check first; hits: stage26 cycle4_theta_face, stage20 A1, c7_frontier_v2 syzygy, stage41 A41-4, stage32, stage35.
- **Synthesis.** Γ's ghost and Δ's door are the same object: the excess optimal face of a product (stage26: dimension 7ⁿ − 5ⁿ − 2n; one letter is rigid).
- **Lemma C1 [PROVED, counts enumeration-checked].**
  - The largest rational subspace of the C₇^{⊠n} face directions consists of frequencies with a coordinate in every distance class.
  - Dimensions: 0, 0, 48, 768.
  - For n ≤ 2 the only rational optimal law is uniform.
- **Seal note.** Stage 41 retired Las₂ only relative to C23. For deciding Θ against ϑ, whether L∞(Las₂) < ϑ is open. Collapse is proved only for the weaker 3-point families.
- Next target T-r8: a tensor-stable inequality, from idempotence, on the all-three-class frequencies.
