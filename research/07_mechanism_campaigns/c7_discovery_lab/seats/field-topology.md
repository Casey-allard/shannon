# C7 DISCOVERY LAB — FIELD SCOUT: TOPOLOGY (algebraic / geometric / topological combinatorics)

**Seat:** field-topology · **Date:** 2026-12-17 · **Anchor:** current lab tree (`dd2e436`; lab untracked)
**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954.
**Tags:** [Proved] [Numerical] [Idea] [Conjecture] [Refuted].

**Read:** SEAT_BRIEF.md; docs/REASSESSMENT_2026-12-17.md; PHASE5_SYNTHESIS.md; IDEAS.md (read from the wick copy — the local lab tree did not yet contain it at read time); seats fresh-eyes-a, fresh-eyes-b, cartographer, field-algebraic-geometry (full), field-analysis-dynamics (cards), field-probability, field-number-theory (headings); `operation_c7_crash/phase0/topologist/README.md` + `BETTI_FINAL.md`; stage18 `geometry_r1.md` §3; docs/BREAKTHROUGHS.md §3.6; docs/OPEN_PROBLEMS.md; `socratic_step19_blackboard/blackboard/L1_linear_state.md`. Archive searches: wick `scripts/archive_search.py` (log §8).

## 0. One screen

| card | one-line claim | shape | tag |
|---|---|---|---|
| **TC-1** | Borel-equivariant cohomology of Ind(C₇ⁿ) has Krull dimension **exactly** the linear-code dimension k_n = max dim{L ≤ F₇ⁿ : (L∖0)∩B_n = ∅} (k = 0,1,1,2,3 for n=1..5). It is a lower-bound datum (7^{k_n} = α_lin ≤ α_n), not an upper bound; the equivariant-cohomology hope is a re-encoding of the linear-code lane. | no-go | [Proved] |
| **TC-2** | The **Fadell–Husseini index of the independence complex itself**, I_n = ker(H*(BZ₇ⁿ;F₇) → H*_{Z₇ⁿ}(Ind C₇ⁿ;F₇)), is a new all-n ideal-valued invariant (I₁=(x₁), degree 2). I₂ is uncomputed; no inequality to α is known. | object-first (R/S open) | [Idea] |
| **TC-3** | Homological connectivity of Ind(C₇ⁿ): η₁=1, η₂=6 exactly (the record only had the ABM floor (7/3)ⁿ−1 → 4.44 at n=2). Lower-bound side; η_n ≥ (θ−ε)ⁿ would prove **Θ=θ** (not Θ<θ). No amplification law known. | A/S (equality branch) | [Idea] + [Numerical] |
| **TC-4** | The translation-equivariant **Lefschetz character profile is not a multiplicative spectral object**: m₁≡0 while m₂ takes values −2 (1 char), −5 (24 chars), −6 (24 chars) — virtual multiplicities. The record's positive '3·1 ⊕ 5⊕good ⊕ 6⊕bad, dim 267' is a leftover of the retracted H₃=267 claim (BETTI_FINAL: β₆=125, β₇=392). | no-go | [Proved] |

**Headline.** I found one new sharp no-go (TC-1: equivariant cohomology of the independence complex collapses to the linear-code parameter), one correction that kills the only 'new equivariant profile' reading in the record (TC-4), and two new objects with no proved implication to α yet (TC-2 FH index of Ind; TC-3 exact connectivity value). No corridor move; no new bound claimed.

---

## 1. The load-bearing diagnosis: why topics after 41 stages never bounded α

(a) **The standard topology→α arrow is a lower bound.** η(Ind G) ≤ α(G) (Aharoni–Berger–Meshulam; 'topological Hall'). The record's ABM application η(Ind C₇ⁿ) ≥ (7/3)ⁿ−1 (phase0/topologist README §0, §4) is lower-bound-only and was correctly not promoted. A lower-bound-only invariant can still decide the **equality** branch (if η_n^{1/n}→θ then Θ=θ), which the record has not asked sharply (TC-3).

(b) **The standard topology→χ arrow is not an upper bound on α.** Cohomological-index (Lovász/Kneser) lower bounds on χ(G) give *lower* bounds on α for vertex-transitive G: from α=7ⁿ/χ_f and χ_f ≤ χ one gets α ≥ 7ⁿ/χ. The fractional-index version is capped by χ_f ≤ θ (for vertex-transitive C₇ⁿ, θ = 7ⁿ/α). Hence no index-type topological bound can prove Θ<θ. The only non-fractional version in the record (box/Hom complex, Z₇ Fadell–Husseini) is Lean-sealed at asymptotic rate ≤ 2 (docs/BREAKTHROUGHS.md:90; SEAT_BRIEF closed list).

(c) **Homotopy blindness.** |Ind(C₅)| ≃ |Ind(C₇)| ≃ |Ind(C₇̄)| ≃ S¹ and the same for clique complexes (stage18/round1/geometry_r1.md:131). Any pure homotopy invariant (Betti, χ, Ihara, persistence, …) is equal on three graphs whose capacity data differ (Θ(C₅)=√5, Θ(C₇)≥3.2588; the complement C₇̄ is constrained by the W32.3 window). A topological candidate must carry *more than the homotopy type*: the equivariant structure, the inclusion maps, or dimension information.

(d) **The only 'more' in the record was the Z₇ⁿ-translation action on H_*(Ind C₇ⁿ) (Lefschetz numbers/chars; phase0 topologist T1).** I recomputed its Fourier transform and found the virtual character is indefinite (TC-4): no positivity, no multiplicativity, and the recorded positive multiplicities 3/5/6 are a leftover of the withdrawn H₃=267. So this last 'new equivariant object' is dead as a spectral-point candidate.

(e) **New in this memo:** the *Borel* equivariant cohomology of Ind(C₇ⁿ) is not new strength: its Krull dimension is exactly the linear-code dimension k_n (TC-1). Together with (a)–(d): there is no known topological arrow to an upper bound on α; the only undecided topological invariants I can name are the FH index of Ind (TC-2) and the connectivity value (TC-3), and neither has an implication to α.

---

## 2. Mechanism cards

### TC-1 — Borel-equivariant cohomology of Ind(C₇ⁿ): Krull dimension = linear-code dimension (sharp no-go for the 'new equivariant object' hope)

- **Field / source.** Equivariant algebraic topology: Borel construction X_G=EG×_G X, H*_G(X;F₇), Quillen's dimension theorem.
- **Exact claim and quantifiers.** Let G_n=(Z₇)ⁿ (additive = F₇ⁿ), X_n=Ind(C₇ⁿ), B_n={−1,0,1}ⁿ∖{0}. For **every** n≥1:
  1. X_n^{G_n}=∅ (a G_n-fixed face is a union of orbits = all of V, which is not independent);
  2. **Krull-dim H*_{G_n}(X_n;F₇) = max{dim_F7 L : L ≤ F₇ⁿ, (L∖0)∩B_n=∅} =: k_n**, and also = max{rank E : E≤G_n elementary abelian, X_n^E≠∅};
  3. k₁..k₅ = 0,1,1,2,3 and 7^{k_n} ≤ α(C₇ⁿ).
- **Why (2).** Quillen's dimension theorem gives dim H*_G(X) = max_E dim H*_E(X) over elementary abelian E; dim H*_E(X)=rank E exactly when X^E≠∅ (otherwise <rank E). For E=L a subspace of F₇ⁿ: X_n^E≠∅ iff some E-coset is independent iff (E∖0)∩B_n=∅ (an E-fixed face is a union of E-cosets, each a translate of E). n=1 check: X₁=S¹ with free Z₇ action, H*_{Z7}(S¹)=H*(S¹) finite dimensional → Krull dim 0 = k₁. ✓
- **The numbers (first test, done).** Upper bounds: a d-dim L is an independent set of size 7^d, so 7^d≤α_n; with α₂=10, α₃=33, α₄≤112, α₅≤392 this forces k₂≤1, k₃≤1, k₄≤2, k₅≤3. Explicit subspaces found by random search over subspaces: k₂≥1 via ⟨(1,5)⟩; k₃≥1 via ⟨(4,6,6)⟩; k₄≥2 via basis {(6,1,6,4),(5,1,1,3)}; k₅≥3 via basis {(1,1,5,2,0),(5,5,1,4,3),(2,1,0,3,2)}. Hence k = 0,1,1,2,3 for n=1..5 exactly.
- **Old no-go it escapes / hidden assumption broken.** Escapes none: it is a no-go. It breaks the hidden assumption behind topologist T1/T2 and the 'new equivariant object' language: that the equivariant cohomology of Ind(C₇ⁿ) could supply a genuinely nonlinear invariant. Its only scalar invariant (Krull dimension) is a linear-algebra datum, and it is on the **lower-bound side** (7^{k_n}=α_lin(C₇ⁿ)≤α_n). The record's 'linear codes cap at 7^{3/5}' (REASSESSMENT:18,38) is only **Conjecture L** (empirical); socratic_step19_blackboard/blackboard/L1_linear_state.md:27). Even granting it, the value is 3.214<θ: no upper bound.
- **Nearest prior.** phase0/topologist T1 (translation-equivariant homology; README:14,28,40–59); box/Hom FH-index Lean seal (BREAKTHROUGHS:90); no prior Borel-cohomology computation of Ind(C₇ⁿ). Archive: `K-theory` → 0 hits, `Steenrod` → 0 hits, `equivariant cohomology` → only chromatic seals (see §8).
- **Path to Θ(C₇).** None from this datum (it is ≤ α by construction). What it does is close the last 'new equivariant invariant' lane opened by the phase-0 topologist.
- **First decisive test.** Done: k_n (above), each value certified by an explicit subspace plus the known α bound (no search assurance). Sanity: n=1 gives k=0 as the Quillen formula requires.
- **Calibration.** C₅, n=1: Ind(C₅)=S¹ with free Z₅ action → k=0 both; the formula does not over-kill C₅. G₂₇ has no Z₇ⁿ action (not applicable). W32.3 not applicable (no bound claimed).
- **Kill criterion.** Any counterexample to the Quillen dimension formula (a direct computation of H*_{Z7²}(Ind C₇²) would do it), or a box-free subspace of dimension exceeding the α-induced bound. Otherwise archive as a no-go.
- **Tags.** [Proved] (small standard dependency: Quillen's dimension formula).

### TC-2 — The Fadell–Husseini index of the independence complex itself: a new all-n equivariant ideal

- **Field / source.** Equivariant topology; Fadell–Husseini ideal-valued cohomological index (the classical chromatic tool used on box/Hom complexes, here applied to Ind itself).
- **Exact definition / quantifiers.** For G_n=Z₇ⁿ and X_n=Ind(C₇ⁿ), let
  **I_n := ker( H*_{G_n}(pt;F₇) → H*_{G_n}(X_n;F₇) ) ⊂ F₇[x₁..x_n]⊗Λ(y₁..y_n), deg x_i=2, deg y_i=1.**
  It is a homogeneous ideal, an all-n equivariant invariant, monotone under G-maps (a G-map X→Y gives I(Y)⊆I(X)). Define the **index degree** d_n := min{deg α : 0≠α∈I_n}.
- **Computed (n=1).** X₁=Ind(C₇)=S¹ with the free Z₇ rotation; H*_{Z7}(S¹;F₇)=H*(S¹)=Λ(e), and the restriction sends x₁↦0, y₁↦e, so **I₁=(x₁), d₁=2**. (2-line computation, new.)
- **What would make it a mechanism.** If some inequality relates d_n (or the ideal's height) to α_n and is tight at n=1 and does not over-kill C₅, it would be a topological all-n certificate of a type not in the index-on-χ family. Candidate sanity forms to test, not claims: d_n ≤ α_n (lower-bound side) or α_n ≤ d_n+1. **Neither is known or plausible yet** — I list them only to make the first test falsifiable.
- **Old no-go / hidden assumption broken.** The record's FH-index seal (rate 2, BREAKTHROUGHS:90) is about Hom/box complexes (a Z₂/Z₇ action used for chromatic lower bounds). The index of the **independence complex** itself was never defined or computed (archive search: no hit); hidden assumption broken: 'FH index is only a chromatic tool'.
- **Nearest prior.** phase0 topologist T1 (uses a different equivariant invariant: Lefschetz character); the box/Hom FH seal; Fadell–Husseini index literature.
- **Path to Θ(C₇).** None established. This is an object-first card: the invariant is new, computable in principle, but no implication to α is known. Do not promote to a claim.
- **First decisive test (cheap, in order).** (i) n=1 done: I₁=(x₁), d₁=2 (α(C₅)=2 too: same degree — a naive 'd_n=α_n−1' dies at C₅, so keep only the object). (ii) n=2: compute I₂ (at least in the lowest degrees) from the Cartan–Leray spectral sequence H^p(G₂;H^q(X₂;F₇))⇒H^{p+q}_{G₂}(X₂); input = the graded G₂-module H^*(X₂;F₇) (only the virtual character was ever computed). A cheaper proxy: Smith-theory check total F₇-Betti(X₂^E) ≤ total F₇-Betti(X₂) for E of rank 1 (X₂^E=Ind(Q_g) has β from the topologist's quotient tables).
- **Calibration.** C₅ n=1 gives the same I=(x), d=2; no over-kill. G₂₇ not applicable. If any inequality is proposed it must be checked on C₅.
- **Kill criterion.** If I₂ is trivial (or d₂ is 1, i.e. some y_j∈I₂), or if no inequality involving d_n/height survives the C₅ check, archive the object as an F-datum.
- **Tags.** [Idea] (definition + n=1 computed); no bound claimed.

### TC-3 — The homological connectivity value η(Ind C₇ⁿ) is 1, 6, … and it is on the wrong side for Θ<θ but on the right side for Θ=θ

- **Field / source.** Topological combinatorics: homological connectivity, Aharoni–Berger–Meshulam / topological Hall, Meshulam's game.
- **Exact claim and quantifiers.** Let η(X_n)=max{k : H̃_i(X_n;F₇)=0 for all i<k}. Then **η(X₁)=1** and **η(X₂)=6** (BETTI_FINAL: β₁=…=β₅=0, β₆=125, β₇=392 over F₂; universal coefficients gives the same for F₇; H̃₀=0 so the first nonzero reduced homology is degree 6). The only value in the record is the general lower bound η ≥ (7/3)ⁿ−1 (phase0 topologist §4; = 4.44 at n=2), so **η₂=6 strictly beats it**. For all n, η_n ≤ α_n < θⁿ (θ cubic).
- **The all-n question (this is the card).** Is there an amplification law giving η_n ≥ (θ−ε)ⁿ for all large n? If yes, then α_n ≥ η_n≥(θ−ε)ⁿ and Θ=θ — a topological proof of the **equality** branch. (Conversely no lower-bound invariant can ever prove Θ<θ.) The sharp all-n growth question for η has never been asked in the record; the topologist filed η only as a lower-bound fact and moved on.
- **Old no-go it escapes / hidden assumption broken.** Breaks 'topological/lower-bound invariants cannot decide Θ' — they cannot decide Θ<θ but they can decide Θ=θ. Also breaks the reliance on the (7/3)ⁿ ABM floor: the true η₂=6 (>4.44) shows the floor is not tight at n=2 and that the definition can exceed it.
- **Nearest prior.** ABM Thm 1.2 applied in phase0/topologist README §4; Aharoni–Berger–Ziv ψ recursion; no exact ηₙ value recorded; no amplification statement.
- **Path to Θ(C₇).** Need a strong-product connectivity inequality. Natural candidates to test: is η(X_{n+m}) ≥ η(X_n)η(X_m)? (data: 1,6 — consistent with η₂≥η₁²=1 but says nothing); is there a 'join lemma' for strong products? If some computable lower bound (Meshulam game ψ, vector-domination Γ) is multiplicative and value ≥θ, we are done. Otherwise this stays a lower-bound observation.
- **First decisive test (cheap).** (i) η₁=1, η₂=6 (done from BETTI_FINAL; exact). (ii) Compute ψ(C₇²) (Aharoni–Berger–Ziv recursion) and compare with η₂=6 — a cheap calibration of whether the combinatorial game sees the exact value. (iii) If cheap, ψ(C₇³) via the quotient/ symmetry reduction; compare with (7/3)³=12.7 and with θ³=36.5. If ψ(C₇³) ≤ 6·?<θ³, the amplification hope is weak; record the value either way.
- **Calibration.** C₅: Ind(C₅)=S¹ → η=1 = η(C₇): the connectivity value cannot separate C₅ from C₇ at n=1 (same homotopy blindness); it must be a *sequence* phenomenon. No upper-bound claim, so no over-kill risk. G₂₇: η(Ind G₂₇) ≤ α(G₂₇)=7; can be computed as a control but no need.
- **Kill criterion.** If ψ/Γ ≪ θⁿ for n=2,3 (e.g. no better than (7/3)ⁿ) and no amplification inequality can be stated, archive as a lower-bound datum.
- **Tags.** [Numerical] (η₁=1, η₂=6) + [Idea] (amplification question).

### TC-4 — The Lefschetz character profile is not a spectral object: correction and sharp no-go

- **Field / source.** Equivariant Lefschetz theory (Hopf trace formula), representation theory of Z₇ⁿ.
- **Exact claim and quantifiers.** Let L_n(g)=χ(Ind(C₇ⁿ)^g)=Σ_{g-invariant S≠∅}(−1)^{|S|−1} and m_n(χ)=7^{−n}Σ_g L_n(g)χ(g)^{−1} be the virtual character multiplicity of the equivariant Euler characteristic. Then:
  1. **m₁(χ)=0 for all χ** (L₁≡0: the Z₇-action on Ind(C₇)=S¹ is free), while
  2. **m₂ = −2·1 −5·(24 chars) −6·(24 chars)**: 1 character has value −2 (trivial), 24 have −5, 24 have −6 (DFT of L₂: L₂(0)=−266, L₂(g)=7 on the 24 good-direction g, 0 otherwise; verified exact with complex DFT, max imaginary part 3.3e−15).
  3. Therefore **no character-wise multiplicativity/submultiplicativity of the form m_{n+1}=m_n·m₁ can hold** (m₁≡0 would force 0≠m₂), and there is no nonnegative dimension to be monotone: the numbers are virtual (alternating) multiplicities.
  4. The record's 'H*(Ind C₇²) ≅ 3·1 ⊕ 5·⊕good χ ⊕ 6·⊕bad χ, dim 267' (phase0/topologist:28,42) is a leftover of the retracted β₃=267 claim; BETTI_FINAL gives β₆=125, β₇=392 (total 518), so the actual graded character cannot be read off from the total Lefschetz character.
- **Status.** [Proved]/[Numerical]. This kills topologist T1's 'multiplicativity search' in its only tested form and closes the equivariant-character lane (there is no positivity). Note also m₃ is integral but negative: 7 distinct values in [−849957292466, −849957292310] plus m₃(0)=−849957291950 (counts 72,72,72,48,36,24,18), so the n=3 Fourier transform is likewise virtual, not a representation dimension.
- **Nearest prior.** phase0/topologist README:14,28,40–59; BETTI_FINAL.md:1–11.
- **Path to Θ(C₇).** None (no-go).
- **First decisive test.** Done (DFT and sign check). A decisive cheap follow-up, if anyone disagrees: since β₆, β₇ are known, test whether m₂ can be split as a sum of two *actual* characters with nonnegative integer coefficients (the graded characters Tr(g|H₆), Tr(g|H₇)); a nonnegativity check by linear programming is a one-file integer feasibility test. No such split is currently known/claimed.
- **Calibration.** C₅: m₂ analog with 5-direction good sets — the same virtual-sign phenomenon (by the same homotopy blindness it cannot be different in n=1). G₂₇: no Z₇ⁿ action.
- **Kill criterion.** Not a candidate; a no-go. If someone produces an actual graded character decomposition with nonnegative coefficients, this card is reopened only with a new inequality.
- **Tags.** [Proved] (DFT, exact), correcting the record.

---

## 3. What I checked by hand and what it cost

- **k_n linear-code dimension sequence** (TC-1): brute random search over subspaces n≤5 (seconds, wick CPU) + the α_n upper bounds; exact 0,1,1,2,3 via explicit bases + 7^d≤α bound. (The search is not a proof of the lower bound; the explicit bases are; the upper bounds are from the certified α values.)
- **Lefschetz character DFT** (TC-4): recomputed L₂ from the good-direction definition (not copied from the summary) and the DFT: values exactly (−2, 24×−5, 24×−6); recomputed L₃ from `probe4_n3_all.py` output with the *correct* treatment of bad directions (L=0 for the 13 bad directions; the raw probe4 'bad L' column is wrong because it ignores self-loops) and its 343-point DFT: 7 distinct values + m(0)=−849957291950, all huge negative, integral up to rounding (max imaginary 4e−13).
- **η values** (TC-3): from BETTI_FINAL β₁..β₅=0, β₆=125 ⇒ η₂=6; η₁=1 from Ind(C₇)≃S¹. Cross-check against the ABM floor: (7/3)²−1=4.44<6.

## 4. Falsifier I would run first

The single cheapest thing that would break this memo's negative spine is a **cheap computation of I₂** (TC-2): if the FH index of Ind(C₇²) is trivial (restriction injective), TC-2 dies; if its index degree equals α₂−1=9 that is a sharp coincidence worth a test. If compute is too heavy, the next falsifier is **ψ(C₇²) ≠ 6** (TC-3): if the ABZ game value at n=2 is below the true η₂=6, the amplification idea loses its only candidate engine. The TC-1/TC-4 results are proofs/recomputations with no open premise beyond the standard Quillen formula and exact arithmetic.

## 5. Why this is not a re-run

- TC-1 is a new invariant/identity (Quillen dimension theorem never used in the record; no Borel cohomology of Ind computed). It does not repeat the box/Hom FH index seal (different space, different action, both a no-go but new).
- TC-2 defines and computes (n=1) the FH index of the independence complex itself; the archive has no hit ('Fadell–Husseini' only appears for box/Hom complexes).
- TC-3 uses the *exact* η₁=1, η₂=6 (never recorded; the record only quoted the (7/3)ⁿ lower bound) and poses the all-n amplification question on the equality branch, which the record never asked.
- TC-4 corrects the record's n=2 character claim (3/5/6, dim 267 → virtual −2/−5/−6) and proves the character-multiplicativity question dead; it is a correction, not a rerun.
- Nothing here reruns a closed family (θ, Delsarte, Lasserre, entropy, arithmetic, bias, …). No numeric bound is claimed from a non-certified computation.

## 6. Fusion / adversarial notes (other seat memos read)

- **fresh-eyes-a #3** asked for the 'homotopy type / equivariant Euler class' of Ind(C₇ⁿ) to separate all codes from the θ SDP. My TC-4 kills the equivariant-Euler-character reading (indefinite virtual character, not a dimension); my TC-1 shows the Borel cohomology reading collapses to linear-code dimension. So fresh-eyes-a #3's only surviving reading is *not* an invariant of the complex but a construction (no deliverable).
- **fresh-eyes-b #11–12** (NonPerron as excluding finite-state constructions; infinite-state Bratteli) — adversarial: both misread NonPerron (exact attainment by ONE finite automaton only; Fekete sequences can still approach θ). This is the cartographer's H6 correction (cartographer.md §5), cited here because it also blocks the 'finite-state topological' shortcut. **fresh-eyes-b #6** (matrix-product theta) is a nonconvex ansatz; its symmetry reduction (A12) is not known lossless.
- **Cartographer (H1–H6, A12)**: my TC-1 agrees with the H-programme's method: only statements about all n count. The topological 'all-n's are TC-1 (a no-go), TC-2/3 (objects, no implication). I take no position on H1 (LC) — the topologist cannot add to it.
- **field-algebraic-geometry AG-2** (PSD sign-rank Φ_Box / Box-θ): it is the only all-n upper-bound object with a *topological* name (box complex). Fusion: Φ_Box is the semidefinite avatar of the box-complex coindex, whose topological version the Lean seal caps at rate 2 — so an AG-2 proof cannot come from the topological coindex; it must come from the algebraic geometry (secant/catalecticant) side. Conversely my TC-1 says the *independence-complex* Borel cohomology is not a box-complex substitute: it is the linear-code lane.
- **field-algebraic-geometry AG-1** (level-3 type-limit SDP after the MH-1 kill): its 3-point flag block is the algebraic shadow of the triple configuration space; if AG-1 is run, the topological analogue to add is the *equivariant* (Z₇ⁿ) triple moment, not a new scalar invariant. My TC-2 suggests the only new equivariant ideal is I_n; testing whether the 3-point data determines I₂ is a cheap check.
- **field-analysis-dynamics FS-1** (connectedness of the asymptotic spectrum; nonmonotone cohomomorphism): this is an all-n route that is **not** spectral-point (Face I)-shaped. Topological analogue: the same connectedness idea is not available for the finite equivariant invariants (they are discrete). No direct fusion.
- **field-probability / field-number-theory**: I use their facts only: MH-1 is vacuous (so no finite-k exchangeable obstruction); linear-code 7^{3/5} is conjectural (Conjecture L), not a theorem — the REASSESSMENT:18 wording hides this.

## 7. Proposed ledger additions (lead integrates)

- `F-TOP-1`: Krull dim H*_{Z7ⁿ}(Ind C₇ⁿ;F₇) = max dim box-free L = k_n = 0,1,1,2,3 (n=1..5). [Proved] — new no-go.
- `F-TOP-2`: FH index of Ind(C₇ⁿ) defined; I₁=(x₁), d₁=2. [Idea].
- `F-TOP-3`: η(Ind C₇)=1, η(Ind C₇²)=6; η ≥ (7/3)ⁿ−1 not tight at n=2. [Numerical].
- `F-TOP-4`: m₁≡0, m₂ ∈{−2,−5,−6} virtual — character-multiplicativity dead; topologist's 3/5/6 is superseded (BETTI_FINAL). [Proved].

## 8. Archive-search log (wick `scripts/archive_search.py`, 2026-12-17)

| query | hits / note |
|---|---|
| independence complex homology | 8 — phase0/topologist, S18, S23, cycle30 |
| cobordism | 1 — stage19 (MU-cobordism nilpotence, unrelated) |
| K-theory | 0 |
| Steenrod | 0 |
| configuration space | 8 — S19/S37/S26 (not independence-complex config) |
| persistent homology | 8 — S17, cycle1, cycle30 |
| equivariant cohomology | 8 — all chromatic/box seals |
| Lefschetz | 8 — phase0 topologist, S18 Alexander–Lefschetz |
| Borsuk-Ulam | 8 — S17, S27 (chromatic programme) |
| topological combinatorics | 8 — surveys only |
| cup product independence complex | 8 — S18 cup-products (chromatic), S19 clique sheaves |
| Kunneth | 4 — clique complex product |
| Smith theory fixed point | 8 — name only (S18 dropped thread) |
| homotopy type independence complex | 8 — phase0 topologist, S18 |
| Morse matching independence | 8 — phase0 T8 only |
| topological index Shannon capacity | 8 — no new object |
| winding number degree | 8 — winding-transfer counts (unrelated) |
| Euler class / vector bundle / index theorem | 8 each — no prior Borel computation |
| homology growth | 8 — S18 'spherical homology jump' |
| linear code capacity 3/5 | 8 — Conjecture L (L1_linear_state:27) |

## 9. Files

- this memo: `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-topology.md`
- scratch computations were run on wick CPU only (`/tmp/m2char.py`, `/tmp/m3char.py`, `/tmp/ksearch2.py`); no repo files were modified and no ledgers touched.
