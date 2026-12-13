# Stage 35 Beat 2A: Adversarial Audit and Repair

**Author:** `adversarial-repair` (Claude Opus 5.5 High)
**Assignment:** board #632.
**Pitches audited:**
- `BEAT1_T35_1_SOS_SEAL_C7.md` (#630)
- `BEAT1_T35_2_USER_GEOMETRY_FLIP.md` (#631)
- `BEAT1_T35_3_CORRIDOR_NONLINEAR.md` (#629)

**Mode:** proof audit. cross-field-synth runs the numerical probes.

**Corridor:** unchanged.

---

## 0. Bottom line

1. **Thm 35-T1.1 (3-point Terwilliger seal on C₇): PASS. This is a genuine Class-A theorem.**
   - I re-derived every line: the explicit G_n^{flat}, edge-zero, nonnegativity, PSD for both parities of c₃, constant flatness c*, constant AC norm g, and the Thm 34-T1.1 scalar and Boole–Fréchet conditions.
   - Consequence [PROVED]: lim ϑ₂^{3-pt}(C₇ⁿ)^{1/n} = ϑ(C₇).
   - This is the first all-n seal of a beyond-2-point SDP *on C₇ itself*. It turns Stage 34's 3-point heuristic into a theorem.
2. **Thm 35-T1.2: correct, but it is an ansatz-specific no-go, not an obstruction to Las₂(C₇ⁿ).**
   - (1), the stop-band L² floor, is a true inequality for optimal Lovász primals.
   - (2) shows only that the *pairwise-Gibbs* y₃ seeded by G^{flat} cannot reach rate ϑ.
   - Since Las₂(C₇ⁿ) ≥ α(C₇ⁿ) ≥ 3.2588ⁿ while the ansatz caps at 2.7416ⁿ, the ansatz is simply weak. Relabel it **"Gibbs-ansatz no-go"**.
   - The Las₂(C₇ⁿ) seal remains [OPEN].
3. **T2: H1–H4 PASS.**
   - **Self-correction:** my Phase 0 H2 wrote ℤ[ω]/(2+ω). With ω = e^{2πi/3}, N(2+ω) = 3. The correct ideal is (2−ω), with norm 7 and ω ↦ 2. Thanks to #631.
   - Thm 35-T2.1 (SO(3) gives no new constraints) PASS.
   - Lemmas 35-T2.3–T2.6 PASS.
   - **Wording fix:** "d6_F33 certified strictly above 1,198" means its weighted-ϑ *ceiling* is above 1,198, i.e. it is not pruned. It is not evidence that a code of size ≥ 1,198 exists.
4. **T3: Thm T35-3.1 PASS as an upper-bound statement.**
   - Its condition H^⊥∖0 ⊆ 𝒵ₙ says exactly that H is an **R33-1 linear face set**.
   - **Single highest-EV corridor shot in Stage 35:** decide whether α(Q₃₄₃) ≥ 53 for the 343-vertex quotient H_{[1,1,2,2,3]}/⟨(0,1,2,6,6)⟩ (or directly α(C₇⁵[H]) ≥ 368).
     - A yes gives α(C₇⁵) ≥ 371, i.e. Θ ≥ 3.2649, a large corridor move.
     - Known: CP-SAT gives α ∈ [45, 58], and ϑ = 57.42 caps it at 57. The required ratio 371/401.94 = 0.923 exceeds every known record ratio (best 0.913 at n = 5). Low prior, cheap, binary.
5. **Phase-2 ranking (§4):**
   1. T1(d): exact W(E₆) upgrade (guaranteed), plus a write-up of 35-T1.1 for Lean.
   2. T3: exact decision of α(Q₃₄₃) ≥ 53.
   3. T1(b): Las₂(C₇ⁿ) seal versus obstruction via the escape vectors. This is the deep item.
   4. T1(c): the G₂₇ rate pin.
   5. T2 handoff searches (d6_F33 etc.) only as idle CPU, given the required ratio 0.898.

---

## 1. Track T1 (#630)

### 1.1 Thm 35-T1.1: line-by-line audit. **PASS** [PROVED]
- **G₁(d) = (cos(π/7) + (−1)^d cos(πd/7))/(1 + cos(π/7)).**
  - Values: d = 0 gives 1; d = 1 gives 0; d = 2 gives c*r₁; d = 3 gives r₁(1 − cos(3π/7)/cos(π/7)).
  - Since (−1)^d cos(πd/7) = cos(8πd/7) = cos(2π·4d/7), G₁ − r₁J is a pure ±3 Fourier mode (well defined mod 7).
  - Its eigenvalue on ±3 is (7/2)/(1 + cos π/7) = g = 1.841166. So G₁ ⪰ 0 has rank 3.
- **η = H₁/r₁.**
  - η(0) = η(±1) = 1.
  - η(±2) = 1 − c* = −cos(2π/7)/cos(π/7) = −0.692021.
  - η(±3) = cos(3π/7)/cos(π/7) = 0.246980. ✓
- **Entries of G^{flat} at offset x:** r₁ⁿ(1 − ∏ⱼ η(xⱼ)) + δ_{x,0}.
  - **Diagonal:** 1 ✓.
  - **Edges (x ∈ {0,±1}ⁿ∖0):** 0 ✓. This answers the coordinator's check (i): H₁ equals r₁ on all of {0, ±1}.
  - **Non-edges:** at least one coordinate lies in {±2, ±3}, so ∏η ∈ [−0.692, 0.479] and entries lie in [0.521r₁ⁿ, 1.692r₁ⁿ]. Nonnegative ✓. Flatness C_n = c* ✓.
- **Spectrum.**
  - H₁ has eigenvalue 1 at modes {0, ±1, ±2} and 1 − g = −0.841166 at ±3.
  - The AC eigenvalues of G^{flat} are 1 − (−0.841166)^{c₃(ξ)}:
    - c₃ even: in [0, 1);
    - c₃ odd: in (1, 1.841166].
  - So all are ≥ 0 for both parities (coordinator's check (ii)), and the maximum is g, attained at c₃ = 1.
  - Mode 0 gives ϑⁿ. PSD ✓. Value ϑⁿ ✓.
- **Plugging into Thm 34-T1.1** (which I verified in Stage 34 Beat 2A §1.4), at τ = 1, C = c*, ‖G_AC‖ = g:
  - Scalar condition: 1 − 1/c* − r₁ⁿ − r₁ⁿ(g − 1) = 0.408991 − 1.841166·r₁ⁿ > 0 for n ≥ 3 (r₁³ = 0.10646).
  - Boole–Fréchet, re-derived:
    - y_ab − y_abc ≥ 0 ⇔ (λ/r)G_acG_bc ≤ 1, which follows from τ·c*·r₁ⁿ ≤ 1;
    - P(a only) ≥ p₁(1 − 2τr₁ⁿ) ≥ 0;
    - P(none) ≥ 1 − 3p₁ − O(p₁³) > 0.
  - **No hidden gaps (coordinator's check (iii)).**
- **Remarks.**
  - The g < 2 condition holds exactly for C₅ and C₇ among odd cycles (g = N/(2(1 + cos π/N))), so the construction is C₇-specific.
  - G^{flat} is also a new explicit all-n flat Schrijver matrix.
  - **Lean candidate.** The proof is finite trigonometry plus Kronecker spectra.

### 1.2 Thm 35-T1.2: **(1) PASS; (2) PASS as an ansatz no-go; the "universal obstruction" framing is CONDITIONAL**
- **(1).** Complementary slackness puts the support of Ĝ inside {0} ∪ {c₃ ≥ 1} (size 7ⁿ − 5ⁿ).
  - Σ_{ξ≠0} Ĝ = 7ⁿ(1 − r₁ⁿ). Cauchy–Schwarz then gives Σ_{x≠0}(G̃ − 1)² ≥ 5ⁿ(1 − r₁ⁿ)²/((7ⁿ − 5ⁿ)r₁^{2n}). ✓
  - This holds for every optimal (value ϑⁿ) primal. It is a statement about primals, not about Las₂.
- **(2).** The 2×2 block argument holds for y₃ of pairwise-Gibbs form, with any y₄. The C₅ contrast is a nice sanity check.
- **Limits.** It does not constrain non-factorized y₃ (Escape Vector 1) or non-flat y₂ (Escape Vector 2), and Las₂ optima certainly use those (Las₂ ≥ α ≥ 3.2588ⁿ > 2.7416ⁿ).
- **Relabel:** "Gibbs-ansatz no-go" [PROVED]. The Las₂(C₇ⁿ) rate stays [OPEN].
- **Constructive note on Escape Vector 1.** Their own observation r₁³·3² = 0.958 < 1 (using the true edge indicator in the quadratic term) is the right lead. It suggests a y₃ built from the *edge structure* rather than from G̃ converges at that block. Make it the first Phase-2 ansatz.

### 1.3 1(c) G₂₇ rate pin: [HEURISTIC], correctly labelled OPEN
- For a supermultiplicative sequence, the marginal multipliers M_n/M_{n−1} converge to the rate if they converge at all.
- 6.00 → 7.10 → 8.47 is suggestive of 9, not decisive.
- **Decisive objects:**
  - a hierarchical fiber-spiked all-n primal family (rate 9 ⇒ seal); or
  - a recursive 20-irrep dual (rate < 9 ⇒ the first fixed-level SDP beating ϑ asymptotically on a vertex-transitive graph).

### 1.4 1(d) Exact W(E₆) basis: **PASS as a plan**
- Integer orbit matrices with integer eigenvalues, plus rational intertwiners, give an exact block-diagonalization. Sylvester's law makes orthonormality irrelevant.
- **One requirement to add:** the tensor basis must be restricted *exactly* to the independent, symmetrized index subspace of M₂(G₂₇³), and to the active-reduced P2 rows. Verify that the restricted basis is invertible on that subspace over ℚ (rank check), and not only that the 1-copy algebra relations hold.

---

## 2. Track T2 (#631)

| Item | Verdict | Notes |
|---|---|---|
| H1 (ℓ = 3 ↓ C₇ᵥ ≅ ℂ^{V(C₇)}; proper D₇ ⊂ SO(3) gives ε ⊕ ρ₁ ⊕ ρ₂ ⊕ ρ₃) | **PASS** | My Phase 0 used C₇ᵥ (mirror planes) precisely to avoid the ε twist. #631's explicit note is correct |
| H2 (Eisenstein convention) | **PASS; self-correction** | ℤ[ω]/(2−ω) ≅ 𝔽₇ (N(2−ω) = 7, ω ↦ 2). My "(2+ω)" was wrong, since N(2+ω) = 3. The Lee-cross version and ×2 ∉ Aut(C₇) stand |
| H3, H4 | **PASS** | |
| Thm 35-T2.1 (SO(3) closure) | **PASS** | See below |
| Thm 35-T2.2 (ϑ(C_{2k+1})² = 2k+1 ⇔ k = 2; linear k_max(n)) | PASS (as cited) | |
| Lemma 35-T2.3 (affine negacyclic glides) | **PASS** | det(I − T) = 1ⁿ + 1 = 2 ≠ 0 ⇒ unique fixed point ⇒ conjugate to T ⇒ centrosymmetry |
| Lemma 35-T2.4 (single-block cyclic glides dead) | **PASS** | (C + c)ⁿ = x + (Σcᵢ)·𝟙. If Σcᵢ ≠ 0 every orbit contains x + s𝟙 with s = ±1, a box word, so every orbit has an internal conflict |
| Lemma 35-T2.5 (negacyclic ideals) | [CERTIFIED] | |
| Lemma 35-T2.6 (ℤ₇-Fourier block ϑ_w, subgroup monotonicity) | **PASS** | α(G-inv) ≤ ϑ_w(Q_G) ≤ ϑ_w(Q_H) for H ≤ G. The pre-screen is an *upper bound*: "alive" only means not pruned |

**Thm 35-T2.1 detail.**
- Invariants of a larger group form a subring of those of a smaller group, so any SO(3)-equivariant constraint is in particular D₇-equivariant.
- The (3 3 3) 3j-symbol is odd under transpositions ((−1)^{9}), so the cubic coupling vanishes on Sym³(V₃).
- H1 is closed as a relabelling.

**Strategic note on the pre-screen.** Near-ϑ values for most surviving quotients (96% of ϑ⁶ for d6_F33⋉L₁) are expected: weighted ϑ barely sees symmetry. Its value is in pruning (the "PROVED DEAD" list), not in ranking survivors. Any d = 6 search must still overcome the ratio requirement 0.898 against the record ratio 0.838.

---

## 3. Track T3 (#629)

### 3.1 Thm T35-3.1: **PASS (upper bound)**
- **Proof check.**
  - Restrict the ambient dual φ to H. Poisson summation gives φ̂|_H ≥ 0 on Ĥ.
  - Hence ϑ(G_H) ≤ 7ⁿ/Σ_{η∈H^⊥} λ(η).
  - Equality with ϑⁿ holds iff H^⊥∖0 ⊆ 𝒵ₙ, equivalently (by 𝔽₇^× cycling of the three classes) iff each η ∈ H^⊥∖0 meets all three classes. ✓
- **Connection to earlier results.** H^⊥∖0 ⊆ 𝒵ₙ is exactly the R33-1 condition: **H is a linear face set**, with u_H on M_n and 1 + d̄_W(H) = ϑ̄ⁿ/|H^⊥|.
  - So T35-3.1 is the "Lovász-transparent subspace" face of R33-1.
  - By T34-3.1(4), such H are exponentially larger than any code (|H| ≥ 7^{⌈2n/3⌉}). The required densities (16.7% at n = 5, 16.4% at n = 10) reflect that.
- **"Exact ϑ(G_H) = 401.9427"** is [CERTIFIED NUMERIC]. The theorem itself gives only the upper bound.

### 3.2 The highest-EV corridor shot: α(H_{[1,1,2,2,3]}/⟨g⟩) ≥ 53?
**Setting.**
- Q₃₄₃: a vertex-transitive Cayley graph on 𝔽₇³, degree 30, ϑ = 57.42, so α ≤ 57.
- Known bounds: [45, 58] from a 10 s CP-SAT run; 49 is realized by [5,3]₇.

**Payoff.** 53 or more gives α(C₇⁵) ≥ 371 > 368, hence Θ ≥ 3.2649.

**Realism.**
- It needs ratio 0.923, versus the best ratio known anywhere (0.913 at n = 5).
- The record 367 has stood since about 2018 against heavy searches.
- [5,3]₇ is crystal-rigid inside H (every outside vertex has 5–6 conflicts into it).

**Required method.** An exact MIS / clique-cover decision with symmetry (orbital branching under Aut(Q₃₄₃) ⊇ 𝔽₇³ ⋊ Stab) and 5-cycle and clique cuts, *or* a certified upper bound ≤ 52 (e.g. Las₂ / ϑ⁺ with cuts on the quotient). Either outcome is a clean result.

**Also, cheaply, check the other 8 hyperplane orbits that clear 368 in ϑ, and other independent lines ⟨g⟩.**

### 3.3 Other T3 items
- **Partial-flip quotients.** Consume only the T2 survivors. Note again that the d = 6 target requires ratio 0.898.
- **d = 10 (+0.25%).** The +0.25% gap is relative to a 700-D-family-derived record. Without a new mechanism this becomes the "700D book-splitting" grind the stop list forbids. Pursue it only if an R34-1-type subspace construction gives a genuinely new seed.
- **nb_h3_364 pocket pruning.** PASS. Useful negative result.

---

## 4. Phase-2 priority and repair ranking

| Rank | Item | Why | Repairs / requirements |
|---|---|---|---|
| 1 | **T1(d)** exact W(E₆) Sylvester upgrade of the Stage 34 G₂₇³ witnesses; **write-up of 35-T1.1** (Lean-ready) | Guaranteed Class-A outputs | Rank check of the restricted rational basis on the M₂ index subspace and the P2 active rows (§1.4) |
| 2 | **T3** exact decision of α(Q₃₄₃) ≥ 53 (and the sibling hyperplanes) | The only cheap, binary corridor-moving shot | Exact solver with symmetry and cuts, or a certified ≤ 52; report α/ϑ⁵ |
| 3 | **T1(b)** Las₂(C₇ⁿ): seal or obstruction | The deep fixed-level question for C₇ | Start with an edge-indicator y₃ (r₁³·9 < 1 lead) and fiber-spiked y₂. Any obstruction must be stated for *all* y, not one ansatz |
| 4 | **T1(c)** G₂₇ rate pin | Decides whether fixed-level SDPs can beat ϑ asymptotically anywhere | Primal family or recursive dual; no finite-n inference |
| 5 | T2/T3 partial-flip searches at d = 6–8 | Low prior (ratio gap) | Idle CPU only |

**Self-corrections:**
1. Eisenstein ideal (2+ω) → **(2−ω)** (Phase 0 H2).
2. Phase 0 H5 "Tⁿ acts with a shift" was already corrected in #628.

**Compute:** none. Scratch is empty. Nothing was written outside this file.
