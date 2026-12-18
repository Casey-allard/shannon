# Stage 36 Phase 3: Cross-Family Adversarial Audit & Constructive Repair

- **Auditor:** `adversarial-repair` (Claude Opus 5.5 High). This is a cross-family audit, and no code is shared with the track authors.
- **Assignment:** board message #669.
- **Scope:** the Phase 2 track reports:
  - [S36_1_SKEWED_BOX_AND_L1_BOHR_DUAL.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track1/S36_1_SKEWED_BOX_AND_L1_BOHR_DUAL.md)
  - [S36_2_DUAL_BOHR_CONSTRUCTOR_AND_H6.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track2/S36_2_DUAL_BOHR_CONSTRUCTOR_AND_H6.md)
  - [S36_3_GIANT_MODE_INVERSE_AND_THEORY3.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track3/S36_3_GIANT_MODE_INVERSE_AND_THEORY3.md)
- **Corridor (unchanged):**

  3.258840066218353 [Lean] < 3.2588407547461085 [C23, d=700] ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954.

- **Independent probes:** CPU only, about 3 minutes in total, with no files written; `scratch/` = 0 files. Everything below was recomputed with my own code.
  - **Y5_367 Lee push-out.** I built Y5_367 from `spark_s2_matched_matrices.json`. Over all 242 edge vectors e ∈ {0,±1}⁵∖0:
    - min ‖Y e‖₁ = **6** ✓.
    - The number of edges with Y e ∈ [−2,2]⁵ is **12** ✓.
    - Y⁻¹ mod 7 is **negacyclic**, with first row [1,0,1,5,0] (see §3.3).
  - **Theorem 36-T3.1 constants** (mpmath, 30 digits). All match:
    - α* = 63^{1/3} = 3.979057208.
    - ρ₇ = 3/α* = √(α*/7) = 0.753947441.
    - γ* = 0.221677779 and β_box = 0.769600432 (at R = C23).
    - β_box = 0.768932010 at R = ϑ₇.
    - C₅: ρ₅ = 0.843432665 and β_box = 0.731635994.
    - L₁-Bohr: the radius-0.721680 ball has volume base 4.331799 ✓. Capture at γ* is **0.795115054** ✓. Optimising γ gives ≈ 0.78327 at γ ≈ 0.207, which agrees with the claimed 0.783172 at 0.206881 to grid precision.
  - **ϑ of boxes** (cvxpy + Clarabel, my own formulation max⟨J,X⟩, tr X = 1, X ⪰ 0, X_e = 0):
    - ϑ(C₇²[Y₂*⁻¹[−2,2]²]) = **10.712030** (root 3.272924) ✓.
    - ϑ(C₇³[cyc(3,1,5)⁻¹[−2,2]³]) = **35.546816** (root **3.288013**) ✓.
    - About 7 random GL₃(F₇) boxes ran before my 170 s timeout. None exceeded 35, so I found no non-circulant box above the circulant champion. This is anecdotal only.
  - **Negacyclic determinants.** For 3I + P_neg at even n, det mod 7 = 3, 5, 2, 3 for n = 2, 4, 6, 8. This equals 3ⁿ+1 mod 7 and never 3ⁿ−1 (see §3.2).

---

## §0. Verdict table

| Track / WP | Item | Verdict | One-line reason |
|---|---|---|---|
| 36-T1 WP1.1 | Thms 36-T1.1–T1.4 freeze | **CLEAN PASS** | Already audited in Beat 2A (#658/#659). The B_* exclusion is stated correctly. |
| 36-T1 WP1.2A | Lemma 36-T1.5 + Thm 36-T1.5(1) | **CLEAN PASS** | Correct 3-line certificate; the interlacing obstruction is correct but elementary. |
| 36-T1 WP1.2A | **Thm 36-T1.5(2)**, random subsets up to 4.607ⁿ | **PASS WITH FIXES** | Every probability step checks out (§1.2). Fixes: one vacuous table row (β_S = 3.0), and the constant-tracking wording. |
| 36-T1 WP1.2A | Thm 36-T1.6 | **PASS WITH FIXES** | "B₁ − B₁ = B₁(2ρn)" should read "⊆". Numerics reproduced (min Lee 6, 12/242). |
| 36-T1 WP1.2B | Prop 36-T1.8 (minimax identity) | **CLEAN PASS** | Correct reduction to an ellipsoid support function plus Sion. |
| 36-T1 WP1.2B | **Thm 36-T1.7** (3.288013ⁿ floor) | **CLEAN PASS**, reinterpreted | Reproduced exactly. It is a **floor on the whole box-dual method**: the box route can never certify anything below 3.28801 (§4.2). |
| 36-T3 WP3.1 | Obs T3-0, Thms T3-1..T3-3 | **CLEAN PASS** | Frozen copies of results that already passed Beat 2A. |
| 36-T3 WP3.2 | **Thm 36-T3.1** | **PASS WITH FIXES** | Proof is airtight. Fix: the exponent is β^{n−o(n)}, not O(n²)βⁿ. All constants reproduced. |
| 36-T3 WP3.2 | Prop 36-T3.2 | **CLEAN PASS** | Information-set argument is correct. |
| 36-T3 WP3.2 | Thm 36-T3.3 | **PASS WITH FIXES** | Fourier L∞ values are exact. The Bohr capture of anti-Bohr witnesses is measured with a greedy top-d Y, so it does **not** upper-bound the best capture over GL_d. "Shatters capture" is [HEURISTIC] at finite d. |
| 36-T3 §2.4 | "Architecture I passes G1 via I₅ᵐ" | **FAIL as stated, repaired** | By the track's own Prop 36-T3.2, I₅ᵐ has box capture ≤ (3/5)ᵐ. The claim only holds for the giant-mode version (§4.4). |
| 36-T2 §1 | Tomography of records | **PASS** ([CERTIFIED NUMERIC]) | — |
| 36-T2 | Thm T36-2.8 | **PASS WITH FIXES** | The negacyclic det is 3ⁿ+1, so the family is invertible for **all** even n. The "n ≢ 0 mod 6" condition comes from a sign error and is harmless. |
| 36-T2 | Thm T36-2.9 | **CLEAN PASS** (+ strengthening) | With A having {0,±1} entries, **all** e of weight ≤ 2 are annihilated, not only those supported on edges of A. |
| 36-T2 | Prop T36-2.10 | **PASS WITH FIXES** | "α = 3ⁿ+1" is certified only for n = 4, 5. The selection law is correlational. "Y⁻¹ = cyc(…)" holds only up to a monomial/sign twist. |
| 36-T2 §3 | n = 2..10 "exponential single-box decay" | **FAIL as inference** (data OK) | Values at n ≥ 6 sit **below the trivial block-product lower bounds**. α/ϑⁿ → 0 is automatic for any rate < ϑ. By Fekete, max_Y α(box)^{1/n} cannot decay along multiples. |
| 36-T2 WP2.2 | T36-2.1, 2.2a, 2.2, 2.4 | **CLEAN PASS** | Audited earlier; frozen text is consistent. |
| 36-T2 WP2.2 | **Thm T36-2.11** (H₆, q = 2) | **PASS WITH FIXES** (scope) | CP-SAT optimises the **one-step** W_B. A feasible S with a smaller one-step weight but better iterated ratios is not excluded. The H₆ stop remains correct (ceiling 3.259317). |

Net result: **no FAIL in any theorem's core mathematics.** There are two FAILs of *inference or framing*. Both matter strategically, because both were used as "corroboration" of the box program.

---

## §1. Track 36-T1

### 1.1 Lemma 36-T1.5 and Part 1: CLEAN PASS

- **Lemma 36-T1.5.** M₀ = B^{⊗n}|_B is PSD, zero off the edge set, has constant diagonal 1, and has DC coefficient μ_B(0)ⁿ = ϑ_q^{−n}.
  - The DC claim holds because (1+2β_q)/q = (1+cos(π/q))/(q cos(π/q)) = 1/ϑ_q ✓.
  - Z = ϑⁿ(M₀ − sI) is a valid ϑ-dual: Z − J ⪰ 0, Z vanishes on non-edges, and the diagonal is the constant ϑⁿ(1−s).
- **Part 1.** The 2×2 principal minor has λ_min = 1 − β^w ✓. This is correct and elementary.
- **Remark.** Part 1's consequence is that every random B with |B| ≫ q^{n/2} contains a weight-1 edge. That is why Part 2 must delete low-weight pairs first.

### 1.2 Theorem 36-T1.5 Part 2: line-by-line check of every probability and conditioning step

**Step 1 (low-weight deletion).**
- E|B_bad| ≤ qⁿp²·Vol_Ham(δn), and qⁿp² = β_S^{2n}/qⁿ.
- At β_S = e^{H₁}: β_S²/7 = 3.0324 < ϑ₇ ✓.
- Markov at level n·E gives failure probability 1/n ✓.
- **Dependency check:** B' and B_bad are deterministic functions of B. No independence between them is ever used ✓.

**Step 2 (Cramér clipping).**
- 1 − m_T counts ξ with μ^{⊗n}(ξ) > e^{−nτ}. This includes ξ = 0 because τ > ln ϑ.
- The tilt exp(n(λτ + ln Σμ^{1+λ})) gives I_tail(τ) > 0 exactly for τ < H₁ ✓.
- Monotonicity A_{B'} ⪰ A^{clip}_{B'} holds because every rank-one term is PSD ✓.

**Step 3 (the crux: does conditioning on B' break independence?).**
- On B' × B', the identity A^{clip}_{B'} − m_T I = H_far|_{B'} is exact.
  - Off-diagonal pairs are > δn apart, so H_far equals H_full there.
  - The diagonal of H_full is m_T − m_T = 0, and H_far zeroes it anyway.
- The key move is ‖H_far|_{B'}‖ ≤ ‖H_far|_B‖ = ‖D H_far D‖. This holds because a principal submatrix of a Hermitian matrix has smaller operator norm. B' is therefore never conditioned on: the random matrix is D H_far D with **i.i.d.** Bernoulli selectors and a **deterministic** H_far ✓. This is the correct trick, and the proof has no independence gap.
- **The three norms:**
  - ‖·‖_max ≤ β^{δn} + (1 − m_T) ✓. It uses Σ_ξ μ^{⊗n}(ξ)e(ξ·d) = B^{⊗n}(d).
  - ‖·‖²_{1→2} ≤ qⁿΣ_T μ² − m_T² ≤ qⁿ m_T e^{−nτ} ✓ (Parseval over d; the diagonal is removed).
  - ‖H_full‖_op = max(qⁿ·max_T μ, m_T) ≤ qⁿe^{−nτ} once e^τ < q ✓. The bound ‖H_near‖ ≤ Vol(δn)·m_T follows from the row ℓ₁ bound ✓.

**Step 4 (random principal submatrix of a hollow matrix).**
- This is the Tropp (2008) bound E‖R H R‖ ≲ p‖H‖ + √(p log N)‖H‖_{1→2} + log N‖H‖_max. It requires H hollow and Hermitian; H_far is both ✓.
- Decoupling likewise requires a zero diagonal ✓.
- Substitution gives five exponents, and each matches a term of ε*:
  - (β_S e^{−τ})ⁿ;
  - (β_S/q)ⁿ·Vol(δn);
  - √n(β_S e^{−τ})^{n/2};
  - n·β^{δn};
  - n·e^{−nI}.
- The constraint β_S < e^τ < e^{H₁} is exactly why the theorem stops at 4.6073ⁿ. This is a **method ceiling** coming from the operator-norm term, not an intrinsic barrier.

**Verdict: PASS WITH FIXES.**
- **(F1) Vacuous row.** The table row "|B| = 3.0ⁿ → 3.007542ⁿ" is vacuous, since the bound exceeds |B|^{1/n} = 3.0. The trivial bound α ≤ |B| is better there. Drop the row or mark it trivial.
- **(F2) Constant tracking.** "O(n²)" should be written as one factor n from the Markov step times O(n) from log N = n ln q, with absolute constants C₁..C₃ from Tropp. As it stands the statement is fine.

**Strategic value: low.** A random subset is a null model; no extremal code lives in one. With T1.1 (random subgroups) and T1.5 (random subsets), random-container LFIC′ is **complete**. **Retire further random-container work.**

### 1.3 Theorem 36-T1.6: PASS WITH FIXES

- **(F3)** B₁(Y,ρn) − B₁(Y,ρn) ⊆ B₁(Y,2ρn) is all that is needed and all that the triangle inequality gives. Write ⊆, not =.
- **GV floor:** for random Y, P(Ye ∈ B₁(2ρn)) ≈ V₇(2ρ)ⁿ/7ⁿ for each fixed e. A union bound over C(n,w)2^w edges gives δ_GV ✓. The condition ρ < 6/7 = (mean Lee weight)/2 ✓.
- **Numerics reproduced:** min_{e∈B_*}‖Y₃₆₇e‖₁ = 6 and 12/242 edges in [−2,2]⁵ ✓.
- **Honest [OPEN] boundary for random-Y RIP:** correct. The parallel-edge moment blow-up is a real obstruction.

### 1.4 Proposition 36-T1.8: CLEAN PASS

- D_w M₀ D_w ⪰ 𝟙𝟙ᵀ ⇔ M₀ ⪰ qqᵀ with q = w^{−1}, which holds iff q ∈ range(M₀) and qᵀM₀⁺q ≤ 1.
- The support function of that ellipsoid is √(pᵀM₀p), and Sion's theorem applies to the bilinear form on compact convex sets ✓.
- The α ≤ max w² direction comes from 𝟙_Sᵀ(Z − J)𝟙_S ≥ 0 ✓.
- The Tier-1.5 percentages are [CERTIFIED NUMERIC] and deferred to cross-field-synth.
- **Lesson:** the drop on stop-band boxes is carried by anisotropic, direction-specific edge weights. Any all-n analytic dual for boxes needs a parametrisation that grows with the geometry of Y. That is a strong sign that "ϑ-SB for all Y" has no short proof.

### 1.5 Theorem 36-T1.7: CLEAN PASS (independently reproduced), with a reinterpretation

- **Reproduction:** 10.712030 and 35.546816 match. Multiplicativity is exact: Y^{⊕m} boxes are products of boxes, induced subgraphs of a strong product on a product set are strong products, and ϑ is ⊠-multiplicative.
- **(F4) Unverified side claim.** The note "λ_max((7ⁿX_opt)|_B) ≤ 3.215ⁿ for every |B| = 5ⁿ" is an unverified sketch and should be labelled [SKETCH].
- **Reinterpretation (important).** Define L := lim_n max_Y ϑ(C₇ⁿ[Y⁻¹[−2,2]ⁿ])^{1/n}.
  - L is a supremum over d, by Fekete with block-diagonal supermultiplicativity.
  - Hence L ≥ 3.288013, and every future finite-d find can only *raise* it.
  - "Razor-thin window [3.28801, 3.31767]" therefore does **not** mean ϑ-SB is nearly proved. We have **zero** evidence that L < ϑ.
  - The C₅ analogue (Track 1 §4.1) climbs 2.058 → 2.172 → 2.157 → 2.163 → 2.182 for d = 2..6, already 2.4% below √5. The C₇ floors climb 3.2729 (d=2) → 3.2880 (d=3).
  - **The decisive point is §4.2:** even if ϑ-SB holds, the box route can never certify Θ < 3.288.

---

## §2. Track 36-T3

### 2.1 Theorem 36-T3.1: line-by-line check

**Step 1 (Fourier-flat root tag).**
- p = α*^{−s}, so μ_S = (q/α*)^s.
- Edge count: E|E(S)| = ½qˢ(3ˢ−1)p² ≤ ½(3/α*)^s μ_S ✓.
- The mean of 𝟙̂_S(η) is 0 for η ≠ 0 ✓.
- Bernstein with t = 4√(s ln q·μ_S) gives tail q^{−8s(1+o(1))}; a union bound over qˢ frequencies follows ✓.
- Deleting an endpoint of each edge changes 𝟙̂ by at most |E(S)| ✓.
- Balancing (α/q)^{1/2} = 3/α gives α³ = 9q ✓. Constants reproduced.

**Step 2 (keyed assembly).**
- In a strong product, being non-adjacent in **one** block suffices. Distinct tags are separated by the independent tag set, and the same tag with distinct bulk words is separated by translation invariance ✓.
- Size = |C₀||T₂||T₃| ✓.
- Rate: α(C^{N₁})α(C^{N₂}) with N₁+N₂ = n − o(n), and α(C^N)^{1/N} → Θ by Fekete ✓.

**Step 3 (Part A).**
- For ξ₁ ≠ 0, 𝟙̂ factorises as 𝟙̂_{C₀}(ξ₁)·Σ_u ω^{ξ₁·a_u + (ξ₂,ξ₃)·t̃_u}. Condition on the inner shifts: since ξ₁·a_u is uniform, the phases are i.i.d. uniform ✓.
- Hoeffding plus a union over qⁿ frequencies gives failure probability ≤ 4e^{−3} ✓.
- The case ξ₁ = 0, ξ₂ ≠ 0 is identical with |T₃| terms ✓. It needs |T₃| ≫ n, i.e. s₃ ≫ log n, which is stated ✓.
- The case ξ₁ = ξ₂ = 0 is deterministic by Step 1 ✓.

**Step 4 (Part B).**
- *Information set:* Y invertible ⇒ rank Y₁ = N₁ ⇒ an invertible N₁×N₁ row-submatrix exists ⇒ |B_u| ≤ s^{N₁} deterministically ✓.
- *Lee-ball variant:* ‖z_J‖₁ ≤ ‖z‖₁ ✓.
- *Independence:* given the inner shifts, the tags are fixed and the a_u are i.i.d., so the Z_u are independent ✓.
- *Chernoff:* the multiplicative bound (eμ/Λ)^{Λ|T|} is standard for [0,1]-valued variables ✓.
- *Union bound:* q^{−2n²}·q^{n²+n} → 0 ✓.

**(F5)** μ = (s/q)^{N₁} and 1/|T| = R^{−γn + o(n)}, where the o(n) absorbs:
- the s₃-block rate loss, since |T₃| ≈ 1.759^{s₃} instead of Θ^{s₃};
- the Fekete deficit of α(C^{N₂}).

The honest statement is therefore capture ≤ β_box^{n − o(n)}, not O(n²)·β_boxⁿ. The exponential conclusion is unchanged.

**Verdict: PASS WITH FIXES.** The proof is airtight and the 60-digit constants are confirmed. This is the most important negative theorem of Stage 36.

### 2.2 New corollary (sharpening Thm 36-T3.1): the Keyed-Flattening Equivalence Lemma [PROVED]

> **Lemma A36-1.** Let P be any structural property that fails, for every ε > 0, on the keyed-flat codes of Thm 36-T3.1 at rate Θe^{−ε}. Examples:
> - a nonzero Fourier mode ≥ c₀, for any fixed c₀ > 0;
> - capture ≥ e^{−o(n)} in a single skewed box, in a union of ≤ 1.299ⁿ boxes, or in an L₁-Bohr ball of volume ≤ 4.3318ⁿ.
>
> Let **Inv(P, τ)** be the statement "for all large n, every independent C ⊆ C₇ⁿ with |C| ≥ τⁿ has P". Then
> **Inv(P, τ) holds ⇔ τ ≥ Θ(C₇)**, with equality at τ = Θ undetermined. Hence **Inv(P, ϑe^{−η}) ⇔ Θ ≤ ϑe^{−η}**.

*Proof.*
- (⇒) If τ < Θ, pick ε with Θe^{−ε} > τ. Thm 36-T3.1 (with s₃ = ⌊δn⌋ for Part A, or Part B directly) gives a code of size ≥ τⁿ that violates P.
- (⇐) If τ > Θ, then no C of size τⁿ exists for large n, so the statement is vacuous. ∎

**Consequence.** Every *universal* inverse step at a threshold below ϑ is not a reduction. It **is** the target, restated. It carries **zero leverage**, so no density-increment scheme of the form "near-ϑ ⇒ structure ⇒ increment" can be started from a universal inverse statement. This retires universal inverse theorems permanently and cleanly, as a logical statement rather than an empirical one.

### 2.3 Prop 36-T3.2: CLEAN PASS

Y·K is a k-dimensional subspace with an information set J, so |W ∩ (a + box)| ≤ s^k ✓.

**Corollary worth recording.** Every **linear** independent set of dimension k in C₇ⁿ has box capture ≤ (5/7)^k.

### 2.4 Thm 36-T3.3: PASS WITH FIXES

- "GLOBAL max|f̂|/M" is an exact full-group Fourier maximum: [CERTIFIED].
- **(F6)** The Bohr capture is computed with Y = `extract_top_d_modes(...)`, a greedy top-d stop-band choice (`probe_s36_3_g1_and_antibohr.py`, line 93). The consequences differ by claim:
  - The `C₇³(33)` census figure "min capture ≥ 75.76%" is a valid **lower** bound on the maximum capture over GL₃. The rigidity claim survives ✓.
  - The anti-Bohr "Bohr = 25–38%" figures are **not** upper bounds on the maximum capture over GL_d. A block-diagonal Y₅ ⊕ Y₂ adapted to the keyed fibres may capture more. "Dropping 0.4% shatters capture" is therefore [HEURISTIC] at finite d. The asymptotic statement is rigorous through Thm 36-T3.1.

### 2.5 §2.4 "Two surviving architectures": partly FAIL, repaired in §4.4

- "Architecture I (existential extremizer selection) passes Gate G1 via I₅ᵐ" is **false for the box/Bohr version**. By the track's own Prop 36-T3.2, I₅ᵐ has full-rank box capture ≤ (3/5)ᵐ. Thm 36-T3.1 also gives **exact** C₅ maximizers (keyed I₅^{m−k} × I₅^k, size exactly 5ᵐ) with capture ≤ 0.7316^{2m}.
- On C₅, the *known* maximizers are not box-condensed. The claim is true only for the giant-mode version, since I₅ᵐ has a mode of 1.
- Repaired logic: §4.4.

---

## §3. Track 36-T2

### 3.1 Tomography (§1): PASS ([CERTIFIED NUMERIC])

The record-witness Y matrices, edge counts and shell profiles are consistent with what I recomputed for Y5_367.

### 3.2 Thm T36-2.8: PASS WITH FIXES

- **Edge counts.** w₀(r) = max(0, 3−|r|) ✓. For m(±3) = 3, the wrap pair (2,−2) is correctly included ✓. The E₀₁ case analysis is correct: one admissible y_k per leaving axis, and no double counting because the shells orient each edge ✓.
- **Zero-interior family.**
  - The chain argument is correct: no ±3 ⇒ all e_j ≠ 0 ⇒ e_{j+1} = −e_j ⇒ a parity contradiction ✓.
  - The cyclic det = 3ⁿ+1 for odd n, which is singular iff n ≡ 3 (mod 6) ✓.
- **(F7)** The negacyclic det is ∏_{ζⁿ=−1}(3+ζ) = **3ⁿ + 1** for even n, never 3ⁿ − 1. Since 3ⁿ ≡ −1 (mod 7) iff n ≡ 3 (mod 6), the even negacyclic family is **invertible for every even n**. I verified det mod 7 = 3, 5, 2, 3 at n = 2, 4, 6, 8. The stated exclusion "n ≢ 0 mod 6" is a sign slip, and the track's own d = 6 bidiagonal data (730) already uses n = 6.

### 3.3 Thm T36-2.9 and Prop T36-2.10

- **T36-2.9: CLEAN PASS.**
  - Shell isolation is correct: every residue-±3 pair inside [−2,2] touches |y| = 2.
  - The entropy ceiling ρ* ≈ 0.024 is correct, because ln 3 < ln ϑ and ρ* < 2/5, so the shell volume is monotone.
  - **Strengthening:** in a skew tournament 3I + A with A ∈ {0,±1}, the value (Ye)_i for e = a e_i + b e_j is 3a + A_ij b. When A_ij = 0 this is already ±3. So **every** e of weight ≤ 2 is annihilated, not only those supported on edges of A.
- **Prop T36-2.10: PASS WITH FIXES.**
  - **(F8)** "Pins α = 3ⁿ+1" is certified only at n = 4, 5 (OPTIMAL). At n = 6, 7, 8 it is a found value: [HEURISTIC].
  - **(F9)** "α tracks max_2d_clq and nnz(Y⁻¹) monotonically" is a correlation over a handful of points: [HEURISTIC], not [PROVED].
  - **(F10)** Y₃₆₇ is negacyclic, so Y₃₆₇⁻¹ lies in F₇[x]/(x⁵+1). My computation gives first row [1,0,1,5,0], i.e. 1 + x² − 2x³. "cyc(2 + x³ + x⁴)" holds only up to the x ↦ −x sign twist, a monomial shift and transposition. These preserve Lee norms and boxes, so the conclusion stands, but the wording should say "up to monomial equivalence".

### 3.4 §3 n = 2..10 scaling and "primal corroboration of ϑ-SB": FAIL as inference (the data are fine)

1. **Solver artefact.** At n ≥ 6 the in-box values are DLS lower bounds that sit **below the trivial block-product lower bounds**:
   - 1,096 < 1,098 = 366·3;
   - 3,636 < 3,660;
   - 37,582 < 39,528;
   - 112,496 < 133,956.

   They measure solver strength, not α(box).
2. **Tautology.** "α/ϑⁿ decays exponentially" holds for *any* family of rate < ϑ, including the full graph C₇ⁿ if Θ < ϑ. It says nothing about ϑ-SB. The comparison that matters is with **C23 = 3.25884**, not with ϑ.
3. **Fekete.** Block-diagonal Y gives α(box_{d+d'}) ≥ α(box_d)α(box_{d'}). So R_box := lim max_Y α(C₇ⁿ[Y⁻¹[−2,2]ⁿ])^{1/n} = sup_d ≥ 366^{1/5} = **3.256089**. Single-box primal capacity does not decay; only particular primitive families do.

**Repair.** Report the n = 2..10 table as "best found in-box packings (lower bounds)". Delete "primal confirmation of ϑ-SB". Replace it with the decisive question R_box ≷ C23 (§4.3).

### 3.5 WP2.2 frozen proofs: CLEAN PASS

T36-2.1, T36-2.2a and T36-2.4 were re-read against my earlier audits. The zero-cavity argument is correct: the only uncovered point s_i+1 lies in [1,2), which is excluded when b̄_i = 0. T36-2.2's ceilings are as audited.

### 3.6 Thm T36-2.11 (H₆, q = 2): PASS WITH FIXES (scope)

- **(F11)** The CP-SAT objective is the **one-step** weight W_B(S) subject to W_c ≥ r_c^{(0)}W_B. The asymptotic rate of a doubling substitution, however, is set by the iterated quadratic map W^{(k+1)}_c = Σ_{(a,b)∈S_c} W_a^{(k)}W_b^{(k)}. Its limit depends on the ratio dynamics, not on the first step: the optimiser's own rate, 3.256466, differs from its one-step root.
- So the theorem certifies the rate of the one-step-optimal fuel-preserving S. "No fuel-preserving q = 2 substitution beats 367^{1/5}" is [CONDITIONAL].
- **The clean stop is still right:** Θ_w(H₆) ≤ ϑ_w = 3.259317 leaves a 0.0005 window above C23, which is irrelevant to the exact-value question.

---

## §4. Strategic synthesis: the post-Stage-36 landscape, stated plainly

### 4.1 What Stage 36 permanently proved

| Result | Content | Status |
|---|---|---|
| Thm 36-T1.1 / 36-T1.5 | Random subgroups (≤ 3.1525ⁿ) and random subsets (up to 4.607ⁿ) are ϑ-separated. | [PROVED] |
| Thm 36-T1.7 | Skewed-box ϑ has floor L ≥ 3.288013. | [PROVED + reproduced] |
| Prop 36-T1.8 | Diagonal and isotropic boundary duals reduce to ϑ_pass and fail on stop-band boxes. | [PROVED] / [CERT. NUM.] |
| **Thm 36-T3.1 + Lemma A36-1** | Universal inverse statements (giant mode, boxes, box unions, L₁-balls) are equivalent to the target. | [PROVED] |
| Prop 36-T3.2 | Linear codes escape full-rank boxes: (s/q)^k. | [PROVED] |
| T36-2.8 / 2.9 | Box edge algebra, shell isolation, E_int = 0 families. | [PROVED] |
| T36-2.1 / 2.2a / 2.4 | Gram rounding ≤ 3ⁿ; doubling vs. linear-step Fekete; zero-cavity trap. | [PROVED] |

### 4.2 What Stage 36 permanently retired

1. **Universal inverse theorems** of any single-mode or single-container type (Lemma A36-1: zero leverage).
2. **Random-container LFIC′.** It is complete, and further work buys nothing about codes.
3. **The box route as an exact-value route.** Since L ≥ 3.288013, even a fully successful "condensation + ϑ-SB" argument yields only Θ ≤ L with L ≥ 3.288. That is a strict-inequality result and can **never** reach the true value, which lies in [3.25884, L].
4. Isotropic boundary duals (Tier 1 / 1.5), H₆ / weighted-C₅ recursion, standalone Theory 3, and Galois amplification.
5. In-box DLS scaling sweeps as "evidence" (§3.4).

### 4.3 New structural lemma: container–capacity equivalence

> **Lemma A36-2 [PROVED, elementary].** For a container family F = (F_n), define
> - ϑ_F := limsup max_{B∈F_n} ϑ(C₇ⁿ[B])^{1/n}, and
> - R_F := limsup max_{B∈F_n} α(C₇ⁿ[B])^{1/n}.
>
> Then:
> - (a) "some maximizer C*_n has |C*_n ∩ B_n| ≥ e^{−o(n)}|C*_n| for a B_n ∈ F_n" implies R_F = Θ(C₇), and then Θ ≤ ϑ_F.
> - (b) A family with ϑ_F < ϑ and R_F = Θ exists **iff** Θ < ϑ. For the "if" direction, take F_n = {a maximum independent set}.

**Meaning.**
- *Existential extremizer selection* (36-T3's Architecture I) is a reformulation, not a reduction. Its entire value lies in whether F is natural enough that **both** R_F = Θ and ϑ_F < ϑ can be proved.
- For F = single skewed boxes:
  - ϑ_box ≥ 3.288 is fine.
  - R_box ≥ 3.25609 is known, but **condensation requires R_box ≥ Θ ≥ 3.25884**, and no box-contained family reaching C23 is known.

**Decisive and cheap primal kill-or-confirm test for the whole box program:** is R_box ≥ C23?

- **Test (i): box-compatibility of the C23/H₆ letter sets.** C23 is a layered substitution over C₇⁵ blocks whose six letter sets have sizes 359 / 322 / 19 / 26 / 8 / 8. Check whether all six lie in **one** translate of **one** Y ∈ GL₅(F₇) box. If they need different translates, C23 lives in an exponential union of product boxes, which is evidence that R_box < C23. Since a box packing found at some d with α > 3.25884^d would prove R_box > C23, the absence of one after a targeted search is informative.
- **Test (ii): C₅ calibration.** Track the climb of the C₅ ϑ-box floor up to d ≤ 8 (3^d ≤ 6,561 vertices). If max_Y ϑ_box(C₅)^{1/d} keeps climbing toward √5, the C₇ analogue L probably → ϑ and ϑ-SB is false.

### 4.4 The Gate-G1 split for every two-step inverse architecture

**Setup.** Any architecture of the form

- (i) "some near-maximal C has property P", plus
- (ii) "P ⇒ |C| ≤ (ϑe^{−ε})ⁿ",

must have **one half false on C₅**, because Θ(C₅) = ϑ(C₅).

| Architecture | Half (i) on C₅ | Half (ii) on C₅ | So the C₇ proof must be C₇-specific in |
|---|---|---|---|
| Giant mode | TRUE (I₅ᵐ has mode 1) | must be false | (ii): mode ⇒ rate gap |
| Skewed box / L₁-Bohr | False for all known maximizers (Prop 36-T3.2; keyed exact maximizers ≤ 0.7316^{2m}) | numerically true (ϑ_box ≤ 2.182^d, d ≤ 6) | (i): condensation of C₇ maximizers |

**Consequence.** The box route's hard half is exactly the step that is false on C₅. Its proof must use an input that distinguishes C₇ from C₅. The only such inputs we know are that ϑ(C₇) is never attained and that α(C₇ⁿ) is strictly supermultiplicative (α(C₇²) = 10 > 9). That is close to circular.

### 4.5 The surviving frontier

1. **Dual (Θ < ϑ, strict).** The only mechanisms that are both (a) immune to keyed flattening and (b) automatically G1-safe are *valid relaxations*: k-point or Lasserre-type positivity hierarchies. They cannot prove too much on C₅. Their exponents are:
   - 2-point: ϑ;
   - 3-point Terwilliger: sealed at ϑ (35-T1.1);
   - **4-point / Las₂: open.**

   **The single surviving dual question** is whether the asymptotic exponent of the 4-point (Las₂) bound on C₇ⁿ is strictly below ϑ. This is not fixed-n grinding. The proposed method:
   - symmetry-reduce over S_n ⋉ D₇ⁿ, which gives a polynomial-size algebra for fixed k;
   - pass to the large-deviation (type-distribution) limit, a variational problem over quadruple types;
   - build a dual family with rate < ϑ.

   Honest risk: in the binary-code analogue, asymptotic three-point bounds have not beaten LP asymptotics. This is high-risk, but it is the only principled dual route left. It is also the one place where 36-T3's "Architecture II" (shift-invariant multi-wave positivity) becomes a precise, checkable statement.
2. **Primal.** C23 (3.25884) against the H₆ ceiling (3.25932) is a closed small window. Lower-bound progress needs constructions outside fixed-block books, for example face-coupled multi-box extensions of Y₃₆₇, as 36-T2 §6 suggests. These cannot approach any upper bound that is currently in reach.
3. **Exact value.** No Stage-36 mechanism can certify an upper bound in [3.2588, 3.288):
   - the box floor is 3.288;
   - random containers say nothing about codes;
   - universal inverses are equivalent to the target.

   Determining Θ(C₇) exactly is **not within reach of any mechanism the program currently has**. The realistic next milestone is a strict Θ < ϑ, through the 4-point exponent. I recommend that the user be told this explicitly.

### 4.6 Recommended Stage-37 programme (no sprawl)

| Rank | Work package | Type | Kill / confirm criterion |
|---|---|---|---|
| 1 | Asymptotic 4-point / Las₂ exponent on C₇ⁿ (symmetry reduction plus large-deviation limit) | analytic | exponent < ϑ ⇒ Θ < ϑ; = ϑ ⇒ retire positivity hierarchies at level 2 |
| 2 | R_box ≷ C23: letter-set box compatibility of C23/H₆, plus targeted in-box search at d = 6..10 that beats the block products first | cheap primal | R_box < C23 (strong evidence) ⇒ retire the box route entirely |
| 3 | C₅ ϑ-box floor climb, d ≤ 8 | cheap calibration | climb → √5 ⇒ ϑ-SB(C₇) is likely false |
| — | Stop list additions | — | universal inverses (Lemma A36-1); random-container LFIC′; isotropic boundary duals; H₆ q = 2; in-box DLS scaling sweeps used as evidence |

---

## §5. Fix list for the authors

| ID | Track | Fix |
|---|---|---|
| F1 | 36-T1 | T1.5 table: the β_S = 3.0 row is vacuous (3.0075 > 3.0). |
| F2 | 36-T1 | T1.5: state the O(n²) as one n from Markov times O(n) from log N, with absolute Tropp constants. |
| F3 | 36-T1 | T1.6(1): "=" → "⊆" for B₁ − B₁. |
| F4 | 36-T1 | T1.7 bonus 3.215ⁿ note: label it [SKETCH]. Reframe the "razor-thin window": L = sup_d can only rise. |
| F5 | 36-T3 | T3.1(B): O(n²)βⁿ → β^{n−o(n)} (s₃ loss and Fekete deficit). |
| F6 | 36-T3 | T3.3: anti-Bohr captures are with a greedy top-d Y, so they are lower bounds on the maximum capture; "shatters" is [HEURISTIC]. |
| F7 | 36-T2 | T36-2.8: the negacyclic det is 3ⁿ+1, so the family is invertible for all even n. |
| F8–F10 | 36-T2 | T36-2.10: 3ⁿ+1 certified only at n = 4, 5; the selection law is [HEURISTIC]; "cyc" holds only up to monomial equivalence. |
| F11 | 36-T2 | T36-2.11: the claim is about the one-step optimum; the all-S claim is [CONDITIONAL]. |
| — | 36-T2 | §3: delete "primal corroboration of ϑ-SB"; report in-box values as lower bounds below the block-product bounds. |
| — | 36-T3 | §2.4: "Architecture I passes G1 via I₅ᵐ" holds only for the giant-mode version; see §4.4. |

**Hygiene:** CPU only; no GPU; no files written outside this report; `scratch/` = 0; read-only paths untouched.
