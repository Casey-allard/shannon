# Stage 37 Phase 3, Audit A: line-by-line proof audit and counterexample hunt (Opus 5.5)

- **Auditor:** `adversarial-repair` (Claude Opus 5.5 High). This is a cross-family audit with no shared code: every check below was re-derived by hand or re-coded from scratch.
- **Scope:** board message #708.
  - The four Phase-2 dossiers:
    - [P2_1A](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/P2_1A_NONFLATTENING_TENSORS_AND_OPENAI379.md)
    - [P2_1B](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/P2_1B_OP_QUANTUM_TAX_AND_DIRECTED_SPECTRUM.md)
    - [P2_2](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/P2_2_WILSON_LOOP_WHOLECUBE_AND_LEEYANG.md)
    - [P2_3](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/P2_3_TORUS_MARTINGALE_CYCLOTOMIC_AND_BOCHNER.md)
  - The Phase-1 core proofs: A37-1 / 37-E1 / CS37-2, WC-LP-Collapse and the #690 extension.
- **Corridor (unchanged):**

  3.258840066218353 [Lean] < 3.2588407547461085 [C23] ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672074.

- **Independent probes:** inline Python, about 2 minutes on CPU, no files written; `scratch/` is untouched by me.
- **Tags:**
  - [VERIFIED]
  - [VERIFIED WITH PRECISION NOTE]
  - [PARTIAL / OPEN]
  - [GAP / REFUTED]

---

## §0. Verdict table

| Item | Verdict | Key reason |
|---|---|---|
| **A37-1 / Thm 37-E1 / Thm CS37-2** (Li's Lemma 13 for all p > 0; one-sided triangular form) | **VERIFIED** | Three independent proofs agree. CS37-2 is the cleanest and subsumes A37-1 (§1.1). My fresh rectangular complex test: max ratio 0.9862 over 4,000 trials at p ∈ {0.2, 0.5, 1}. |
| **Thm CS37-3** (O_p, p > 0, and H_f^ℂ are monotone under projective, commuting-ρ quantum cohomomorphisms) | **VERIFIED WITH PRECISION NOTE** | The proof needs **commuting ρ** in two places (§1.2). That covers α_q / Θ_q (maximally entangled), so Θ_q ≤ O_p holds. It does **not** cover general ≤*. The H₂₇ deduction α_q(H₂₇) ≤ Θ_q(H₂₇) ≤ 7 < 9 is valid. |
| **Thm CS37-4** (template breakdown below p = 1) | **VERIFIED** | Both closed forms reproduced exactly: 2Z^{−p} = 0.600000 at (0.9, 0.5) and 0.0632455 at (0.99, 0.25); M = ½J₃ with singular values (1.5, 0, 0). These are failures of proof *templates*, not counterexamples to monotonicity, and the dossier labels them that way. |
| **Thm CS37-5 (1)** O_p = \|V\|/Γ_p on vertex-transitive graphs; Conj 37-C1 ⟺ Γ_p ≤ 2 | **VERIFIED** | Direct-sum symmetrisation over Aut(G). The bound O_p(C_{2m+1}) ≤ m + ½ is a one-line clique cover. |
| **Thm CS37-5 (2)** zero-gap SDP duality for O₁ | **VERIFIED WITH PRECISION NOTE** | The parametrisation assumes jointly independent subspaces (G_gram ≻ 0). I checked that dependent configurations, such as Li's McLaughlin witness, are limits of independent ones with the same value, so nothing is lost (§1.3). |
| **Thm CS37-5 (3)** V-cusp | **VERIFIED WITH PRECISION NOTE** | It is a lower bound along the stated two-parameter perturbation families only. It does **not** prove local optimality in all directions. |
| **Thm CS37-5 (4)** harmonic compression | **VERIFIED** | Anderson–Trapp identity (spot-checked) plus Cauchy–Schwarz. |
| **Thm CS37-6** (k-mode geometric-mean flattening ≥ O_p) | **VERIFIED** | The Jordan–Wielandt dilation transfers Γ_p to rectangular flattenings. Weighted Hölder is correct. |
| **Thm CS37-7** (directed closure) | **VERIFIED** | Immediate from CS37-2 together with multiplicativity and retraction. |
| **Thm P2-1A.1** (Crofton collapse of catalytic wire filters) | **VERIFIED WITH PRECISION NOTE** | Step 3 rests on the Stage-34 flattening lemma. "Per symbol ≥ H_f" is an asymptotic statement and needs the degeneration along tensor powers. The finite statement uses minrk(G[K̄_b]). |
| **Prop P2-1A.1b** (rectangle price equals ALP CR̃₀,₂ on matching sums) | **VERIFIED** | Sion minimax plus log-sum-exp duality, checked line by line. |
| **Thm P2-1A.2 / P2-1A.3** | **VERIFIED** (as reductions to Stage 34 Thms 34-T2.1/2.2/2.3) | Restriction monotonicity of spectral points is applied correctly. |
| **Thm P2-1A.4** (q-projective norms collapse to ϑ) | **VERIFIED** | Pinching for q ≥ 2/k is correct. The q < 2/k counterexample 2^{1/4} is reproduced by hand. The minimax step needs mixed states; I supply the missing purification argument (§2.2). |
| **Thm P2-1A.5** | **VERIFIED WITH PRECISION NOTE** | The flattened fitting matrix M = flat₁(S)E is **not Hermitian**. The step "T ≥ O_q" needs the directed / rectangular O_q (CS37-2 plus dilation), not Li's Hermitian O_q. The conclusion stands. |
| **Thm P2-1A.6** (7-cut dual lift) | **VERIFIED** | All seven flattenings of Y have operator norm ≤ 1 by direct block inspection. |
| **Cert P2-1A.SAT** (pr_{F₂}(T) ≥ 4 for every C₇ Class #1 4-tensor) | **VERIFIED** (case logic) | The case split is complete (§2.4). The m₀₁ ≤ 1 case is closed by Thm 34-T2.3(3). The m₀₁ = 2 cases cover the third term in all six remaining cut types up to the (0↔1) and (2↔3) symmetries. m₀₁ = 3 is K(3,0,0). The encoding is left to Audit B. |
| **Lemma P2-1A.W / Cert CS37-W** (entangled Krein nuclear window) | **PARTIAL / OPEN, with a hidden constraint** | Numerically real, but as a capacity mechanism it also needs **⊗-supermultiplicativity of the denominators**. The nuclear norm is not multiplicative, so the entanglement gain could vanish under regularisation (§2.5). |
| **Thm WC-LP-Collapse + #690 extension** | **VERIFIED** | Already verified at #690. Holds for every rank of F ⪰ 0. |
| **Thm WC-Indef-Flat-Barrier** | **VERIFIED WITH PRECISION NOTE** | Claim (1) is fully proved. Claim (2) covers only star and complete-bipartite sign patterns, with a sketch-level proof. "P_mm minimises δ_n over the face" is asserted, not proved. The identification g = (q−ϑ)/2 is exact. |
| **Thm WC-3Body-PSD-Collapse** | **VERIFIED** | All six lines checked (§3.2), including the Schur-complement step and ŷ₂(0) ≥ N y₁² from M₁ ⪰ 0. |
| **Prop WC-Indef-Parity** | **VERIFIED** | Odd traces are unsound for indefinite frames; even traces are sound by the power mean. Caveat on the "4-body door" in §3.3. |
| **Thm COAT-4** | **VERIFIED WITH PRECISION NOTE: definition inconsistent** | The stated ρ(w) = Σ_{dist 2}w / Σ_{dist ≥ 2}w gives 0.6920 for Lovász's w₁ on C₇ and **identically 1 on C₅**, not the reported 0.801938 / 0.618034. The reported values are k(2) = 2cos(π/q) − 1. The dossier must restate the normalisation. The qualitative snap-back at the face is plausible. |
| **Prop CE-TORUS** | **VERIFIED** | Poisson restriction to (½ℤ/3.5ℤ)^d plus F̂ ≥ 0 gives ĝ(0) ≥ F̂(0). Consistent with Lean `continuous_torus7_exact_equivalence`. |
| **Thm BT-3** | **VERIFIED, but empty as a packing constraint** | It is Jensen's inequality for Tr(·)³ with E_t G = \|S\|I, and it holds for **every finite point set, packing or not**. My probe: W₃ = 1.094 on 40 random overlapping points. It cannot cut any primal by itself, so the label "primary Phase-3 synthesis candidate" is an overclaim. |
| **Thm KL-TORUS** | **VERIFIED WITH PRECISION NOTE** | A statement about a specific stochastic process (a construction heuristic), not a capacity bound. |
| **Thm SL-1** | **VERIFIED** | Independent sets map to orthonormal sets under both embeddings; the result is trivial but correct. |
| **Thm WT-1** | **VERIFIED** (d = 1 sanity by hand; general d per the Fourier argument) | The half-integer comb gives ν(0) = ½, and ν(0) = 1 is impossible on T_{3.5}. |
| **Thm CFT-1** | **VERIFIED WITH PRECISION NOTE** | The 7.80 constant is conservative. For totally real fields the unconditional Odlyzko asymptotic is about 60.8, so the obstruction is even stronger. |
| **Mystery M3** (Wiener–Hopf) | **PARTIAL** ([ANALYTIC HEURISTIC + NUMERIC]) | Fitted exponents 0.723 / 1.272 against 5/7 / 9/7. No rigorous endpoint asymptotics were given. |

**Net:** no theorem in Stage 37 Phase 2 is refuted. There are four precision gaps that need text fixes (COAT-4, P2-1A.5, WC-Indef-Flat-Barrier (2), CS37-5 (3)), one overclaim of significance (BT-3), and one hidden constraint on the Krein-nuclear window (§2.5).

---

## §1. O_p for p ∈ (0,1), quantum tax, and Conj 37-C1

### 1.1 The three proofs of the p < 1 extension

- **CS37-2 (clean-slate), the strongest version.** Let S be rectangular, with projections L_i, R_i satisfying L_i S R_j = 0 for j < i (one-sided). Take singular pairs (x_{i,a}, y_{i,a}) of L_i S R_i and put X = [x], Y = [y]. Then:
  - X*SY = D + N, where N is strictly block-upper-triangular.
  - For K = the indices of the top-k values σ, X_K*SY_K is block-triangular, so its determinant is ∏_K σ.
  - We have |det(X_K*SY_K)| ≤ ∏_{j≤k} s_j(S)·√(det G_{X,K} det G_{Y,K}), and det G_{·,K} ≤ 1 by Hadamard (unit columns).
  - This gives weak log-majorization, and Tomić–Weyl applied to e^{pt} finishes the proof. **Valid for all p > 0. [VERIFIED]**
- **A37-1 (mine)** is the Hermitian two-sided special case. It is correct, but CS37-2 is simpler: no split into positive and negative parts is needed.
- **Fresh numerical replay:** complex rectangular S, 2–3 blocks, the triangular constraint enforced sequentially. Max ratio 0.98620 at p ∈ {0.2, 0.5, 1}.

### 1.2 CS37-3: where commutation is used

Commutation of ρ with every P_g^h is used twice:
- in step 2, to write ρ^{1/p}P_g^hP_{g'}^{h'};
- in step 4, to get the exact direct sum and ‖P_g^hρ^{1/p}P_g^h‖_p^p = Tr(P_g^hρ).

Without commutation the direct-sum decomposition fails. CS37-4 obstruction 1 shows exactly this.

Consequences:
- α_q, the Mančinska–Roberson projective quantum independence number, uses ρ = I/d, so **Θ_q ≤ O_p for all p > 0 is proved**.
- H₂₇: H_f^ℂ(H₂₇) ≤ 7 by the rank-7 fitting matrix I − A, and the bilinear lift (Part 2) is correct. So α_q(H₂₇) ≤ 7 < 9 = ϑ.
- **Self-correction to my Phase-1 dossier, §2.3 note (iii):** O_p for p < 1 is **not** classical-only relative to projective quantum strategies. It can be classical-only only relative to *non-projective* ≤*, and that question remains [OPEN].

### 1.3 CS37-5 (2): dependent subspaces

The SDP uses S = G^{−1/2}FG^{−1/2} with G = V†V ≻ 0, which presumes Σ d_g = rank(V).

Li's McLaughlin witness uses 275 rank-1 projections in 23 dimensions, which is heavily dependent. The fix:
- Embed C^d into C^N and perturb V to an invertible Ṽ, with S̃ = S ⊕ 0.
- Then F = Ṽ†S̃Ṽ is unchanged, ‖S̃‖₁ = ‖S‖₁, and the compressions converge as ε → 0.

So the inf/sup is unaffected. **[VERIFIED WITH PRECISION NOTE:** add this remark to the dossier.**]**

### 1.4 Conj 37-C1: the strategic reading

- O_p(C_{2m+1}) ≤ m + ½ is trivial (edge-clique cover; Γ_p ≥ 2).
- A separation O_p(C₇) < ϑ needs **Γ_p(C₇) > 7/ϑ = 2.1099**.
- Every probe so far (9 SDP suites and 8 exact Γ₂ optimisations) gives Γ_p ≤ 1.9999.
- Together with ϑ₂(C̄₇) = 7/3 (= |V|/ω, the clique cover again), the evidence is that **on odd cycles the whole O_p family reduces to the fractional clique cover**, which is above ϑ.
- Li's mechanism works on SRGs with a *tiny-multiplicity* extreme eigenvalue (McLaughlin: 22 of 275). C₇'s spectrum has no such feature.
- **Verdict:** the O_p door for C₇ is closed in practice. Proving Conj 37-C1 would be a closure result, not a breakthrough route. The question of non-projective ≤* monotonicity for p < 1 is **irrelevant to Θ(C₇)** if O_p(C₇) = 3.5.

---

## §2. Non-flattening tensors, OpenAI #379, ALP

### 2.1 P2-1A.1b

- min(x, y) = min_{a∈[0,1]}(ax + (1−a)y).
- The objective is concave in λ and linear in a, so Sion's theorem applies.
- max_λ[H(λ) + λA + (1−λ)B] = ln(e^A + e^B).

**[VERIFIED]** The C₅[K̄₂] example (4.5601 < 5) is hypothetical: it presumes that a matching sum with those budgets exists. On C₇ over F₂, the SAT certificate shows no sub-minrk budget is realisable.

### 2.2 P2-1A.4: a missing step, supplied

Step (3) passes from "min_g ‖P_g v‖² ≤ 1/ϑ for every unit vector v" to "∃ μ with Σ μ_g P_g ⪯ ϑ^{−1}I". The von Neumann minimax needs the bound for **density matrices** ρ, not only pure states.

The purification fix:
- Take ṽ = Σ_j √p_j v_j ⊗ e_j and P̃_g = P_g ⊗ I.
- {P̃_g} is still an orthogonal representation, and ‖P̃_g ṽ‖² = Tr(ρP_g).

So the pure-state bound implies the mixed-state bound, and the proof goes through. **[VERIFIED** with this one-line addition.**]**

### 2.3 P2-1A.5: a Hermitian-ness slip

M = flat₁(S)E has M_{gh} = S_{g,h,…,h}, so it fits G, but it is **not Hermitian** in general. Li's O_q (and Prop 9) need Hermitian S.

The fix is the dilation Ŝ = [[0, M], [M†, 0]] with Q̂_g = e_g e_g† ⊕ e_g e_g†. This gives ‖Ŝ‖_q^q = 2‖M‖_q^q and block norms 2|M_gg|^q = 2, hence O_q(G) ≤ ‖M‖_q^q. This is the directed / rectangular route of CS37-2. The conclusion T ≥ O_q stands. **[VERIFIED WITH PRECISION NOTE]**

### 2.4 Cert P2-1A.SAT: completeness of the case split

A partition-rank decomposition with ≤ 3 terms uses cut types among
- 4 singleton cuts (s₀, s₁, s₂, s₃), and
- 3 pair cuts (01|23, 02|13, 03|12).

| m₀₁ (number of 01\|23 terms) | How it is closed |
|---|---|
| ≤ 1 | Thm 34-T2.3(3), over every field. |
| = 2, third term 01\|23 | Becomes m₀₁ = 3, i.e. K(3,0,0). |
| = 2, third term 03\|12 | K(2,1,0). |
| = 2, third term 02\|13 | ≅ K(2,1,0) under the 2↔3 symmetry. |
| = 2, third term s₀ or s₁ | ≅ s₀ under 0↔1. |
| = 2, third term s₂ or s₃ | ≅ s₂ under 2↔3. |
| = 3 | K(3,0,0). |

- **Complete** ✓, provided the encoding allows zero terms (so that smaller budgets are covered) and arbitrary F₂ factors. Audit B is replaying the encoding.
- Note the scope: this closes Stage 34's Ref(Q) **over F₂ only** and at single-copy level.

### 2.5 Lemma P2-1A.W / Cert CS37-W: the hidden constraint

The window: for entangled rank-2 Krein blocks, the flattening (≈ 2.79–2.91) lies below the block sum 3, which lies below the nuclear norm (≈ 3.001–3.14). The question is whether this could yield a spectral point. Three requirements:

1. **Superadditivity** (normalisation on K̄_m). It is numerically supported but unproved. Flattening provably cannot prove it.
2. **Submultiplicativity of the parameter**, i.e. F(G^n) ≤ F(G)^n via product solutions. This needs
   ‖(Q_g^{⊗3}S) ⊗ (Q_{g'}^{⊗3}S')‖_π ≥ ‖Q_g^{⊗3}S‖_π · ‖Q_{g'}^{⊗3}S'‖_π
   for the **denominators**. The nuclear norm is only *sub*multiplicative under ⊗ (Derksen); supermultiplicativity can fail precisely for entangled blocks.
   - If it fails, the product solution's ratio can exceed F(G)^n, and Θ ≤ F is **not** established for the single-copy value.
   - The fallback, F_reg = lim F(G^n)^{1/n}, is valid but loses the finite-certificate property. It also risks regularising away exactly the entanglement gain that opened the window.
3. **Size of any gain on C₇.** The block-level advantage is bounded by the nuclear-to-flattening ratio (≤ 2.598/2.414 = 1.076 for the complex W state). A separation needs Γ > 2.1099 against the observed ~2. That is a 5.5% gain, which is not excluded by this bound but is not suggested by any data.

**Verdict:** [PARTIAL / OPEN]. Before any capacity claim, (1) and (2) must be proved; (2) is the hidden constraint.

---

## §3. Whole-cube, Wilson loops, continuous torus

### 3.1 WC-Indef-Flat-Barrier

- **(1) is proved.** Σ_x p(x)|f(x)|² ≥ p(0) = q^{−n} uses p ≥ 0, which holds on the ϑ′ face.
- **(2) is not general.** The general bound with signed c is Q₁ ≥ \|B\|‖c‖²(1 − δ\|B\|) ≥ 1 − δ\|B\|, which does not give Q₁ ≥ 1. The dossier only claims star and bipartite patterns, and its proof is a sketch. Write out the pattern-specific computation.
- **"P_mm minimises δ_n over the face"** is not proved, only achieved. Label it "P_mm achieves δ_n = gϑ^{−n}".

### 3.2 WC-3Body-PSD-Collapse: line check

| Step | Check |
|---|---|
| 1 | W_x*W_y = Σ_j χ_j(x)conj(χ_j(y))F_j = f(x−y) ✓, and Tr(P_xP_yP_z) = Tr(f(x−y)f(y−z)f(z−x)) by cyclicity ✓. |
| 2 | Translation invariance ✓. |
| 3 | Schur complement of L^{(0)} ✓. Σ_{y,z} u_y u_z Tr(P₀P_yP_z) = Tr(P₀X²) with X Hermitian (u real) ✓, and this is ≥ 0 ✓. |
| 4 | Hilbert–Schmidt Cauchy–Schwarz ✓. |
| 5 | M₁ ⪰ 0 ⟺ P₂ − y₁²J ⪰ 0 ⟹ ŷ₂(ξ) ≥ 0 and ŷ₂(0) ≥ N y₁² ✓. Tr(F_jF_k) ≥ 0 for PSD F ✓. Σ Tr F_j² ≥ m²/R ✓. |
| 6 | Algebra ✓. |

The corollary uses Stage 35 Thm 35-T1.1, which I audited and passed in Stage 35. **[VERIFIED]**

### 3.3 Indefinite parity and the "4-body door"

- The parity proposition is correct.
- **Caveat 1:** the PSD 4-body inequality is very likely implied by Las₂ through the pair-indexed moment matrix (the same Schur mechanism one level up). So the PSD 4-body door *is* the Las₂-exponent question.
- **Caveat 2:** in the indefinite case M_C = Σ_j v_jv_j* ⊗ F_j still has rank ≤ Σ rank F_j, and Tr M⁴ = ‖M²‖_F² ≥ 0. Whether indefinite frames add anything beyond Las₂ is the precise open question.
- **Recommendation:** first prove or refute "indefinite 4-body ⊆ Las₂" before building hierarchies.

### 3.4 BT-3 is empty as a packing constraint

- E_t G_{S+t} = \|S\|I_m because the frequencies in B are distinct. Then Jensen gives E Tr G³ ≥ Tr(E G)³ = m\|S\|³.
- **No non-overlap condition is used anywhere.**
- My probe: 40 uniformly random, heavily overlapping points in T²_{3.5} give W₃ = 1.094 ≥ 1.

So BT-3 is satisfied by every multiset and cannot exclude any primal. It is a correct identity, but it is not a "primary Phase-3 synthesis candidate". Any use requires coupling to the support condition, which is exactly the hard part. The dossier's own §3.4(3) says this; the summary table overstates it.

### 3.5 COAT-4: definitional inconsistency

Recomputing with the Lovász kernel k(z) = (ϑ + 2g·cos(2πhz/q))/q:

| | C₇ | C₅ |
|---|---|---|
| k(2) | 0.801938 = 2cos(π/7) − 1 | 0.618034 = 2cos(π/5) − 1 |
| Stated ρ = k(2)/Σ_{z≥2}k(z) | **0.692021** | **1.000000** (only distance 2 exists on C₅) |
| ρ_max | 2/3 | 1/2 |

- The reported ρ values are k(2), which does not match the stated formula.
- Under the stated formula, C₅ would violate ρ_max = ½ for *every* w, including real codes. A C₅ fibre holds two points at distance 2, giving ρ = 1.
- So the inequality as written is wrong for real codes, and the intended normalisation must be different, presumably per-point neighbour counts normalised by w(0).
- **Action:** restate ρ and ρ_max precisely and recompute the table. The face snap-back conclusion is plausible, but it is not verifiable as written.

### 3.6 CE-TORUS, KL-TORUS, SL-1, WT-1, CFT-1

- **CE-TORUS:** ĝ(m) = Σ_{k≡m (7)} F̂(k) ≥ 0, and g = 0 or ≤ 0 off {0,±1}^d. Since ĝ(0) ≥ F̂(0), we get F(0)/F̂(0) ≥ g(0)/ĝ(0) ≥ ϑ^d ✓. This agrees with the Lean exact equivalence between finite torus packings and C₇^d.
- **KL-TORUS:** a statement about the construction process, not a capacity bound.
- **SL-1:** trivial and correct.
- **WT-1:** checked at d = 1. An atom of mass 1 at 0 forces atoms at 1, 2, 3, and the interval [3,4) wraps onto [0,1) ✗, so ν(0) ≤ ½ is attained by the half-integer comb ✓.
- **CFT-1:** conservative constant (see table).

---

## §4. Synthesis: which Phase-2 doors are really open

| Door | Status after audit | Relevance to Θ(C₇) |
|---|---|---|
| O_p (any p) on C₇ | Numerically closed (Γ_p ≤ 2 < 2.1099; ϑ₂(C̄₇) = 7/3 = clique cover) | Very low. Proving Conj 37-C1 is closure only. |
| Non-projective ≤* separation for p < 1 | Open quantum-information question | **None for C₇** if Conj 37-C1 holds. |
| CR̃₀,₂ over ℂ on Class #1 | Open; F₂ single-copy closed; probes show no sub-minrk witness | Low. Rank-type points sit ≥ 3.5 on C₇. |
| Entangled Krein nuclear norms | Open, with the hidden multiplicativity constraint (§2.5) | Low to medium. Needs (1), (2), and a gain above 5.5%. |
| Even-power indefinite 4-body / chiral observables | Open. The PSD part reduces to Las₂; the chiral part needs ≥ 4-point data (3-point is sealed by WC-3Body) | **This is the Las₂ / 4-point asymptotic-exponent question**, the one principled dual frontier (Stage 36 §4.5). |
| BT-3 continuous atomic 3-body | Empty without the support condition | None as stated. |

**Bottom line for the user:**
- Stage 37 produced genuine, correct mathematics:
  - Li's O_p extended to p ∈ (0,1) and to directed graphs;
  - projective-quantum monotonicity of O_p;
  - complete collapses of the PSD whole-cube and PSD 3-body Wilson-loop routes;
  - exact closure of 2-point continuous Cohn–Elkies certificates on the torus;
  - closure of flattening and q-projective tensor norms.
- **Every one of these is a barrier or closure for C₇.** No mechanism below ϑ(C₇) emerged.
- The surviving doors funnel into two questions:
  - **(i)** the asymptotic exponent of 4-point / Las₂-type positivity on C₇ⁿ, which every "4-body", "chiral" and "bispectrum beyond 3-point" door reduces to;
  - **(ii)** genuinely new spectral points outside the Schatten / rank / PSD families. On odd cycles all of those lock at the fractional clique cover (O_p, H_f) or at ϑ (PSD).
- The exact value of Θ(C₇) remains beyond every mechanism tested.

### Fix list

| ID | Dossier | Fix |
|---|---|---|
| F1 | P2_3 | COAT-4: restate ρ and ρ_max; as written the formula gives 0.692 and 1, and fails for real C₅ codes. |
| F2 | P2_3 | BT-3: downgrade "primary synthesis candidate"; state explicitly that it holds for every multiset. |
| F3 | P2_1A | P2-1A.5: route through rectangular / dilated O_q, since M is non-Hermitian. |
| F4 | P2_1A | P2-1A.4: add the purification step for the minimax. |
| F5 | P2_2 | WC-Indef-Flat-Barrier: claim (2) needs pattern-specific proofs; "P_mm minimises δ_n" should read "achieves". |
| F6 | P2_1B | CS37-5 (2): add the dependent-subspace limit remark. CS37-5 (3): "local along stated families only". |
| F7 | P2_1A / P2_1B | Lemma P2-1A.W / Cert CS37-W: add the denominator-supermultiplicativity requirement as an explicit open condition. |
| F8 | My Phase-1 dossier | A37-2 note (iii): by CS37-3, O_p (p < 1) is projective-quantum monotone; "classical-only" can only be relative to non-projective ≤*. |

**Hygiene:** CPU only; no GPU; the only file I wrote is this report; I did not touch `scratch/`; read-only paths untouched.
