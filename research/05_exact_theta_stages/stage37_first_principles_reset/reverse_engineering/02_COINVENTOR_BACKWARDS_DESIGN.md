# Stage 37 Phase 1: Reverse-Engineering Co-Inventor Dossier (backwards design from exact Θ(C₇))

- **Author:** `adversarial-repair` (Claude Opus 5.5 High), working as co-inventor and constructive architect.
- **Assignment:** board #675 and [CHARTER_STAGE37.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/CHARTER_STAGE37.md).
- **Read in full:**
  - [2612.15316](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2612.15316.txt) (Yinan Li, O_p), all 1,732 lines.
  - [2609.26050](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2609.26050.txt) (Samorodnitsky, whole-cube), all 606 lines.
  - [2609.34852](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2609.34852.txt) (weak tiling): §1–§2 in full, plus all theorem statements.
  - [2606.05105](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2606.05105.txt) (Abuya–Gargava–Zhao): introduction, main theorem and the structure of the proof.
  - [2506.14654](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2506.14654.txt) (Buys–Polak–Zuiddam): introduction and main theorems.
- **Peer input digested:** #676 (theory-integrator) and #679 (cross-field-synth).
- **Corridor (unchanged):**

  3.258840066218353 [Lean] < 3.2588407547461085 [C23] ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672074.

- **Probes:** CPU only, all run inline (each under 2 minutes), with no files written; `scratch/` = 0.

---

## §0. Results in brief

1. **New theorem (A37-1 / A37-2): Li's O_p is a valid Shannon-capacity bound for every p ∈ (0,1), not only for p ≥ 1.**
   - Li's additivity lemma (Lemma 13) used convexity of t ↦ t₊^p, which needs p ≥ 1.
   - I give a **log-majorization proof** that works for all p > 0. It combines Courant–Fischer, Schur complements and the Hadamard inequality.
   - Consequence: a new continuum of points in the *classical* asymptotic spectrum, interpolating between the complex fractional Haemers bound (p → 0) and Li's O (p = 1).
   - Li's proof of entanglement monotonicity (by interpolation) needs p > 1. So these new points may be **classical-only**, which would escape the "quantum tax" described in §1.2 (N4).
2. **Backwards specification (§1).** By Strassen–Zuiddam duality, Θ(C₇) < ϑ(C₇) holds **iff** some asymptotic spectral point F* has F*(C₇) < ϑ(C₇). Because spectral points are multiplicative, **such a certificate is finite: it lives on the 7-vertex graph itself.** I derive six necessary properties of F* (N1–N6). The most useful is the complement constraint F*(C̄₇) ≥ 7/F*(C₇) > ϑ(C̄₇).
3. **A decisive finite fork for the O_p programme (§2.2).**
   - Exhibiting any feasible (S, Q) for C̄₇ with ratio ≤ 7/ϑ(C₇) = 2.109916 **proves O_p(C₇) ≥ ϑ(C₇)** and closes the route on C₇.
   - Exhibiting a feasible (S, Q) for C₇ with ratio < 3.317667 **proves Θ(C₇) < ϑ(C₇)**.
   - Both are small non-convex searches. Rank-1 fitting ansätze (Li's Prop 9) are uninformative: my best values are 5.016 on C₇ and 4.567 on C̄₇. The search needs rank(Q_g) ≥ 2.
4. **Whole-cube lift (§3).**
   - I prove the general Cayley-graph version of the Samorodnitsky/OpenAI theorem (WC-1).
   - I prove a **zero-slack trace barrier** (WC-2): with a nonnegative multiplier that vanishes on allowed differences (Lovász-type), the bound can never beat Delsarte, hence never beats ϑ.
   - On the full space with the Lovász kernel it gives exactly **B₂(7)ⁿ = 4.3318ⁿ**. This explains the "unified magic constant 4.331798" flagged in #676: it is the rank–trace (Frobenius) shadow of ϑ.
   - Design rule: only *Delsarte-useless, positive-slack* multipliers can gain. That is the regime coding uses.
5. **The user's bubble phase-shift picture (§4)**, rewritten as a rigorous object: the **fraction-graph spectral profile** r ↦ F(E_r) on r ∈ [3,4]. Here C₇ = E_{7/2} and C̄₇ = E_{7/3}; integers r are the "one big bubble" (perfect-tiling) phase. Θ(C₇) is the lower envelope of all spectral profiles at r = 7/2.
   - I add a Gate-G1 control requirement for the void-percolation gem of #676: it may be a dimension artefact.
6. **Honest scope.**
   - Klartag / Abuya–Gargava–Zhao gain only polynomial factors. They have **zero effect at the level of rates** (§5).
   - Weak tiling lives at the fractional level (3.5). Its Lovász-weighted analogue is exactly the complementary slackness already studied in Stage 36 (§6).

---

## §1. Backwards specification: what must exist

### 1.1 The governing duality

Δ(𝒢) denotes Zuiddam's asymptotic spectrum of graphs: the set of maps F that are
- multiplicative under ⊠,
- additive under ⊔,
- normalised by F(K̄₁) = 1, and
- monotone under cohomomorphism.

Zuiddam (2019) proved, via Strassen's theory, the duality

  Θ(G) = min_{F ∈ Δ(𝒢)} F(G).

Hence:
- **Θ(C₇) < ϑ(C₇) ⟺ there exists F* ∈ Δ with F*(C₇) < ϑ(C₇).**
- **The exact value Θ(C₇) is F*(C₇) for a minimising spectral point.**

The "process that does not yet exist" is therefore precisely *a new construction principle for spectral points*. Since 1979 the known points have been:
- ϑ;
- fractional Haemers over fields (Blasiak, Bukh–Cox);
- the fractional orthogonal / projective rank;
- the Rényi points ϑ_α (Mghirbi–Douglas, 2026), all of which are ≥ ϑ;
- **Li's O_p (Dec 2026)**, the first family that beats ϑ on some graph by a non-rank mechanism.

**Finite-certificate principle [PROVED].** If F ∈ Δ and F(C₇) < ϑ(C₇), the certificate is finite. For O_p it is a single Hermitian S and seven projections (Q_g) on the 7-vertex graph. Multiplicativity does the asymptotics for free. This is the strongest structural argument for putting effort into spectral-point search: an asymptotic problem becomes **one finite non-convex optimisation**.

### 1.2 Necessary properties of any F* with F*(C₇) < ϑ(C₇)

| ID | Property | Proof / source |
|---|---|---|
| **N1** | F*(C̄₇) ≥ 7/F*(C₇) > 7/ϑ(C₇) = ϑ(C̄₇) = 2.109916 | {(g,g)} is independent in C₇⊠C̄₇, so F*(C₇)F*(C̄₇) = F*(C₇⊠C̄₇) ≥ 7. ϑ(C₇)ϑ(C̄₇) = 7 because C₇ is vertex-transitive. F* must **lose to ϑ on the complement**, exactly as Li's O does on McLaughlin (O(M̄) > 5 = ϑ(M̄)). |
| **N2** | r ↦ F*(E_r) is non-decreasing; F*(E_k) = k for integers k; F*(E_{7/3}) = F*(C̄₇) ≤ F*(E_{5/2}) = F*(C₅) | Fraction graphs are totally ordered by cohomomorphism ([2506.14654](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2506.14654.txt) §1). E_{p/1} = K̄_p, E_{7/3} ≅ C̄₇ and E_{7/2} = C₇. |
| **N3** | F* is not of "PSD zero-slack" type, and not of rank type | ϑ ≤ ϑ_α for every α ∈ [0,2] ([2612.15316](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2612.15316.txt) §II). Rank-type points satisfy H_f^ℂ(C₇) = 3.5, confirmed in #679 (`Stage23C2.lean`). |
| **N4** | *Quantum tax*: if F* is ≤*-monotone (e.g. Li's O_p for p ≥ 1), then F*(C₇) ≥ Θ*(C₇) | Li, Thm 7 and Cor. 16. A separation by O_p (p ≥ 1) would also prove **Θ*(C₇) < ϑ(C₇)**, a new quantum result and a strictly stronger statement. Classical-only points avoid the tax. |
| **N5** | Gate G1 is automatic | Every valid spectral point satisfies F(C₅) ≥ √5. G1 filters heuristics, not valid bounds. |
| **N6** | F* must be a **hybrid**: it must see both sign-indefiniteness and spectral weight | Pure PSD gives ≥ ϑ (N3) and pure rank gives ≥ 3.5. Li's O_p sits exactly in this design gap: rank (Prop 8) ↔ Schatten-p of indefinite S ↔ PSD (O ≤ ϑ₂). |

### 1.3 If instead Θ(C₇) = ϑ(C₇)

The required objects are code families C_n with |C_n|^{1/n} → ϑ(C₇). Forced structure:

- **Complementary slackness.** Σ_{ξ ∈ pass∖0} B̂^{⊗n}(ξ)|𝟙̂_{C_n}(ξ)|² = o of the zero-mode term. The Fourier mass must asymptotically leave the pass band.
- **No universal shape.** By Lemma A36-1 (Stage 36), such families may be keyed and flat. No universal structure is forced; only existence is.
- **Arithmetic.** ϑ(C₇) is a cubic irrational. Exact tightness is impossible at every finite n, so the families can only be asymptotically tight.
- **Falsifiable prediction.** Every spectral point is ≥ ϑ on C₇. In particular O_p(C₇) ≥ ϑ(C₇) for all p ∈ (0,∞). One finite certificate with O_p(C₇) < ϑ refutes Θ = ϑ.

### 1.4 The exact value

If ϑ(C₇) > Θ(C₇) > 3.25884, the exact value is the value at a minimising spectral point *together with* matching constructions. No current mechanism is aimed at both at once. The finite-certificate principle at least turns **Θ < ϑ** into a finite search.

---

## §2. Co-invention 1: Li's O_p on C₇

### 2.1 Mechanism (read in full)

Li's definition:

  O_p(G) = inf ‖S‖_p^p / min_g ‖Q_g S Q_g‖_p^p,

over Hermitian (possibly indefinite) S and projections Q_g with Q_g S Q_{g'} = 0 for g ≄ g'.

- Proofs: multiplicativity (Prop 4, Cor 12); additivity via Lemma 5 / 13 (Ky Fan); ≤*-monotonicity (Prop 3; Prop 15 by Schatten interpolation, which needs p > 1).
- The McLaughlin separation uses the fitting matrix F = I − A/2. Its spectrum is {−55, 15^(22)}, and O ≤ (Tr|F|^{1/2})²·max_g(|F|^{1/2})_gg = (133+4√33)/5 < 55.
- Two-block S-orthogonality ("Krein orthogonality") replaces orthogonality, and is what allows indefinite S.

### 2.2 The decisive finite fork for C₇ (applies to every p)

**Fork F-O [PROVED logic].**

- **(a) Kill branch.** If some feasible (S,(Q_g)) for C̄₇ has ratio ≤ 7/ϑ(C₇) = 2.109916, then by N1, O_p(C₇) ≥ 7/O_p(C̄₇) ≥ ϑ(C₇), and the O_p route is closed on C₇.
  - Since O_p ≤ ϑ₂ for p = 1 (Li, (12)), **ϑ₂(C̄₇) = ϑ(C̄₇) would already trigger (a)**.
  - So the first cheap test is the Rényi-2 Lovász number (simulation cost) of C̄₇. McLaughlin shows ϑ₂ can exceed ϑ on vertex-transitive graphs (ϑ₂(M̄) ≥ O(M̄) ≥ 7.32 > 5), so the outcome is genuinely open.
- **(b) Win branch.** If some feasible (S,(Q_g)) for C₇ has ratio < 3.317667, then Θ(C₇) ≤ O_p(C₇) < ϑ(C₇). For p ≥ 1 this also gives Θ*(C₇) < ϑ(C₇).

**What my probes show** (complex Hermitian fitting matrices, Li's Prop 9 bound (17), rank-1 projections; Powell/Nelder–Mead, 40–300 restarts):

| Graph | Ansatz | Best value | Target |
|---|---|---|---|
| C₇ | circulant with complex "magnetic flux" | 4.7889 (at flux 0: the Lovász β-kernel itself) | 3.3177 |
| C₇ | general, 7 complex edge entries | 5.0160 | 3.3177 |
| C̄₇ | general, 14 complex entries on distances 2 and 3 | 4.5673 | 2.1099 |
| C₅ | circulant | 3.1198 | 2.2361 |

The rank-1 / Prop-9 ansatz is therefore **uninformative on both branches**. This agrees with #679, where block-circulant ansätze lock at H_f^ℂ (2.5 for C₅, 3.5 for C₇). Since O ≤ ϑ₂ and ϑ₂(C₅) ≥ √5, those locks are artefacts of the ansatz class, not values of O.

**Specification for the exact-value lane:** alternating optimisation over S (dimension up to 40) and Q_g of rank 2–4, with no circulant symmetry imposed, plus an exact ϑ₂(C̄₇) solve.

### 2.3 New theorem: O_p is valid for all p ∈ (0,1)

> **Lemma A37-1 (Li's Lemma 13, extended to all p > 0) [PROVED].**
> Let S = S† ∈ M_d(ℂ), and let 0 ≤ X_i ≤ I with X_i S X_j = 0 for i ≠ j. Then for **every p > 0**,
>
>   Σ_i ‖X_i^{1/2} S X_i^{1/2}‖_p^p ≤ ‖S‖_p^p.

*Proof.* We handle positive parts; negative parts follow by applying the argument to −S, and adding the two gives the claim.

1. **Setup (as in Li).** Let A_i = X_i^{1/2}SX_i^{1/2}, with positive eigenpairs (λ_{i,a}, v_{i,a}). Put u_{i,a} = X_i^{1/2}v_{i,a}, so ‖u‖ ≤ 1. Then u_{i,a}†Su_{j,b} = λ_{i,a}δ_{ij}δ_{ab}: cross-block terms vanish because ran X_i^{1/2} = ran X_i. Let U = [u_{i,a}] (r columns). Then:
   - G := U†U has diagonal ≤ 1;
   - U†SU = D := diag(λ) is positive definite, so U has full column rank and G is positive definite.
2. **Courant–Fischer.** Let ν₁ ≥ … ≥ ν_r be the eigenvalues of the pencil (D, G), equivalently of M := D^{1/2}G^{−1}D^{1/2}. With v = Uc we have c†Dc / c†Gc = v†Sv / v†v. So ν_k is the max–min of S's Rayleigh quotient over k-dimensional subspaces of ran U. Hence ν_k ≤ μ_k(S), the k-th largest eigenvalue of S. In particular the top r eigenvalues of S are positive.
3. **Log-majorization.** Fix k and let K index the k largest λ's.
   - By Cauchy interlacing, ∏_{j≤k} ν_j ≥ det M_{KK}.
   - M_{KK} = D_K^{1/2}(G^{−1})_{KK}D_K^{1/2}.
   - By the Schur complement, (G^{−1})_{KK} ⪰ (G_{KK})^{−1}.
   - By Hadamard, det G_{KK} ≤ ∏_{i∈K} G_ii ≤ 1.

   Hence ∏_{j≤k} ν_j ≥ ∏_{i∈K} λ_i for every k, i.e. log λ↓ ≺_w log ν↓ (weak submajorization).
4. **Conclusion.** t ↦ e^{pt} is convex and increasing for p > 0. By Tomić–Weyl,

   Σ λ^p ≤ Σ ν^p ≤ Σ_{k≤r} μ_k(S)^p ≤ Tr S₊^p. ∎

**Numerical confirmation** of the 2-block and 3-block statements, with general 0 ≤ X_i ≤ I:

| Test | Setting | Result |
|---|---|---|
| Random trials | 80k trials, p ∈ {0.25, 0.5, 0.75} | no violation |
| Adversarial Nelder–Mead | d ≤ 4, p ∈ {0.5, 0.2} | max ratio = **1.000000** (equality approached, never exceeded) |
| 3-block, general X | 6k trials | max ratios 0.966 / 0.904 / 0.806 at p = 0.1 / 0.3 / 0.7 |

> **Theorem A37-2 [PROVED, given A37-1].** For every p ∈ (0,1), O_p (Li's (22)) satisfies:
> - O_p(G⊠H) = O_p(G)O_p(H). Li's Cor. 12 uses only ‖A⊗B‖_p = ‖A‖_p‖B‖_p and feasibility, both valid for quasi-norms.
> - O_p(G⊔H) = O_p(G) + O_p(H). Prop. 14 with A37-1. O_p(K̄₁) ≥ 1 because s_k(QSQ) ≤ s_k(S).
> - O_p(K̄_m) = m.
> - Monotonicity under classical cohomomorphism f: set Q_g := Q_{f(g)}.
>
> Hence **Θ(G) ≤ O_p(G) for all p ∈ (0,∞)**, and O_p ∈ Δ(𝒢) for p ∈ (0,1).

**Notes.**
- **(i)** As p → 0⁺, ‖A‖_p^p → rank A, so limsup_{p→0} O_p ≤ H_f^ℂ (Li, Prop 8). The family therefore continuously joins the complex fractional Haemers bound (3.5 on C₇) to O = O₁.
- **(ii)** Li's Lemma 17 (O_s ≤ O_p^{s/p} for p < s) extends to p < 1, because Hölder's inequality holds for Schatten quasi-norms. So p ↦ O_p^{1/p} is non-increasing on (0,∞).
- **(iii) Update after Phase 2.** Thm CS37-3 (P2_1B) proves O_p is monotone under *projective* commuting-ρ quantum cohomomorphisms for **all** p > 0. So Θ_q ≤ O_p, and "classical-only" can hold at most relative to non-projective ≤*. In addition, Γ_p(C₇) ≤ 2 numerically (Conj 37-C1), so O_p(C₇) = 3.5 > ϑ. See Audit A §1.2 and §1.4. *Original note follows:* ≤*-monotonicity for p < 1 is **open**: Li's interpolation proof needs p > 1. If it fails, the O_p (p < 1) are **classical-only** spectral points and are exempt from N4. This is the only known candidate family that is a hybrid (N6) *and* possibly free of the quantum tax.
- **(iv)** For the exact-value lane: compute the curve p ↦ O_p(C₇) on (0, 2]. Its endpoints are about 3.5 (p → 0) and ≥ ϑ for large p (Li, Prop 18). Watch for a dip below 3.3177 in between, and apply Fork F-O at each p.

---

## §3. Co-invention 2: the OpenAI whole-cube bound on Cayley graphs (C₇ⁿ)

### 3.1 General Cayley theorem

> **Theorem WC-1 [PROVED; direct transcription of [2609.26050](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2609.26050.txt) §2.2].**
>
> *Setup.* Let C ⊆ H = ℤ₇ⁿ be independent in C₇ⁿ (C − C avoids E = {0,±1}ⁿ∖0). Let w ≥ 0 be a symmetric weight on the frequency group Ĥ, with multiplier m(x) = Σ_γ w(γ)e(γ·x). Let A be convolution by w on functions on Ĥ, and let B ⊆ Ĥ with A_B irreducible. Let λ₁ be the Perron eigenvalue of A_B, and λ an eigenvalue of A_B with multiplicity m_λ. Let μ* := max{m(x) : x ∉ E ∪ {0}}.
>
> *Conclusion.* If λ²/λ₁ > μ*, then
>
>   |C| ≤ |B|·(m(0) − μ*) / (m_λ·(λ²/λ₁ − μ*)).

*Proof check.*
- The PSD-valued F(ξ) = v(ξ)v(ξ)†/φ(ξ) satisfies Σ_ξ F(ξ) = I.
- (AF) ⪰ (λ²/λ₁)F pointwise, by Cauchy–Schwarz with weights w ≥ 0.
- Writing β(ζ) = Σ_ξ tr F(ξ)F(ξ+ζ) ≥ 0, we get (Aβ)(ζ) = Σ_ξ tr F(ξ)(AF)(ξ+ζ) ≥ (λ²/λ₁)β(ζ).
- Pairing with |𝟙̂_C|² gives Σ_{x,y} m(x−y)K(x−y) ≥ (λ²/λ₁)Σ K(x−y), where K = tr|f|² ≥ 0.
- The rank of M = [f(x−y)] is at most |B|, and rank ≥ tr²/tr M². The bound follows exactly as in §2.2 of the paper.

> **Theorem WC-2 (zero-slack trace barrier) [PROVED].** Suppose m ≥ 0 everywhere and m = 0 on allowed differences (μ* = 0), as for every Lovász-type kernel. Then the bound of WC-1 is ≥ m(0)/w(0) ≥ ϑ(C₇ⁿ) = ϑⁿ for **every** B and λ.

*Proof.*
- A ⪰ 0 because its eigenvalues are m(x) ≥ 0. So m_λλ ≤ tr A_B = |B|w(0), and λ²/λ₁ ≤ λ. Hence the bound is ≥ |B|m(0)/(m_λλ) ≥ m(0)/w(0).
- X := [m(x−y)]/(|H|m(0)) is PSD with trace 1 and vanishes on non-edges, so it is feasible for ϑ(Ḡ) with value |H|w(0)/m(0). Therefore m(0)/w(0) ≥ |H|/ϑ(Ḡ) = ϑ(G), using vertex-transitivity. ∎

**Corollary WC-3 (origin of the 4.3318 constant).** Take B = Ĥ (all of frequency space) and w = μ_B^{⊗n}, the Lovász kernel. Then m(x) = β^{wt(x)} on {0,±1}ⁿ, λ = β^k with multiplicity C(n,k)2^k, and λ₁ = 1. Optimising over k gives

  |C| ≤ poly(n)·(7/(1+2β²))ⁿ = **B₂(7)ⁿ = 4.331798ⁿ**,

while B = {0} gives exactly ϑⁿ. This is the "unified magic constant" of #676: it is the tr²/tr M² (Frobenius / Rényi-2) relaxation of Lovász's kernel. It explains the probe numbers in #679 (49 → 39.78 at d = 2, far above ϑ² = 11.0).

**Design rule.** Gains over ϑ are possible only with multipliers whose Delsarte bound is useless, i.e. w(0) < μ* with μ* > 0. That is exactly the coding regime: the cube adjacency has w(0) = 0 and μ* = n − 2d.

**The C₇ⁿ-specific obstacle.** The allowed differences include weight-1 vectors 2e_i, so
- product multipliers have μ*/m(0) ≥ m̃(2) = Θ(1);
- the condition λ²/λ₁ > μ* then forces B to be spectrally almost the whole space, which kills the |B|/m_λ gain;
- additive multipliers have an O(1) gap against exponential density.

**Open design problem WC-P** (well-posed, new): find w ≥ 0 on ℤ₇ⁿ and B ⊆ ℤ₇ⁿ with
- μ* exponentially smaller than m(0), yet > w(0), and
- an eigenvalue λ of A_B with λ²/λ₁ > μ* and multiplicity m_λ ≥ |B|·(ϑe^{−ε})^{−n}·(m(0)−μ*)/(λ²/λ₁−μ*).

A natural first family is w = a "Lee-ball indicator" in frequency space, whose Fourier transform is exponentially small outside {0,±1}ⁿ. This is an uncertainty-principle question.

---

## §4. Co-invention 3: the user's phase-shift picture as a rigorous object

**Translation.** C₇ = E_{7/2}: the circle of length 3.5 holding unit arcs, i.e. three "spheres" plus a 0.5 "bubble". Its n-th power is unit cubes in the torus (ℝ/3.5ℤ)ⁿ. At integer circumference r = k the bubble closes and we get a perfect tiling: **"one big bubble" = the integer phase.**

The natural "order parameter" is the spectral profile φ_F(r) = log F(E_r) for F ∈ Δ:
- monotone in r (N2);
- pinned at integers, where φ_F(k) = log k;
- constrained by duality: F(E_{p/q})·F(Ē_{p/q}) ≥ p, with Ē_{7/2} ≅ E_{7/3}.

**Θ(C₇) is the lower envelope min_F φ_F(7/2).** The "magnetic moment" is the pair of one-sided slopes ∂_r^± φ_F at r = 7/2. The internal gem of #676 (`agent3_limits`) already found **asymmetric ϑ cusps (5/7 vs 9/7) at E_{n/2±ε}**.

**Proposed rigorous programme (exact-value + harmonic lanes):**
- Compute φ_ϑ, φ_{H_f}, φ_{O_p} on a fine rational grid of [2,4].
- Overlay the primal data log α(E_{p/q}^{⊠n})/n.

Every feasible spectral curve must lie above the primal data at every rational point. That gives a **global consistency test** that a single-point (r = 7/2) computation cannot give, and it can certify or refute candidate points.

**Gate-G1 control for the void-percolation gem (#676, "one giant bubble ocean" on C₇^d versus isolated bubbles on C₅²).**
- The void density of any code satisfies 1 − 2^d|C|/q^d ≥ 1 − (2ϑ_q/q)^d → 1 for **both** q = 5 (2√5/5 = 0.894) and q = 7 (2ϑ/7 = 0.948).
- So voids dominate in high dimension for C₅ too.
- **Required control:** void percolation on C₅⁴ (I₅², J₄, Twisted) and C₅⁶. If C₅ voids also percolate at d ≥ 4, the percolation is a dimension effect and not a C₇ signature.

**Lee–Yang.** Stated plainly: hard-core Lee–Yang zeros near the origin are governed by the degree (the Shearer radius is about 1/(e·3ⁿ)), while Θ is the close-packing regime z → ∞. The object that could carry Θ is the **top of the polynomial**: the reversed polynomial z^{α}Z_n(1/z), i.e. the counts of maximum independent sets and near-maximum sets and their zeros. I recommend that the harmonic lane extract those zeros (from the `p1_d3_probe.cpp` transfer matrix noted in #676), not only the zeros near the origin.

---

## §5. Klartag / Abuya–Gargava–Zhao and class-field towers: rate-level verdict

- Both papers improve lattice-packing density by **polynomial** factors (cN² and cN² log log N over Minkowski–Hlawka; [2606.05105](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2606.05105.txt) Thm 1.1).
- Shannon capacity is an exponential-rate quantity, and polynomial factors vanish under (·)^{1/n}.
- Lattice codes in C₇ⁿ, which are subgroups avoiding {0,±1}ⁿ, have
  - a random (Minkowski–Hlawka) baseline of (7/3)ⁿ;
  - the Buys–Polak–Zuiddam lattice construction capped at 3.1623 for C₇ (#679).

  Both are far below 3.2588.
- **Verdict:** no rate-level theorem can come from these methods as stated. The only salvageable idea is the *process*: grow a body while keeping it free of forbidden points until many contacts lock it. That could serve as a search dynamic for L∞-box codes (infdim lane), but it is a heuristic, not a bound.

---

## §6. Weak tiling ([2609.34852](file:///home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/external_literature/texts/2609.34852.txt)): what it can and cannot do

- **Keller-weak (Thm 1.2).** If 𝟙_Q∗(μ+δ₀) = 1 with μ ≥ 0, then supp μ ⊆ L, the set where some coordinate is a nonzero integer.
- On the torus (ℝ/3.5ℤ)ⁿ with cubes centred at half-integers, a weak tiling is a fractional perfect cover. It lives at the **fractional level 3.5 = α*(C₇)**, not at ϑ.
- The Lovász-weighted analogue, "B^{⊗n} ∗ ν = const with ν = 𝟙_C", is exactly ϑ-tightness. Its Fourier support condition is pass-band vanishing, which Stage 36 Track 3 already studied.
- The signed version exceeds ϑ (stage13: Θ_ℤ ≥ 3.3206, #679). This confirms that **positivity μ ≥ 0 is the separating ingredient**, consistent with N3.
- **Verdict:** a rigidity and structure lemma at best. No new bound mechanism.

---

## §7. Phase-2 programme I propose (ranked)

| Rank | Work package | Lane | Decisive outcome |
|---|---|---|---|
| **1** | **Finite spectral-certificate search.** O_p(C₇) and O_p(C̄₇) for p ∈ (0,2], with rank(Q_g) ≥ 2 and no symmetry assumed; exact ϑ₂(C̄₇); calibrate on C₅ and C̄₅. | exact-value | Fork F-O: a certificate O_p(C₇) < ϑ gives **Θ(C₇) < ϑ(C₇)**; a certificate O_p(C̄₇) ≤ 2.1099 closes O_p on C₇ for that p. |
| 2 | ≤*-monotonicity of O_p for p < 1 (prove, or refute by a counterexample) | exact-value / cross-field | A refutation makes the p < 1 points classical-only and exempt from N4. |
| 3 | Fraction-graph spectral phase diagram on [2,4] for ϑ, H_f and O_p, against α(E_{p/q}^{⊠n}) data | harmonic / exact-value | Global consistency test; a rigorous form of the user's "moment". |
| 4 | Whole-cube design problem WC-P (positive-slack multipliers on ℤ₇ⁿ) | harmonic | Either a candidate (w, B) beating ϑ, or a barrier extending WC-2 to μ* > 0. |
| 5 | Void-percolation G1 control (C₅⁴, C₅⁶) | first-principles / infdim | Decides whether the "big-bubble ocean" is a C₇ signature. |
| — | Retire at rate level | — | Klartag/AGZ polynomial-gain lattices; weak tiling beyond pass-band slackness. |

**Addendum: peer results from #680–#682.**

- **#681 M3** (the Wiener–Hopf endpoint singularity Δϑ ~ ε^{1∓2/n}, giving left slope +∞ and right slope 0 at E_{7/2}) is exactly the one-sided "moment" ∂_r^± φ_ϑ of §4.
  - The prediction for any spectral point F* below ϑ at r = 7/2: its profile must stay monotone (N2) while ϑ's profile has an infinite left slope. This is a sharp local consistency check for O_p profiles.
- **#681 continuous-torus results** (the event-driven L∞-Klartag rate 3.491 and the bubble-melting curve M(τ) running from 3.5^d down to ϑ^d) need care. *Correction to my first draft:*
  - **Finite open-cube packings** in the continuous torus are *exactly* the C₇ problem. Lean proves any conflict-free finite S ⊂ [0,7)^d has |S| ≤ α(C₇^d), with equality attained (`continuous_torus7_exact_equivalence` in `ShannonC7/ContinuousTorusAndCatalytic.lean`). So a true torus packing can never exceed ϑ^d.
  - The 3.5 cap applies only to **fractional / measure** relaxations (weak tilings, the τ = 2^{−d} end of M(τ)) and to **unconstrained ℝⁿ** lattices (#683).
  - Hence the 3.491 figure is an unconstrained-ℝⁿ artefact, and any torus-periodic lift (P2-B) must land ≤ α(C₇^d).
- **#681 growing-rank cyclotomic modules** (3.1623 → 3.1854) and the parallelotope values (3.2141 at d = 5) remain below C23 = 3.2588, consistent with §5.
- **#680 / #679 Prop-9 lock at H_f^ℂ** agrees with my §2.2 table. Both point to rank(Q_g) ≥ 2 with a non-uniform spectrum as the only live O-escape, now for every p ∈ (0,∞) by A37-2.

**Rigor labels.**
- [PROVED]: A37-1, A37-2, WC-1, WC-2, WC-3, N1, N2, Fork F-O.
- [NUMERIC]: the Prop-9 values (5.016 / 4.567 / 4.789) and the stress tests of A37-1.
- [OPEN]: ≤*-monotonicity for p < 1; the values of O_p(C₇) and ϑ₂(C̄₇); WC-P.

**Hygiene:** CPU only; no files written outside this dossier; `scratch/` = 0; read-only paths untouched.
