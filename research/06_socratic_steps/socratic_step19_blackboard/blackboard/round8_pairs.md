# Round 8 — Seat β report: gadget pairs, excess faces, and the two Galois derivations

Working directory: `research/06_socratic_steps/socratic_step19_blackboard/round8_pairs/`. No commits, no branches.
Bounds are unchanged: 3.2588 ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3177. Nothing here decides Θ(C₇).

## 1. Summary

**The question I was given.** Seat Δ (round 7) showed that a first-order certificate of Θ = ϑ needs gadgets
with positive Galois gap, multiplied in pairs, on both sides of a relation. I was to either build such a
pair, or prove that the dual Galois entropy J′ is a derivation everywhere (Δ's conjecture Δ-C1).

**What I found. Both halves have an answer, and they point the same way.**

1. **A calculus for excess faces.** For any two graphs, the extra optimal face of G⊠H is cut out by
   linear algebra over the gadgets' number field:
   - a containment (Lemma β1): excess directions lie in ker K_G ⊗ 1^⊥ + 1^⊥ ⊗ ker K_H, where K_G is an
     optimal Lovász dual;
   - an exact formula (Theorem β3) when the product dual is strictly complementary;
   - the mirror statement for the dual face (Theorem β5).
   Stage 26's face theorem for C₇ⁿ is the special case G = H = C₇.
2. **Seat Δ's example Gmix was a numerical artefact.** Its layer coupling cannot lie in the face of Gmix²
   (proved from the rank of one 2×2 block; ω confirmed it independently).
3. **The right-hand door is real, and I built a pair for it.** G₉ is a 9-vertex graph with ϑ(G₉) = 1 + ϑ(C₇)
   and all optimal data in ℚ(ϑ(C₇)). On G₉ ⊠ G₉ the Galois entropy J is strictly below its Leibniz value:
   29.3068 against 29.3287. This is the first verified Galois-twisted excess face in the C₇ field.
4. **The left-hand door closes, under one hypothesis.** Δ-C1 is true whenever the product's Lovász dual is
   strictly complementary (hypothesis (H×)): the dual face of a product is then the product of the dual faces,
   and J′ is exactly Leibniz. So on any family of gadgets whose monomials satisfy (H×), −J′/τ* is a
   monotone ϑ-derivation with value −ϑ on C₇, and no first-order certificate exists there — even though
   J fails on G₉.
5. **What is left of the door.** A certificate must contain a left-hand monomial for which (H×) fails:
   a product that has an optimal Lovász dual which is not a product of the factors' duals. That is exactly
   what happens on C₅² (the perfect 5-code), and exactly what Stage 26 rules out on C₇ⁿ.

**What died.**
- Seat Δ's Gmix as a door gadget (solver accuracy).
- My own conjecture that the kernel bound of Lemma β1 is always attained (it is not, for non-vertex-
  transitive gadgets).
- The hope that small symmetric C₇-built gadgets give a J-defect: they are "rigid" and J is exactly Leibniz
  on them (Theorem β2).
- Gadgets from other number fields as door gadgets: they can be neutralised (Lemma β6).

## 2. Statements and proofs

Notation follows `round7_derivation.md` and `r7_tight_fill.md` §10–15.
- An optimal Lovász dual of G is a matrix K_G ⪰ 0 with unit diagonal, supported on edges and the diagonal,
  such that Z_G = ϑ(G)·K_G − J ⪰ 0.
- X_G is an optimal primal matrix (X ⪰ 0, zero on edges), normalised so that X_G·1 = y is the optimal
  weighting (a point of the face F_G) and 1ᵀX_G1 = ϑ(G).
- N_G = range of a maximum-rank X_G. N⁰_G = N_G ∩ 1^⊥. U_G = (N⁰_G)^⊥.
- "Strict complementarity" for G means rank X_G + rank Z_G = |V| for some optimal pair. Then N_G = ker Z_G and
  N⁰_G = ker K_G for a maximum-rank K_G.
- σ is a real embedding of the field of all data with σ(ϑ(C₇)) = r₂ = 1.2741. ρ = y/σy entrywise.
- L_{G⊠H} is the direction space of the affine hull of F_{G⊠H}. W_G is the dual face (Δ3).

### Lemma β1 — kernel containment [PROVED; re-derived independently by ω]

**Statement.** For any graphs G, H and any optimal duals K_G, K_H:
- K_G ⊗ K_H is an optimal dual of G⊠H, with slack Z_G⊗Z_H + Z_G⊗J + J⊗Z_H (three PSD terms).
- Every optimal weighting of G⊠H lies in the common kernel of the three terms.
- Every excess direction E of F_{G⊠H} (zero row and column sums, by R11's row-sum lemma) lies in
  ker K_G ⊗ 1^⊥ + 1^⊥ ⊗ ker K_H.

**Proof.**
- (ϑ_GK_G)⊗(ϑ_HK_H) − J⊗J = (Z_G+J)⊗(Z_H+J) − J⊗J, which expands to the three terms. K_G⊗K_H has unit
  diagonal and is supported on pairs that are equal or adjacent in both coordinates, i.e. on the strong
  product's edges and diagonal.
- An optimal weighting is x = X·1 for an optimal X, and range X ⊆ ker(slack).
- A vector with zero marginals is killed by Z_G⊗J and J⊗Z_H, so the condition is (Z_G⊗Z_H)E = 0, i.e.
  E ∈ ker Z_G ⊗ ℝ^H + ℝ^G ⊗ ker Z_H. Write ker Z_G = ℝy ⊕ ker K_G (k ∈ ker Z_G with 1ᵀk = 0 has K_Gk = 0).
  Imposing zero marginals removes the y-components. ∎

**Remarks.**
- The lemma holds for every optimal dual, so the right object is the common kernel (ω's caveat).
- For G = H = C₇: ker K = span χ_{±3}, and the bound is 20 = 7² − 5² − 4, Stage 26's dimension.

### Theorem β2 — rigid gadgets: J is exactly Leibniz [PROVED, given Δ6 and Δ4 as stated by Seat Δ]

**Definition.** (G, Γ) with Γ ≤ Aut(G) is *rigid* if some optimal dual has (ker K_G)^Γ = 0.
Equivalently: the Γ-invariant block of the dual slack has corank 1 (ω's formulation).

**Statement.**
- A rigid gadget has a unique Γ-invariant optimal weighting y, and J(G) = D(y‖σy) when σy ≥ 0.
- The rigid class is closed under ⊠ and ⊔ (with product groups).
- On every monomial P of rigid gadgets and Galois-tight gadgets, J(P) equals its Leibniz value.
- Hence −J/τ* is a monotone ϑ-derivation on the semiring they generate, and no first-order certificate
  exists there, not even in closure form (Δ1(b)).

**Proof.**
- ker Z_P = ker K_P ⊕ ℝp₀ for the product point p₀, and ker K_P = Σ_i (ker K_{G_i} ⊗ rest). Its invariant part
  under the product group is 0. So the invariant part of the affine hull of F_P is {p₀}.
- By Δ6, J(P) is attained on invariant pairs, so J(P) = D(p₀‖σp₀), which is the Leibniz sum.
- For a mixed monomial R⊠T (R rigid part, T Galois-tight part): Δ4 gives
  J(R⊠T) ≥ ϑ_TJ(R) + ϑ_RJ′(T), and J′(T) ≥ Leibniz of J′ = Leibniz of J on tight generators. ∎

**Members.**
- Every vertex-transitive graph (invariant vectors are constants, and ker K ⊥ 1).
- **Gmix** [VERIFIED: Δ's 160-digit block-0 eigenvalues 5.984 and −2.669; ω: two solvers, gap 8.65].
- **D_{0..5}** = C₇⊠C₇ minus the diagonal j − i = 6 (42 vertices), under its stabiliser Γ of order 28.
  - [PROVED] The Γ-invariant vectors of ker Z_{C₇²} that vanish off D_{0..5} form the line spanned by
    y(d) = 1 − cos(6π(d+1)/7), d = j − i ∈ {0,…,5}. (Diagonal-translation-invariant kernel modes are
    (0,0), ±(3,−3); vanishing on d = 6 and the reflection d ↦ −d−2 leave one dimension.)
  - [NUMERICAL, 1e-9, two scripts] ϑ(D_{0..5}) = ϑ(C₇)². Given that, the averaged optimal point is exactly
    y(d) = (ϑ₇²/49)(1 − cos(6π(d+1)/7)). It matches Δ's orbit sums (5.97823, 1.18406, 3.84462) and my SDP
    to 6e-7 (`b1`).
  - σy(d) = (r₂²/49)(1 − cos(4π(d+1)/7)) > 0, so D_{0..5} is admissible and not proportional, and
    J(D_{0..5}) = ϑ₇²(2τ* + 0.4770). This is a closed form for a non-vertex-transitive C₇ gadget.

**Not rigid:** the 42-vertex core s1 of round 6 (stabiliser of order 2; invariant kernel of dimension 8), the
cores s0, s2 (trivial stabiliser), G₉ and Θ(3,3,2) below.

### Refutation of Δ's Gmix coupling [VERIFIED; KILL]

- Theory: block 0 of Gmix's dual slack has rank 1, so by Lemma β1 the layer-coupling direction
  E = (1,−1)⊗(1,−1) is not in the kernel of the product slack, hence not in L_{Gmix²}.
- Numbers (`b2`): a rigorous one-sided bound from dual-feasible points, evaluated with numpy eigenvalues.
  The span of ⟨E, x⟩ over the face is ≤ [f(η) + f(−η) − 2ϑ²]/η with f the weighted ϑ.
  It falls linearly with η: 2.88, 0.293, 0.030, 0.012 for η = 1e-1, 1e-2, 1e-3, 3e-4 (orbit-sum units).
  In Δ's per-vertex units the last value is 2.5e-4, against Δ's reported 7.2e-3.
  A positive control (K₂[C₇]², true span 22.01) plateaus at 22.01 for every η.
- The dual coupling is absent too (`b5` part A): ϑ(Gmix², 1 + s·e) − ϑ² = 12.1·s², a pure quadratic.
- **Failed assumption in round 7:** a solver error ε = 5e-5 in ϑ² allows a spurious span of about √ε.

### Theorem β3 — linear formula for the excess face [PROVED under (H×); checked on four pairs]

**Hypothesis (H×) for the pair (G, H).** G⊠H has an optimal X whose range is all of
N_× := ker(Z_G⊗Z_H + Z_G⊗J + J⊗Z_H), for maximum-rank duals Z_G, Z_H. Equivalently, the product dual
K_G⊗K_H is a maximum-rank optimal dual of the product and strict complementarity holds.

**Statement.** Under (H×),
L_{G⊠H} = { Δ·1 : Δ ∈ Sym(N_×), Δ_uv = 0 for every edge uv of G⊠H, tr Δ = 0 }.
Without (H×) the left side is contained in the right side.

**Proof.**
- ⊆: optimal X's have range in N_×, so differences are such Δ.
- ⊇: let X* have range N_×. For small ε, X* ± εΔ is PSD, vanishes on edges and has trace 1. Its objective is
  unchanged: ⟨Z_×, Δ⟩ = 0 gives ⟨J, Δ⟩ = ϑ⟨K_×, Δ⟩ = ϑ·tr Δ = 0, because Δ vanishes on edges. ∎

**Why it matters.** N_× and the edge constraints are defined over the gadget field, so σ(L) is obtained by
the same linear algebra from σ(N_G), σ(N_H). This is what makes Δ2c's test computable.

**Checks (`b8` formula against `b7`, `b13` SDP sampling of the face).**

| Pair | Kernel bound (β1) | Linear formula | SDP-measured dimension |
|---|---|---|---|
| C₇ ⊠ C₇ | 20 | 20 | 20 (Stage 26, exact) |
| C₉ ⊠ C₉ | 28 | 28 | not measured (= 9² − 7² − 4) |
| C₇ ⊠ C₅ | 16 | 16 | 16 |
| Θ(3,3,2)² | 20 | 16 | 16 |
| (Θ(3,3,2)+chord)² | 20 | 12 | 12 |
| Θ(3,3,2) ⊠ C₅ | 16 | 14 | 14 |
| G₉ ⊠ G₉ | 28 | 20 | 20 |
| **C₅ ⊠ C₅** | 12 | 12 | **8** |

**Calibration on C₅ [NUMERICAL dimension; exact count].** (H×) fails on C₅²: the face has dimension 8, not 12.
- The 10 perfect codes {(i, 2i+c)}, {(i, −2i+c)} lie on the face (α(C₅²) = 5 = ϑ²). Their indicator vectors
  have one linear relation, so their affine hull has dimension exactly 8.
- So the excess face of C₅² is rational and spanned by real codes. The excess face of C₇² attains the
  kernel bound and has no rational point except the uniform law (Lemma C1).
- (H×) failing means the product has an optimal dual that is not a product. That is the C₅ mechanism in
  this language. Nothing here over-kills C₅: no upper-bound claim is made, and J does not exist for C₅
  (√5 ↦ −√5 is not admissible).

**C₉ and G₂₇.** C₉ is Galois-silent (both other conjugates of ϑ(C₉) are negative), so J and J′ do not exist
for it; the linear formulas hold and give 28. ϑ(G₂₇) = 9 is rational, σ acts trivially, J ≡ 0: silent.

### The pair: G₉ ⊠ G₉ has a Galois-twisted excess face [NUMERICAL on exact algebraic data; one solver-free certificate]

**The gadget.** G₉ = C₇ on {0,…,6}, plus v adjacent to 1 and 6 (a non-adjacent twin of vertex 0), plus u
adjacent to 0 and v. Nine vertices, eleven edges, |Aut| = 4, α = 4.

**Exact data (`b12`, 60-digit Gauss–Newton on XZ = 0, residual 2e-61, then PSLQ).**
- ϑ(G₉) = 4.31766720739409539… with minimal polynomial x³ + 4x² − 60x + 104, i.e. **ϑ(G₉) = 1 + ϑ(C₇)**.
- Every entry of the optimal X lies in ℚ(ϑ₇). y = ϑ₇/7 on the eight vertices 0,…,6, v and 1 − ϑ₇/7 on u.
- rank X = 3, rank Z = 6: strictly complementary. The optimal dual is not unique.
- The face is a single point (`b13`: spans scale like √δ; the single-graph linear formula gives 0).
- Invariant primal rank 2: not rigid.

**Galois data for σ: ϑ₇ ↦ r₂.**
- σy = 0.18202 on the eight vertices and 0.81798 on u: positive, so G₉ is admissible.
- ρ = 2.60388 on the eight, 0.64310 on u: not proportional.
- J(G₉) = 3.39636. Galois value ϑ ln(ϑ/σϑ) = 2.76814. J′(G₉) = 3.32125 (`b16`).
  **Galois gap γ(G₉) = 0.0751 > 0.**
- The third embedding (ϑ₇ ↦ −11.59) is inadmissible.

**The product.**
- (H×) holds numerically: the face of G₉⊠G₉ has dimension 20 by SDP sampling and by the linear formula.
- Δ2c's test: the projection of ρ⊗ρ on σ(L) has norm **1.0994** (it must be 0 for Leibniz).
- Convex program (`b12` step 6, CLARABEL, exponential and PSD cones): J(G₉⊠G₉) = **29.30682**.
  Leibniz value 2ϑJ(G₉) = **29.32871**. Defect 2.19e-2. Control (z forced to the product point): 29.32835,
  i.e. noise 3.6e-4 from the δ-relaxed face.
- Solver-free certificate (`b12` step 7): x = y⊗y and z = σy⊗σy + c·P_{σL}(ρ⊗ρ) with c = 0.00925 is a
  feasible pair with D(x‖z) = 29.32320 < 29.32871. This uses only numpy and the linear formula.
- Consistency with Δ4: defect 0.0219 ≤ ϑ·γ = 0.324.

**Meaning.** J is not a derivation on ℕ[C₇, G₉]. R11/R10's exact Galois curve does not extend to right-hand
monomials containing G₉². Δ's right-hand door exists in the C₇ field.

**Caveats.**
- The identification of X in ℚ(ϑ₇) is by PSLQ at 60 digits. For G₉ the cross-check σ(X)σ(Z) = 0 is not
  available because the dual is not unique; what is checked is tr σ(X) = 1 and Σσy = σϑ to 1e-12.
- The value 29.30682 comes from one solver with status `optimal_inaccurate`. The existence of the defect
  does not depend on it (Δ2c value, and the solver-free pair).
- I have no ϑ-tight relation with G₉² on its right-hand side. A defect is necessary for a certificate, not
  sufficient.

**Toy twin: Θ(3,3,2)** (two vertices joined by paths of lengths 3, 3, 2; seven vertices) [same pipeline].
- ϑ = 3.19655759… is the middle root of x³ − 5x² − 8x + 44. The other roots are 4.71982 and −2.91638:
  a second positive conjugate, in a non-cyclic cubic field (discriminant 2⁶·79).
- X ∈ ℚ(ϑ)^{7×7}, validated by σ(X)σ(Z) = 0 to 2e-16. Invariant primal rank 2.
- Under ϑ ↦ 4.71982: σy > 0, Δ2c value 0.827, J(Θ²) = −7.0000 against Leibniz −6.7764 (defect 0.224);
  solver-free pair gives a defect ≥ 2.5e-2.
- This shows the phenomenon is not special to C₇. For C₇ it is neutral: see Lemma β6.

### Lemma β6 — gadgets from a disjoint field are neutral [PROVED, by R11's argument]

**Statement.** Let G have a single-point (or Γ-averaged single-point) face with data in a real field F that
does not contain cos(2π/7). Then there is an embedding σ with σ(ϑ₇) = r₂ and σ = id on F. For that σ, ρ_G ≡ 1
and J_σ is exactly multiplicative with G as a factor.

**Proof.** ℚ(cos 2π/7)/ℚ is Galois of prime degree 3, so it is linearly disjoint from F, and embeddings of
the compositum are pairs. With σy = y, Hölder's inequality in R11's bound (U) is attained, as for a
Galois-proportional factor. ∎

**Consequence.** A certificate must defeat J_σ for every admissible σ. So every gadget that matters must
have cos(2π/7) in the field of its face data. G₉ does (its field is ℚ(ϑ₇) itself). Θ(3,3,2) does not.

### Theorem β5 — the dual face is made of diagonals [PROVED for face points with positive coordinates]

**Statement.** Let p be a relative-interior point of F_G with p > 0, and X the corresponding maximum-rank
primal. Then every w ∈ W_G is w = diag(S) for a symmetric S supported on edges and the diagonal with
S·N⁰_G = 0. Every such S satisfies S·p = diag(S).

**Proof.**
- *Weighted complement.* w ∈ W_G iff w maximises ⟨p, ·⟩ over TH(Ḡ), with value 1. Let W̃ be its moment matrix
  (diag W̃ = w, W̃ = 0 on non-adjacent pairs of G, W̃ ⪰ wwᵀ). Then pᵀW̃p ≥ (pᵀw)² = 1 and the weighted
  ϑ(Ḡ, p) = 1 force (W̃ − wwᵀ)p = 0, so W̃p = w.
- *Dual slack.* With D = diag(p), the matrix D^{−1/2}(ϑX − ppᵀ)D^{−1/2} is an optimal dual slack of that
  weighted problem (unit diagonal part supported where X is; PSD because X11ᵀX ⪯ (1ᵀX1)X). Its kernel is
  D^{1/2}(ker X ⊕ ℝ1), and ker X ⊕ ℝ1 = (N⁰_G)^⊥ = U_G. Complementary slackness puts the range of W̃ in U_G.
- *Diagonal identity.* For any S supported on edges and the diagonal with S·N⁰_G = 0: for every v,
  Xv = n + (pᵀv/ϑ)p with n ∈ N⁰_G, so SX = (Sp)pᵀ/ϑ. The diagonal of SX is S_uu·X_uu = S_uu·p_u/ϑ, because
  X vanishes on edges. Hence (Sp)_u·p_u = S_uu·p_u. ∎

**Checks (`b14`, `b13`, `b16`).** The space 𝔡_G = {diag S} has dimension 1 (only K, so W_G is the point 1/ϑ)
for C₅, C₇, C̄₇, C₇², Gmix; dimension 2 for Θ(3,3,2) and for the split control G1 (Δ: dual face is a segment);
dimension 3 for G₉, and SDP sampling of W_{G₉} gives affine dimension 2. In a scan of 111 small graphs,
antisymmetric edge matrices A with A·N⁰ = 0 exist in 10 cases, and A·p = 0 in all of them, as the diagonal
identity predicts.

### Theorem β6 — Δ-C1 holds under (H×): J′ is exactly Leibniz [PROVED under the stated hypotheses]

**Hypotheses.** G, H strictly complementary with positive relative-interior face points; (H×) for the pair;
and span W_G = 𝔡_G, span W_H = 𝔡_H (strict complementarity of the factors' weighted complement problems).

**Statement.** aff W_{G⊠H} = aff W_G ⊗ aff W_H. Hence J′(G⊠H) = ϑ(H)J′(G) + ϑ(G)J′(H).
The hypotheses on spans propagate to the product.

**Proof.**
- By (H×), N⁰_{G⊠H} = N⁰_G⊗ℝ^H + ℝ^G⊗N⁰_H, so U_{G⊠H} = U_G ⊗ U_H.
- Take w ∈ W_{G⊠H} and its S from Theorem β5. Split S by the partial swap of the G-indices:
  S = S⁺ + S⁻ with S⁺ ∈ Sym⊗Sym and S⁻ ∈ Alt⊗Alt. The set of pairs that are non-adjacent in the G-coordinate
  is invariant under the swap, so both parts vanish there; the same for H. The range condition is preserved
  as well.
- Writing S⁺ = Σ S_i⊗S′_i with independent S′_i, each S_i is supported on edges and the diagonal of G with
  S_i·N⁰_G = 0, and likewise each S′_i.
- diag(S⁻) = 0. So w = diag(S) ∈ 𝔡_G ⊗ 𝔡_H = span W_G ⊗ span W_H, and ⟨y⊗x, w⟩ = 1 makes it an affine
  combination of products. The reverse inclusion is Δ3.5.
- Product points are then feasible for J′(G⊠H), giving "≤"; Δ3.5 gives "≥". ∎

**Checks.**
- G₉⊠G₉: the formula gives 3·3 − 1 = 8 directions (`b14`); SDP sampling of the dual face gives affine
  dimension 8, with all sampled points within 1.4e-3 of span(𝔡⊗𝔡) (`b16`).
- C₇⊠C₇: the dual face is the single point 1/ϑ². Θ(3,3,2)²: 3 = 2·2 − 1.

**Corollary (the left-hand door).** Let 𝒢 be a family of connected, strictly complementary gadgets with
positive face points such that (H×) holds on every monomial, and assume Δ3's Slater condition. Then
−J′/τ* is a monotone ϑ-derivation on ℕ[𝒢] with value −ϑ on C₇. By Δ1(b), no first-order certificate of
Θ(C₇) = ϑ(C₇) exists in ℕ[𝒢], exact or in closure form.
- This applies to ℕ[C₇] (Stage 26 proves (H×) for all powers) and, on the numerical evidence for (H×) at
  degree 2, to ℕ[C₇, G₉], where J fails.
- Vertex-transitive and proportional factors can be added by Δ3.6.

### Where the door is now [synthesis of the above]

A first-order certificate needs all of the following.
- **Right-hand side:** a monomial with a J-defect. This requires a gadget that is not rigid, not
  Galois-tight, has cos(2π/7) in its field, and has ρ not orthogonal to σ(L). G₉ is one.
- **Left-hand side:** a monomial with a J′-defect. By Theorem β6 this requires (H×) to fail on it: the
  product must have an optimal Lovász dual that is not a product of the factors' duals.
- (H×) fails on C₅² because codes attain ϑ². I know no example with irrational ϑ. Whether one exists is the
  precise open question this seat leaves.

**[CONJECTURE β-H]** If ϑ(G⊠H) is irrational and G, H are strictly complementary, then (H×) holds. If true,
J′ is a global monotone ϑ-derivation on all admissible strictly complementary gadgets, and no first-order
tight certificate of Θ(C₇) = ϑ(C₇) exists. Evidence: four pairs above; counter-evidence: none; proof: none.
Note that β-H would not decide Θ(C₇): it only says a proof of Θ = ϑ cannot be a limit of ϑ-tight relations.

## 3. Kill list

| Killed | Status | Failed assumption |
|---|---|---|
| Δ's "the coupling direction lies in L_{Gmix²}", and "J strictly sub-Leibniz on Gmix²" | [KILLED: proved from block-0 rank; numerically bounded] | A solver error of 5e-5 in ϑ² was treated as zero; off-face excursions cost only second order |
| Conjecture β-C (mine): the kernel bound of Lemma β1 is attained | [KILLED: Θ² 16 < 20, G₉² 20 < 28] | Edge-vanishing constraints are not independent on Sym(N_×) for non-vertex-transitive gadgets |
| "Stage 26's dimension formula holds for every odd cycle square" | [KILLED for C₅: 8 < 12] | Strict complementarity of the product dual; it fails when codes attain ϑ² |
| "A door gadget is a gadget with a degenerate invariant SDP" (ω, first post; corrected by ω) | [KILLED] | Invariant primal rank ≥ 2 is compatible with strict complementarity (G₉, Θ(3,3,2)) |
| Small symmetric C₇ gadgets (Gmix, D_{0..5}) as J-door gadgets | [KILLED: Theorem β2] | Non-proportional was taken to imply a twisted excess face; rigidity prevents it |
| C₇ plus one extra vertex as an exact gadget | [KILLED: `b6`, 0 hits] | ϑ stays in ℚ(ϑ₇) only when the new vertex is weightless or the graph splits |
| Gadgets over a disjoint field (Θ(3,3,2)) as C₇ door gadgets | [KILLED: Lemma β6] | The embedding σ may be chosen trivial on a linearly disjoint field |
| "The dual face of a product can have genuinely new (non-product) directions" as a generic mechanism | [KILLED under (H×): Theorem β6] | New directions would have to come from Alt⊗Alt, which has zero diagonal |

## 4. Cross-links

**Repo results used.**
- Stage 26 `dual/cycle4_theta_face/README.md`: the face theorem. Lemma β1 generalises its restriction
  half; Theorem β3 its constructive half; (H×) for C₇ⁿ is its full-support optimal matrix ρ.
- `r8_coupling.md` Lemma C1 (no rational excess direction for n ≤ 2): the contrast with C₅² (rational,
  code-spanned excess face).
- `round7_derivation.md` Δ1 (closure form), Δ2c (Leibniz criterion), Δ3 (J′), Δ4 (gap bound), Δ6
  (symmetrisation): used as tools; Δ's Gmix example and Δ-C1's literal scope are corrected here.
- `r7_tight_fill.md` R9, R11 (row-sum lemma, proportional factors), §10 (the 42-core).
- Stage 39 T1-5/T1-6: same tensor-of-Lovász-duals kernel; different object (Las₂).
- Stage 20 Lemma A1 (ϑⁿ ∉ ℚ): the reason (H×) can fail on C₅ⁿ and is expected to hold on C₇ⁿ.
- r6 `core_C7xC7_s*.json`: the cores tested in `b1`.

**Seat posts used and answered.**
- **ω** re-derived Lemma β1 and the Gmix closure, and asked for the corank criterion: Theorem β2 is stated
  in that form. ω's point that rank-type quantities are Galois-symmetric fits Theorem β5: dual faces are
  diagonals of edge-supported matrices, a linear object with no place distinguished.
- **γ** (P1): the parity involution τ of C₇ is I − 2P_{ker K}. For any gadget ker K_G is the "odd" space;
  primal excess is carried by Sym(N_×), dual excess would be carried by Alt⊗Alt and vanishes.
  γ-4's conditioned gadget (C₇ⁿ∖N[a] weighted by p_a) is a ϑ-core of C₇ⁿ if it exists, so Lemma β1 gives its
  kernel space explicitly (modes with a ±3 coordinate that vanish on N(a)); its Galois gap needs the exact
  point and is open.
- **α**: both linear formulas are ℚ(ζ₇)-linear systems attached to the graph, i.e. on the certificate side,
  where α-4 says arithmetic must sit. (H×) is a rank condition on such a system.
- **lead** asked whether Stage 26 gives a gadget with invariant dual corank ≥ 2 inside C₇ powers.
  Inside C₇²: D_{0..5} has corank 1 (rigid); the asymmetric 42-core has an 8-dimensional invariant kernel
  but its exact point is unknown. Outside but in the same field: G₉.

## 5. History log

`scripts/archive_search.py` queries (before the first idea):
"excess face product dual slack kernel"; "strict complementarity theta product face"; "dual optimal face
disjunctive product complement"; "gadget pair Galois gap derivation"; "kernel of dual certificate tensor
product gadget"; "bicirculant coupling layer"; "Kronecker kernel slack row sum identity"; "weighted theta
multiplicative disjunctive product face".

What the hits said.
- Stage 26's face theorem is the only exact product-face result, for C₇ powers only.
- Stage 39 T1-5/T1-6 and Stage 25 C4-G2 use Kronecker duals for Las₂ and for block-Kronecker LP duals; they
  do not describe optimal faces of gadget products.
- All gadget-pair and Galois-gap hits are round 7's own. There was no prior general statement of the
  product-face kernel, no linear formula, and no example of a J-defect.

## 6. Files (all in `round8_pairs/`)

| File | Content |
|---|---|
| `b1_core_kernels.py`, `b1_out.txt` | kernel spaces of the ϑ-cores of C₇²; explicit point of D_{0..5} |
| `b2_gmix_coupling.py`, `b2_out.txt` | rigorous bound on the Gmix² coupling span; positive control |
| `b3_excess_formula.py`, `b3_out.txt` | spans inside and outside the kernel bound on small graphs |
| `b4_small_gadget.py` | identification of the Θ(3,3,2) graphs found in `b3` |
| `b5_dual_coupling.py`, `b5_out.txt` | Gmix² dual coupling (absent); face dimension of (Θ+chord)² |
| `b6_c7_plus_scan.py`, `b6_out.txt` | scan of C₇ + 1 or 2 vertices for ℚ(ϑ₇) gadgets (found G₉) |
| `b7_face_dims.py`, `b7_out.txt` | SDP-measured face dimensions of products |
| `b8_linear_formula.py`, `b8_out.txt` | Theorem β3 evaluated by linear algebra |
| `b9_rigidity_small.py` | invariant primal ranks |
| `b10_toy_defect.py`, `b10_out.txt` | first run of the defect pipeline on Θ(3,3,2) |
| `b11_checks.py`, `b11_out.txt` | single-graph linear formula (faces are points) |
| `b12_defect_general.py`, `b12_g9_out.txt`, `b12_theta332_out.txt` | exact data, Δ2c test, J program, solver-free certificate |
| `b13_g9_checks.py`, `b13_out.txt` | G₉: single-point face, dual face dimension, product face dimension |
| `b14_flows.py`, `b14_out.txt` | Theorem β5 spaces; product dual-face formula |
| `b15_flow_scan.py`, `b15_out.txt` | scan for antisymmetric edge matrices moving p (none) |
| `b16_dual_g9.py`, `b16_out.txt` | J′(G₉), Galois gap, SDP-sampled dual face of G₉² |
| `post1.md`, `post2.md`, `post3.md` | board posts |

Scratch directory left empty. No binaries.

## 7. What I ran and why

All runs: CLARABEL, mpmath or numpy, pinned to at most 4 cores.

| Run | Idea it tests | Time |
|---|---|---|
| `b1` | Lemma β1 applied to cores gives explicit kernel spaces; is D_{0..5} rigid | ~5 s |
| `b2` | Lemma β1 predicts no coupling in Gmix²; bound the span rigorously | 42 s |
| `b3` | Does excess exist at all for asymmetric gadgets, and only inside the kernel bound | ~5 min |
| `b5` | Is there a dual coupling on Gmix²; dimension of one product face | ~100 s |
| `b6` | Is there a small non-rigid gadget with data in ℚ(ϑ₇) | ~1 min |
| `b7` | Is the kernel bound attained (Conjecture β-C) | 213 s |
| `b8` | Theorem β3 as linear algebra, against `b7` | < 1 s |
| `b10`, `b12` | Does a Galois-twisted excess face occur (toy field, then C₇ field) | 4 s, 23 s |
| `b13` | The three facts the G₉ claim needs | 394 s |
| `b14`, `b15` | Theorem β5 and the absence of p-moving antisymmetric matrices | ~1 min, 16 s |
| `b16` | Independent SDP check of Theorem β6 on G₉²; J′(G₉) | 195 s |

Runs that failed and what I did.
- SDP sampling of dual faces with a tight equality constraint made CLARABEL fail on 49-vertex products
  (`b5` part B, first `b11`). I replaced it by the linear formula (`b14`) and by sampling with a 1e-7
  slack on G₉² (`b16`, no failures).
- `b6`'s PSLQ height cap (60) is low; its last hit (ϑ = 3.33097…) is noise and is not used.

Not done.
- A second solver for the J(G₉⊠G₉) program. The defect is certified without a solver instead.
- An exact (symbolic) proof of ϑ(D_{0..5}) = ϑ₇² and of ϑ(G₉) = 1 + ϑ₇. Both are PSLQ/numerical
  identifications (1e-9 and 60 digits).
- Any search for a pair on which (H×) fails with irrational ϑ. That is the next step, and it is a search for
  non-product optimal duals, not a scan of gadgets.
