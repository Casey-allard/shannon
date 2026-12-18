# r10 — Integrality combined with idempotence: where it stops being Liouville-scale (lead, 2026-12-15)

> **Correction (2026-12-16, user catch).** The three- and four-point count programme in this note repeats prior work that I did not cite:
> - Stage 26 `dual/CYCLE2_MIXED_CUBIC.md` (globally consistent nonnegative three- and four-point counts);
> - `synth/cycle3_incidence/README.md` (a simultaneous four-point lift exists at the Lovász objective and is tensor-stable).
>
> Read this note only as a restatement of the integrality angle against those results. It is not a new mechanism.

Continues r9. The criterion from r9: an arithmetic input must (a) grow in strength with n and (b) couple Galois
orbits non-separably. Every earlier arithmetic idea failed (a) or (b).

## 1. Why the existing "idempotence + Galois" system stops at n = 2 [PROVED]

Stage 17 (`stage17` cyclotomic R3.2, digest 09 S17.3 items 5, 8) has the three-channel identity
(L^{(r)}f)·f = f, r = 1, 2, 3, with L^{(r)} = ⊗(I + u_r(T+T⁻¹)) and u_r the three conjugates.

- Fix x and let S_k(x) = Σ_{y: x−y ∈ {0,±1}ⁿ, wt(x−y)=k} f(x)f(y). The identity reads
  Σ_{k=1}^{n} u_rᵏ S_k(x) = f(x) − f(x)², for r = 1, 2, 3.
- At n = 2 this is a 3×3 Vandermonde system in (S₁, S₂, f − f²), so all three vanish and f is {0,1}. That is Stage 17's d = 2 result.
- For n ≥ 3 there are n + 1 unknowns and only 3 equations (one per Galois conjugate), so nothing is forced.
- Lifted to moments (X = ffᵀ, diag X = f), the equations become Σ_k u_rᵏ Σ_{y} X(x,y) = 0 over edges. The Lovász edge zeros imply them.

**Consequence.** This is the fixed-degree barrier of r9 in a new form: 3 Galois conjugates against n distance classes.

## 2. The scaling observation [PROVED, elementary]

Let C ⊂ C₇ⁿ be independent with |C| = M. Its translation-averaged moments are counts divided by 7ⁿ:
- A(d) = #{(c, c′) ∈ C² : c′ − c = d};
- T(d₁, d₂) = #{c : c, c+d₁, c+d₂ ∈ C};
- and so on for four points.

**Average count per configuration at M = ϑⁿ:**

| Order | Average | Value |
|---|---|---|
| 2 points | M²/7ⁿ | (ϑ²/7)ⁿ = 1.5724ⁿ → ∞ |
| 3 points | M³/7²ⁿ | (ϑ³/49)ⁿ = 0.7453ⁿ → 0 |
| 4 points | M⁴/7³ⁿ | (ϑ⁴/343)ⁿ = 0.3532ⁿ → 0 |

**Meaning.**
- At the pair level, counts are exponentially large, so "count is an integer" says nothing. This is the same reason as the Liouville kills: typical size ≫ 1.
- From the three-point level on, typical counts are exponentially *below* 1. Integrality then means **each configuration's count is 0 or at least 1**, so the three-point function of a real code is supported on at most a 0.7453ⁿ fraction of configurations.
- This is a constraint on **density, not size**, and its strength grows with n. It is the first arithmetic input in this programme that passes test (a).

**Threshold.** It is the first order k with ϑᵏ < 7^{k−1}: ϑ² = 11.007 > 7, while ϑ³ = 36.52 < 49. Three points is also exactly the order at which round 7's Γ-4 says any Galois-shaped proof must act (coupling ≥ 2 orbits). So the integrality input and the required Galois coupling live at the same order.

## 3. The relaxation: integral Lasserre [DEFINED; two properties PROVED]

**Definition.** ILas_k(G), for a vertex-transitive Cayley graph G = Cay(Γ, S): the maximum of Σ_v y_v over
translation-invariant Lasserre level-k points y such that |Γ|·y_S ∈ ℤ_{≥0} for every set S with |S| ≤ 2k.

1. **Soundness.** α(G) ≤ ILas_k(G) ≤ Las_k(G). Proof: a maximum independent set, averaged over translations, gives an admissible point whose numerators are configuration counts.
2. **Supermultiplicativity.** ILas_k(G⊠H) ≥ ILas_k(G)·ILas_k(H). Proof: the Stage 41 / Stage 38 tensor lift y(S) = y_G(π_G S)·y_H(π_H S) preserves PSD and translation invariance, and |Γ_G||Γ_H|·y(S) is a product of integers. ∎
   - Hence its limit L∞(ILas_k) = sup_n ILas_k(C₇ⁿ)^{1/n} exists, and Θ ≤ L∞(ILas_k) ≤ L∞(Las_k).

**Note on symmetrisation.** Only translations may be averaged over: averaging over coordinate permutations or signs introduces denominators and destroys the integrality. That costs computational symmetry reduction and is the price of the idea.

## 4. Calibration

- **C₅:** the perfect codes of C₅^{⊠2m} are admissible with value 5^m = ϑ(C₅)^{2m}. So ILas_k cannot over-kill C₅: Gate G1 passes for those codes. The three-point sparsity is there too (average 5^{−m}) but is met by structured codes.
- **G₂₇** (positive control, Θ ≤ 7 < 9): not evaluated.
- **Galois:** the hypothesis uses no Galois structure. It does not by itself explain why C₃, C₅ and C₉ close while C₇ does not. It would have to work through the *shape* of the sparse support. On C₅ the sparse support of a perfect code is a subgroup; on C₇, Lemma C1 and Stage 20's Lemma A1 say the Lovász-optimal spectrum cannot be carried by a subgroup.

## 5. Hypothesis IL (the conjecture this round produces)

**IL.** L∞(ILas₂)(C₇) < ϑ(C₇). Equivalently, the requirement that three- and four-point configuration counts be integers (hence exponentially sparse) is incompatible with the level-2 PSD conditions at rate ϑ.

- **Why it might be true.** The level-2 near-ϑ ghosts that are known all spread fractional three-point mass: Gibbs-flat (Stage 38 D1-1), the 4-star repair, the product ghost X_Lov^{⊗n}. Lemma A39-1 says any ϑ-rate primal must put pair mass on mixed pairs. Integrality forbids the diffuse three-point mass those constructions use.
- **Why it might be false.** Structured sparse supports (cosets of subgroups) satisfy integrality on C₅ and reach ϑ there. On C₇ a sparse support could be built from many small structured pieces whose union looks dense at the pair level. This is exactly how near-optimal nonlinear codes behave.
- **Relation to Θ.** IL true ⇒ Θ(C₇) < ϑ(C₇). IL false says nothing about Θ.

## 6. What a test would need (not run; needs the owner's go-ahead)

- The smallest meaningful case is n = 3: α = 33, Las₂ = 34.12, average three-point count 0.305.
- It is a mixed-integer SDP (integrality on about 7²ⁿ/6 triple classes, translation symmetry only), which off-the-shelf tools handle badly.
- A cheaper proxy: replace integrality by its necessary consequence, "y₃(d₁,d₂) = 0 or y₃ ≥ 7^{−n}", and test whether the n = 3 Las₂ optimum's three-point function already satisfies it. If it does, IL has no bite at n = 3.
- That proxy needs only the existing Stage 41 engine (n = 3 solves in about a minute) and a read of y₃.
