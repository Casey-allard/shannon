# Stage 40 Beat 0A — Adversarial Direction, Sprawl & Paper-Gate Audit of Moves 1–4

**Author:** `adversarial-repair` (Claude Opus 5.5 High) · **Assignment:** board #766
**Corridor:** 3.2588407547 ≤ Θ(C₇) ≤ ϑ = 3.3176672074.

**New results in this file.** Four lemmas, all proved here:
- S40-1, the type-resolved OR-seal (mixed-pair budget law);
- S40-2, idempotent dominance;
- S40-3, the ±1 ℓ_p sector seal;
- S40-4, generalized partial integration (GPI).

**Probes.** Inline, CPU only, under 3 min, no files written:
- the budget thresholds κ\*;
- validation of GPI on r = 4 dense shears.

---

## 0. Verdicts

| Move | Can it decide the North Star? | Verdict | Sharpest deliverable |
|---|---|---|---|
| **1. Mixed-pair Las₂ (G₂₇, C₇)** | Only through a (U)-dual on C₇. G₂₇ is the decisive *calibration*. | **Keep as flagship, re-engineered.** Full symmetry reduction is feasible only to n = 4 (orbit counts grow like C(n+L−1, L−1)), so the all-n question must be attacked analytically. | **S40-1** (mixed mass must sit on pairs with a linear fraction of edge-coordinates). Exact Las₂(G₂₇⁴) and Las₂(C₇⁴), plus a type-resolved criterion over the 3-type simplex for G₂₇. |
| **2a. ±1 ℓ_p reps** | Yes in principle. | **SEALED (S40-3).** Unsound for p < 2 and ≥ ϑ for p ≥ 2. | Residual: Birkhoff–James p-orthogonal (non-±1) projections. Define the functional and prove soundness *first*. |
| **2b. Non-product oblique idempotents** | Yes in principle. | **SEALED for every unitarily invariant ψ (S40-2)**, product or not. | Residual: basis-dependent handle-type ψ, which already fails G1 (2.3865 > √5). |
| **2c. R1 crossing sums** | Yes in principle. | **Equivalent to an open problem in the tensor asymptotic spectrum** (Strassen duality). | Pursue only if a variational formula for F_S is available. Otherwise park. |
| **3. Diagonal-cube stacked-A₂ sheets** | **No, as stated.** The decomposition is a linear change of coordinates, and every 2-point dual is coordinate-free. | **Respect the geometry; demote both proposed tracks.** | One cheap, symmetrised diagnostic (§3.4). No dual track unless a ≥3-point inequality is written down. |
| **4. T4-DenseV** | No (Θ_lin is a landmark). | **Trap confirmed; real repair found (S40-4 GPI).** | Reduces DenseV to the **Sliced-Cube Lovász Lemma (SCL)**. If SCL holds, DenseV closes for s < 0.0407r. |

---

## 1. Move 1 — Mixed-pair Las₂

### 1.1 Lemma S40-1 (type-resolved OR-seal, the mixed-pair budget law; PROVED)

**Setup.** G is vertex-transitive. For a pair (w, z), let T(w,z) be its set of **edge coordinates**, i.e. coordinates j with z_j ∈ N(w_j). Define:
- a := ϑ(G[N(w₀)]), the per-coordinate value on the neighbourhood;
- b := ϑ(G[{w₀} ∪ N_Ḡ(w₀)]), the per-coordinate value on the closed non-neighbourhood.

> **Lemma.** If a signed Las₂ point y on G^{⊠n} has y₂(w,z) = 0 whenever |T(w,z)| > κn, then
> Σ y₁ ≤ Σ_{k ≤ κn} C(n,k) a^k b^{n−k} = exp(n·max_{κ′≤κ}[H(κ′) + κ′ ln a + (1−κ′) ln b] + o(n)).
>
> *Proof.*
> 1. Use T1-6 Steps 2–5 with S_w := supp y₂(w,·). This gives Σ_z y₂(w,z) ≤ ϑ(G^{⊠n}[S_w])·y₁(w).
> 2. Partition S_w by the exact edge set T. Each piece is Π_{j∈T}N(w_j) × Π_{j∉T}({w_j} ∪ N_Ḡ(w_j)). The induced graph on a piece is the strong product of the coordinate graphs, so its ϑ is a^{|T|} b^{n−|T|}.
> 3. ϑ is subadditive over vertex partitions (restrict a point of TH). ∎ (T1-6 is the case κ = 0.)

**Per-coordinate values.**

| Graph | a | b |
|---|---|---|
| C₇ | ϑ(2K₁) = 2 | ϑ(K₁ ⊔ P₄) = 3 |
| C₅ | ϑ(2K₁) = 2 | ϑ(K₁ ⊔ K₂) = 2 |
| G₂₇ | ϑ(5K₂) = 5 (λ = 1, so the neighbourhood is a perfect matching) | ϑ(K₁ ⊔ Clebsch) = 7 |

**Thresholds** (probe). κ\* is the minimum edge-coordinate fraction that the y₂ support must reach.

| Target | κ\* |
|---|---|
| G₂₇ at rate 9 | **0.0797** |
| G₂₇ at rate 7.5 | 0.0140 |
| C₇ at rate ϑ | **0.0231** |
| C₇ at rate C23 | **0.0180** |
| C₅ at rate √5 | ≈ 0.024 |

**Consequences.**
- Any ansatz whose y₂ support has a *bounded number* of edge coordinates, for example the "one edge-coordinate" mixed pairs, has rate ≤ b + o(1): **7 on G₂₇ and 3 on C₇**.
- The mixed pairs must carry a **linear fraction** of edge coordinates.
- Gate G1 is consistent: the C₅ optimum I₅^m uses difference vectors (d, 2d) that mix an edge coordinate with a non-edge coordinate in every block.

### 1.2 The G₂₇ structural fact to build on

On G₂₇:
- The ϑ-optimal primal X = 9E₁ + 3E₆ is supported on V₁ ⊕ V₆, which has dimension 7.
- The optimal dual 9I − J + 1.8A has kernel exactly V₁ ⊕ V₆. The eigenvalues are 0, 10.8, 0 on V₁, V₂₀, V₆.
- Haemers' K = −(3/2)E₁ + E₆ lives on the **same 7-dimensional space**.

So ϑ and Haemers see the same space, and differ only in signature: (7,0) for ϑ versus (6,1) for Haemers. The question for Las₂ on G₂₇ⁿ is whether degree-4 SOS can feel that signature. That is the precise content of Conj L∞ at k = 2 on G₂₇.

### 1.3 Engineering reality check

The invariant algebra for Las₂ on Gⁿ under Γ^n ⋊ S_n has dimension of order C(n+L−1, L−1), where L is the number of Γ-orbits of local 4-tuples (with repetition).
- For C₇ under D₇, L is large (7⁴/14 ≈ 170 or more).
- For G₂₇ under W(E₆), L is a few dozen.

So the Gijswijt / Litjens–Polak–Schrijver block-diagonalisation keeps everything *polynomial* in n, but the degree is about L. In practice that means exact values only at **n = 4**: G₂₇⁴ has more than 3·10⁵ orbits (T1), and C₇⁴ has 35 blocks of size ≤ 1160 (gen20 estimate, about 0.4 GB).

**Recommended.**
1. Compute exact **Las₂(C₇⁴)**. It has never been done. It is also a direct upper bound on α(C₇⁴) ∈ [108, 112].
2. Compute exact **Las₂(G₂₇⁴)**. The next step ratio after 6 → 7.10 → 8.46–8.63 will indicate whether the trend continues toward 9.
3. Do **not** promise n ≥ 5.

### 1.4 The all-n criterion that is actually decidable

- **Ansatz class.** Type-symmetric product-kernel moments: y_S = Σ_c Π_j φ_c(S_j), with finitely many signed channels c and local functions φ_c on configurations of ≤ 4 points of G₂₇. Mixed pairs are mandatory by S40-1.
- **Why G₂₇ is tractable.** Every Fourier/eigen-block is indexed by a type τ = (n₁, n₆, n₂₀)/n in the 2-simplex, because there are only 3 eigenspaces per coordinate (C₇ needs 4). The PSD conditions become a large-deviation exponent Λ(τ) on that 2-simplex.
- **Criterion within the class.** Rate 9 is reached iff sup_τ Λ(τ) ≤ 0 with value exponent ln 9.
- **Warning 1.** If no kernel in the class works, that is evidence for the (U)-side, not a proof.
- **Warning 2.** T1-1 already shows the gen20 pairwise architecture explodes on G₂₇: |r₁â| = 2 on V₆, and the V-diagram base B(G₂₇) = 117 = 13ϑ. The class must contain genuine 3- and 4-point channels from the start.

**Decision rules.**
- Las₂(G₂₇⁴) step ratio ≥ 8.9 *and* an ansatz with sup Λ ≤ 0 ⇒ accept Conj L∞ on G₂₇. Pivot every upper-bound effort for C₇ off fixed-level SOS.
- Step ratio stalls *and* every mixed-kernel class has sup Λ > 0 ⇒ extract the maximising τ\* as the support of a candidate all-n dual, and transplant it to C₇ using the 4-type simplex.

---

## 2. Move 2 — Non-submodular cracks

### 2.1 Lemma S40-3 (the ±1 ℓ_p sector is sealed; PROVED)

**Setup.** A ±1 contractive rank-1 projection on ℓ_p^d is P_v x = (⟨σ_v, x⟩/|S_v|)·σ_v, where σ_v ∈ {0, ±1}^d has support S_v. Its norming functional is σ_v/|S_v| for *every* p.

**Observation.** These maps are exactly the **Euclidean orthogonal projections** onto span(σ_v). Moreover P_uP_v = 0 iff ⟨σ_u, σ_v⟩ = 0. So the sector consists of ordinary orthogonal representations that happen to have ±1 entries.

**Natural functional.** F_p := min over ±1 orthogonal representations and handles d of max_v ‖d‖_p^p / ‖P_v d‖_p^p, where ‖P_v d‖_p^p = |⟨σ_v, d⟩|^p / |S_v|^{p−1}.

- **p < 2: unsound.** Take K̄₂ with σ = (1,1), (1,−1) and d = e₁. Then each ‖P_v d‖_p^p = 2^{1−p}, so F ≤ 2^{p−1} < 2 = α(K̄₂).
- **p ≥ 2: sound and ≥ ϑ.** Consider the analytic family T_z d = (p\*_v^{(1−z)/2} ⟨σ_v, d⟩ / |S_v|^{(1+z)/2})_v, where p\* is the TH-optimal weight vector.
  - At z = 0 (on ℓ₂): ‖T₀‖ ≤ ϑ^{−1/2}, by the antiblocker inequality Σ p\*_v ⟨σ̂_v, d⟩² ≤ ‖d‖²/ϑ.
  - At z = 1 (on ℓ_∞): ‖T₁‖ ≤ 1.
  - Stein interpolation at θ = 1 − 2/p gives Σ_v p\*_v ‖P_v d‖_p^p ≤ ‖d‖_p^p / ϑ.
  - Hence some v has ‖P_v d‖_p^p ≤ ‖d‖_p^p / ϑ, so **F_p ≥ ϑ**.
  - The same interpolation with p\* ≡ 1 on an independent set gives soundness. ⊠-submultiplicativity holds via tensor products of ±1 vectors. ∎

**Residual.** Non-±1 contractive projections P_v = e_v ⊗ J_p(e_v), with mutual annihilation ⟨J_p(e_u), e_v⟩ = 0 (Birkhoff–James p-orthogonality, which is not Euclidean). Neither soundness nor any bound is known. **Mandate:** define the functional, prove K̄_m soundness, and pass the C₅ / C̄₇ gates on paper before any optimiser.

### 2.2 Lemma S40-2 (idempotent dominance; PROVED, 3 lines)

> Let E be an idempotent of rank k. In an orthonormal basis adapted to ran E ⊕ (ran E)^⊥, E = [[I_k, X],[0,0]]. So the nonzero singular values of E are √(1 + σ_i(X)²) ≥ 1.
>
> Hence ψ(E) ≥ ψ(P_{ran E}) for **every monotone unitarily invariant gauge ψ** (all Schatten-p quasi-norms with p > 0, the operator norm, and Ky Fan norms). Equality holds iff E is orthogonal. ∎

**Consequence.** For any regularised functional Φ = lim inf_{E²=E} ψ(E)^{1/n} with unitarily invariant ψ, obliqueness can only *raise* ψ above the rank of its range projection. So Φ is at least the rank-based (Kaplansky / fractional Haemers) functional, which is ≥ 3.5 by CS38-Submod-Wall and D2-4.

This holds **for non-product representations too**. It closes Open Lemma S29-Tracial-Mult for the whole unitarily invariant class; T2-2(c)'s product-only echo is superseded.

**Residual.** Only basis-dependent ψ remain, such as handle functionals ⟨d, E d⟩. The Stage 39 probe of the obvious handle version gave 2.3865 > √5 on C₅, failing G1.

### 2.3 R1, stated precisely

By Strassen duality, min over tensor spectral points F of F(T) = Q̃(T). Also Θ(G) ≤ Q̃(T) for every ⊠-sound fitting tensor T. So:

> **R1 is equivalent to:** there exist a ⊠-sound fitting tensor T of C₇ and *one* tensor spectral point F with F(T) < ϑ(C₇).

What is already known:
- Support functionals and quantum functionals are ≥ H_f (Stage 34).
- Single-network F_S bounds are ≥ H_f (T2-4).
- The only live candidate is F_S evaluated on crossing sums.
- The induced graph parameter G ↦ inf_T F(T) is ⊠-submultiplicative, so it must also pass the C̄₇ gate: > 2.1099.

**Recommendation.** Park R1 unless the OpenAI preprint supplies a *computable* variational formula for F_S. Upper bounds on F_S via networks are already sealed by T2-4.

---

## 3. Move 3 — Diagonal-cube (1,1,1) stacked-A₂ sheets

This is a respectful but honest audit.

### 3.1 What is true

- **Sheets.** The sheet index s = x₁+x₂+x₃ (mod 7) partitions Z₇³ into 7 planes P + s·e, where |P| = 49.
- **Edge classes.** The 26 edge offsets split by Δs into 6 (Δs = 0), 6 + 6 (Δs = ±1), 3 + 3 (Δs = ±2) and 1 + 1 (Δs = ±3, the (1,1,1) spoke). Total 26 ✓.
- **Within a sheet** the graph is the 6-regular triangular (A₂) torus on 49 vertices ✓.
- **Continuous picture.** The cross-section of a unit cube by a plane ⊥ (1,1,1) through its centre is a regular hexagon. This is the genuine geometric picture behind the user's diagram.

### 3.2 Why neither proposed track can beat ϑ as stated

1. **Duals.** s is a group homomorphism. Delsarte / ϑ / ϑ′ bounds on the Cayley graph C₇^{⊠3m} do not depend on the choice of coordinates: every 2-point dual written in sheet coordinates is a 2-point dual on Z₇^{3m} and is ≥ ϑ^{3m}.
   - Subgroup and coset duals along the diagonals are clique-cover-type. The m diagonal lines span L_m ≅ Z₇^m, with C₇^{⊠3m}[L_m] ≅ C₇^{⊠m}. This gives α ≤ [Γ : L_m]·α(C₇^{⊠m}), i.e. rate ≤ (49·Θ)^{1/3} ≈ 5.4. That is useless.
   - Within-sheet triangles are cliques, and clique inequalities are already implied by TH.
   - A diagonal dual can only matter if it carries **≥ 3-point, non-LP** information.
2. **Primal.** Bohr / helical-lattice constructions along s are impossible: the kernel P contains the hex edges (1,−1,0), and T3-1 forces an edge-free kernel. So any helical interleaving must be **non-coset inside each sheet**.
   - The within-sheet constraint is not the binding one. Optimal codes have about 33/7 ≈ 4.7 points per sheet, against a per-sheet maximum of about 14.
   - Any finite "sheet book" (outer code on sheet labels with inner offset-avoiding sets) is a fixed-alphabet construction. By T3-5 it is capped at ϑ_w^{1/d₀}.
3. **The spoke is not unique.** The 3-cube has **4** body diagonals, (1,1,±1) and (1,−1,1) up to sign, and they are all equivalent under the sign-flip symmetry of C₇³. Any "spoke" statistic must be symmetrised over all four, or it is an artefact of the coordinates.

### 3.3 Gate G1 gives the right calibration

On C₅² the sheets are s = x₁ + x₂. The optimum I₅ = {(t, 2t)} has s = 3t, so it is a **sheet transversal**: one point per sheet, using only the |Δs| ≥ 2 offset classes between occupied sheets.

### 3.4 One cheap, genuinely unexplored diagnostic

For the champion codes (367 in d = 5 and 3,686 in d = 7, grouped into 3-coordinate blocks) and for a size-matched random-MIS null, measure:
1. the sheet-occupancy profile;
2. the usage of each Δs offset class between nearby codewords;
3. the Δs = ±3 spoke usage,

each averaged over all 4 diagonals and all block choices.

**Only if** champions differ significantly from the null (as I₅ does on C₅) should a design principle be extracted. An example would be "conflicting neighbours preferentially sit 3 sheets apart", with a rate formula then derived analytically. Otherwise, close Move 3.

---

## 4. Move 4 — T4-DenseV

### 4.1 The trap, made exact

The only transformations that preserve the ternary cube are signed permutations. Rows and columns can be permuted *independently*: Σ(PMQ) = PΣ(M) and G(PMQ) ≅ G(M).

T4-BUT therefore needs an r₂ × r₁ zero submatrix with r₁ + r₂ = r (a Frobenius–König pattern). Dense rank-1 shears M₀ + uvᵀ have generically no zero entries, so **coordinate BUT is inapplicable**. A general basis change MQ destroys T^r. So "flag-adapted BUT" in the literal sense is void.

### 4.2 Lemma S40-4 (generalized partial integration, GPI; PROVED and numerically validated)

> **Lemma.** Fix an edge-free M. Split the a-coordinates as A₁ ⊔ A₂ = [r] and, *independently*, the b-coordinates as B₁ ⊔ B₂ = [r]. Let Σ₁ := T^{A₁} + M_{·,B₁} T^{B₁} ⊂ 𝔽₇^r. Then
> ϑ′(G(M)) ≤ ϑ′(Cay(𝔽₇^r, Σ₁∖{0})) / ϑ̄^{|A₂|+|B₂|}.
>
> *Proof.* Take W = Ψ ∗ (push-forward of h₇^{⊗A₂} ⊗ h₇^{⊗B₂} under (a₂, b₂) ↦ a₂ + M_{·,B₂} b₂), where Ψ is an optimal Schrijver dual for Cay(Σ₁).
> - W(0) ≤ 1 and W ≤ 0 on Z(M), both by edge-freeness, exactly as in BUT Steps 1–2.
> - Ŵ = Ψ̂ · ĥ^{A₂} · ĥ^{B₂}(M_{·,B₂}ᵀ ·) ≥ 0.
> - Ŵ(0) = Ψ̂(0)·ϑ̄^{|A₂|+|B₂|}. ∎
>
> BUT is the special case with zero lower-left block.

**Specialisation to dense shears.** Let M = M₀ + UVᵀ with M₀ block-diagonal, rank s, and I a union of 2×2 blocks with U_{I^c} of full column rank. Then Σ₁ ⊂ 𝔽^I × im(U_{I^c}). Splitting into cosets of 𝔽^I × 0 gives
> **ϑ′(G(M)) ≤ F₀^{|I^c|} · ϑ′(Cay(𝔽₇^I, Σ₀^{V_I}))**, where Σ₀^{V_I} := {a + M₀_{II} b : a, b ∈ T^I, V_Iᵀ b = 0}.

No zero blocks are needed, and the dense U disappears entirely. The whole cost of the shear is moved into **slicing b by s linear constraints**.

**Numerical validation.** M_{H₅}^{⊕2} + uvᵀ, r = 4, 6 random dense edge-free shears: the bound is valid in 6/6 cases (exact LPs). It is weak for single-block I: one hyperplane leaves only 3 points of T². The sliced/unsliced ratios at r₁ = 2 were 1.57, 2.45 and 5.22, all **< 7**.

### 4.3 The single remaining lemma (OPEN, well-posed)

> **Sliced-Cube Lovász Lemma (SCL).** For block-diagonal edge-free M₀ (2×2 blocks) and any V ∈ 𝔽₇^{r₁×s}, the sliced Cayley graph satisfies ϑ′(Cay(𝔽₇^{r₁}, Σ₀^V(M₀)∖0)) ≤ 7^{cs} · ϑ′(G(M₀)).

**Payoff.** With c = 1 and I^c a single block:
- ϑ′(G(M)) ≤ F₀²·7^s·ϑ̄^{t−1} = F₀^r · 7^s · 0.85336^{t−1}.
- This is below F₀^r for s < 0.0407r.
- That closes DenseV on that range. The interval s ∈ [0.0407r, 0.0993r) needs c < 1 or larger I^c.

**Route.** A T4-RankStab-style coset argument on the *primal* side: colour hole-cliques by the 7^s values of Vᵀb.

**Caveat.** The representation b of a difference is not unique, so a direct colouring fails. A dual "lifting" through auxiliary s coordinates is the cleaner attempt.

### 4.4 S26-C13-1 recheck

Recompute its thresholds with the corrected rk(M − PΣ) ≥ r(1 − log₇ϑ) = 0.3837r. The claimed ⌈r log₇3⌉ is false (Stage 39 F10). Also state explicitly which region of Δ₂ each tool covers (Tool A-1 / g₅, S26-C13, T4-BUT). The T4 dossier lists DenseV as open for s < 0.0993r while also claiming a g₅ shortcut for s < 0.0947r; the two claims must be reconciled by region.

---

## 5. Priorities

1. **Move 1**
   - Exact Las₂(G₂₇⁴) and Las₂(C₇⁴).
   - Construct the G₂₇ mixed-kernel ansatz on the 3-type simplex, respecting S40-1 (κ ≥ 0.08).
2. **Move 4**
   - Attack SCL (GPI is proved).
   - Recheck S26-C13-1.
3. **Move 3**
   - One symmetrised diagnostic against a random-MIS null. Close it if there is no signal.
4. **Move 2**
   - Done except the Birkhoff–James ℓ_p residual (definition first) and R1 (parked).
