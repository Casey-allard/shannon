# Stage 39 Phase 3 — Audit A: Line-by-Line Proof Audit & Counterexample Hunt (Targets T1–T4)

**Auditor:** `adversarial-repair` (Claude Opus 5.5 High) · **Assignment:** board #761 · **Companion:** Audit B (`cross-field-synth`, numerical replay)
**Corridor:** 3.2588407547 ≤ Θ(C₇) ≤ ϑ = 3.3176672074. **No Phase-1 result moves it. Confirmed.**

**Method.**
- Every theorem in T1–T4 was re-derived from first principles.
- I wrote independent inline probes, CPU only, none longer than 3 minutes, with no files written and zero code shared with `phase1_targets/`.
- I ran one literature check, on the status of Schrijver's ϑ′.

**Independent probes.**
- T1-3 polytope minimum: min r₁³ (â₁²(0))² = **1.539628** on the slice θ ≥ 3.2588407547, and θ_crit = **3.073669**. These agree with the dossier's 1.539613 and 3.073675 to within 2·10⁻⁵ (grid resolution).
- T4 "pigeonhole rank" claim: **refuted at r = 2** (§4.1).
- BUT corollary at δ = ½: the rate is **3.26655**, not 3.26835.
- ℓ_p support-disjointness: **refuted** by an explicit construction (§2.4).

---

## 0. Verdict Table

| Theorem | Verdict | Reason |
|---|---|---|
| **T1-1** r₁â_G(ξ) = 1 − λ_ξ(X_G) | **VERIFIED** (trivial) | Follows from J's spectrum. The G₂₇ spectrum (9, 3, 0 on V₁, V₆, V₂₀) and C₉'s λ = 2.3199 were checked. |
| **T1-2** Krein J₇ "obstruction" | **VERIFIED (factorization) / HEURISTIC (obstruction)** | K = (I−A)/6 has eigenvalues −3/2, 0, 1, hence signature (6,1) and rank 7 ✓. The claim that "negative cross-squares prevent degree-4 SOS" is an explanation, not a proof. The only rigorous content is the numeric fact Las₂⁺(G₂₇³) ≥ 360.78 > 343. |
| **T1-3** Λ curves and **POLYTOPE-SEAL** | **VERIFIED WITH SCOPE NOTE** | Numbers reproduced. Scope: the seal covers 1-D-product 3-point kernels built on a 2-point prefix X; it does not cover Las₂. |
| **T1-4** Ω_low collapse vs zero-mode cube | **NUMERIC** (labelled [PROVED]) | The general claim "cannot certify ϑⁿ once n ≥ k₀+2" is shown on one instance (C₅³) only. |
| **T1-5** k_ne = 1 localisation | **VERIFIED** (0 % mixed-edge identity is trivial) / **NUMERIC** (94.8 %) | |
| **T1-6 OR-SEAL** | **VERIFIED — the most important result of Stage 39** | All six lines check out (§1.1). |
| **T1-7** blow-up "ceiling" + S65-cascade | **VERIFIED**; relabel the ceiling as a *rate-preserving reduction*, not a seal | The clique blow-up invariance of Las_k was checked via the aggregation congruence. The cascade's four-point argument was checked coordinate by coordinate. |
| **CS39-T2-1** Ω_{k,π} ≥ ϑ | **VERIFIED** | b ∈ TH(Ḡ) holds for subspace representations (Bessel argument on w_v⊗P_v x). Antiblocker step correct. |
| **CS39-T2-2(a)** shear / Kempf–Ness | **PARTIAL** | The 2t² shear blow-up is correct. The step "Kempf–Ness forces P_v = P_v*" holds only for the K̄₂ pair. In general Kempf–Ness yields the balanced moment map Σ_v[P_v, P_v*] = 0, not orthogonality. |
| **CS39-T2-2(b)** Schur–Weyl | **VERIFIED WITH PRECISION** | Rank-only functionals fall to the Submod-Wall. |
| **CS39-T2-2(c)** parity echo | **VERIFIED (computation) / PARTIAL (claim)** | E_even = ½(I + R^{⊗n}) and σ± = √(1+t²) ± t are exact. But it penalises *product* oblique representations on K̄₂^{⊠n} only. "Closes S29-Tracial-Mult for all graphs" does not follow: non-product representations on C₇^{⊠n} are unaddressed. |
| **CS39-T2-3** wire restriction | **VERIFIED** (A38-1-type generic diagonal) | |
| **CS39-T2-4** single-network Crofton | **VERIFIED as stated; the table's "F_S SEALED ≥ 3.5" is OVERSTATED** | It bounds network-certified upper bounds only. F_S(T) itself is bounded below only by T2-3's minrk^{‖x_i−x_j‖/W(S)}, so R1 is wider than "sums only". |
| **CS39-T2-5(a)** Ando ℓ_p | **GAP / REFUTED STEP** | The support-disjointness claim is false (§2.4). The "valuation" is never defined. |
| **CS39-T2-5(b)** ‖DMD⁻¹‖_{p→p} ≥ ϑ′ | **VERIFIED** | Soundness via principal J-blocks is also fine. |
| **CS39-T2-6(a,b)** cones | **VERIFIED** | Moreau step and pairing with Schrijver X* checked. |
| **CS39-T2-7(a)** Δ_s(m+1) ≤ T_G^{(s)} | **VERIFIED** | All five tuple cases checked on C₇ with I = {0,2,4}, (u,v) = (6,5), (x,y) = (0,4). |
| **CS39-T2-7(b)** C₅ minimal-flattening rigidity | **VERIFIED** | All three collinearity cases checked, including the dual-basis independence in Case 3. |
| **T3-1** Bohr reduction | **VERIFIED** (elementary: a coset union of ker φ) | |
| **T3-2** cyclotomic Weyl rates | **UNCLEAR MODEL — not auditable as stated** (§3.1) | |
| **T3-3** q/3 alteration | **VERIFIED** for alteration arguments | P_quant integral = 3 ✓. Siegel mean ✓. A bound on the *true* α of the induced graph on a random L is plausible but not proved. |
| **T3-4** B₅ quantisation | **NUMERIC**; the "ϑ-approaching family must shell-concentrate" synthesis is **HEURISTIC** | |
| **T3-5** quotient-automaton ceiling | **VERIFIED for ϑ_w; the ϑ′_w link is INVALID** (§3.2) | |
| **T3-6** H₁₉ / zsym audit | **NUMERIC** (Audit B replays) | Reported "ϑ′_w headroom" values are **not** certified asymptotic ceilings; use ϑ_w^{1/d₀} (H₁₉: 3.259844). |
| **T3-7** MAX_THETA dual | **VERIFIED in method** | Any edge-supported B gives ϑ ≤ λ_max(J+B). Numbers pending Audit B. |
| **T4-1** RankStab + g⋆ constant | **VERIFIED**; contains one **false side-claim** (§4.1) | |
| **T4-2** GL₂ ±3-projection dichotomy | **VERIFIED** | The closed-form dual Ψ̂(0) = 49/ϑ̄ and the hole-pair primal value ϑ̄ were checked. The census was reproduced in Stage 38. ⇒ Every 2×2 block-diagonal M₀ is capped at 7^{3/5}. |
| **T4-3** LP_tile collapse | **VERIFIED** given Stage 31's LP_tile constraint form | Load Σ f₀ g₀ ≤ ϑ̄^{−4t}·ϑ̄^{4t} = 1. |
| **T4-4 (BUT)** | **VERIFIED — genuinely new** (§4.2) | |
| **Cor T4-SparseCol** | **VERIFIED**, with a numeric slip | At δ = ½ the rate is 3.26655 (not 3.26835). |
| **T4-5, T4-6** | **VERIFIED** (T4-5 is trivial; T4-6 is a numeric falsification of a conjecture nobody held as proved) | |
| **T4-7** scope | **VERIFIED** | C₅ gate exact (F₀(C₅) = 1). The NL-1 and lattice walls are correctly stated. |

---

## 1. Target 1

### 1.1 T1-6 (OR-SEAL): every line checked

1. **Step 1.** Suppose y₂(u,v) = 0 on an OR-edge. Then the diagonal entry of row {u,v} of M₂ is 0, and PSD forces the whole row to vanish. Every y_S with S ⊇ {u,v} and |S| ≤ 4 equals {u,v} ∪ T for some |T| ≤ 2, so it appears in that row and is 0 ✓. Hence y is Las₂-feasible on G^{*n}.
2. **Steps 2–3.** The non-neighbourhood of w in G^{*n} is the product set Π_j({w_j} ∪ N_Ḡ(w_j)) ✓. On the principal block {x_w} ∪ {x_w x_z}, the idempotent identities give diag = r. The entry Ỹ_{zz′} = y₃(w,z,z′)/y₁(w) vanishes on edges of H_w: for G^{⊠n}-edges by the ideal, for OR-edges by Step 1 ✓.
3. **Step 4.** [[1, r^T],[r, Ỹ]] ⪰ 0 with diag Ỹ = r and Ỹ_E = 0 is exactly the theta-body description of TH(H_w), so 1^T r ≤ ϑ(H_w) ✓. No sign constraint is needed ✓. ϑ(F₁*F₂) ≤ ϑ(F₁⊠F₂) = ϑ(F₁)ϑ(F₂), because adding edges cannot increase ϑ ✓.
4. **Step 5.** Cauchy–Schwarz on the degree-1 block gives (1^T y₁)² ≤ 1^T Y₂ 1 ✓.
5. **Bases.**
   - C₇: K₁ ⊔ P₄, so ϑ = 3 ✓.
   - C₅: K₁ ⊔ K₂, so ϑ = 2 ✓.
   - G₂₇: the induced graph on the 16 non-neighbours is the complement of the Schläfli local graph SRG(16,10,6,6), i.e. Clebsch SRG(16,5,0,2). Hoffman gives 16·3/8 = 6, so ϑ = 7 ✓.

> **Lemma A39-1 (consequence; proved by T1-6).**
> - **Statement.** On C₇, every Las₂ point whose y₂ vanishes on all pairs having some coordinate at difference ±1 has value ≤ 3ⁿ. Since 3 < Θ(C₇), every Lovász-shaped 2-point prefix (Y₁^{⊗n}, any rescaling of it, #751's Y_{n,2}) is incompatible with Las₂ at any rate in the corridor.
> - **Consequence for past work.** The gen18–gen20 primal programme fixed y₂ to a rescaled Lovász kernel, so its global rate was capped at 3 from the start. The headline "1 − 778e^{−0.0102n} of blocks closed at 100 % of ϑ" (S62) **has no bearing on the rate**: global feasibility forces λ ≤ (3/ϑ)ⁿ. gen20 S63's analytic 2.70 < 3 is consistent with this.
> - **Corollary for the (B)-side of Q1.** Any primal with Q1 = ϑ must place y₂-mass on **mixed pairs**: at least one coordinate edge-adjacent (±1) and at least one coordinate a non-edge. Stage 35's G_flat does this (1 − η^{⊗n} ≠ 0 there) but dies at Las₂ (D1-1).
> - **G₂₇ curiosity.** A Lovász-shaped prefix on G₂₇ is capped at exactly the Haemers value 7ⁿ.

### 1.2 Remaining T1 items

- **T1-7.** Las_k(G_{n,r}) ≤ Las_k(G^{⊠(n−r+1)}).
  - The containment K_N^{⊠(r−1)} ⊠ G^{⊠(n−r+1)} ⊆ G_{n,r} is correct (k_ne ≤ r−1).
  - Las_k of a clique blow-up equals Las_k of the base graph: the aggregation y′ = Pᵀ-congruence preserves PSD, and lifts that disagree inside a clique vanish.
  - This shows that row deletion costs O(1) letters and **does not change the rate question**. It is a reduction, not a seal.
  - The S65-cascade four-point argument is correct: each coordinate j ≤ r needs {0, u_j, t_j, t_j+u_j} to be a 4-independent set in C_p, which is impossible.
- **T1-2 trajectory.** On G₂₇, the step ratios 6 → 7.104 → [8.46, 8.63] are trend evidence for Conj L∞ only. They are consistent both with a rate of 9 and with a limit near 8.8.

---

## 2. Target 2

### 2.1 What holds

- **T2-1.** The bound holds for orthogonal-subspace representations. Key step: Σ_v (dᵀw_v)²‖P_v x‖² ≤ 1, because the vectors {w_v ⊗ P_v x} are pairwise orthogonal for every pair (w orthogonal on edges, P orthogonal on non-edges).
- **T2-5(b).** The real-part contraction step is fine.
- **T2-6.** Both parts are fine.
- **T2-7(a,b).** Both are fine; these are clean, correct pieces of algebra.
- **T2-3 and T2-4.** Correct as stated.

### 2.2 T2-2: two overreaches

- **(a) Kempf–Ness.** At a minimum of Σ_v‖gP_vg⁻¹‖² over GL_d/U(d), the moment map vanishes: Σ_v[P_v, P_v*] = 0. For the K̄₂ pair P₁ + P₂ = I this forces normality, hence orthogonality. For a general family with only P_uP_v = 0 on non-edges it does **not**: balanced non-normal families exist. The claimed route to "#751 g = I gate + T2-1" is therefore unproved beyond K̄₂.
- **(c) Parity echo.** The algebra is exact. But the bound penalises representations of the form P^{⊗n} on K̄₂^{⊠n}. A Stage-29-type functional on C₇^{⊠n} optimises over all oblique representations of the product graph, including non-product ones, so obliqueness could still pay off there.
- **Repair.** State (c) as "no *product* oblique family is K̄₂-calibrated". The general Open Lemma S29-Tracial-Mult stays **OPEN**.

### 2.3 T2-3/4 scope

T2-4 lower-bounds H(N) for every network N realising T. That bounds the *network upper bounds* on F_S(T), not F_S(T) itself. Without a matching lower bound F_S(T) ≥ H_f, the master table's "SEALED ≥ 3.5" for F_S is too strong. The honest status: F_S(T) ≥ minrk^{‖x_i−x_j‖/W(S)} (T2-3), and the rest is open, with R1 as the stated crack.

### 2.4 T2-5(a): counterexample to the support-disjointness step

**Construction.** On ℓ_p², take e_u = (1,1) and e_v = (1,−1), and let P_u = e_u φ_uᵀ and P_v = e_v φ_vᵀ, with φ_u = (½, ½) and φ_v = (½, −½).

**Properties.**
- Both are contractive for every p ≥ 1, by the power-mean inequality |x₁ ± x₂|·2^{1/p−1} ≤ ‖x‖_p.
- They are idempotent.
- P_uP_v = P_vP_u = 0.
- Yet supp(P_u) = supp(P_v) = {1,2}.

**Diagnosis.** The step "a common coordinate yields a nonzero coupling on the positive-amplitude support" ignores sign cancellation. ℓ_p-contractive rank-1 projections onto ±1 vectors are exactly **±1-valued orthogonal representations** (Hadamard-type). That sector is untested, and the "valuation counting projected coordinate mass" is not defined.

**Verdict.** [GAP]. Repair: define the functional, then treat the ±1 orthogonal-representation sector separately (it likely reduces to ϑ via T2-1, but that needs proof).

---

## 3. Target 3

### 3.1 T3-2: the model is not well-defined as written

The dossier maps the asymptotic density ρ of a unit-cube Meyer-set packing in ℝ^{d_phys} to a C_q rate R_eff = (q/2)ρ^{1/d_phys}. But unit cubes **tile** ℝ^d (ρ = 1), giving R_eff = q/2 for free. On C₅ with d_phys = 1 this would even exceed √5.

So the meaningful constraint must be compatibility with the (q/2)ℤⁿ torus periodicity (or an n-fold product structure), and that constraint is neither stated nor proved. The negative numbers (2.711 and 2.024 on C₇) cannot be audited as statements about Θ.

**Verdict.** UNCLEAR. **Repair:** define the packing in T_{q/2}^n explicitly (e.g. the m-fold product with coupled rational convergents) and prove the density-to-rate map.

### 3.2 T3-5/T3-6: the ϑ′ link is invalid

The chain ρ(T)^{1/d₀} ≤ Θ_w(G₀)^{1/d₀} ≤ **ϑ′_w(G₀)^{1/d₀}** ≤ ϑ_w(G₀)^{1/d₀} uses "Schrijver ⊠-multiplicativity". But **Schrijver's ϑ′ is not ⊠-submultiplicative in general**: Sason (2024–25) exhibited a 32-vertex Tanner graph with ϑ′(G) < Θ(G).

The first and last inequalities hold, since ϑ is multiplicative. The middle one is unjustified.

**Consequences.**
- T3-6's ϑ′_w "headroom" figures (3.259394, 3.259646, 3.260016) are not certified asymptotic ceilings.
- The valid ceilings are the ϑ_w^{1/d₀} values: H₁₉ 3.259844, zsym2 3.260016 (there ϑ = ϑ′).
- The conclusion "fixed books ≤ ~3.2600" survives.

**Fix.** Delete ϑ′_w from the chain. Note that ϑ′(C_q^{⊠n}) = ϑ(C_q)ⁿ holds for the specific reason that the optimal primal is nonnegative, so T2-5(b) and T2-6(b) are unaffected.

---

## 4. Target 4

### 4.1 False side-claim in T4-1(2)

The dossier claims that every edge-free M satisfies min_{P,Σ} rk(M − PΣ) ≥ ⌈r log₇3⌉ "by pigeonhole on {0,1}^r".

**Counterexample.** M = [[0,2],[2,2]] ∈ GL₂(𝔽₇) is edge-free, but rk(M − PΣ) = 1 < 2 = ⌈2 log₇3⌉ for some signed permutation PΣ. Found by exhaustive search over all 904 edge-free M ∈ GL₂(𝔽₇).

**What the correct bounds are.**
- Pigeonhole on binary vectors gives ⌈r log₇2⌉ (0.356r).
- The Lovász bound on ker(M−PΣ), a ternary-avoiding code, gives ≥ r(1 − log₇ϑ) = 0.3837r.
- No bound of 0.5646r holds: an H₅-type kernel of dimension about 0.6r is allowed.

**Consequence.** The parenthetical justification that "S26-C13-1 covers all s on 88.24 % of Δ₂" must be rechecked against the correct 0.3837r (Stage 26 is read-only; flagged).

### 4.2 T4-4 (BUT): every line checked

1. **W(0,0) ≤ 1.** A nonzero (a₂,b₂) with a₂ + M₂₂b₂ = 0 and −Δ₁₂b₂ ∈ Σ(M₁₁) would give a ternary (a,b) ≠ 0 with a + Mb = 0, contradicting edge-freeness ✓.
2. **W ≤ 0 on Z(M).** If z₁ − Δ₁₂b₂ = a₁ + M₁₁b₁, then (z₁,z₂) = (a₁,a₂) + M(b₁,b₂) ∈ Σ(M) ✓.
3. **Ŵ ≥ 0.** Ŵ(ξ) = Ψ̂(ξ₁)·ĥ^{⊗r₂}(ξ₂)·ĥ^{⊗r₂}(M₂₂ᵀξ₂ + Δ₁₂ᵀξ₁) ≥ 0 ✓ (W is symmetric, so everything is real).
4. **Value.** Ŵ(0) = (7^{r₁}/ϑ′(G(M₁₁)))·ϑ̄^{2r₂}. Weak duality then gives ϑ′(G(M)) ≤ ϑ′(G(M₁₁))·F₀^{r₂} ✓.

The theorem uses edge-freeness of M only; M₂₂ need not be edge-free ✓. SparseCol: a simultaneous block permutation of rows and columns keeps M₀ block-diagonal, and clean column blocks give a zero lower-left block ✓.

This is a correct, new, sharp theorem. With T4-2 it closes every perturbation of a 2×2-block-diagonal M₀ that leaves a positive fraction of column blocks untouched.

### 4.3 What remains open

**Open Lemma T4-DenseV** is correctly isolated: dense-V rank-s shears with 0 < s < 0.0993r, plus general non-block matrices with E₂ ≥ 1.

**Suggested angle.** A BUT-type convolution dual along a **flag** adapted to im(U) rather than to coordinate blocks. M = M₀ + UVᵀ is block-triangular in a basis where im(U) is an invariant-complement direction. The obstruction is that this basis change does not preserve the ternary cube T^r.

---

## 5. Fix List

| # | Item | Fix |
|---|---|---|
| F1 | T1-4 | Relabel the general claim as NUMERIC (shown on C₅³ only). |
| F2 | T1-7 | Call the "ceiling" a rate-preserving reduction. |
| F3 | T1-2 | Relabel the "Krein obstruction" as a heuristic explanation; only the numbers are rigorous. |
| F4 | T2-2(a) | Kempf–Ness gives Σ[P_v,P_v*] = 0, not orthogonality, beyond K̄₂. |
| F5 | T2-2(c) | Restrict the claim to product oblique representations; S29-Tracial-Mult stays OPEN. |
| F6 | T2 table / T2-4 | "F_S SEALED ≥ 3.5" → "network-certified bounds ≥ H_f; F_S(T) ≥ minrk^{‖x_i−x_j‖/W}". |
| F7 | T2-5(a) | Support-disjointness is false (±1 counterexample). Define the valuation; treat the ±1 orthogonal-representation sector separately. |
| F8 | T3-2 | State and prove the map from Meyer-set density to Θ rate on T_{q/2}^n. |
| F9 | T3-5, T3-6 | Remove ϑ′_w from the asymptotic chain (Sason: ϑ′ is not ⊠-submultiplicative). Report ϑ_w^{1/d₀}. |
| F10 | T4-1(2) | ⌈r log₇3⌉ is false (counterexample at r = 2). The correct bound is ≥ 0.3837r. Recheck the S26-C13-1 dependency. |
| F11 | Cor T4-SparseCol | At δ = ½ the rate is 3.26655. |

---

## 6. Post-Stage-39 Strategic Synthesis (39 stages)

**What Stage 39 genuinely settled.**
1. **Lovász-shaped Las₂ primals are dead at rate 3** (A39-1, from T1-6). The upper-bound relaxation question Q1 now lives entirely on **mixed-pair-supported** degree-4 moment sequences. No such all-n construction exists yet, and neither does any all-n dual.
2. **Every tested functional family collapses to ϑ, H_f, or χ̄_f.** That covers orthogonal and obtuse Hilbert families, tracial and rank families, cone families, and single-network Euclidean prices.
   - Open items that remain: T2-2(c) general case, the ±1 ℓ_p sector, and F_S below network bounds (R1–R3).
3. **Θ_lin.** Block-diagonal and column-sparse perturbations are closed (T4-2, T4-BUT). Exactly one analytic gap remains, T4-DenseV. Θ_lin is still a landmark, not North-Star progress.
4. **Primal.** No mechanism with a rate approaching ϑ exists. Fixed books are capped at ϑ_w^{1/d₀} ≤ 3.2600 (with the ϑ′ link removed).

**Sharpest Stage-40 move.** Build the first **mixed-pair Las₂ primal family on G₂₇^{⊠n}** and push it toward rate 9.
- **Why G₂₇.**
  - G₂₇ has a 2-class Bose–Mesner algebra, so the n-fold product algebra is a tensor power of a 3-dimensional algebra. A type-symmetric ansatz with weight on mixed (edge, non-edge) coordinate pairs reduces to a polynomial-size LMI family in the type variables.
  - Θ(G₂₇) ≤ 7 is *known*.
- **If the family reaches 9^{n(1−o(1))}:** fixed-level Lasserre provably cannot see a proven capacity gap (Conj L∞ at k = 2 on G₂₇). That justifies abandoning SOS-based upper bounds for C₇ and concentrating on R1–R3.
- **If it stalls below 9 and the dual becomes all-n:** that is the first Lasserre gap detector and the template for a C₇ (U)-certificate.
- **Either way the answer is decisive.** It is cheaper than C₇ (no 4-class distance structure), and it uses the one structural fact Stage 39 proved: mixed pairs are mandatory.
- **Second priority:** T4-DenseV, via flag-adapted BUT duals (§4.3).
