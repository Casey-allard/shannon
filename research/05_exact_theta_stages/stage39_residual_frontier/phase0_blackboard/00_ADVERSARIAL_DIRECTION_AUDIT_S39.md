# Stage 39 Beat 0A — Adversarial Direction, Sprawl & Engineering Audit of Targets 1–4

**Author:** `adversarial-repair` (Claude Opus 5.5 High) · **Assignment:** board #741 · **Companion:** [00_HISTORY_CHECK_STAGE39.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase0_blackboard/00_HISTORY_CHECK_STAGE39.md) (#742)

**Single goal:** exact Θ(C₇). Corridor: 3.2588407547 ≤ Θ ≤ ϑ = 3.3176672074.

For each target, the test is whether it can *decide* "Θ < ϑ" or "Θ = ϑ", or else bring us measurably closer to deciding it.

**Probes.** All inline, CPU only, each under 10 s, no files written:
- the Target 4 adversary-class census (§4.2);
- constant checks.

---

## 0. Executive Verdicts

| Target | Can it decide the North Star? | Verdict | Sharpest Stage-39 deliverable |
|---|---|---|---|
| **T1: Las₂ rate (Q1)** | **Only one outcome is decisive.** A dual certificate with rate < ϑ would prove Θ < ϑ. A primal construction at ϑ only seals Las₂. | **Primary upper-bound track, but reframed.** 38 stages invested only on the side that can never prove anything about Θ. | (a) Correct the Q1 interval. (b) Test **Conj L∞** on G₂₇, where a gap is known to exist. (c) Run the S65(b) co-designed-prefix seal attempt, labelled as a seal. |
| **T2: new spectral points** | Yes, in principle. Any spectral point F with F(C₇) < ϑ decides Θ < ϑ. | **Definition-first, with cheap gates before any optimiser.** The claim in #742 that k=4 Krein boosts cancel is **false for the D2-2b construction** (§2.2). | Lemma S39-K (boost-weight lemma), plus the complement-sacrifice gate applied as a test. |
| **T3: primal** | **No.** The headroom of every known book is ≤ 3.2600, i.e. ≤ 2 % of the gap. Only a ϑ-approaching family decides anything. | **Minimal allocation.** A finite d counts only above the C23 thresholds. | One mechanism whose rate is analytic in a parameter (so its limit is computable), with Gate G1 and a null model. α(C₇⁵[H]) has low value. |
| **T4: Θ_lin < ϑ** | **No.** Θ_lin ≤ Θ, and nonlinear codes already beat every known linear code (3.2588 > 3.2141). Only the conditional NL-1 lift touches Θ. | **Landmark sub-problem; label it so.** | **Lemma S39-R** (rank-robustness of spectral collisions, proved) identifies the true worst-case adversary: block-diagonal plus low-rank shear. The S26-C8-5 kill must be made robust to it. |

---

## 1. Target 1: Las₂(C₇ⁿ) rate (Q1)

### 1.1 Correction C1: the Q1 interval is wrong in STAGE38 and in #742

Las₂ and Las₂⁺ are relaxations, so the indicator moment vector of any independent set is feasible. That gives Las₂⁺(C₇ⁿ) ≥ α(C₇ⁿ).

Supermultiplicativity (S58(a)′) makes lim Las₂⁺(C₇ⁿ)^{1/n} = sup_n Las₂⁺(C₇ⁿ)^{1/n} by Fekete. Since sup_n α(C₇ⁿ)^{1/n} = Θ, the limit is at least Θ ≥ **3.2588407547**.

> **Q1 ∈ [Θ, ϑ] ⊆ [3.2588407547, 3.3176672074]**, not [3.23956693, ϑ].

**Consequence.** Every primal floor-raising push with a target below ϑ is **vacuous**. That includes the gen20 G20-S1(1–3) "push past 3.258839" goals and the S66 floor. Real codes already imply such floors. A primal Las₂ point matters only if it reaches **exactly ϑ** asymptotically, and then it *seals* Las₂.

### 1.2 The asymmetry nobody named

- **Outcome (B), Q1 = ϑ, proved by a primal construction:** says nothing about Θ. It is a seal, which redirects effort.
- **Outcome (U), Q1 < ϑ, proved by an all-n degree-4 SOS dual:** proves Θ < ϑ. Decisive.
- **Where the effort went:** gen18–gen20 and Stage 38 D1 are 100 % primal machinery, i.e. (B). No all-n dual candidate has ever been written down.
- **Implication:** even complete success on Ω_low via S62/S65(b) delivers only (B).

### 1.3 Conjecture L∞ and the Haemers calibration gate (G₂₇)

> **Conj L∞ (stated here as the decisive structural question).** For every graph G and every fixed k, lim_n Las_k(G^{⊠n})^{1/n} = ϑ(G).

**Evidence.**
1. On C₅ it holds trivially, since Las_k ≥ α = √5ⁿ for even n.
2. On G₂₇ (Stage 34; Haemers: Θ ≤ 7 < 9 = ϑ), Las₂(G₂₇³) ≥ 356.24 > 7³ gives a Las₂ rate **≥ 7.0889 > 7 ≥ Θ(G₂₇)**. So Las₂ is *already proved* not Θ-tight on the canonical gap graph, and it loses to a rank argument.
3. The Gibbs-flat ansatz dies on C₅ as on C₇ (A38-2), so ansatz deaths carry no information here.

**Why G₂₇ comes first.**
- It is the only graph where we *know* Θ < ϑ.
- If the Las₂ rate on G₂₇ equals 9, fixed-level Lasserre is blind to a known capacity gap. Q1 = ϑ then becomes the default expectation, and upper-bound resources should pivot to non-SOS objects (T2).
- If the rate is below 9, Lasserre can detect gaps, and the G₂₇ dual certificate becomes the template for C₇.
- Either answer is more informative than the C₇ Ω_low patchwork.
- The machinery exists: W(E₆) ≀ S₃ compression to 5,195 orbits (Stage 34).

**Concrete Stage-39 tasks for T1.**
- **(i)** Push the Las₂(G₂₇ⁿ) per-letter sequence: n = 2 gives 42.62 (6.528 per letter), n = 3 gives ≥ 356.24 (7.089). Get the n = 3 dual value and attempt n = 4 via orbit compression. Fit the trend toward 9 versus a limit below 9.
- **(ii)** Attempt a **general** proof of Conj L∞ at k = 2 that uses only an optimal orthonormal representation. A general theorem would close T1 for every fixed k at once, and would be a clean, publishable structural result.
- **(iii)** In parallel, the S65(b) seal attempt on C₇ as described in #742: a co-designed (y₂, y₃) prefix supported on k_ne ≥ 2, plus gen20 high-weight machinery. Label it **seal**, not progress toward Θ < ϑ.

### 1.4 What an (U)-side certificate must look like (so nobody builds the wrong thing)

- **Gate G1 is automatic for duals.** Soundness forces ≥ √5ⁿ on C₅. The C₅/C₇ asymmetry must therefore enter through a mechanism that is *inactive* on C₅. The only known C₇-specific Las₂ phenomenon is the S65(d) low-weight demand base: **1.772062 on C₇ versus 0.969194 on C₅**.
- **The low-weight sector costs exponentially.** On (0,…,0,1) with the Lovász prefix, the demand grows like 1.772ⁿ. So the Ω_low infeasibility is *not* a constant-factor boundary effect, and a dual living on low-weight / atypical-type blocks is the only plausible (U) shape. S62 already makes the Lovász-rate prefix feasible on 1 − 778e^{−0.0102n} of blocks.
- **The object to compute** is the type-resolved Schur growth exponent Λ(ω): the worst exponential growth rate of the PSD defect on blocks whose fraction of nonzero frequency coordinates is ω.
  - Q1 = ϑ holds if some prefix makes Λ(ω) ≤ 0 for all ω.
  - Q1 < ϑ requires that, for every prefix, some ω has Λ(ω) > 0.
  - This is a 1-parameter large-deviation problem. It replaces the 778-term block patchwork with a single curve.

### 1.5 If Las₂ seals at ϑ: the next object

Do **not** default to Las₃ or even-6-body. If Conj L∞ holds, every fixed level is blind. Evidence so far: Las₃⁺(C₇²) = 10 and Las₃⁺(C₇³) ≤ 34.19 are finite-n numbers with no rate implication.

The only Lasserre-type object that could still beat ϑ is a growing-level relaxation, level k(n) → ∞. For that object the A38-2 lesson applies: primal ansatz deaths prove nothing, and only an explicit dual counts.

---

## 2. Target 2: new spectral points / non-PSD functionals

### 2.1 The complement-sacrifice gate as a test (W32.3, made operational)

Take any sound, ⊠-submultiplicative F. The diagonal of C₇ ⊠ C̄₇ is independent, so 7 ≤ F(C₇)·F(C̄₇).

> **Corollary (5 lines).** If F ≤ ϑ on C̄₇ (in particular, if F is any refinement of ϑ: Schrijver-type extra constraints, or a min-formulation that contains the Euclidean case J = I), then F(C₇) ≥ 7/ϑ(C̄₇) = ϑ(C₇).
>
> **Hence every Target-2 candidate must report F(C̄₇) > 2.1099164 *before* C₇.** Concretely, F(C₇) ≤ 3.30 needs F(C̄₇) ≥ 2.1212, and F(C₇) ≤ 3.28 needs F(C̄₇) ≥ 2.1341.

**K̄_m superadditivity** (F(K̄_m) ≥ m) and **C₅ = √5** complete the minimum calibration set. **Mandate:** no optimiser on C₇ until a candidate passes all three gates on paper.

### 2.2 Correction C2: the "k = 4 Krein boosts cancel" claim in #742 is false as stated (Lemma S39-K, proved)

**Setup.** In D2-2b's null frame, ũ = (eᵗa + e^{−t}b)/√2 and ṽ = (eᵗa − e^{−t}b)/√2. Here a and b are J-null (⟨a, Ja⟩ = ⟨b, Jb⟩ = 0, with J swapping them), and the boost acts as a ↦ eᵗa, b ↦ e^{−t}b.

> **Lemma S39-K.**
> **(i)** For every symmetric multilinear X of order k, X(ũ,…,ũ) − X(ṽ,…,ṽ) has leading term ∝ e^{(k−2)t}, coming from the terms with exactly one b factor. It is boost-invariant **only for k = 2**. At k = 4 it grows like **e^{2t}**, which is worse than k = 3 (eᵗ).
> **(ii)** Under Euclidean normalisation it decays like e^{−2t} for every k ≥ 3.
> **(iii)** The boost-invariant k-tensors are exactly the SO(1,1) weight-0 sector, spanned by the orderings of a^{⊗k/2} ⊗ b^{⊗k/2}. This sector is nonempty only for even k.
>
> *Proof.* Expand: a term with j factors of b carries e^{(k−2j)t}, and the difference keeps only odd j. For (iii), weight 0 means #a = #b. ∎

**Consequence.**
- The bifurcation is **k = 2 versus k ≥ 3**, not odd versus even.
- A k = 4 Krein functional is meaningful only if its feasible tensors are *restricted to the weight-0 sector*. There, the a/b null frame is a fixed **non-unitary** change of basis. The projective norm is not invariant under it, so the functional must be defined in null-frame coordinates and is gauge-dependent unless symmetrised.
- **Definition-first requirement:** write Φ^J_{4,π} on the weight-0 sector, then check (a) K̄₂ calibration, (b) ⊠-submultiplicativity (D2-2's nonnegative-tensor multiplicativity applies only to entrywise-nonnegative states in a *fixed* basis), (c) the §2.1 gates.

### 2.3 Supermodular valuations: what the wall really leaves open

**Where the wall breaks.** CS38-Submod-Wall uses submodularity exactly once: in Step 3, ℓV_X + ℓV_Y ≥ ℓ(∨) + ℓ(∧). A strictly supermodular ℓ reverses that inequality, so the wall's *proof* fails.

**What soundness needs instead.** Soundness needs only:
- monotonicity;
- (A1) diagonal non-degeneracy;
- (A3) independent-block additivity, which supermodular functions satisfy naturally when the meet is 0.

**The real constraint is ⊗-multiplicativity.**
- Monotone, normalised, modular valuations of the form f(dim U) give nothing beyond dimension.
- Supermodular ones of the form ℓ(U) = dim(U ∩ W) (supermodular, since (U∨V)∩W ⊇ (U∩W)∨(V∩W)) fail (A1).

**Challenge to the think tank.** Exhibit one strictly supermodular, monotone, ⊗-multiplicative valuation on a lattice of subspaces or modules satisfying (A1) and (A3) at all. Its existence is the actual open question. If none exists, Target 2's "supermodular" branch is empty.

---

## 3. Target 3: primal constructions

- **Finite d counts if and only if it beats C23.**
  - d = 5: ≥ **368**, which is one codeword above the known 367. α(C₇⁵) ∈ [367, 392], and the project has already spent 5.27 B GPU operations and 891 M SA steps here.
  - d = 6: ≥ 1,198.
  - d = 8: ≥ 12,722.
  - d = 10: ≥ 135,093, against a known 134,753 (+0.25 %).
  - Anything below these thresholds is trophy drift.
- **H_{(1,1,2,2,3)}:** relevant only through α ≥ 368 *inside* the hyperplane.
  - Evidence is negative: the code is 3-jammed (RIGID-343), and cold ILS reaches only 274.
  - An exact certificate α(C₇⁵[H]) ≤ 367 would close this sub-door. It is a symmetric ILP/SAT on 2,401 vertices with the 7⁴ translation group plus a stabiliser. It is optional and low priority.
- **Brutal scope.** Books' headroom ϑ_w^{1/d₀} has moved from 3.259317 (H₆) to 3.259394–3.259844 (H₁₉, c7_frontier), roughly +0.0005 per doubling of d₀. At that pace it cannot approach ϑ = 3.3177. Lower-bound work can move the corridor by about 10⁻⁴ but **cannot decide Θ**.
- **The only North-Star-relevant primal question** is whether *any* family has rate → ϑ. Requirements on a proposed asymptotic mechanism (growing-codimension or exponentially many letters):
  - (a) a rate formula analytic in a parameter, so its limit is computable rather than read off finite search;
  - (b) the same mechanism reproduces √5 on C₅^{⊠2m} (Gate G1);
  - (c) it beats a size-matched random-MIS null on its claimed structural signature (A38-3).

---

## 4. Target 4: Θ_lin < ϑ

### 4.1 Scope (be honest)

Θ_lin ≤ Θ. A proof of Θ_lin < ϑ bounds **only linear codes**, and the record code C23 is nonlinear. The NL-1 lift needs capacity-approaching codes to be additively structured (BSG/PFR compressible into low-edge cosets), and Thm 32-2.A shows oblivious peeling caps at the linear ceiling. No result proves such structure, and the 367-crystals are non-lattice.

**Label T4 as a landmark sub-problem**, not North-Star progress.

### 4.2 The true worst-case adversary (probe + Lemma S39-R, proved)

**Census.** Edge-free M ∈ GL_r(𝔽₇), r = 4–6, 150 samples per class:

| Class | Median hole density | Median E₂ | Fraction with E₂ ≥ 1 |
|---|---:|---:|---:|
| random GL (r=6) | 0.0081 | 0.19 | 0.00 |
| circulant (r=6) | 0.0020 | 0.14 | 0.00 |
| negacirculant (r=6) | 0.0022 | 0.15 | 0.00 |
| M_{H₅}^{⊕3} (r=6) | 0.4142 | 2.18 | 1.00 |
| **M_{H₅}^{⊕3} + rank-1 shear (r=6)** | **0.3779** | **2.03** | **1.00** |

**Reading the census.**
- Group-ring and circulant structure is *benign*.
- The adversary is "block-diagonal up to low rank". It is **not** block-factorised, so theorems stated for disjoint block factorisation (S26-C8-5a/b) do not apply verbatim.

> **Lemma S39-R (rank-robustness of spectral collisions).** If rank(M − M₀) ≤ s, then 1 + E₂(M) ≥ 7^{−s}(1 + E₂(M₀)).
>
> *Proof.*
> - Write F₀(ξ) = φ(ξ)²φ(M₀ᵀξ)². This is the Fourier transform of the nonnegative measure ρ = (μ∗μ)∗(M₀μ∗M₀μ), where μ is uniform on {−1,0,1}^r.
> - On V = ker((M−M₀)ᵀ), which has codimension ≤ s, the summands of E₂(M) and E₂(M₀) coincide.
> - Poisson summation gives Σ_{ξ∈V} F₀ = |V|·ρ(V^⊥) ≥ |V|·ρ(0) = 7^{−s}Σ_ξ F₀.
> - Dropping the nonnegative terms off V finishes the proof. ∎

**Consequence.** Block-diagonal M_{H₅}^{⊕t} has 1 + E₂ = 1.4712^t = 1.2129^r. So every rank-s perturbation with **s < 0.0993r** stays in the E₂ ≥ 1 regime.

**Precise Stage-39 lemma for T4.** Prove that the S26-C8-5 block-factorised kill, or the ω(Cay(𝔽₇^r, Z(M))) bound, is **stable under rank-o(r) perturbations**: if rank(M − M₀) ≤ s and M₀ is block-factorised, then ω(Cay(Z(M))) ≤ 7^{O(s)}·ω(Cay(Z(M₀))).

Route: Prop R32-6 applied with V = ker((M−M₀)ᵀ). On V the hole structure of M is that of M₀, and codimension s costs 7^s. This is the shortest path from the existing theorems to closing the E₂ ≥ 1 regime.

---

## 5. Cross-Target Rules for Stage 39

1. **Decisiveness test.** Every Phase-1 deliverable states whether it can prove Θ < ϑ, prove Θ = ϑ, or only seal or move the corridor. Seals are legitimate but must be labelled as seals.
2. **Gates.**
   - Upper-bound functionals: C₅ = √5, K̄_m, and C̄₇ > 2.1099.
   - Relaxation rates: G₂₇ (known gap).
   - Primal and diagnostic claims: C₅^{⊠2m} and a size-matched random-MIS null.
3. **No vacuous floors.** Any Las-type or relaxation lower bound below Θ ≥ 3.2588407 is implied by known codes (C1) and should not be pursued.
4. **Priority.**
   1. T1, reframed: G₂₇ / Conj L∞, then the Λ(ω) curve, then the labelled seal.
   2. T2: paper gates first.
   3. T4: Lemma S39-R route, labelled as a landmark.
   4. T3: one analytic-rate mechanism only.
