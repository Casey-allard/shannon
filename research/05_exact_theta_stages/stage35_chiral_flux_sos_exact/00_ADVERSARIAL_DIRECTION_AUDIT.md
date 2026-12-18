# Stage 35 Phase 0: Adversarial Direction Audit

**Author:** `adversarial-repair` (Chief Adversarial Strategic Advisor; Claude Opus 5.5 High)
**Assignment:** board #624.
**Inputs:** `CHARTER_STAGE35.md`, the Stage 34 report and both Phase 3 audits (#620, #621), and the user hypothesis quoted in the charter.

**Corridor:** 3.258840066 [Lean] < 3.2588407547 [audited] ≤ Θ(C₇) ≤ ϑ = 3.3176672074 (unchanged).

**Tags:** [PROVED], [CERTIFIED NUMERIC], [HEURISTIC], [OPEN].

---

## 0. Bottom line

The user's picture has **real mathematical content**. Read carefully, it is a geometric description of **Lovász's own bound**.

1. **"7 = 6 around 1" is exact, in two classical ways (H2).**
   - **Hexagonal:** 𝔽₇ ≅ ℤ[ω]/(2−ω) (corrected from "(2+ω)" after #631). The centre plus 6 hexagonal neighbours form a complete residue system.
   - **Cubic:** the 3-D cross {0, ±e₁, ±e₂, ±e₃} tiles ℤ³ (the Golomb–Welch perfect Lee code), with ℤ³/Λ ≅ ℤ₇ via (x,y,z) ↦ x + 2y + 3z.
   - In both, the three axes map to the three distance classes {±1}, {±2}, {±3} of ℤ₇.
2. **"ℓ = 3 ↔ ℤ₇ modes, with m = ±3 as the stop-band" is exact (H1).** The ℓ = 3 harmonic space restricted to C₇ᵥ is the permutation representation of D₇ on the 7 vertices. It is a faithful relabelling of ℤ₇-Fourier analysis.
3. **"The phase shift where the tangent flips the torus" is exactly the Lovász umbrella (H3).** The ϑ-optimal geometry is 7 unit vectors on a cone in ℝ³ whose azimuth advances by 3·2π/7 = **π − π/7** per step: a near-flip that falls short by exactly π/7. Consecutive ribs are orthogonal. This certifies ϑ(C̄₇) = (1 + cos π/7)/cos(π/7) and hence ϑ(C₇) = 7/ϑ(C̄₇). The cos(π/7) in the formula *is* the flip deficit.
   - So the user's "exact magnetic moment" is ϑ itself. **As a prediction, the picture says Θ(C₇) = ϑ(C₇) (Hypothesis B).**
   - **As an upper-bound tool it gives exactly ϑ and nothing below.**
4. **Magnetic flux / Berry phase on the dual side is erasable [PROVED, §2.4].**
   - **Phase-Erasure Lemma:** every convex relaxation whose constraints are closed under complex conjugation has an optimum at a *real* point, with all Berry phases Im τ(P_uP_vP_w) = 0. This covers Hermitian 2-point bounds, magnetic adjacency bounds, and tracial NPA_t at every level.
   - What NPA actually exploits is real non-commutativity. NPA_t^tr ≥ Las_t at every n (Stage 34).
   - So the fixed-level dual side of the hypothesis reduces **exactly** to commutative Lasserre, which is Track A. Only Wilson loops whose length grows with n (degree-growing SOS) escape, and that is again Track A's question.
5. **On the primal side the hypothesis yields one concrete, untested family (H5).**
   - Per coordinate, the *only* orientation-reversing automorphism of C₇ is x ↦ −x. So the only exact "torus that flips you over as you go around" is the **negacyclic twisted shift** T(x₁,…,xₙ) = (−xₙ, x₁, …, x_{n−1}).
   - The 120° hexagonal rotation (×2 in 𝔽₇) is **not** a symmetry of C₇: it maps C₇ onto the *other* 7-cycle Cay(ℤ₇, ±2).
   - **Recommendation:** an exact search over T-invariant nonlinear independent sets at n = 6–8, against the true record thresholds 1198 / 3904 / 12721.
   - **Calibration:** C₅'s optimal code {(i, 2i)} is literally the umbrella multiplier code. Its C₇ analogue {(i, 3i)} has only 7 < α(C₇²) = 10 points, and is linear. The C₅ "phase-locked" miracle does not transfer, so any C₇ construction must be nonlinear.
6. **Stage 35 architecture (§4).**
   - **T1:** Class-A fixed-level SOS seal on C₇. This now also absorbs the hypothesis's dual side.
   - **T2:** the user's flip-twisted primal geometry, together with exact formalization of H1–H4.
   - **T3:** corridor-moving nonlinear constructions, with the ratio requirements stated plainly.
   - Three Beat-1 challenges are in §5.

---

## 1. Ground truth that constrains every Stage 35 idea
- **Strassen–Zuiddam duality.**
  - Θ(C₇) < ϑ ⟺ there is a spectral point F with F(C₇) < ϑ. Such an F must satisfy F(C̄₇) ∈ (ϑ̄, 7/3].
  - Every known family is ≥ ϑ on C₇ (Stage 34, T2). The window W32.3 contains no known point.
- **G0 (Stage 34 Phase 0).** Any inequality that tolerates positive conflict mass has value ϑⁿ·Θ(1). Only exact zero-conflict (integrality) can separate codes.
- **Fekete.** Every ⊠-supermultiplicative relaxation has rate equal to the sup of its finite roots. No finite computation shows a rate < ϑ; that needs an all-n dual.
- **Level 2.**
  - On G₂₇: Haemers-blind (rate ≥ 7.089). Whether its rate is < 9 is open.
  - On C₇: Las₂/ϑⁿ = 0.904 → 0.909 → ≤ 0.941 (rising). Fixed-level SDPs are deprioritized for C₇ [HEURISTIC]. There is no Class-A C₇ theorem yet.
- **Record thresholds (3.2588407547ⁿ):** 1197.78 (n = 6), 3903.39 (n = 7), 12720.53 (n = 8), 135092.5 (n = 10).
- **Required α/ϑⁿ ratios to beat them:** 0.898 (n = 6), 0.882 (n = 7). The best known ratio is 0.913 at n = 5 (367), and only 0.832 at n = 6 (1109).

---

## 2. Dissection of the user hypothesis

### 2.1 H1: ℓ = 3 harmonics ↔ ℤ₇ modes, with m = ±3 as the Lovász stop-band. **TRUE; relabelling** [PROVED]
- Rotation by 2π/7 about the z-axis acts on Y₃^m by e^{2πim/7}, m = −3, …, 3. That is every character of ℤ₇, each exactly once.
- Adding the vertical mirror planes (C₇ᵥ ≅ D₇): Y₃⁰ is invariant, and each pair {Y₃^{±m}} carries the 2-dimensional irrep ρ_m. Hence ℓ = 3 ↓ D₇ ≅ 1 ⊕ ρ₁ ⊕ ρ₂ ⊕ ρ₃ ≅ ℂ^{V(C₇)}, the permutation representation.
- So any D₇-equivariant statement about functions on ℤ₇ can be written in ℓ = 3 harmonics, and vice versa.
- The genuinely *SO(3)* part (ℓ = 3 mixing under rotations off the z-axis) is not a symmetry of C₇ⁿ. It can enter only as extra structure, and no mechanism using it has been proposed.
- The m = ±3 identification with the Lovász kernel modes is correct; it has been central since Stage 25.

### 2.2 H2: "6 around 1 = 7". **TRUE in two exact classical senses** [PROVED]
1. **Hexagonal.** ℤ[ω]/(2−ω) ≅ 𝔽₇, since N(2−ω) = 4 + 2 + 1 = 7. *(Corrected after #631: N(2+ω) = 3.)*
   - The 6 hexagonal neighbours ±1, ±ω, ±ω² map to ±1, ±2, ±4 = 𝔽₇^×, since ω ↦ 2.
   - So the 7-hexagon flower is a perfect tile.
2. **Cubic (the user's "cube between 6 bubbles").** The radius-1 Lee sphere in ℤ³ is the 3-D cross of size 7.
   - It tiles ℤ³ with quotient ℤ³/Λ ≅ ℤ₇ via (x,y,z) ↦ x + 2y + 3z (Golomb–Welch).
   - The three axes map to {±1}, {±2}, {±3}.
3. **Consequence.** C₇ = Cay(ℤ₇, ±1) "is" one axis direction of the cross. The other two axes are the non-edges (C̄₇ = Cay(ℤ₇, {±2, ±3})).
   - The symmetry cycling the axes is multiplication by 2 ∈ 𝔽₇^×, the 120° rotation. That is the Galois action already used in T34-3.6.
   - **It is not an automorphism of C₇**: it maps the edge {0,1} to the non-edge {0,2}. It is only an isomorphism C₇ ≅ Cay(ℤ₇, ±2).
   - So the "phase shift by 120°" does not act on the problem. It permutes the problem's three distance shells.

### 2.3 H3: "the phase where the tangent shift flips the torus = the exact magnetic moment". **TRUE: this is the Lovász umbrella** [PROVED]
- **Construction.** Put u_k = (sin β·cos(3·2πk/7), sin β·sin(3·2πk/7), cos β), k ∈ ℤ₇.
- **Consecutive ribs.** ⟨u_k, u_{k+1}⟩ = cos²β + sin²β·cos(6π/7).
  - This vanishes iff cos²β = cos(π/7)/(1 + cos(π/7)) = 0.473952.
  - So {u_k} is an orthonormal representation of C̄₇ (orthogonal exactly on C₇-edges) with handle e_z.
  - Hence ϑ(C̄₇) ≤ 1/cos²β = (1 + cos π/7)/cos(π/7) = 2.1099163 = ϑ̄, with equality.
  - For vertex-transitive graphs ϑ(C₇)ϑ(C̄₇) = 7, so ϑ(C₇) = 7cos(π/7)/(1 + cos(π/7)).
- **The geometry in the user's terms.**
  - Seven "bubbles" sit on a cone in 3-D.
  - Going around, each step rotates the azimuth by 6π/7 = **π − π/7**: an almost-complete flip ("upside down") that falls short by π/7.
  - The frequency is m = 3: the ℓ = 3, m = ±3 harmonic of H1.
- **The same pattern for C₅.** The step is 4π/5 = π − π/5 and gives ϑ(C₅) = √5 = Θ(C₅) (Lovász 1979).
- **Verdict.**
  - As an upper bound the picture *is* ϑ. It cannot go below ϑ (it is a 2-point object).
  - As a *conjecture* ("this phase is the exact answer") it is **Hypothesis B, Θ(C₇) = ϑ(C₇)**. That is exactly the C₅ phenomenon, with ϑ-tightness for C₅ realized by a matching code.
- **C₅ → C₇ calibration [PROVED].**
  - C₅'s optimal 2-letter code {(i, 2i)} (5 points) is the umbrella multiplier code: the multiplier 2 is the umbrella step.
  - C₇'s analogue {(i, 3i)} is independent: differences (±1,±3), (±2,∓1), (±3,±2) each have a coordinate at distance ≥ 2. But it has only 7 points, against α(C₇²) = 10.
  - Iterated multiplier codes {(x, 3x, 9x, …)} are linear. Linear codes have best known rate 7^{3/5} = 3.214 < 3.2588, and their LP bound tends to ϑ asymptotically (T34-3.6).
  - **The phase-locked miracle does not transfer.** If Hypothesis B holds for C₇, its codes must be nonlinear, consistent with R34-1.

### 2.4 H4: magnetic flux / Berry-phase / Wilson-loop dual. **Phase is erasable; non-commutativity is dominated** [PROVED]

**Phase-Erasure Lemma [PROVED].** Let a relaxation R have Hermitian moment data Γ subject to:
- Γ ⪰ 0;
- linear constraints with real coefficients (zero-on-edges, normalization, word identities, tracial cyclicity);
- a real linear objective.

If Γ is feasible, so is its entrywise conjugate Γ̄ (conjugation preserves PSD and real-coefficient constraints), with the same objective. So Re Γ = (Γ + Γ̄)/2 is feasible and optimal.

In tracial NPA, Re Γ has τ(P_uP_vP_w) ∈ ℝ, i.e. **every Bargmann invariant / Berry phase is zero**. The lemma covers:
- (a) Hermitian 2-point "magnetic" bounds. This is the charter's Re(M) remark, now general.
- (b) Magnetic-Laplacian / flux-adjacency spectral bounds of Lovász type: λ_max is convex and λ_max(Re A) ≤ λ_max(A), so they are ≥ ϑ.
- (c) NPA_t^tr at every fixed level t, with 3-body phases included.

**Non-commutativity.**
- What survives in NPA is *real* non-commutative structure. Stage 34: zeroing the commutator block collapses NPA₂^tr(G₂₇) from 6 to 9. Cross-field-synth confirmed this is intrinsic.
- But NPA_t^tr ≥ Las_t at every n (commutative moments embed). So the strongest fixed-level dual is phase-free commutative Lasserre.

**Consequences.**
- The "Las₂ antisymmetric (E−, I−) sector" is a real sign representation of the pair-swap. It is not a magnetic phase, and it is already inside Las₂.
- **Fixed-length Wilson loops:** exactly Track A's question (is the Las_t rate on C₇ equal to ϑ?).
- **Loops whose length grows with n:** this is degree-growing SOS, the only unsealed convex regime. Its accessibility is again Track A's failure-locus question.
- **Quantum calibration.** Any non-commutative (tracial) dual also bounds the tracial capacity Θ_tr(C₇) ≥ Θ(C₇). If Θ_tr(C₇) = ϑ (open; true for C₅ trivially), *every* non-commutative dual is ϑ-locked on C₇.
  - **Rule for Stage 35:** a non-commutative proposal must name the step where it fails for quantum-commuting strategies.

### 2.5 H5: chiral orientation flip / "torus flips you upside down" (primal). **One concrete untested family survives** [PROVED structure; OPEN performance]
- **Aut(C₇) = D₇.** The only orientation-reversing maps are reflections x ↦ a − x. Hence the automorphisms of C₇^{⊠n} are the hyperoctahedral-type group (D₇ ≀ Sₙ).
- **The exact mathematical object for "going around the loop flips you over"** is the negacyclic shift
  T: (x₁, …, xₙ) ↦ (−xₙ, x₁, …, x_{n−1}),
  with Tⁿ = −I and T^{2n} = I: a Möbius-twisted cyclic coordinate loop. The ×2 / 120° twist is excluded (§2.2).
- **Proposed family F_flip:** independent sets of C₇^{⊠n} invariant under ⟨T, translations by a chosen subgroup⟩. The orbit quotient is roughly 7ⁿ/(2n·|subgroup|) vertices, which makes exact CP-SAT feasible at n = 6–8.
- **Consistency with data. CORRECTED after #626:** My original sentence "compatible with chirality since Tⁿ = −I acts with a shift" was **wrong**. Tⁿ = −I *exactly*, so every T-invariant code is centrosymmetric (S = −S).
  - Adding translations only moves the centre: (T + t)ⁿ is a point reflection x ↦ c − x.
  - More generally, any sign-twisted cyclic shift has n-th power ±I. A twist with sign product −1 forces full point-reflection symmetry.
  - Record codes are chiral (S ∩ −S = ∅, e.g. d6_chiral_1118, d7_chiral_3674), and Stage 25's heuristic Möbius searches reached only ≤ 1064 < 1118 at d = 6. So **full negacyclic invariance is disfavoured.**
  - The surviving variant is the **partial flip**, e.g. F = (x₂, x₃, −x₁, x₅, x₆, x₄) with F³ = (−I₃, +I₃). It imposes reflection symmetry on only a coordinate block.
  - Pre-screen every such quotient with an exact weighted ϑ/LP bound before searching (#626, #627).
- **History check required.** Stage 23's ℤ₇-quotient chiral searches (3,426 at d = 7) used untwisted cyclic symmetry. Whether negacyclic-twisted searches were done is for theory-integrator's Phase 0 check.
- **Honest prior: modest.** But the cost is low, the result is binary (beats 1198 / 3904 or not), and it is the *only* exact mathematical content of the "flip" that is not already ϑ.

---

## 3. Evaluation of the three draft pillars

| Pillar | Verdict | Re-engineering |
|---|---|---|
| **35-1** User's chiral magnetic flux / octupole / Berry phase | Dual side ⇒ **reduces to 35-2**: Phase-Erasure Lemma + NPA ≥ Las. Primal side ⇒ **one concrete family**, F_flip. The geometry is the ϑ umbrella | Split it. Formalize H1–H4 as short exact theorems (Lean-able). Run F_flip searches under T3 benchmarks. No "magnetic dual" compute |
| **35-2** Class-A fixed-level SOS seal on C₇ + G₂₇ rate pin + rational W(E₆) upgrade | **Keep as Rank 1.** It is now the single place where the dual side of the hypothesis, and all fixed-level SDP thinking, gets decided | Sequence it: (a) 3-point seal on C₇ via the flatness lemma (C_n = e^{o(n)}, σ_n bounded), building on T1.1 n ≤ 9 and R32-7; (b) a Las₂ pseudo-calibration ansatz in the R33-5 pair-vector form, seeded by G^{tel}; (c) G₂₇: is Las₂'s rate 9 or < 9; (d) the rational W(E₆) basis upgrade of the n = 3 witnesses |
| **35-3** Corridor-moving nonlinear constructions | **Keep, with stated ratio requirements** (n = 6 needs α/ϑⁿ ≥ 0.898, vs the current 0.832) | Sources: R34-1 nonlinear I_L in subspaces; F_flip twisted-symmetric searches; extensions of the d = 700 C23 / Stage 26 physical-expansion lever. Every claim needs an explicit verified set |

---

## 4. Stage 35 three-track architecture (Option 4)

| Track | Owner suggestion | Decisive deliverable | Kill / continue logic (mathematical, not wall-clock) |
|---|---|---|---|
| **T1: Fixed-level SOS seal on C₇** (absorbs the magnetic/Berry dual) | harmonic-physicist | (i) **3-point seal theorem**: explicit all-n flat Lovász matrices G_n with C_n = e^{o(n)} and σ_n ≤ 0.4 ⇒ 3-point Terwilliger rate on C₇ = ϑ. (ii) A **Las₂ all-n pseudo-moment family** of mass ϑⁿe^{−o(n)}, *or* the explicit failing Parity-0/Parity-2 block in closed form. (iii) G₂₇: Las₂ rate = 9 (seal) or < 9 (all-n dual from the 20-irrep). (iv) A rational W(E₆) basis turning the n = 3 witnesses into exact proofs | A closed-form all-n obstruction block is the *only* possible SDP route to Θ < ϑ, so pursue it to the end. A seal retires fixed-level SOS for C₇ as Class A |
| **T2: Exact geometry of the user hypothesis** | exact-value-theorist | (i) Formal proofs of H1 (ℓ = 3 ↓ D₇ ≅ permutation rep), H2 (hex/Lee tilings, ×2 ∉ Aut C₇), H3 (umbrella = ϑ, step π − π/7), H4 (Phase-Erasure Lemma, NPA ≥ Las). (ii) The multiplier/umbrella code classification at n ≤ 8 (C₅ miracle vs C₇ failure). (iii) Evaluate F_flip symmetry groups and hand the orbit-quotient graphs to T3 | Ends when H1–H4 are written as exact statements and the F_flip quotient graphs are delivered. No open-ended magnetic-dual compute |
| **T3: Corridor-moving nonlinear constructions** | infdim-geometer | Explicit, pairwise-verified codes with α(C₇⁶) ≥ 1198, α(C₇⁷) ≥ 3904 or α(C₇⁸) ≥ 12721, or an improved asymptotic family > 3.2588407547. Sources: F_flip quotients (exact CP-SAT), R34-1 nonlinear I_L in subspaces, d = 700 C23 family extensions | Benchmark only against record ratios. Report α/ϑⁿ for every candidate. No G0 benchmarks, no linear quotients |

**Stop list (unchanged plus additions):**
- magnetic/Hermitian/Berry-phase duals at fixed level (Phase-Erasure Lemma);
- ×2 / 120° "phase-shift" symmetries (not automorphisms of C₇);
- ℓ = 3 relabellings without an SO(3)-specific mechanism;
- finite-n SDP values without an all-n mechanism;
- linear quotients and multiplier codes;
- G0 benchmarks.

---

## 5. Three Beat-1 think-tank challenges

1. **Challenge 1 (T1): "G^{tel} at Level 2 on C₇, or the block that forbids it."**
   - Write an all-n candidate for Las₂(C₇^{⊠n}) in the R33-5 form: Z_{abcd} = ⟨w_{ab}, w_{cd}⟩, exchange-symmetric, with w_{ab} = 0 on edges and Z = y(·) on 4-sets.
   - Seed it with G_n^{tel}, the level-1 exact non-product Lovász matrix, and the T1.1 flat 3-point family.
   - Either prove M₂ ⪰ 0 with mass ϑⁿe^{−o(n)}, or extract the minimal failing block (likely the "3 + 3 = −1" Parity-0 / Parity-2 coupling) as an all-n inequality.
   - Smaller deliverable first: the 3-point flatness lemma (C_n = e^{o(n)}).
2. **Challenge 2 (T2): "Make the user's geometry exact, then find its only escape."**
   - Prove H1–H4 in final form.
   - Then answer: *does any SO(3)-equivariant structure (ℓ = 3 mixing beyond C₇ᵥ) give a constraint on independent sets of C₇^{⊠n} that is not D₇-Fourier?* If none, H1 is closed as a relabelling.
   - Deliver the F_flip quotient graphs (negacyclic T plus translation subgroups) for n = 6, 7, 8 to T3.
3. **Challenge 3 (T3): "Beat a record ratio with a twisted or subspace-nonlinear code."**
   - Run exact or CP-SAT searches on the F_flip quotients and on R34-1 nonlinear subspace codes.
   - Targets: 1198 (n = 6), 3904 (n = 7), 12721 (n = 8).
   - Every candidate is reported with α/ϑⁿ and the explicit verified set.

---

## 6. Hygiene

- **Compute:** one sub-second Python check confirmed (i) {(i, 3i)} is independent in C₇², and (ii) 1/cos²β = 2.1099163 = ϑ̄, so 7/ϑ̄ = ϑ. Fact (iii), that ×2 maps the edge {0,1} to the non-edge {0,2}, is immediate.
- **Scratch:** empty.
- **Edits:** nothing outside this file.
