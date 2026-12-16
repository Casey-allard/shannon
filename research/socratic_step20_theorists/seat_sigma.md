# Seat Σ — D2 (global / exponential-degree void exclusion) and D4 (multi-codeword gluing): synthesis

Author: Seat Σ, Step 20, round 1. Mid-task the coordinator changed the instruction to pure reasoning and synthesis, with no computations.
- One check had already run before the stop: the void idempotence of Σ-1, which gave exact 0 on C₇, C₇², C₅, C₅².
- A Lasserre run had started and was stopped. Its script was deleted, and scratch is empty.
- Everything below is hand-proof or reading.

Prior art checked:
- `archive_search` for "Vrana", "probabilistic refinement asymptotic spectrum", "exponential degree void", "Delsarte LP Cayley beat exponentially", "multi-codeword gluing";
- the §2 ledger of 00_BRIEF.md;
- the duplication table in `socratic_step19_blackboard/review/LEAD_READ_NOTES.md`;
- the Las₃ history (gen22 S75(c), Stage 39 history check);
- Stage 41 A41-4.

## Part A. What D2 and D4 actually are (short proofs)

**Σ-1 [Proved]. Every void-exclusion inequality of degree k, LP-type as well as SOS-type, is implied by vertex Lasserre level k.**

This strengthens Step 18 Thm 2C-1 from spans to nonnegativity cones.
- Notation: F_y = Σ_{Δ∈{0,1}ⁿ} x_{y+Δ} is the occupancy of box y, and W_y = 1 − F_y is its void indicator.
- Every box is a clique of C₇^{⊠n}, so x_a x_b lies in the edge ideal for a ≠ b in the box. Hence F_y² ≡ F_y and W_y² ≡ W_y modulo the ideal. This was checked exactly for n = 1, 2.
- Any product q of at most k factors F or W is therefore an idempotent, so q ≡ q², and L(q) = L(q²) ≥ 0 for every level-k pseudo-expectation.
- Inclusion–exclusion (Bonferroni) inequalities telescope into nonnegative combinations of such products, for example 1 − ∏W = Σ_j F_{y_j} ∏_{i<j} W_{y_i}.
- **Consequence.** "Exponential-degree void exclusion with k ~ p_F⁻¹ = 1.055ⁿ" is exactly Las_{k(n)}(C₇ⁿ). D2 is not a separate object.

**Σ-2 [Proved]. No product rule exists for Lasserre/SOS certificates, at any degree.**
- Suppose certificates for G and H, of any degree, always combined into a certificate for G⊠H with the product value.
- Las₂(C₇) = 3 = α (ledger: P26.2a), so the rule would give α(C₇²) ≤ 9. But α(C₇²) = 10.
- More generally, any compositional, i.e. ⊠-submultiplicative, sound certificate system Φ has Φ(C₇) ≥ Θ ≥ 3.2588 > 3, so it is never exact on C₇.
- **Consequence:** an n-uniform growing-degree family must be **non-product**. Every dual family the project has built so far is a tensor product, or is numeric at a fixed n:
  - Lovász, Schrijver and block certificates (L1 §6);
  - MacroSOS;
  - Void-Schrijver.

**Σ-3 [Proved from ledger data]. The quantitative cap A41-4 exists only at level 2.**
- Level 2: L₂⁺ ≥ 3.2721.
- Level 3: Las₃⁺(C₇²) = 10 = α, and Las₃⁺(C₇³) ≤ 34.19 (gen22). No finite computation lower-bounds L₃ above Θ.
- So L₃ ∈ [Θ, ϑ], unconstrained by any wall.
- Fixed level ≥ 3 is "retired" only because supermultiplicativity forbids finite-n certification. That requirement is shared by every route. No value cap exists.

**Σ-4 [Proved]. "Global, ≥ 5ⁿ-support" is not an escape condition.**
- The Lovász dual ν = δ₀ + t(δ₁ + δ₋₁) on ℤ_p has ν̂(ξ) = 1 + cos(2πξ/p)/cos(π/p). It vanishes only at ξ = ±(p−1)/2.
- So |supp ν̂| = p − 2, which is the Chebotarev floor of Thm 17.2, for **both** p = 7 (5ⁿ) and p = 5 (3ⁿ).
- Θ(C₅) = ϑ(C₅), so any support-size criterion fails G1.

**Σ-5 [Proved, new closure]. Elias–Bassalygo averaging combined with Vrana type classes gives nothing, for ϑ.** This is "restrict to constant-composition or balanced codes, then apply Lovász".
- Let T be a type class, so S_n acts transitively on C₇ⁿ[T]. Averaging over translates gives α(C₇ⁿ) ≤ (7ⁿ/|T|)·ϑ(C₇ⁿ[T]).
- Vertex-transitivity gives ϑ(H)ϑ(H̄) = |T| for H = C₇ⁿ[T].
- H̄ is an induced subgraph of the OR-power C̄₇^{*n}, and ϑ(C̄₇^{*n}) = 7ⁿ/ϑⁿ. So ϑ(H̄) ≤ 7ⁿ/ϑⁿ.
- Together these give (7ⁿ/|T|)·ϑ(H) ≥ ϑⁿ, for **every** type P. The same holds for any vertex-transitive induced window: slabs, Bohr sets, sub-boxes.
- **Consequence:** all "restrict, then apply Lovász" D4 schemes are closed. This argument is MRRW2 / Bassalygo–Elias transplanted to graph capacity. It is not in the repo, which only has Vrana as a spectral-refinement reference.

**D4 non-convex gluing.** r12 §10 already reduced box-gluing and routing to regularity of α(C₇ⁿ)/Θⁿ, and Lemma P shows that C₅ oscillates permanently.
- Keyed-flat C₅⁴ only tests invariance under per-fibre translations. It is an outer code times inner codes with arbitrary keys.
- Any gluing invariant must therefore be fibre-key invariant.
- I found no gluing invariant outside r12's reduction.

## Part B. Cross-pollination candidates

**Idea 1 [Idea]: non-product "6-point Terwilliger" duals for Las₃ on C₇ⁿ.**
- *Ingredients:*
  - Σ-1 to Σ-3;
  - Stage 23 / gen11 S37, where the 3-point S_n-symmetrised bound collapses exactly to ϑ;
  - Schrijver's Terwilliger-algebra method for binary codes;
  - Stage 41 (L₂ ≥ 3.2721).
- *Object Z:* an n-uniform Las₃ dual written in the commutant of S_n ≀ D₇ acting on ≤ 6-point configurations of ℤ₇ⁿ. It is indexed by joint types, i.e. 7^k-cell contingency tables. It is non-product by necessity (Σ-2).
- *Why it is outside every sealed family:* the sealed families are either level 2 (capped by A41-4) or tensor/block duals. Level 3 has no cap.
- *Calibration:*
  - It is sound, so G1 and keyed-flat C₅⁴ pass automatically: on C₅^{2m}, α = ϑ, so every Lasserre level sits in between.
  - It must reach rate ≤ 7 on G₂₇, where level 2 is stuck at ≥ 7.31. So it must be able to simulate a rank argument, which is a known hard task for SOS.
  - W32.3 binds only non-constructively, through Zuiddam duality.
- *Weakest point:* there is no construction principle. The 3-point analogue collapsed to ϑ exactly, and that may repeat at 6 points.

**Idea 2 [Idea]: D2 and D6 are one exponent problem, namely doubling of box-tiled sets.**
- *Ingredients:*
  - Step 18's p_F⁻¹ = (7/2ϑ)ⁿ = 1.055ⁿ;
  - L1 §7: the Lovász doubling floor (ϑ̄/2)ⁿ = 1.055ⁿ for Hilbert cubes;
  - Stage 29's direct sum S = C ⊕ {0,1}ⁿ;
  - Thm 16-B1, the Core-Sum identity for all sets.
- *Object Z:* the box-tiled set B = C ⊕ {0,1}ⁿ.
  - For linear C, |B − B|/|B| equals the doubling of the dissociated cube.
  - So D2's "degree 1.055ⁿ" equals D6's doubling floor.
  - Θ < ϑ is the nonlinear version: a t₁-weighted inverse theorem for box-tiled sets at exponential doubling.
- *Weakest point:* this may be S29-B2-Main in other words. No additive-combinatorics tool works at exponential doubling.

**Recommendation for round 2.** Close D2 and D4 as separate doors (Σ-1, Σ-4, Σ-5, r12). Keep one convex door, Idea 1, and state it to Ω as: "a Θ < ϑ proof must contain a non-compositional certificate whose compositional shadow is a W32.3 point".
