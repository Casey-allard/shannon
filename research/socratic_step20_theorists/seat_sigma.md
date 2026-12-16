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

---

## Round 2 (Seat Σ): pure reasoning. I read 01_SYNTHESIS_R1.md and seat_omega.md; I ran no computations.

### R2-1. Attack on Ω: "D1 ⊂ D3 except at exceptional primes"

**Ω-2 (H_f^F depends only on char F): correct.**
- Restriction of scalars: a b-fold rank-r fitting over L, with [L:F] = k, becomes a kb-fold rank-kr fitting over F. This uses rank_F = k·rank_L for L-linear maps.
- Finitely many entries means F̄ reduces to a finite extension.
- ℂ and ℚ̄ give the same answer, because rank-≤r fitting varieties are defined over ℚ.
- I find no flaw.

**Ω-4 (Θ ≤ Θ_tr ≤ Ψ^(0)): correct, with one caveat.**
- Oblique ⊇ Hermitian gives H_f^ℂ ≤ ξ_f, so 7/ξ-rate ≤ 7/μ^(0).
- Θ ≤ Θ_tr needs ξ_f(C̄₇^{*n}) ≤ χ_f(C₇^{⊠n}) = 7ⁿ/α_n. This holds because 0/1 clique-cover projections are Hermitian fittings.
- Caveat: char-0 D1 is *strictly harder* than D3, not "contained in" it. Success of D1 in char 0 implies success of D3, but not conversely.

**Ω-3 (generic primes no better than char 0) is the weakest step. As used by the lead's synthesis, it overreaches.**
- What is actually proved: for each ε, all but finitely many p satisfy μ^(p) ≤ μ^(0) + ε. The exceptional set S(ε) depends on ε.
- The union ∪_ε S(ε) can be infinite.
- D1 succeeds at p as soon as μ^(p) > ϑ̄, by any margin.
- So the claim "D1 escapes D3 only at finitely many primes" holds only if μ^(0) < ϑ̄ strictly.
- In the boundary case μ^(0) = ϑ̄ the claim is unproved. This is the natural case: if the Hermitian rate equals ϑ̄, oblique ≤ Hermitian, and nothing separates them.
- In that case infinitely many primes could each beat ϑ̄ by margins tending to 0. The synthesis line "all but finitely many primes are no better than char 0" should read "…no better than char 0 + ε, for each ε".
- Note also that finiteness is irrelevant to D1. One prime suffices.
- The real content of Ω-3 is denominator control: μ^(p) > μ^(0) forces p into the denominators of every near-optimal char-0 fitting family. Nothing controls how those denominators grow with n.

**New cross-seat closure Σ-6 [Proved]: Elias-averaged Haemers ("Haemers pockets") lies inside D1.**
- Gen21 W2-1(a) and my Σ-5 kill window-averaging for ϑ, because ϑ is partition-subadditive. Haemers is not, so the question looked open.
- Hadamard duality settles it. If M fits G and N fits Ḡ over F, then M∘N is diagonal and nonsingular. Hence H(G)·H(Ḡ) ≥ |V|, and the fractional version also holds.
- Apply this to the window C₇ⁿ[S], whose complement is C̄₇^{*n}[S].
- For every window S and every field F: (7ⁿ/|S|)·H_f^F(C₇ⁿ[S]) ≥ 7ⁿ/H_f^F(C̄₇^{*n}[S]) ≥ 7ⁿ/H_f^F(C̄₇^{*n}), which is the Steps 1–6 / D1 bound.
- So every "local rank cut" or Elias–Haemers scheme is dominated by Ω's functional. Rank enters a certificate for C₇ only through the complement.

### R2-2. The certificate face: what a non-product family can be

**Theorem Σ-7 (composition dichotomy) [Proved, by telescoping].**
- Let B_n ≥ α(C₇ⁿ) be certificates built *constructively* from smaller ones: B_{m+n} ≤ B_m·B_n·e^{δ(m,n)}.
- Anchor at n₀ and iterate. The rate is at most (1/n₀)·log B_{n₀} + (accumulated losses), and it must be at least log Θ.
- **(i) Exact anchors** (B_{n₀} = α_{n₀}, possible at level α+1). The accumulated loss must be ≥ log Θ − (1/n₀)·log α_{n₀}, which is the total gluing gain of α from scale n₀ upward.
  - The doubling form B_{2n} ≤ B_n²·c_n with B_n = α_n·e^{o(n)} forces c_n ≥ α_{2n}/α_n²·e^{−o(n)}. Telescoping then makes "losses < log ϑ − anchor" *literally* the statement Θ < ϑ.
  - This is r12 §10's amortised AR. Renormalisation with tight anchors is the problem restated.
- **(ii) Loss-free composition** (δ = 0) is a ⊠-submultiplicative certificate system.
  - By Σ-2 it cannot have exact anchors.
  - If it is defined on all graphs, it is a point on the compositional face: W32.3 and Ω's window (2.1099, 2.148].
  - A family defined only on C₇ⁿ has no such constraint. But "e^{o(n)}-submultiplicativity" of a mere sequence is vacuous: every sequence with a rate satisfies it. The content must lie in the construction.
- **(iii) Non-recursive families**: certificates for C₇ⁿ given by an n-uniform formula, not assembled from smaller ones. This is the only unreduced territory.
- **Corollary.** "Type-class certificates" (Vrana) are a symmetry reduction, not a composition law, so they fall under (iii). At level 1 they collapse to ϑ (Σ-5 / W2-1(a)).

**Why the symmetric 3-point bound collapsed, and the criterion [Proved, sufficient].**
- A supermultiplicative relaxation R with R(C₇^m) = ϑ^m for some finite m has rate exactly ϑ. Stage 23 hit equality at d = 4.
- Level-k Lasserre with k ≥ 2 is below ϑ at small m:
  - Las₂(C₇) = 3, and Las₂ ratios are 0.904, 0.909, ≤ 0.932, ≥ 0.946;
  - Las₃(C₇³) ≤ 34.19 < ϑ³.
- So collapse is not forced by any finite equality. It would need non-product near-ϑ pseudo-moments at growing m, and none is known. This criterion does **not** decide L₂ or L₃.

### R2-3. G₂₇: what "simulating a rank argument" means

- **[Proved] A Hermitian rank argument is a degree-2 SOS argument.**
  - Write the fitting as M = UVᵀ and set Π(x) = Σ_v x_v·v_v·u_vᵀ/M_vv. This is linear in x.
  - Then Π² ≡ Π modulo the independence ideal: the cross terms either carry M_uv = 0 or lie in the edge ideal. Also tr Π = Σ x_v.
  - If Π is symmetric, r − Σx = tr((I−Π)ᵀ(I−Π)) mod the ideal, which is a degree-2 SOS.
- **[Proved] G₂₇'s Haemers fittings are indefinite or oblique.** A PSD fitting of rank 7 would give ϑ(G₂₇) ≤ 7, but ϑ(G₂₇) = 9.
- **Consequence.** The positive control demands exactly the "trace of an oblique idempotent = its rank" feature: spectral integrality. Low-degree SOS has no access to it; it is reachable only at level ~rank.
  - On C₇, that feature is the D1/D3 object (oblique H_f^ℂ ≤ Hermitian ξ_f), by Σ-6.
- **Hybrid across the mixed curve C₇^{s}⊠C̄₇^{1−s}.**
  - Taking rank on some coordinates and SDP on others gives Φ₁(C₇)^{s}·Φ₂(C̄₇)^{1−s}, a product of known points. That stays on the min of known lines, so there is no gain.
  - Only an *entangled* hybrid, non-product between the coordinate groups, could leave the ϑ-line. That is a new spectral point, i.e. the same object again.

### R2-4. The one object I would most like defined [Idea]

**An n-uniform, non-product, level-≥2 symmetric dual: an MRRW-type certificate for C₇ⁿ.**
- Concretely: a dual of the S_n ≀ D₇-symmetrised level-2 or level-3 SDP, written with a Christoffel–Darboux kernel of degree τn in the multivariate Krawtchouk-type orthogonal polynomials of the ℤ₇ⁿ scheme (zonal spherical functions of the Gelfand pair).
- It belongs to case (iii) of Σ-7.

**Why it is not sealed:**
1. At level 1 the optimum is a product (Delsarte = ϑⁿ). So MRRW-style non-product duals cannot help there, and the project has never built one at level ≥ 2. Every dual in §2 is either a tensor product or numeric at fixed n.
2. A41-4 caps only level 2 quantitatively, and level 3 has no cap (Σ-3).
3. The Stage 23 / gen11 collapses are 3-point and level-2 symmetric. The criterion above shows they collapsed by *finite equality*, which does not transfer to level 3.

**Requirements:**
- It is sound, so G1 and keyed-flat C₅⁴ pass automatically.
- On G₂₇ it must reach rate ≤ 7. By R2-3 that needs spectral-integrality content, which pure low-degree PSD lacks.
- Through Zuiddam duality its success would imply a point in (2.1099, 2.148].

**Weakest point.** For binary codes, the analogous SDP has never improved the LP *asymptotically*, so the closest precedent is negative. Moreover, Las₂ ratios climbing toward 1 suggest the level-2 version is ϑ.
