# Step 20, session 2 — Branch A (Θ = ϑ): lead's red-team and synthesis (2026-12-16)

Seats Ψ-C (`seat_psiC.md`, construction principles) and Ψ-N (`seat_psiN.md`, necessary conditions). Reasoning only; about 0.58M tokens.

## Red-team: what is not new
- **Ψ-C Theorem A** says no exact finite relation in ℕ[C₇] certifies Θ ≥ ϑ (positive conjugate 1.274, Jensen). **This is Step 19 round 7's Theorem R8** (`r7_tight_fill.md` §5, BREAKTHROUGHS §6.1), specialised to powers of C₇. Its corollary, the minimal-polynomial relation 49·C₇ ≲ C₇³ ⊔ 7C₇² ⊔ 49K₁ holding only asymptotically, is in the same R7/R8 circle ("m divides Q"). So "Branch A is limit-only, like ω for matrix multiplication" is already established.
- **Ψ-C Theorem C** (finite alphabets with finite-range gluing are maximised by periodic words, so they keep a gap) restates NonPerronBarrier plus the Stage 17 automata kill (r11 H3).
- **Ψ-C Theorem B** (transfer filter f(H) ≤ Θ(H)^{1.0446}) generalises the lead's χ̄_f kill of the diagonal route. It is small.
- **Ψ-N's point about the "±3-face" figures:** random sets already score 81.4% / 96.5%. This agrees with Stage 29 Ceiling-1/2 (codes look random to every 2-point statistic). Ψ-C also notes that active energy = 1 − ρ, so "face concentration" is tautological as a Branch A target.

## What survives
1. **No contradiction is available from the known necessary conditions (Ψ-N) [Proved, one scope caveat].**
   - Each listed condition is implied by a relaxation whose n-th-root value is already ϑ:
     - 2-point (Delsarte): the conservation law, ±3 concentration, Thm 16-B1, the dual face;
     - Galois balance: Galois maps Delsarte inequalities to each other, and S42 prices the rest at e^{o(d)};
     - R29-1: Cauchy–Schwarz under 1_S, i.e. anchored 3-point positivity, with limit ϑ by S37;
     - Lemma P and jamming: these constrain constructions, not sets.
   - **This explains why the Galois obstruction kept being rediscovered without ever biting.**
   - **The caveat:** R29-1's inclusion in the S37 / Las₁.₅ class must be checked against the Stage 32 definitions.
2. **The one non-convex condition is marginal realizability (MR), a new framing (Ψ-N) [Proved].** Coordinate-block projections of S must be genuine probability profiles with bounded clique fibres.
   - MR kills the pure-±3 product spectrum in one coordinate (it needs |P̂(3)|² = t₁; any probability vector gives ≤ t₁²).
   - MR kills every product of bounded blocks ("product-fake lemma").
   - MR allows near-uniform low-order marginals, with slack 1.055^k on k-blocks.
3. **Gluing-loss accounting (Ψ-C) [Numerical, from ledger values].** In r12's identity the right target is the averaged excess 2(ϑ − A_{n+1}/A_n) → 0, not "loss → 0". The record's excess is 0.1177; the ϑ of the best 5-D intermediate (G_bridge900) already caps it at ≥ 0.1127. **So ≥ 96% of the gap is lost inside the intermediate's ϑ, not in rounding α.** Every 5-D-core gluing family is therefore limited by its building block's ϑ, not by how it is glued.

## The live question this session leaves
- **Q-Ψ (Ψ-N):**
  - Take the symmetrised Delsarte type-LP for C₇^d and add the constraint that the spectrum vanishes on all types of Hamming weight ≤ τd (orthogonal-array strength τd).
  - Does its value stay ϑ^d e^{−o(d)}?
    - **If it drops exponentially for every τ > 0:** near-ϑ sets must have bounded strength. MR then pits that against near-uniform marginals, which is a candidate lever for **Θ < ϑ**.
    - **If it stays at ϑ:** growing-strength nonlinear orthogonal arrays are the Branch A blueprint.
  - Ψ-C's concrete template for that blueprint: keyed codes S = L + K with a keyed Core-Sum identity [Proved]: |S| = ϑ^d / (1 + Σ_{L^⊥ ∩ Core} w·|1̂_K|²/|K|²). Built basis-free, since the Stage 41 extremisers were basis artefacts.
  - Q-Ψ is a small symmetrised LP that runs in seconds, not a search.
- **Prior art to check before Q-Ψ:** the Rao bound and Delsarte's orthogonal-array duality (dual distance), and gen21 W2-1 (MRRW1 / single-container sealed at level 1).

## Net
- No new theorem decides Θ(C₇).
- Branch A's finite-certificate impossibility was already R8.
- The necessary-condition route cannot produce a contradiction, because every known condition lives inside a relaxation with limit ϑ. **Only a non-convex, realizability-type condition can separate.**
- MR is the first such condition named. Q-Ψ is the one well-posed question that says whether MR has teeth.
