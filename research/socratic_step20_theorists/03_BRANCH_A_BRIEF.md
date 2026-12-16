# Step 20, session 2 — Branch A (Θ(C₇) = ϑ): brief

**Reasoning and synthesis only. No computation, no searches beyond targeted reads.** Rules from `00_BRIEF.md` apply: never in a silo, cite the nearest prior result, tag every claim [Proved] / [Numerical] / [Conjecture] / [Idea], and do not inch lower bounds. A construction matters only as evidence about which branch holds, or as a *principle* that would reach ϑ in the limit.

## What Branch A must overcome (all established)
- **Strictness at every n:** α(C₇ⁿ) < ϑⁿ for every finite n (ϑ is irrational). Equality can only hold in the limit.
- **NonPerronBarrier** (Lean): no finite nonnegative integer transfer matrix has Perron root ϑ^d, because ϑ has a conjugate −11.59 of larger modulus. **So no finite-state / periodic / transfer-matrix family reaches ϑ.** A ϑ-achieving family must be genuinely aperiodic or growing-dimensional.
- **Conservation law (discovery_v5 §4.1):** with ρ_d = |S|/ϑ^d, the weighted active-mode energy satisfies Σ (0.8019)^{n₁}(0.3569)^{n₂}|1̂_S(ω)|²/|S| = 1 − ρ_d. **Branch A ⟺ families with ρ_d = e^{−o(d)}**, i.e. almost all Fourier mass on the ±3 "Lovász face".
  - Records concentrate there: 92% at d = 5 and 99.3% at d = 10. Yet ρ_d still decays exponentially in every known family: (3.2588/3.3177)^d.
- **Linear codes cannot do it:** the evidence says they stop at 7^{3/5} = 3.2141 (Conjecture L, `L1_linear_state.md`). Branch A needs nonlinear families.
- **Jamming:** continuous unpinned torus packings jam at r = 7/8 (MS-W4-5). Lattices jam near 3.21 (Step 18). Local cavity moves are rigid around the 367 / 1,109 / 3,686 / 12,127 cores (frontier_v2 MS-W3-5/6, W4-4).
- **Diagonal transfer is dead** (lead, this session) [Proved]:
  - Pushing Θ(C₇⊠C̄₇) = 7 into C₇ powers needs C̄₇ ≲ C₇^{⊠s} with s = log ϑ̄/log ϑ = 0.627.
  - The spectral point χ̄_f forces s ≥ log(7/3)/log 3.5 = 0.676, so this route caps at Θ ≥ 7^{1/1.676} ≈ 3.19.
- **Record history:** 33^{1/3} = 3.2075; 108^{1/4} = 3.2237; 367^{1/5} = 3.2579; 134,753^{1/10} = 3.2580; d = 700 (C23) gives 3.25884.
  - Since Stage 25 every gain has come from glued products of the 5-D core (baseR5 / H₆ / G_710 bridges).
  - Step 18 found that G_710's ϑ allows 3.2613, and G_bridge900 reaches 3.2613 in ϑ, not α.
  - The 2026 literature (Itty et al.; Buys–Polak–Zuiddam) gives only lower records ≤ 3.2588.
- **Analogy:** where Θ = ϑ is known (C₅; vertex-transitive self-complementary graphs; Kneser graphs), the proof is a single explicit code meeting ϑ at a finite power. For C₇ that is impossible (strictness), so the mechanism must be new.

## Seats
- **Ψ-C (construction principles):**
  - What *principle*, not search, could produce a family with ρ_d = e^{−o(d)}? Candidates to reason about: growing-dimension recursive / substitution constructions that escape NonPerron (non-constant substitution rules; hierarchical, quasicrystal-like with growing windows); probabilistic templates with absorption; families concentrating on the ±3 face by design.
  - For each, say which established barrier it must evade, and whether it plausibly can.
  - Identify what the 5-D core gluing loses per step (r12's gluing identity D_n = 7A_n − 2A_{n+1}), and whether any principle drives that loss to o(1).
- **Ψ-N (necessary conditions):**
  - What must a sequence S_d with |S_d|^{1/d} → ϑ satisfy? Use the conservation law, ±3-face concentration, Galois balance (W29.1, R29-1), the dual face structure (Stage 26: optimal face dimension 7ⁿ − 5ⁿ − 2n), the Core-Sum identity for nonlinear sets (Step 16 Thm 16-B1), the jamming results and Lemma P.
  - **Do these conditions conflict?** A contradiction proves Θ < ϑ. A consistent asymptotic ansatz (for example a limiting measure or type profile satisfying all of them) is evidence for Θ = ϑ and a blueprint for Ψ-C.
