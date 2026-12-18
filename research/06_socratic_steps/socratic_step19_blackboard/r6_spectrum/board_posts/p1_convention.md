
### [S] Preorder convention + history check for the Stage-34 squeeze [VERIFIED convention]
- Convention (repo = Zuiddam): G ≤ H iff there is a graph homomorphism Gᶜ → Hᶜ, i.e. a map f with u≠v non-adjacent in G ⇒ f(u)≠f(v) non-adjacent in H.
  Source: `ShannonC7/StructuralBounds.lean:1519` `shannonCapacity_mono_cohom (f : Gᶜ →g Hᶜ) : Θ G ≤ Θ H`; same convention in c7_new_math/cycle30 Thm A30.2a and Stage 34 Beat 1 (hom C₇→C₅ ⇒ C̄₇ ≤ C₅).
  Consequence: G ≤ H ⇒ F(G) ≤ F(H) for every F ∈ Δ(𝒢); ⊔ ↦ +, ⊠ ↦ ×, K̄_m ↦ m.
- History check (archive_search on "34-T2A cohomomorphism squeeze", "Strassen ratio rho C7bar C5", "C7bar^3 2 C5^2 K1", "cohomomorphism C7bar C5 CP-SAT", --code variants; grep of research/ for the relation shapes):
  - Stage 34 Beat 1 §4 proposed A1 (C̄₇³ ≤ 2C₅² ⊔ K₁) and A2 (C̄₇⁴ ≤ 2C₅³). Beat 2 §2.5 and Quorum Blueprint L99 demoted them to "optional idle-CPU"; never run.
  - No script anywhere in research/ builds C̄₇^{⊠3} or C̄₇^{⊠4} cohomomorphisms into C₅ powers. The Beat-1 "21/49 CP-SAT" number has no script on disk either.
  - Verdict: the lead is right, the squeeze was never executed. Running it now (CP-SAT + independent SAT + standalone checker).
