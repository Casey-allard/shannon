# Seat: prior art for the complex / time-direction / Riemannian lens (2026-12-18)

- **Seat:** prior art (read-only sweep). Campaign: `research/08_open_exploration/2026-12-18_complex-riemannian-lens/`.
- **Corridor (unchanged):** 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954. Nothing in this file moves it.
- **Method:** about 45 `scripts/archive_search.py` queries (§13), direct reads of every file named in the brief, `git log --follow --diff-filter=A` first-commit dates, and five small exact checks run in memory (no files written; code in §11).
- **Tags:** every numbered item is prior art unless marked. "Checked here" means I re-derived the stated fact with exact arithmetic in this sitting.

Notation as in the brief: A = A(C₇), W_s = I + sA, m_n(s) = min over the simplex of pᵀW_s^{⊗n}p, F_n(s) = m_n(s)^{−1/n}, u₁ = 1/(2cos(π/7)) = 0.554958. Older files write α, γ or a for s, Φ_COP(α) or 1/m for F_nⁿ, and L_α for W_s.

---

## 0. One screen

1. **The s-interpolation is older than this week.**
   - It is Stage 18's "Door C1''" Θ_COP(α) (git 2026-12-07), with Θ ≤ Θ_COP(α) ≤ ϑ for every α in (u₁, 1].
   - Before that it was c7_new_math cycle 24's "non-PSD Motzkin–Straus homotopy" (2026-12-03).
   - It was then developed in Stage 26 cycles 19–21 (2026-12-11), Stage 27 (free energies f(θ), g(α)), Stage 29 (the J₃ parity involution) and Stage 30's coupling-constant identity (1/n) ln α_n = ln ϑ − ∫_{u₁}^{1} Λ_n(s) ds/s (2026-12-12).
   - Of the 2026-12-18 open-exploration campaign texts (READMEs and seat files), only the parallel SPC seat `2026-12-18_spc-proof-blackboard/seats/basecases.md` cites any of these (Stage 18 Thm 4B.1).
2. **The golden point is old at n = 1 and n = 2.**
   - Stage 18 Thm 4B.1 proved the two n = 1 closed forms, the switch at 1/φ, and λ_min of W_s on the P₄ block = 1 − sφ. Stage 30 §3.1 re-derived them: Λ₁ jumps from 0.227458 to 0.145898 at 1/φ, which is the kink.
   - Stage 18 Thm 4B.2 found that the n = 2 record branch loses its K₄ core at exactly s = 1/φ. The core weight is (1 − s − s²)/((1 − s)(1 + s)³), checked here.
   - New on 2026-12-18: the Fibonacci/Cassini values at the convergents, the golden null vectors of the n = 3 record point, and the end of the 57-state basin.
3. **The fiber run-length lemma is Stage 27 Proposition 2.2.**
   - It comes from the round 1 spectrum chair and was certified exact in round 2.
   - Statement: every local minimiser has W_SS ⪰ 0 (because m > 0). So once s > 1/(2cos(π/(k+1))), the support contains no induced coordinate path P_k.
   - The file writes out the ladder: 0.554958 (P₆), 0.577350 (P₅), 0.618034 (P₄), 0.707107 (P₃).
   - The P₂ rung (merge an edge whose weight is ≥ 1) is Stage 26 Thm U21-1.
4. **The n = 2 record branch used by the C1 certificate, G2, Wave 5 and s-profiles is Stage 18's f₂*.** Checked here four ways (§2, §11).
5. **The pseudo-Euclidean split of W_s for s > u₁ is old, and so are the attempts to use it.**
   - The split has signature (5,2) per coordinate. The negative space is "an odd number of ±3 coordinates", of dimension (7ⁿ − 3ⁿ)/2.
   - It appears as a Krein super-metric (+I₅) ⊕ (−I₂) in c7_frontier_v2 seminar 1. Its k-loop supertraces for k ≥ 3 were killed as Wall 7.
   - It appears as the "tachyonic stop-band parity condensate" in Stage 27 Thm H3.1, and as the J₃ involution in Stage 29.
   - The s-interpolation is exactly the k = 2 member of that k-loop family, with s = γ².
6. **Seals on angle (b).**
   - Sealed: every attempt to turn an indefinite (Lorentzian or Krein) Gram, or a Galois-conjugated certificate, into a sound multiplicative bound. The seals are ConicSubmultCollapse.lean, the B2.5 boost lemma, the 37-E6 Minkowski fan, S26-A1(2), Stage 15 B2 and Wall 7.
   - Sealed: pointwise geodesic or Riemannian packing, which stops at 3.5.
   - Not sealed: Fisher–Rao or Hellinger geometry on the simplex. It is named in FS-2 and Stage 29 White Space 7 and has never been run.
7. **Angle (c).**
   - Lee–Yang has only been done in the fugacity variable. It is sealed at low fugacity (Stage 37 Thm LY-Blindness), and the zeros are real for n ≤ 3.
   - Nobody has looked at m_n(s), or at the branch polynomials, for complex s. The exact n = 2 branch polynomials are on disk.
   - The Galois conjugates of u₁ are the other two singular points of W_s (Discovery Lab note).
8. **Angle (a).**
   - Transfer matrices along a coordinate exist in Stage 17, Stage 26 (U19-3, U21-2c), Stage 27 (fiber transports) and r12 (gluing).
   - NonPerronBarrier.lean seals finite-state transfer matrices for *attaining* ϑ.
   - The per-run Chebyshev picture (D_k = s^k U_k(1/(2s)), rotation angle θ with cos θ = 1/(2s), Hecke numbers 2cos(π/q)) appears nowhere in the record.
   - The only "golden time evolution" in the record is Stage 26's rounded Fibonacci trajectories. Its rate is exactly φ, far below Θ.
9. **Coincidences, with no mechanism recorded.**
   - log₇ϑ(C₇) = 0.6162987 versus 1/φ = 0.6180340 (Stages 14, 26, 27).
   - Stage 30's heuristic freezing points s_c(d) ≈ 0.59–0.62 for d = 5..8.
   - The m1-lc observation ρ ≤ (√5 − 1)/2.
   - Stage 26 U19-2's (α_crit)² = 1/φ, which is not a 4-run rung (checked here).

---

## 1. Lineage of the s-interpolation (oldest first; dates are git first-commit dates)

| Date | Path | Object and result | Status | Hidden assumption that failed / lesson |
|---|---|---|---|---|
| 2026-12-03 | `research/01_spectral_and_upper_atlas/c7_new_math/cycle24/banach/cycle24_banach.md` (Thm B24.1, B24.2) | Homotopy B(τ) = (1−τ)B_lov + τ(I + A), which is I + cA on C₇. γ_n(B)^{−1} = (min_Δ xᵀB^{⊗n}x)^{−1}. The right derivative at the ϑ end is negative on C₇ (n = 1: −0.6220; n = 2: −0.5150) and zero on C₅² and K(7,3). PSD + N (𝒦⁽⁰⁾) gives exactly ϑ for every τ. Indefinite B makes γ₂ < γ₁² immediately past u₁, via the direction 1 ⊗ v_min. | proved + numerical | Every Kronecker-stable cone inside 𝒦⁽⁰⁾ is PSD, N or DNN, so a conic relaxation of the homotopy stays at ϑ′. The first use of the timelike direction 1 ⊗ v_min is already here. |
| 2026-12-07 | `research/02_discovery_stages/stage18/round4/asymptotic_r4b.md` | Θ_COP(α) := lim (min_Δ pᵀL_α^{(d)}p)^{−1/d} ∈ [Θ, ϑ] for α ∈ (u₁, 1] (Prop 3C.3). Thm 4B.1: n = 1 exact, golden switch. Thm 4B.2: n = 2 f₂* exact, 21→20 at 0.5635461760, 20→16 at 1/φ. Thm 4B.3: correlated log-Gaussian ceiling ϑ(u₁/α)^{γ_Lov}. Thm 4B.4: MGF factorisation, Danskin slope s_d, Hölder interpolation in ln α. Melting α_melt ≈ 0.5877–0.5956: an 87-vertex C₃×{−I} wave at d = 3 beats f₂* at α = 0.60 (3.275821 > 3.274606). | proved (4B.1–4B.4); numerical (melting) | Θ_COP(α) < ϑ for some α is "genuinely open"; it needs a non-conic proof that escapes ConicSubmultCollapse. Smooth (log-Gaussian) fields cannot follow F_∞. |
| 2026-12-07 | `research/02_discovery_stages/stage18/lean_proto/Stage18UB.lean` | `cop_alpha_indepNum_le` (L186): α(G)·min_Δ pᵀLp ≤ 1 for every symmetric L with unit diagonal and zeros on non-edges. `subthm_C1_cop_alpha_stage18_open` (L666) is the open lemma. | Lean prototype, 0 sorry apart from the 2 isolated open lemmas | Soundness of every F_n(s) as an upper bound is machine-checked (prototype, outside `ShannonC7/`). |
| 2026-12-11 | `research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle19_recovery/CYCLE19_UR1_REPORT.md` | U19-1: exact 13-vertex chiral ground state 9K₁ ⊔ K₄ at n = 2 (49/505 at s = 3/4). U19-2: all 240,100 mixed-chirality unions of optimal 10-codes acquire a 2-D negative-definite tangent plane iff α > φ^{−1/2}, with (α_crit)² = u₁(C₅) = 1/φ. U19-3: the slice-bag identity along one coordinate, and a stride-2 seven-step monodromy that never closes on C₇ (0/4, 0/14, 0/63, 1/266 return words) while it always closes on C₅ controls. | proved (iv(55)) | Barrier statements only; there is no all-n bound. |
| 2026-12-11 | `.../frontier/cycle20_recovery/CYCLE20_UR1PLUS_REPORT.md` | U20-2: mixed kernels L_{u₁}^{⊗(d−k)} ⊗ Q; the P₄ fiber at u₁ carries Ψ(P₄, L_{u₁}) = 2(2 − u₁)/(1 + u₁ − u₁²) = ϑ − 1. | proved | The P₄ fiber is native at u₁ (it is the n = 1 optimum K₁ ⊔ P₄). |
| 2026-12-11 | `.../frontier/cycle21_recovery/CYCLE21_UR1PP_REPORT.md` | U21-1: sliding mass along e_a − e_b changes the value by 2t²(1 − M_ab), so edges with weight ≥ 1 are removable (the P₂ rung). Bridge 1 (Hoeffding): Θ ≤ Θ_COP(α_θ) ≤ Θ_mix(θ) ≤ ϑ with α_θ = u₁ + θ(1 − u₁). U21-2c: a 30-state transfer-matrix DP proves Ψ_{2,1}^∞ = 7 + ϑ. | proved | Proportional-rank mixing gives the same window. |
| 2026-12-12 | `research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/spectrum_proposals.md` (L172–177) | **Prop 2.2:** W[S,S] ⪰ 0 at every local minimiser, so P_k is forbidden past 1/(2cos(π/(k+1))). Notes that L_α^{⊗n} has (7ⁿ − 3ⁿ)/2 negative eigenvalues. | proved; certified exact in `round2_adversarial_repair/ROUND2_FORMAL_VERIFICATION_NOTES.md` L24, L119–120 | Explains melting; it cannot bound independent sets directly (their W[I,I] = I). |
| 2026-12-12 | `.../stage27_exact_theta_c7_seminar/round1_proposals/harmonic_proposals.md` (§0 item 5, Thm H3.1) | f(θ) = log Θ_mix(θ) is concave and non-increasing; g(α) = log Θ_COP(α). If Θ < ϑ then f has a negative initial slope or a kink. **Tachyonic Z₂ stop-band:** λ₃(α) = 1 − α/u₁ < 0, so pᵀW_s^{⊗n}p = ((1 + 2s)/7)ⁿ + E₊ (even n₃) − E₋ (odd n₃). Reaching ϑ^{−n} needs a sign cancellation of 1.369762ⁿ at s = 0.75. Critical occupancy θ_* = log₇ϑ = 0.61630. | proved (concavity, sandwich); idea (barrier programme) | The parity split is exact, but no inequality was extracted from it. |
| 2026-12-12 | `research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track1_coupling/S30_1_COUPLING_LAMBDA.md` | Thm R30-1 (coupling-constant identity); n = 1 exact with the golden switch (§3.1); the n = 2 phase diagram, with 1/m₂ = 9 + 4/(1+s)² MILP-certified at the six points s = 0.70, 0.75, …, 0.95; susceptibilities χ₁ = 0.059906, χ₂ = 1.862564; Thm 30-1C-1 (fixed p is strictly convex in τ = ln s, the infimum is not); Thm 30-1C-3 (Clausius–Clapeyron: rate ≥ 3.2588407547 forces ∫Λ ds/s ≤ 0.01789, so the whole gap lives in [u₁, ~0.61]); Table 3.1 freezing points s_c(d). | proved / certified numeric / heuristic numeric as tagged there | Open: Λ_∞ = inf Λ_n(u₁⁺) > 0, and nondegenerate χ_n. |
| 2026-12-12 | `research/05_exact_theta_stages/stage29_grand_discovery/beat1/BEAT1_PHYSICS_TORUS.md` (Mechanism 1); `beat2/BEAT2_ADVERSARIAL_REDTEAM_REPAIR.md` §1.1 | J₃ = (I − 2Π_{±3})^{⊗n} parity involution: pᵀLp = E₊(p_even) − E₋(p_odd) with p_even ≥ abs(p_odd). A rank-1 chasm separates true distributions on {0,±3}ⁿ (rate 3.0654 at 0.75) from X_Lov. The red team: the bare spectral moments of T_G(λ)⁷ cap at 3.5; edge-smeared COP minimisers may climb; dualising the pointwise constraint was proposed and not run. | proved (identities) / numerical | A sign-problem picture of the same pseudo-Euclidean split. |
| 2026-12-16 → 18 | Operation C₇ Crash Phases 3–5; c7_discovery_lab (C1, FP-2, G2, T-09); Grand Blackboard Waves 1–6; `08_open_exploration/2026-12-18_*` | LC/IT-GAP, C1, SP, G2, p* at n = 3, s-profiles, golden-convergents, subproduct-C1. | as recorded in WORKING_STATE | These build directly on objects 1–3 above, mostly without citing them. |

**Krein k-loop family (c7_frontier_v2), where the s-interpolation sits as the k = 2 member.**
- `research/01_spectral_and_upper_atlas/c7_frontier_v2/seminar1/SEMINAR1_SYNTHESIS.md` (Candidate 1, L50–62) splits A_γ = I + γA(C₇), for γ > u₁, as E_γ − O_γ with Krein metric (+I₅) ⊕ (−I₂) on {0,±1,±2} versus {±3}. It then proposes Tr((A_γ^{⊗d}F)³) as a bound.
- `.../c7_frontier_v2/stage3/exp_u1/EXP_U1_REPORT.md` (git 2026-12-05) killed every k ≥ 3 ("Wall 7: universal indefinite k-loop Krein supertrace instability"): the uniform point loses global minimality strictly below the targets on both C₅ and C₇.
- For k = 2, Tr((A_γ^{⊗d}F)²) = pᵀ(A_γ∘A_γ)^{⊗d}p = pᵀW_{γ²}^{⊗d}p. So the brief's frame is the k = 2 case, which is sound for every s by Motzkin–Straus-type soundness (Stage18UB).

---

## 2. The golden point 1/φ in the record

| Where | What | Status | Relation to 2026-12-18 work |
|---|---|---|---|
| Stage 18 Thm 4B.1 (`asymptotic_r4b.md` §2.1) | 1/m₁ = (5 − s − s²)/(1 + s − s²) on [u₁, 1/φ] with support K₁ ⊔ P₄ = {0,2,3,4,5}, and 1/m₁ = (4 + 2s)/(1 + s) on [1/φ, 1] with support 2K₁ ⊔ P₂. Proof: all 127 supports. λ_min(L_s restricted to P₄) = 1 − sφ vanishes at 1/φ. The two curves cross where (1 − s)(s² + s − 1) = 0. The outside slack at u₁ is "minus the minimal polynomial of u₁", which pins Φ(u₁) = ϑ. | proved | Identical to golden-convergents result 1 (checked here at 3/5, 8/13, 21/34: same rationals, e.g. 31/101). |
| Stage 30 §3.1 | Same n = 1 solution. Λ₁ jumps from 0.227458 to 0.145898 at 1/φ and then rises to 1/6; 1/m₁(1/φ) = 2φ. | proved | Λ = s m′/m, so the jump is exactly golden-convergents' kink (slopes 0.11373 and 0.07295). |
| Stage 18 Thm 4B.2 (§2.2) | f₂* = 13-vertex chiral block ⊔ 8-vertex block (K₄ = {3,4}² plus 4 pendants Z₄(2,3)), no edges between the blocks. The K₄ core weight is w(3,3) = (1 − s − s²)/((1 − s)(1 + s)³), so the 20→16 drop happens at exactly 1/φ. | proved; **checked here exactly** (0 inter-block edges; w(3,3) matches the closed form and is + at 3/5, 8/13, 21/34 and − at 13/21, 5/8) | The n = 2 analogue of the golden boundary. It is a weight extinction (a first-order KKT boundary), not a loss of PD: the 8-block determinant has no factor s² + s − 1. Cassini shows here too: at 3/5 the numerator is 1/25, giving w = 25/1024. |
| Stage 30 §2.3 | n = 2 phases: [0.575, 0.615] H₈ + 2H₆ (support 20), then [0.615, 0.665] 4K₁ + 2H₆ (support 16) on a coarse grid. | numerical | Agrees with Stage 18's exact 20→16 at 1/φ. |
| Stage 26 U19-2 (`CYCLE19_UR1_REPORT.md` §3) | A 2-D negative tangent plane on every mixed union iff α > φ^{−1/2}; λ₂ = −4.6e−66 at φ^{−1/2} on the 14-vertex union U*. | proved (75-digit) | A second golden pin at n = 2. **Checked here:** U* has no coordinate or diagonal run longer than 2, so this is not the P₄ rung applied to the s² weights. Its mechanism is unexplained in the record. |
| Stage 18; Stage 26 U19-2; Stage 30 §3.4 | 1/φ = u₁(C₅). In the C₅ control, Λ_{2m}(s) ≡ 0 on [1/φ, 1] for C₅^{2m}. | proved | The golden point of C₇'s window is the Lovász point (left end) of C₅'s window. Elementary reason, not written in the record: λ_min(A(P₄)) = −φ = λ_min(A(C₅)). |
| Stage 30 Table 3.1 / 3.2 | Melting s_c(d): d = 1 exactly 0.6180; d = 2 0.677; d = 3, 4 about 0.650–0.655; d = 5..8 about 0.590, 0.600, 0.600, 0.605 (the d = 8 jump is between 0.595 and 0.620). | proved (d = 1); heuristic numeric (d ≥ 3) | No record asks whether s_c(d) tends to 1/φ (see §10). |
| `research/05_exact_theta_stages/stage26_theta_c7/primal/cycle3_fibonacci/README.md` | (i) Rounded Fibonacci trajectories t_{j+2} = t_{j+1} + t_j on ℝ/7ℤ: lim P_n^{1/n} = φ exactly (upper bound and construction). (ii) Cassini's identity for Fibonacci lattices: the output graph collapses to its first two coordinates, at most 10 words. (iii) 7^{1/φ} > ϑ, so 7^k-word linear codes at Fibonacci ratios ≥ 13/21 are impossible, while 8/13 is the open [13,8]₇ target. (iv) It cites Stage 18's "genuine golden-ratio threshold in a finite variational model". | proved | Cassini identities were already used in the record, for a different object. The golden rate there is a hyperbolic (Anosov) time evolution, at rate φ ≪ Θ. |
| `research/07_mechanism_campaigns/operation_c7_crash/phase5/m1-lc/README.md` | ρ := ⟨u,Ku⟩/Var_p(h) ≤ (√5 − 1)/2 at all tested KKT points; dropped as a proof route. | numerical | An unrelated golden appearance (a ratio of variances, not s). |

**What is new in the 2026-12-18 golden work, relative to all of the above:** the Fibonacci/Cassini closed forms of m₁ at convergents, the n = 3 record point's degeneracy (rank 81 with golden null vectors on six 4-path fibers), the linear vanishing λ_min(K_T) ≈ 0.0635(1/φ − s), C1 through the boundary, and the end of the 57-state basin at 1/φ by outside slack (`2026-12-18_subproduct-c1-conjecture/checks/golden_check.py`).

**Identification checked here (§11).** The record n = 2 branch is Stage 18's f₂*:
- (i) The s-profiles S20 is Stage 18's 20-vertex support translated by (−1, −1).
- (ii) `c7_discovery_lab/checks/c1_n2_certificate.json` Q factors contain Stage 18's block denominators: 4s⁸ − 4s⁵ − 5s⁴ − s³ − s² + s + 1 (S21), s⁴ + s³ + s² − s − 1 (S20), and (1 − s)(1 + s)³.
- (iii) Stage 18's closed form gives m₂(3/5) = 143104/1534511 = 0.0932570702, which is the G2 candidate value.
- (iv) The switch point is the same: 0.5635461760 (Stage 18) and [0.5635461759667167, 0.5635461759667169] (Discovery Lab).

**n = 3 (checked here).**
- The W6 record point p* (87 states, s = 3/5) has a weighted stabiliser of order 3 in D₇≀S₃: a cyclic coordinate rotation with sign twists, and no −I. So p* is not Stage 18's 87-vertex C₃×{−I} wave.
- Stage 18's wave has rate 3.275821, so m ≈ 0.028447; p* has m = 0.0284380.
- Stage 18 put the n = 3 over n = 2 crossover at about 0.5877; s-profiles puts it at about 0.575.

---

## 3. The path-threshold ladder and the fiber run-length lemma

**Present in the record.**
- **Stage 27 Prop 2.2** (spectrum chair; `spectrum_proposals.md` L172–177; certified "100% exact" in `ROUND2_FORMAL_VERIFICATION_NOTES.md` L120).
  - Statement: for any local minimiser p* with support S, the second-order condition on 1⊥ together with W_SS p = m1 (m ≥ 7^{−n} > 0) gives W_SS ⪰ 0.
  - Consequence: "for every k ≥ 3, once α > 1/(2cos(π/(k+1))) (0.554958 for P₆, 0.577350 for P₅, 0.618034 for P₄, 0.707107 for P₃) the support S cannot contain any induced 1D path P_k along any coordinate axis."
  - The strict version in this campaign's brief (strict local minimiser ⇒ W_SS ≻ 0 ⇒ strict inequality) is the same two-line proof with the strict second-order condition.
  - Also summarised in `research/06_socratic_steps/socratic_step19_blackboard/review/10_stages25_27.md` L680.
- **P₂ rung:** Stage 26 Thm U21-1 (`CYCLE21_UR1PP_REPORT.md`): an adjacent pair with M_ab ≥ 1 can be merged without raising the value. That is the k = 2 rung at s = 1 (Motzkin–Straus).
- **P₄ rung at n = 1:** Stage 18 Thm 4B.1 (λ_min = 1 − sφ). The P₄ fiber carries ϑ − 1 at u₁ (Stage 26 U20-2).
- **P₃ rung:** Stage 30's adversarial repair (`phase3_audit/STAGE30_ADVERSARIAL_REPAIR.md` L72) corrects a sign claim about the middle entry (1 − 2s)/(1 − 2s²) of (I + sA_{P₃})^{−1}1. Its denominator is det(I + sA(P₃)), which vanishes at 1/√2. W1-STAT-01 (`c7_grand_blackboard_2026_12_17/WAVE1/W1_STAT.md` L41–75) records a support jump 14→12 on its n = 2 QP branch at s ≈ 0.707 ≈ 1/√2, where its β-concavity flips sign. That this jump is caused by a P₃ fiber has not been checked.
- **Certification of PD on a branch:** W5-G2IN (`WAVE5/W5_G2IN.md`, `WAVE5_VERIFY.md` §6) certifies W_SS ≻ 0 on the n = 2 branch over [u₁, 3/5] by Sylvester minors.
- **Equality case at the P₄ rung:** golden-convergents (n = 3, p* singular at 1/φ on six 4-path fibers).

**Absent from the record (no hits for Chebyshev U_k paths, continued fraction, rotation number, Hecke group, or 1/(2s)):**
- the transfer-matrix derivation D_k = det(I + sA(P_k)) = s^k U_k(1/(2s)), with the recursion D_k = D_{k−1} − s²D_{k−2};
- the elliptic Möbius rotation by θ with cos θ = 1/(2s) (all of [u₁, 1] lies in the elliptic range s > 1/2), whose k-th rung is (k+1)θ = π;
- the Hecke reading s_k = 1/λ_{k+1} with λ_q = 2cos(π/q) (Hecke 1936);
- the identity P_{2m} ↔ C_{2m+1}: λ_min(A(P_{2m})) = λ_min(A(C_{2m+1})), so P₂, P₄, P₆ sit at the Lovász points of C₃, C₅, C₇. The record states only 1/φ = u₁(C₅).
- diagonal-run thresholds (a run along a direction of weight w has block I + s^w A(P_k)). This does **not** explain U19-2 (§2).

**Diagnostic.** Prop 2.2 is local: one fiber, one minimiser. It explains melting and restructuring, but it does not bound F_∞, because independent sets have W[I,I] = I. Any use of the ladder for Θ must couple fibers through the KKT system or through n.

---

## 4. Angle (a): time direction (transfer matrix along a run, rotation, Hecke)

| Path | What was tried | Result / status | Failed assumption | Bearing on (a) |
|---|---|---|---|---|
| `research/02_discovery_stages/stage17/round1/holonomy_r1.md` §H2 (L97–137) | Z(C₇⊠G; z) = Tr T_G(z)⁷ = Σ_ξ Tr T_G(z;ξ)⁷ with Peierls/Aharonov–Bohm phases; spectral inversion cancels the zero-flux sector. Phase-binned K-state compression. | exact toy identities; no all-n bound | Monotone/PF bounds see only ξ = 0 (Wall 28 Thm A1); the binned version keeps a 3.5 ceiling past n = 3 | The C₇ coordinate itself as a periodic "time" of length 7. Related to (a), but it uses the fugacity, not s. |
| `research/02_discovery_stages/stage17/round1/wildcard_r1.md` (L158–199) | Witten-index odd-trace cancellation Tr T⁷; independence polynomials real-rooted. | numerical | Bare spectral moments are blind to signs | Same transfer-in-the-cycle-direction idea. |
| Stage 29 Beat 2 Catch 1B | Bounding Tr T_G(λ)⁷ from Tr T, Tr T², Tr T³. | proved counterexample: moments cap at 3.5 | Moment data are too weak | Seal for moment-only transfer bounds. |
| Stage 26 U19-3 | Slice-bag identity pᵀL^{(n)}p = α Σ_r (p_r + p_{r+1})ᵀL^{(n−1)}(…) − (2α − 1) Σ_r p_rᵀL^{(n−1)}p_r; stride-2 collision floor; seven-step return operator T₇. | proved identity and floor; numerical monodromy | The floor stops at ϑ-level | The closest existing "transfer along a coordinate" inside the s-interpolation itself. |
| Stage 26 U21-2c | 30-state transfer-matrix (max-plus) DP proving Ψ_{2,1}^∞ = 7 + ϑ. | proved | — | A transfer matrix used for an exact value, not for the s-window. |
| Stage 27 harmonic H3(C) | Fiber transports T_j(u) along base coordinates, plaquette curvature F_ij, seven-loop holonomy. | idea | — | Holonomy along runs; never computed. |
| `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r12_gluing_loss.md`; Stage 26 `dual/cycle3_box_gluing/SLACK_HOLONOMY.md`, `dual/cycle3_gluing_census/ROUTING_ENERGY.md` | Box-gluing loss D_n = 7A_n − 2A_{n+1} (= the α-ratio); exchange rigidity (a 7-step loop C₀→C₂→…→C₅→C₀); Hypothesis AR tested on all 21,336 optimal 33-code atlases. | proved identity; AR killed at k = 2 (max tensor-stable bound 0.300 < 0.3647; only a hand-built non-optimal atlas reaches 53/16) | Optimal codes are exactly the ones that route well | The "time" around the cycle is exhausted at k = 2. |
| `ShannonC7/NonPerronBarrier.lean` | No finite nonnegative integer transfer matrix has spectral radius ϑ^m (conjugate −11.59). | Lean-certified | Finite-state periodicity | Seals finite-state transfer constructions that *attain* ϑ; says nothing about upper bounds via transfer. |
| FS-3 (`c7_discovery_lab/seats/field-analysis-dynamics.md` L19, L124+) | Non-stationary (S-adic) substitutions and joint spectral radius. | idea | — | Named only. |
| Stage 26 primal `cycle3_fibonacci/README.md` | Hyperbolic toral time evolution (matrix [[0,1],[1,1]]) with rounded outputs: rate exactly φ. | proved | Rate φ ≪ Θ | The only exact "golden time evolution" in the record. |
| Stage 26 `dual/cycle6_fused/CYCLE6_REPORT.md` (L92–95) | Riccati map R_k = b_k − c_k/R_{k−1} for the Krawtchouk three-term recurrence, outside the root band. | proved (linear-code barrier O1-1) | — | Same Möbius/Riccati iteration as the path determinant, used on a different object (linear codes). |
| β = ln(1/s) as time: W1-STAT-01; FP-2 (`seats/field-probability.md`); Stage 30 Thm 30-1C-1; Stage 18 Thm 4B.4 | g_n(β) = log m_n(e^{−β}) has g″ = E_q[a] − Φ_n. Fixed-p log-convexity in τ = ln s; Hölder interpolation in ln α; Danskin slope. | proved identities; concavity conjectured on [u₁, 0.60] and false past ≈ 0.707 on the n = 2 branch | The optimised pressure is not convex; it has jumps at transitions | "Time = log-coupling" is well explored; it reaches the LC/C1 programme. |
| Hecke | Only the Hecke *algebra* of the wreath product appears (`socratic_step23_convocation/representation_theorist/README.md` R4: non-commutative, but the 2-point matrix-valued collapse kills any gain). | — | — | Hecke-group language is absent. |
| "Maslov" | Only tropical/Maslov dequantisation of Hadamard powers (`c7_new_math/cycle1/banach/cycle1_banach.md` §3.2). | — | — | The Maslov index or rotation number of a transfer matrix is absent. |

---

## 5. Angle (b): Euclidean → pseudo-Euclidean, Riemannian, Fisher–Rao

**The Euclidean endpoint.** `research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_twistor/RIEMANNIAN_GRID.md` ("optimal margin on a round sphere"):
- W_{u₁}^{⊗n} is the Gram matrix of unit vectors on a round sphere. Distinguishable pairs sit at π/2, confusable pairs at most arccos(u₁ⁿ).
- This tensor construction maximises the minimum confusable inner product among all unit Gram representations. The optimal angular margin is arcsin(u₁ⁿ).
- So s = u₁ is exactly where the brief's Gram picture stops being Euclidean.

**The signature change.** For s in (u₁, 2.247), W_s has eigenvalues 1 + 2s cos(2πk/7), which are positive for k = 0, ±1, ±2 and negative for k = ±3. That is signature (5,2) per coordinate, and ((7ⁿ + 3ⁿ)/2, (7ⁿ − 3ⁿ)/2) for W_s^{⊗n}. The negative space is the odd-n₃ Fourier sector. Recorded as:
- Stage 27 Prop 2.2 (the count);
- Stage 27 H3.1(3) (tachyonic condensate);
- Stage 29 J₃ involution;
- c7_frontier_v2 seminar 1 Krein metric;
- Stage 26 S26-C1 ("exponential Fourier power on odd-n₃ modes" forced inside the ψ̂₂ carrier, `stage26_theta_c7/dual/CYCLE1_REPORT.md` §4.2);
- Stage 17 axis suppression (P(±3e_k) controlled by Δ_Lov).

The first use of a timelike direction by the minimiser is c7_new_math B24.2(3) (1 ⊗ v_min bends γ₂ below γ₁²).

**Seals that apply before spending (angle b).**
- `ShannonC7/ConicSubmultCollapse.lean`: if every Kronecker power of M is copositive, then M_sym ⪰ 0 or M ≥ 0. Every ⊗-closed copositive relaxation is ≥ ϑ.
- **Thm B2.5, handle-sign dichotomy** (`socratic_step19_blackboard/blackboard/r6_branchB.md` L188–221). For signed orthonormal representations in ℝ^{a,b}, a Lorentz boost of rapidity t moves the handle overlap to any value. So every sound, ⊗-submultiplicative cost that depends only on the signature and the handle overlap is ≥ a + b ≥ minrk_ℝ. On C₇ that is ≥ min(Euclidean value, 7/2) ≥ ϑ. B3.1 "Lorentzian / indefinite-handle ϑ hybrids" is KILLED. This is the record's hyperbolic-rotation picture (a boost lemma on representation vectors).
- **Thm 37-E6, Minkowski spacetime fan** (`stage37_first_principles_reset/new_processes/01_YINAN_LI_OP_AND_SPECTRUM_INTERPOLATION.md` §3.3): no pointwise boost penalty f(cosh(2η)⁻¹) makes an indefinite ϑ₀ sound on K̄_m.
- **S26-A1 item 2** (`stage26_theta_c7/dual/CYCLE1_REPORT.md` §3): indefinite signature mixing; the Kronecker cross-term M₁₋⊗M₂₋ → (M₁⊗M₂)₊ forces any ⊗-submultiplicative weight on M₋ to be ≥ 1.
- **Stage 15 Candidate B2** (`research/02_discovery_stages/stage15/seminar/pos1_ub_class6.md` §2): hyperbolic (2,3,7) representations. Timelike ℍ^d vectors have ⟨u,v⟩ = cosh d ≥ 1. The spacelike dS² heptagonal Gram is the Galois conjugate of Lovász's Gram (eigenvalue −11.59179); it loses Lorentzian signature under ⊗. KILLED.
- **Wall 7** (c7_frontier_v2 Exp U1): Krein k-loop supertraces for k ≥ 3.
- **D2-NONPSD-QV** (`research/02_discovery_stages/stage22/cycle2/wedge_d_c2.md` §2.4): 7/(4 − 2cos(π/7)) = 3.18462 on C₇, but it violates W32.3 on C̄₇ and is not ⊠-submultiplicative.
- **gen17 W17-P1** (`upper_attack_v6/gen17/wild/gen17_phase_d.md`, `PRIOR_BARRIERS_INDEX.md` §22): non-PSD Schatten ψ_p ≥ 3.874 on C₇; parked.
- **Stage 41 inertia** (`stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md` §5.2–5.3): Cvetković/Chebyshev SOS. For W_s^{⊗n} the inertia bound would be (7ⁿ + 3ⁿ)/2 (rate 7; useless).
- **Geometry seals:**
  - W1-WILD-03 and RIEMANNIAN_GRID L45: equal-volume geodesic regions give only 3.5ⁿ.
  - `docs/notes/RESEARCH_BREAKTHROUGHS.md` §4.3: the SPD(n) Lovász face is flat; affine-invariant geodesic tricks are ruled out.
  - `stage26_theta_c7/dual/cycle3_pointed_flow/README.md`: the flat torus is Ricci-stationary.
  - W1-WILD-02 (`WAVE1/W1_WILD.md` §3): C₇ⁿ is not a comparability graph, so no causal (Alexandrov) order exists.
  - Stage 29 Family 4 (`00_GRAND_HISTORY_POSTMORTEM.md` L53–59): ℍ^d/Lorentz/Krein/CAT(0) norms stalled.
- **Yinan Li O_p** (Krein-space orthogonality; arXiv:2612.15316). It is sound and beats ϑ on McLaughlin and on Q⁻(5,q). On C₇ it locks numerically at 3.5 = H_f^ℂ for r ≤ 4, d ≤ 21, p ∈ [0.1, 15] (Stage 37 Fork F-O); Conj 37-C1 is open. Best witness: O(C₇) ≤ 4 (`socratic_step23_convocation/STEP23_SYNTHESIS.md` L12). Low-inertia rank-one strata give no witness (`operation_c7_crash/phase0/proof-architect2/README.md` §2A). The cheap Hermitian-fitting witnesses are dead (W6-1, `socratic_step22_grand_blackboard/round6/wildcard2/README.md`).

**Fisher–Rao: named, never run.**
- FS-2 (`c7_discovery_lab/seats/field-analysis-dynamics.md` L102–122):
  - Euclidean joint convexity of (p, s) ↦ pᵀW_s p is refuted at n = 1. The tangent Hessian is negative at every s ∈ [u₁, 0.60] because the negative eigenvector of W_s has coordinate sum 0, so it is tangent to the simplex.
  - "What would revive it: a coordinate change (Fisher–Rao softmax coordinates, or the Hellinger coordinates p = φ²) in which F is geodesically convex."
- Stage 29 White Space 7 (`00_GRAND_HISTORY_POSTMORTEM.md` L162–170) names "replicator-dynamics / Fisher–Rao Wasserstein gradient-flow Lyapunov functionals" and "KKT critical-point Morse-index counting" on COP(α) as never built.
- W1-GAME-03 (`WAVE1/W1_GAME.md`) reads C1 as an ESS/AT second-variation condition. It found 0 archive hits for ESS or replicon.
- No record computes anything in these coordinates.

**Diagnostic for (b).**
- Every attempt that makes the Krein/Lorentzian structure itself the bound has hit B2.5 (cost ≥ minrank 3.5) or a soundness failure (E6, Wall 7).
- The s-interpolation escapes these seals because it never uses the Gram signature as a certificate: it uses the simplex (copositivity of W_s − mJ).
- So a geometric angle that stays on the simplex side (Fisher–Rao sphere p = φ², replicator flow, Morse counts) is the unsealed one.

---

## 6. Angle (c): complex plane, Lee–Yang, Galois

**Lee–Yang (always in the fugacity z, never in s).**
- Stage 17 wildcard: I(C₇ⁿ, z) real-rooted for n ≤ 2; giant outlier root −78.333 at n = 2.
- Stage 28 `synthesis/HISTORY_CHECK_ATTACK3.md` Prong 1: Lee–Yang zeros pinch the real axis at distance O(2^{−n}) (an induced star K_{1,2ⁿ}). Mayer/Dobrushin expansions die at λ_c ~ e·3^{−n}. Bethe/TRW give 3.5ⁿ.
- Stage 37 `phase2_explorations/P2_2_WILSON_LOOP_WHOLECUBE_AND_LEEYANG.md` (sub-track 2B): I(C₇³, z) has all 33 zeros real and negative. Chiral flux shatters the n = 2 gas band into complex pairs; C₅² never does.
- Stage 37 `new_processes/02_OPENAI_WHOLE_CUBE_AND_PHASE_SHIFT.md` Thm LY-Blindness (proved): low-fugacity methods are blind to the satellite roots that carry α − 3ⁿ; only the reversed polynomial w^α Z(1/w) near w = 0 sees them.
- `docs/notes/RESEARCH_BREAKTHROUGHS.md` §4.3: zeros real and negative on 8/8 testbed graphs.
- Math-historian W8 (`operation_c7_crash/phase0/math-historian/README.md`): C₇ is claw-free (real-rooted, Chudnovsky–Seymour), but C₇ⁿ is not.
- *Seal:* low-fugacity Lee–Yang/cluster methods cannot see Θ.

**Complex s: untouched.**
- No record studies m_n(s), F_n(s), det W_SS(s) or the KKT branch polynomials off the real axis. Stage 30 Thm 30-1C-2A shows only that Λ_n is smooth (linear decay, finite χ_n) just above u₁.
- Exact data on disk: `research/07_mechanism_campaigns/c7_discovery_lab/checks/c1_n2_certificate.json`, which holds the coefficients and factorisations of P/Q of degree 54 (S21) and 38 (S20). Q's factors are Stage 18's block determinants (§2).
- At n = 1 every path determinant has only real zeros (A is symmetric). For n ≥ 2, W_SS(s) has entries s^a with a ≤ n, so complex zeros are possible and have never been looked at.

**Complex flux and chirality.**
- Stage 17 dossier (`STAGE17_INVENTION_DOSSIER.md` §2.2): Isomorphism I (chiral box-holonomy = twisted Bethe–Nussinov transfer = chiral dimer). Isomorphism IV, the chiral–Galois factorisation (1 + e^{−iθ}z)(1 + e^{iθ}z) = 1 + 2cos θ·z + z², is Lean 0 sorry (`lean_proto/Stage17UB.lean`).
- Flat U(1) bundles give ϑ_flat(C₇) = 3.25, but this fails W32.3 (3.25 × 2 < 7), and H¹_inv(Ind(C₇²)) = 0, so flat bundles vanish for n ≥ 2 (`round1/holonomy_r1.md` §2.3).
- Stage 35 Phase-Erasure Lemma H4 (`stage35_chiral_flux_sos_exact/STAGE35_REPORT.md` L23, L105) is proved and on the Stage 35 stop list: averaging with τ^op erases every Berry phase in every conjugation-closed fixed-level Hermitian, magnetic or NPA_t^tr relaxation.
- Stage 37 P2_2: 80% of optimal C₇² codes break −I with nonzero Berry loops (numerical).

**Galois.**
- u₁ satisfies u³ − 2u² − u + 1 = 0, with conjugates 2.246980 and −0.801938. These are exactly the other singular points 1 + sλ = 0 of W_s (`c7_discovery_lab/GALOIS_C1_CROSS_POLLINATION_2026-12-17.md`). Also recorded as Rauzy-7 Pisot conjugates (`stage14/seminar/pos1_prime_fib.md`) and as K(θ) at 7th roots (Stage 17 `round3/quasicrystal_r3.md` Thm R3.4). W6-1 found Hermitian fitting min-rank 5 at exactly these three values of c.
- C1(u₁) = 0.300422 has conjugates 0.735960 and −7,749,652; positivity is not Galois-invariant (same note).
- ϑ's conjugates are 1.2741 and −11.59: NonPerronBarrier.lean; R7/R8/R8′ (no finite vertex-transitive certificate of Θ = ϑ; C₇ is Galois-obstructed; C₃, C₅, C₉ are silent); `socratic_step19_blackboard/blackboard/r7_tight_fill.md` §4–5, §16.
- F_c = ϑ^{1−c}(σϑ)^c is spectral for some c > 0 iff α(C₇^k) ≤ ϑ^k(1.2741/ϑ)^{ck}. It is consistent with the record for c ≤ 0.0187. It cannot come from PSD certificates (σ makes them indefinite; B2.5) or from Galois transfer (r7 §15–16; `round7_brief.md` Seat Γ).
- Galois reciprocity γ₂(C̄₇) = γ₁(C₇) (`stage33_c7_exact_solution/STAGE33_REPORT.md` L46–47).
- Galois norms give only Liouville-type gaps (Stage 36 T1.4).
- The conjugate of 1/φ in ℚ(√5) is −φ, the other root of s² + s − 1 (elementary).

**Another complex "phase" profile.** `stage37_first_principles_reset/reverse_engineering/02_COINVENTOR_BACKWARDS_DESIGN.md` §4 defines φ_F(r) = log F(E_r) over the fraction graphs E_r. Θ(C₇) = min_F φ_F(7/2), and the ϑ cusps at E_{n/2±ε} are asymmetric (5/7 versus 9/7). It is a one-parameter interpolation in the circumference, not in s.

**Diagnostic for (c).** Lee–Yang in z is sealed where it was tried. Galois-conjugated certificates fall to B2.5. The only unworked complex object is the s-plane structure of the KKT branches themselves.

---

## 7. Other items named in the brief

- **Vrana / Vrana–Zuiddam interpolation barrier** (`.../01_YINAN_LI_OP_AND_SPECTRUM_INTERPOLATION.md` §6.1). On vertex-transitive graphs, geometric-mean paths ϕ₀^{1−t}ϕ₁^t between known spectral points never dip below ϑ(C₇). arXiv:2611.34664 covers graphs and matches Vrana (2019); verified below. F_∞(s) is not built as such a path (it is not known to be a spectral point), so the barrier does not apply to it directly. It does apply to any attempt to realise F_∞(s) as a geometric-mean family of known spectral points. Related: Stage 37 §6.3 records Alman–Li–Pratt Prop 3.13 (arXiv:2604.01386 is about tensors; the graph version is Stage 37's reading, not checked here), by which a ≤-monotone, ⊔-additive, ⊠-supermultiplicative functional regularises to a minimum over a closed set of spectral points. 1/m is ⊔-additive; whether G ↦ 1/m(s; G) is ≤-monotone for s < 1 is not in the record.
- **Theorem BD and the Fritz boundary case** (r7 §15; `STEP19_BLACKBOARD_SYNTHESIS.md` §11). Θ < ϑ implies a monotone ϑ-derivation with D(C₇) < 0. A first-order certificate built from ϑ-tight relations would prove Θ = ϑ. The catalytic case is the boundary case of Fritz's Vergleichsstellensätze (arXiv:2112.05949).
- **Additivity / entanglement** (`stage33_c7_exact_solution/STAGE33_REPORT.md` L79, L140). Entanglement spectra are relabelings: Δ_ent ≡ 0 on the ghosts G1–G6, and the "STOP pure relabelings" rule applies. Thm 33-C3.1's "ghost-proof" claim was withdrawn. Stage 27 Thm 2.3 (balanced-cut coherence 1.25396ⁿ) has a self-flagged Law-4 blow-up flaw. W6-2 (Meiburg, arXiv:2403.10985) was refuted by arithmetic.
- **Representation theory** (`socratic_step23_convocation/representation_theorist/README.md`): the linear representation-theory route is ϑ-tight (R4). Open ideas: the type-limit SDP (R2) and modular representations at p = 7 (R3).
- **Hyperbolic / Klein quartic / curvature** (`operation_c7_crash/phase0/{science-patterns,topologist,math-historian}/README.md`). There is no exact E₇/octonion/Klein-quartic match; 168 = |PSL(2,7)| is numerology only. No Fano line is C₇-independent. Fano/Heawood/Klein incidence remained an idea (topologist T7). Math-historian W7 named Fekete–Szegő potential theory (idea).

---

## 8. Seals to check before spending (one line each)

| If the plan is to … | It is already sealed by |
|---|---|
| make W_s's indefinite (Krein, Lorentzian) form, or a boost-penalised variant, into a sound ⊠-multiplicative bound | B2.5; 37-E6; S26-A1(2); ConicSubmultCollapse.lean; Wall 7 (k ≥ 3 loops) |
| use σ-conjugated (Galois-twisted) certificates as bounds | r7 §16 item 1 + B2.5; Stage 15 B2 |
| bound Θ by low-fugacity Lee–Yang, Mayer, Bethe or TRW | Stage 28 Prong 1; Stage 37 LY-Blindness |
| use Riemannian or geodesic ball volumes, or curvature flow | RIEMANNIAN_GRID L45; W1-WILD-03; consult_geodesic; cycle3_pointed_flow |
| encode time as a causal partial order | W1-WILD-02 |
| attain ϑ with a finite-state transfer matrix | NonPerronBarrier.lean |
| bound Tr T_G(λ)⁷ from low moments | Stage 29 Beat 2 Catch 1B (3.5) |
| use fixed-level Hermitian or magnetic Berry phases | Stage 35 H4 Phase-Erasure |
| interpolate geometrically between known spectral points | Vrana / Vrana–Zuiddam barrier (Stage 37 §6.1) |
| use Galois norms or heights | Stage 36 T1.4; Gen 13 S42 |
| use Euclidean joint convexity in (p, s) | FS-2 (n = 1 tangent Hessian < 0) |
| relabel entanglement spectra | Stage 33 STOP rule |
| use the gluing/routing loss around the cycle | r12 Test T-AR (no optimal atlas clears 0.3647 at k = 2) |

## 9. Not sealed (where the three angles are actually free)

1. Fisher–Rao or Hellinger (p = φ²) geodesic geometry, replicator flow, and Morse counting for pᵀW_s p on the simplex (FS-2 revival; Stage 29 WS7).
2. Complex-s zeros and branch points of the KKT branch polynomials and of det W_SS(s) for n ≥ 2 (data on disk for n = 2).
3. Per-run transfer matrices and Chebyshev rotation used *across* fibers, i.e. through the KKT system or through n, rather than one fiber at a time. One fiber at a time is Prop 2.2.
4. The large-d limit of Stage 30's freezing points, and whether F_∞ has a corner at 1/φ (golden-convergents' open question; Stage 27 H3.1 says a kink or a negative initial slope is necessary if Θ < ϑ).
5. The mechanism behind U19-2's (α_crit)² = 1/φ.
6. Whether the n = 2 golden event (a weight extinction with Cramer numerator 1 − s − s²) is forced by a P₄-type minor of the 8-block.

## 10. Coincidences (labelled as such)

- **log₇ϑ(C₇) versus 1/φ.** 0.6162986961 versus 0.6180339887. The continued fraction of log₇ϑ is [0;1,1,1,1,1,1,5,1,6,…], computed here; its first six partial quotients agree with 1/φ's. Seen in Stage 14 `pos1_prime_fib.md`, Stage 26 `primal/cycle3_fibonacci/README.md` (7^{1/φ} > ϑ) and Stage 27's critical occupancy θ_*. They are different objects (a rate exponent versus a coupling). No mechanism.
- **Stage 30's heuristic freezing s_c(d) ≈ 0.590–0.605 for d = 5..8** (d = 8 bracket 0.595–0.620) lies near 1/φ. The grid is coarse, the solvers are local, and no link to the P₄ rung is recorded.
- **m1-lc's ρ ≤ (√5 − 1)/2.** A variance ratio, explicitly dropped.
- **U19-2's (α_crit)² = 1/φ** is exact to 65 digits but is not a 4-run rung (checked here). Its cause is open.

## 11. Checks run by this seat (exact; run in memory, nothing written to disk)

All were run as `PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B -W error -c "…"`.

1. **s-profiles S20 = Stage 18's 20-vertex support.** Stage 18's blocks: Z₄(p) is the orbit of p under (x, y) ↦ (−y, x) mod 7. Block 1 = {(0,0)} ∪ Z₄(0,3) ∪ Z₄(1,1) ∪ Z₄(2,1); Block 2 = Z₄(2,3) ∪ Z₄(3,3); S20 = S21 \ {(0,0)}. The s-profiles indices [0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45] are decoded as (x//7, x%7). Search over D₇×D₇×swap: equal via (x, y) ↦ (x+6, y+6). Result: True.
2. **Stage 18 closed forms.** Φ₂^{(20)}(3/5) = 4(a⁴ − 2a³ + 5a² − 3)/(a⁴ + a³ + a² − a − 1) + 4(2 − a²)/((1 − a)(1 + a)³) = 1534511/143104, so m₂ = 0.09325707016762995, the G2 candidate. The n = 1 formula (1 + s − s²)/(5 − s − s²) equals golden-convergents' (s² − s − 1)/(s² + s − 5) at 3/5, 8/13, 21/34 (31/101, 209/677, 1429/4625).
3. **Block-2 golden extinction.** There are 0 edges between the blocks. The exact solve of W_SS w = 1 on Block 2 gives w(3,3) = (1 − a − a²)/((1 − a)(1 + a)³) at a = 3/5, 8/13, 21/34, 13/21, 5/8: + + + − −. At 3/5 the value is 25/1024.
4. **p* symmetry.** The weighted stabiliser of (S87, N87) from `2026-12-18_m3-low-branch-search/checks/c1_exact_check.py` in D₇≀S₃ has order 3: identity, ((1,2,0), (−1,−1,1), (2,2,0)) and ((2,0,1), (1,−1,−1), (0,2,2)), in the form (permutation, signs, translation). There is no −I element.
5. **U19-2 union U*.** U* = {0,2,11,14,16,25,26,29,31,34,38,41,46,47}, decoded as (x//7, x%7). Maximal runs in the directions (1,0), (0,1), (1,1), (1,−1) all have length ≤ 2. At α = φ^{−1/2}, the tangent-space spectrum of L_α restricted to U* has lowest eigenvalues −0.404185 and 0 (this reproduces the report).

## 12. Literature verified (research-desk reference lookup, 2026-12-18)

| Reference | Check |
|---|---|
| L. Lovász, "On the Shannon capacity of a graph", IEEE Trans. IT 25 (1979), doi 10.1109/TIT.1979.1055985 | verified (DOI) |
| T. S. Motzkin, E. G. Straus, "Maxima for graphs and a new proof of a theorem of Turán", Canad. J. Math. 17 (1965) | verified (title) |
| E. Hecke, "Über die Bestimmung Dirichletscher Reihen durch ihre Funktionalgleichung", Math. Ann. 112 (1936) (Hecke groups, λ_q = 2cos(π/q)) | verified (title) |
| Y. Li, "Entanglement-assisted Shannon capacity can be smaller than the Lovász theta function", arXiv:2612.15316 | verified (arXiv id; title and author) |
| P. Vrana, J. Zuiddam, "The asymptotic spectrum of tensors is connected", arXiv:2611.34664 (the abstract says the method covers graphs and Shannon capacity, matching Vrana 2019) | verified (arXiv id; abstract in `stage37_first_principles_reset/external_literature/arxiv_batch1_core.json`) |
| T. Fritz, "Abstract Vergleichsstellensätze for preordered semifields and semirings II", arXiv:2112.05949 | verified (arXiv id) |
| N. Alon, "The Shannon capacity of a union", Combinatorica 18 (1998) | verified (title) |
| A. Meiburg, "Bounding the graph capacity with quantum mechanics and finite automata", arXiv:2403.10985 | verified (arXiv id) |
| M. Chudnovsky, P. Seymour, "The roots of the independence polynomial of a clawfree graph", J. Combin. Theory Ser. B 97 (2007), doi 10.1016/j.jctb.2006.06.001 | verified (title; OpenAlex lists 2006, the online date) |
| J. Alman, B. Li, K. Pratt, "The edge of the asymptotic spectrum of tensors", arXiv:2604.01386 | verified (arXiv id). Only cited through Stage 37 §6.3; the Prop 3.13 content was not re-read here |

## 13. Search log (`scripts/archive_search.py`, compact mode)

"golden ratio jump sqrt5-1 R30-1"; "P4 fiber spectrum mixed Lovasz Motzkin"; "path threshold 2cos(pi/(k+1)) positive definite run length"; "fiber run length positive definite W_SS strict local minimiser"; "Chebyshev transfer matrix path eigenvalue 2cos"; "Hecke group lambda_q modular"; "Mobius rotation hyperbolic cos theta 1/(2s)"; "hyperbolic rotation transfer matrix elliptic parabolic"; "Klein quartic hyperbolic curvature heptagon"; "Lee-Yang zeros hard-core"; "Lee Yang 3d exact polynomials atlas"; "HISTORY_CHECK_ATTACK3 prong"; "S26-A1"; "D2-NONPSD-QV"; "W17-P1"; "indefinite quadratic form non-PSD Motzkin Straus copositive"; "Maslov index"; "Maslov gluing loss holonomy"; "monodromy transfer matrix winding"; "cycle 6 gluing holonomy Maslov" (stage26); "complex coupling s analytic continuation m_n(s)"; "branch point Riemann surface rational function s"; "Fisher-Rao Hellinger geodesic simplex"; "Riemannian metric simplex geodesic convexity"; "hyperbolic plane Poincare disk upper half plane"; "temporal dimension time direction"; "time evolution dimension n as time"; "spacetime causal Lorentzian time"; "Hofstadter Coriolis inertia duality spin Hopf Dirac"; "phase no-go Wall 32 Stage 19 phase"; "Krein space indefinite metric Gram signature negative eigenvalues W_s"; "Cassini identity Fibonacci"; "Mobius transformation"; "tachyonic stop-band parity odd n3"; "golden vector null space path fiber".

Plain greps:
- `pi/(k+1)` → only Stage 27 Prop 2.2.
- `1 − αφ` → only Stage 18.
- `arccos(1/(2` and `1/(2s)` → none relevant.
- Chebyshev "second kind" or continued fraction → no path-determinant use.
- Citations of Stage 18/27/30, cycle 24, U19–U21 across `research/08_open_exploration/` → in campaign texts, only `spc-proof-blackboard/seats/basecases.md` (Stage 18 Thm 4B.1). Two founding-lab search dumps (`checks/wildcards/fts_audit.json`, `checks/entropy/archive_fts_entropy.txt`) also match, but they are raw archive-search output, not citations.
