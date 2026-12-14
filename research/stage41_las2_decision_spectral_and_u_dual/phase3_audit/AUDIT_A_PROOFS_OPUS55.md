# Stage 41 Phase 3 — Audit A: Line-by-Line Proof and Counterexample Audit of Moves 1–4

**Auditor:** `adversarial-repair` (Claude Opus 5.5 High). **Assignment:** board #42.
**Corridor:** unchanged and **confirmed**: 3.258840066218353 [Lean] < 3.2588407547461085 [C23] ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954. No claim in Moves 1–4 moves it.

**Method.**
- Every theorem, lemma and headline claim was re-derived by hand, with special attention to the proof joints flagged in #42.
- Independent in-memory checks were run with no files written and no imports from `phase1_moves/scripts/`:
  - `th_219`: decomposition, brute-force edge-freeness over T⁶, det ≡ 4, |Z| = 12,950, and the full weight distribution of K(M).
  - The Bochner rounding ⌊log_ϑ̄ ϑ′⌋ for all nine Move-4 extremizers.
  - The C23 thresholds.
- Large LP/SDP replays are Audit B's scope.

**Labels.** **C** = CERTIFIED · **C-P** = CERTIFIED WITH PRECISION FIX · **R/O** = REFUTED / OVERREACH · **NUM** = numeric (Audit B to replay). Issue IDs are A41-n.

---

## 0. Headline Findings

1. **Move 3's all-order partition-rank closure is correct.** I checked Thm CS41-All-s-PR line by line and found no gap.
   - The fiber-membership argument via the Schur correction holds: Φⱼcⱼ = −AⱼAⱼ⁻¹Bⱼaⱼ + Bⱼaⱼ = 0 on a Zariski-open set of t.
   - The multilinear telescoping is valid.
   - The squarefree [t₂⋯t_{s−2}] extraction is valid.
   - The variable separation holds: y_i enters c only through t_i·y_i, and Δⱼ has zero constant term.
   - **Status.** The theorem is conditional on Stage 34 T2.1 and T2.2(1), including Step 4's reduced-family soundness for every s.
   - **Consequence.** Together with Lemma CS41-Crofton-Steiner, **every OpenAI R1 crossing sum, at every order s, is ≥ H_f (≥ 3.5 on C₇).** This is Stage 41's most important theorem.
2. **Move 1's L∞ claims hold** (the critical check in #42). Both Las₂⁺ and Las₂^sgn are supermultiplicative (§1.1, with proof), so L∞ ≥ ℓ₄^{1/4} is valid. There are three fixes:
   - **A41-1 (primal certificates).** These are certified for the *computed float blocks*. They do not account for the non-orthogonality of Q (2.2e-13), and the margins are 1e-11.
   - **A41-2.** The n = 4 Las₂⁺ rate 7.10597 is *weaker* than the n = 3 rate (7.1155). Only the signed value, 7.30987, is a new floor.
   - **A41-3.** q₄ ≈ 0.978 is computed from uncertified raw values (P > D). The certified interval is q₄ ∈ [0.785, 0.984].
3. **New consequence the dossier missed (A41-4).** By supermultiplicativity, L∞(C₇) ≥ 114.6304^{1/4} = **3.2721 > C23**. No fixed-level-2 Lasserre argument, through any power, can ever certify Θ(C₇) < 3.2721.
4. **Move 4's "decisive 3-block rescue" is mostly vacuous at these r (A41-26).**
   - The Bochner bound ϑ̄^{m₃} ≤ ϑ′(G(M)) already gives exactly the claimed integer bounds: m₃ ≤ 3 for `th_219` (log ratio 3.468), m₃ ≤ 2 for M_Opus (2.281), m₃ ≤ 1 for u2466 (1.265).
   - Tool 4 adds information on **1 of 9** instances (`reg1_rk1_166`: 3.238 → 2).
   - "Rate 3.2141 < ϑ" for a specific finite code is trivial.
5. **Move 4's own gauge theorem invalidates its lattice-cancellation readings (A41-24, A41-25).** Because 1 − ν_W is gauge-dependent (Thm M4-2(2)), my Phase-0 S41-12 is a *necessary* condition only. The reported decay rates (0.40^t, 0.52^t) and the "7^{−t} delocalization", read off non-canonical ADMM duals with B_W/7 = 3.0–6.8 F₀^r, are gauge artefacts.
6. **Scope corrections to the floors (A41-22).** The direct sums th_219^{⊕k} (and my S41-11's M_Opus^{⊕k}) are rank-k shears with s/r = 1/6 (respectively 1/4), which is greater than 0.0993.
   - c ≥ 0.978739 binds **universal** ϑ′ bounds.
   - It does **not** bind a DenseV-restricted bound (s < 0.0993r, r ≥ 22).

---

## 1. Move 1 — `M1_LAS2_G27_AND_C7_DECISION.md`

### 1.1 The critical check: supermultiplicativity of Las₂⁺ *and* Las₂^sgn [PROVED here]

For moment vectors y_G, y_H of Las₂(G) and Las₂(H), define the tensor lift y(S) := y_G(π_G S)·y_H(π_H S) for S ⊆ V(G) × V(H).

1. **Consistency.** The entry M(y)_{S,T} = y(S∪T) equals y_G(π_G S ∪ π_G T)·y_H(π_H S ∪ π_H T), because π(S∪T) = πS ∪ πT. Hence M(y) = Pᵀ(M_G ⊗ M_H)P, where P is the 0/1 map S ↦ (π_G S, π_H S). Note |π_G S| ≤ 2 when |S| ≤ 2.
   - P need not be injective. The "mixed" sets {(a,b),(c,d)} and {(a,d),(c,b)} receive the *same* value, which is consistent.
2. **PSD.** M(y) is a congruence of a PSD matrix, so it is PSD. The sign of y plays no role, so the argument covers the signed relaxation. For the + version, products of nonnegative numbers are nonnegative.
3. **Dependent sets vanish.** If S contains an edge {(g,h), (g′,h′)} of G ⊠ H, then either g ~ g′, so π_G S is dependent, or g = g′ and h ~ h′, so π_H S is dependent. In both cases y(S) = 0.
4. **Normalisation and objective.** y(∅) = 1, and the objective factorises.

So ℓ_{m+n} ≥ ℓ_m ℓ_n for both relaxations (this generalises Stage 40 M1-5 to the signed case). Fekete then gives L∞ = sup_n ℓ_n^{1/n}, hence **L∞ ≥ ℓ₄^{1/4} is valid.**

### 1.2 Verdict table

| Claim | Verdict | Reason / fix |
|---|---|---|
| **M1-1** Las₂⁺(G₂₇⁴) ∈ [2549.731, 3189.642]; Las₂^sgn ∈ [2855.209, 3189.642] | **C-P (A41-1)** | **Dual UBs: C.** Any rigorously PSD Z in block coordinates gives Z_orig = congruence ⪰ 0 for *any* real Q. The PSD-first bound uses 0 ≤ y_{|S|=2} ≤ y₁ and \|y_{3,4}\| ≤ y₁ (2×2 minors). The affine-first trace slope uses 1ᵀY1 ≤ ϑ(Gⁿ)·Tr Y, which is correct. Using Las₂⁺ ≤ Las₂^sgn as the UB is valid. **Primal LBs: precision fix.** The certified Cholesky in `m1_cert_utils.py` is a valid a-posteriori Higham-type bound for the *computed* blocks. But Q is orthogonal only to 2.2e-13, so the exact Qᵀ M(y) Q = W + E has off-block residual ‖E‖ not covered by the margin (`cert_min_eig_lb` = 1.26e-11, 4.97e-11). **Required:** a rigorous bound δ_b ≥ ‖E_b‖₂. Given δ ≪ 1e-11, the θ-shift toward X₀ (μ = 2.86e-10, value 710.55) still keeps LB > 2401 whenever δ ≲ 4e-11. At δ ≈ 1e-10 it would fall to about 2071 < 2401. |
| M1-1 rate floors L∞⁺ ≥ 7.10597, L∞^sgn ≥ 7.30987 | **C (via §1.1) + A41-2** | The n = 3 certified LB 360.2607 already gives L∞⁺ ≥ 7.1155 > 7.10597, so the n = 4 positive rate is **not** a new floor. The signed 7.30987 is new (subject to A41-1). |
| M1-1 q₄ ≈ 0.978, "1 − q_n: 0.211 → 0.060 → 0.022" | **R/O (A41-3)** | Computed from raw (P, D) = (3206.9, 3172.5). P > D, so the raw primal is infeasible. Certified: q₄ ∈ [2549.73/(9·360.834), 3189.64/(9·360.261)] = **[0.785, 0.984]**. It is [HEURISTIC] at best, and the interval does not support "climbs rapidly toward 1". |
| M1-1 ℓ₄ > 2401 (Haemers-blind) and > 1513 (inertia-blind) | **C, conditional on A41-1** | The margins (+148.7 and +1036.7) are large relative to the A41-1 risk only if δ ≲ 4e-11. |
| **M1-2** Las₂⁺(C₇⁴) ∈ [114.630, 116.377]; Las₂^sgn ∈ [114.955, 116.706] | **C-P (A41-1)** | Same primal caveat (margin 4.6e-12, anchor μ = 1.07e-10). "α(C₇⁴) ≤ 116" is correct but weaker than the known 112/114, and is correctly labelled finite. The trend is **certified**, not just raw: ℓ₃/ϑ³ ≤ 0.9319 < 0.9462 ≤ ℓ₄/ϑ⁴. The certified step is ℓ₄/ℓ₃ ≥ 114.630/34.029 = **3.3686 > ϑ₇** ([HEURISTIC] meaning, per S41-1). |
| **A41-4 (new consequence)** | **C (via §1.1), conditional on A41-1** | L∞(C₇) ≥ 114.6304^{1/4} = **3.2721** (signed: 3.2744), which is **above C23 = 3.25884**. Any bound on Θ(C₇) obtainable from fixed-level Las₂ rates is ≥ 3.2721. Record this in the theory map. |
| M1-2 strict separation Las₂⁺(C₇³) ≤ 34.029 < 34.052 ≤ Las₂^sgn(C₇³) | **C** | The margin (0.023) is large relative to all rounding. |
| Header "Θ(C₇) ∈ [3.25787, 3.31767]" (line 5) | **C-P (A41-5)** | Misquoted corridor: 3.25787 = 367^{1/5}. Use 3.258840066 [Lean] / 3.2588407547 [C23]. |
| S41-1 / S41-2 compliance; Z_n sanity (51.08 ≤ 81, 686.15 ≤ 729, 5562.56 ≤ 6561) | **C** | |
| Result M1-3 (mixed-pair share, K₄ statistics) | **NUM / C** | Data are consistent with S40-1 (κ̄ ≥ 0.0797). |
| M1-3 "Class-A Diagnosis: any all-n primal proof CANNOT use a pure additive ansatz" | **R/O (A41-6)** | A *least-squares-fitted* additive log-potential failing PSD does not show that *every* additive ansatz is infeasible. Downgrade to "the fitted additive potential fails; a feasibility-optimised additive ansatz is untested". |
| Result M1-4 (dual delocalisation, 2\|2 Schmidt entanglement) | **NUM** | |
| M1-4 "quantitatively proving why separable duals fail" | **R/O (A41-7)** | Optimal duals are not unique. Entanglement of the *computed* optimum does not exclude separable near-optimal duals. Use "observed in the computed optimal duals". |

---

## 2. Move 2 — `M2_SPECTRAL_PRIMAL_AND_CUBE_GEOMETRY.md`

| Claim | Verdict | Reason / fix |
|---|---|---|
| **Result M2-1** (full-weight pure-3 amplification; 5D-inheritance downgrade) | **C (EMPIRICAL)** | Correctly null-controlled. The downgrade of Law M3-D1 to about two independent codes (108, 367) is endorsed. |
| **Result M2-2** (A/B/C, 30 seeds per arm) | **C (EMPIRICAL) + A41-8** | The statistics are appropriate. **A41-8:** every arm stays below *trivial* constructions (d = 6: 33² = 1,089, champion 1,118; d = 5: 343 linear). So "Arm C shatters the glass" is relative to the amorphous baseline only, and does not say anything about C23. |
| **Result M2-3** (monomial cold seeds: 367 recovered; 1,101 = I₃₃×I₃₃ + 12) | **NUM / C-P (A41-9)** | "Refutes universal Law M3-D1" overreaches. Law M3-D1 is a statement about *champion* codes, and 1,101 < 1,118 is not a champion. Correct wording: "(3,3,3) suppression is not universal among high-density d = 6 codes". |
| **Thm M2-3.1** exact completion 349 + 18 = 367; two-box capture 680/710 | **NUM (C pending replay)** | |
| M2-3.1 "any single box caps at 400–418/710"; "C23 does NOT live in a single Dual-Bohr box" | **R/O (A41-10)** | The script tests exactly three matrices (Y5_I, Y5_X, and Y5_union from the top-5 Fourier modes), not all boxes (GL₅(F₇) × shifts). State "no box among the three tested". |
| **Thm M2-3.2(1)** slope quantisation A ∈ (2/7)Z^{k×d} | **C** | Elementary. |
| M2-3.2(2) ker-invariance; empty for k < ⌈0.3837d⌉ | **C** | A coset of K inside an independent set forces K ∩ T^d = {0}, so 7^{d−k} ≤ ϑ₇^d. |
| M2-3.2(3) "seam-jump obstruction 2.5^d" | **R/O (A41-11)** | This is a volume heuristic, not a bound on codes (points near seams remain usable, and the text itself says "unless repaired"). Label it [HEURISTIC]. |
| **Thm M2-4.1** (ψ = a + 2b + 4c; Z³/Λ₇ ≅ Z[ω]/(2−ω) ≅ Z₇; rotation = ×2; inversion = −1) | **C** | Checked: 2ψ(a,b,c) ≡ ψ(c,a,b); ψ(1−a, 1−b, 1−c) ≡ −ψ. "Mersenne exceptionality" holds only within the map family Σ2^j a_j (scope note). |
| **Thm M2-4.2** (W₆, Gray-path C₇ + 5 chords, 3-axis split of K₇) | **C** | Elementary and known; W₆ is perfect, so α = ϑ = Θ = 3. |
| **Thm M2-4.3** (shadow ratio 3/7; K₇ shadow conflicts) | **C** | Hexagon area √3; projected covolume 7/√3. Trivial capacity content. |
| **Thm M2-5.1(1,2)** | **C** | Elementary. |
| M2-5.1(3) / M2-5.3(3): "2 self-complementary axes ⟹ Θ(C₅) = √5"; "isolating C₇ … generating the irrational corridor" | **R/O (A41-12)** | Narrative causation, not proof. Label it interpretive. |
| M2-5.1(3) −I-breaking counts 0/10 (C₅²) vs 784/980 (C₇²) | **NUM / C-P (A41-13)** | The definition must be stated. Under literal invariance −C = C, only 2 of the 10 maximum independent sets of C₅² are invariant (cosets L + t with t ∈ L). So "0/10 breaking" must mean "invariant up to translation". Fix the definition, then have Audit B replay. |
| **Thm M2-5.2** (mini-twistor identities; μ_z = ((q−ϑ)/2)·sin Δφ; Berry phases) | **C** | The identities are correct. They have no bearing on Θ. |
| **Thm M2-5.3(1,2)** honest obstruction verdict | **C** | |

**S41-3/4 and A38-3 compliance:** endorsed. The "leverage explains Law M3-D1" claim is retired throughout.

---

## 3. Move 3 — `M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md`

### 3.1 Partition rank and R1

| Claim | Verdict | Line-by-line notes |
|---|---|---|
| **Thm CS41-Class1-2x** minrk ≤ μ + 2m₀₁ + m₂ + m₃ ≤ 2pr | **C (cond. S34 T2.2(1))** | **Step 1:** generic (x⁰, y⁰) ∈ 𝓕 (irreducible bundle over the generic-rank locus) kills the m₂, m₃ and m₀₁ terms. The contracted matrix has rank ≤ μ and vanishes on non-edges by (C1). **Step 2:** R₂(x₀ + tz) = tR₂(z), and Φ₂(x₀ + tz) = tΦ₂(z). The [t¹] coefficient gives R₂(z) = Φ₂(z)Φ₁(x₀)⁻¹R₁(x₀), so R̃^{(u)} ∈ 𝒲₀ + Hom(W₂^⊥, P). This is characteristic-free with no division. **Step 3:** r u-slices + r mode-3 slices + m₂ + m₃. **Asymptotic step:** (G[K̄_b])^{⊠d} ⊆ G^{⊠d}[K̄_{b^d}] as a spanning subgraph, and minrk(H[K̄_m]) ≥ m·H_f(H). Valid. |
| **Lemma CS41-Crofton-Steiner** 2^{H/W(S)} ≥ min_B rk_B ≥ pr | **C** | The cut-rank bound across a generic hyperplane is valid (copy-tensors split with rank q_e). Tonelli applies to nonnegative integrands, and Steiner overhang only increases H. **Note:** the Gaussian mean-width normalisation agrees with R1's Euclidean/Crofton normalisation up to a constant that cancels in W(e)/W(S) (rotation-invariant direction measures). |
| **Thm CS41-Cross4** | **C (cond.)** | Uses subadditivity of pr, S34 T2.3(2) for Class #2, and CS41-Class1-2x. |
| **Thm CS41-All-s-PR** minrk ≤ 2^{C(s−2,2)} pr, all s, all characteristics | **C (cond. S34 T2.1, T2.2(1) incl. Step-4 for all s)** | Verified as in §0.1. Additional checks: the chosen r_j functionals stay independent near x⁰, so dim W_j(c_{<j}(t)) = r_j (max). The rational function R^{(u)}[c(t)] vanishes on an open set, hence identically. The count is Σ_j r_j (telescoping slices) + Σ_j (2^{j−2} − 1) r_j = Σ 2^{j−2} r_j. For s = 4 it reproduces the Class1-2x structure. |
| **Thm CS41-Cross-All-s** | **C (cond.)** | |
| §2.2 "Conceptual meaning": closes "Strassen support functionals ρ^θ, quantum functionals F_θ, …" | **C-P (A41-14)** | This holds only for functionals that dominate asymptotic partition rank. Flattenings and slice rank qualify. Quantum and support functionals qualify via F_θ ≥ asymptotic slice rank ≥ p̃r (Christandl–Vrana–Zuiddam, over ℂ). Cite this explicitly and state the field scope. |

### 3.2 Clean-slate mechanisms

| Claim | Verdict | Reason / fix |
|---|---|---|
| **Thm CS41-Krein-All-k** (J-norm blow-up; Euclidean collapse O(e^{−2t}) < 2) | **C-P (A41-15)** | Both proofs are correct. The null-basis projections are contractions, and telescoping gives ‖û − v̂‖ = √2·e^{−t}/√cosh 2t. Scope: this seals the **B_t-boost family on K̄₂ in these two normalisations**, not "all Krein boosts". |
| **Thm CS41-Opi4** | **C-P (A41-16)** | Soundness ≥ α is correct. The pinching X ↦ Σ Q_k^{⊗4}X is a π-contraction, and π-norm is additive on orthogonal blocks, both via 4-fold Hölder with Σ‖Q_k x‖² ≤ ‖x‖². "≥ Θ by submultiplicativity" is **unproved**, and so are (2) and (3) beyond the citations. |
| **Thm P2.1** (domino soundness) | **C** | |
| **Thm CS41-Domino-Audit** (tautological reformulation barrier) | **C** | Honest and correct. |
| **Thm CS41-SOS-G27-Exact** | **C-P (A41-17)** | The identity is correct: 6DPD ≡ D + xxᵀ/3 ⇒ B² ≡ B + 2(Uᵀx)(Uᵀx)ᵀ, and the traces follow. But S(3+S)²(6−S) = SOS is a **multiplier (Positivstellensatz) identity**. It proves α ≤ 6 pointwise, but it is **not** a Las₂ dual certificate of S ≤ 6 (the pseudo-expectation of the LHS being ≥ 0 does not bound E[S]). Relabel it. |
| **Thm CS41-Chebyshev-SOS** | **C** | Checked: DMD ≡ D gives B̃ − D ≡ DM₋D and ΛD − B̃ ≡ DWWᵀD. The Pell identity gives 1 − z² = 4(t−1)(Λ−t)/(Λ−1)². p ↦ p_D(B̃) is a homomorphism with unit D. The trace identity Tr(Bᵏ) ≡ Tr(B̃ᵏ) holds. It is a genuine Lasserre-form certificate (linear in Σx). |
| **Thm CS41-G27-Inertia** α(G₂₇ⁿ) ≤ (7ⁿ + 5ⁿ)/2 | **C** | M₂₇^{⊗n} is a fitting matrix of G₂₇^{⊠n}. Independent sets give PD principal identity submatrices, so interlacing gives α ≤ n₊. The count is Σ_{k even} C(n,k)·6^{n−k}. Gives α(G₂₇²) ∈ {36, 37} and α(G₂₇⁴) ≤ 1,513. The asymptotic rate is still 7. |
| **Thm CS41-Chebyshev-Barrier** | **C-P (A41-18)** | The Chebyshev extremal argument is correct *within univariate trace-polynomial certificates built on the fixed Kronecker fitting matrix*. It does **not** bound true Las_{cn}(G₂₇ⁿ) or non-univariate certificates. "Proportional-degree collapse" headlines (also in M1-4 and the closure table) must carry this scope. |
| **Thm CS41-Twistor-Plucker** | **C-P (A41-19)** | (1)–(3) are correct and elementary. (2): (D/k)Z − J ⪰ 0 is exactly Lovász's min-t formulation. (3): R₊(M^{⊗n}) = (rⁿ + (R₊−R₋)ⁿ)/2, but only for **Kronecker powers**. (4) relies on A41-14's scope. This is a seal of the listed sub-mechanisms, not of "Penrose twistor duals". |
| **Thm CS41-SU2-Quaternionic (1)** ϑ_ℍ = ϑ_ℝ | **C** | Right-multiplying by unit quaternions and taking Re⟨·,·⟩ gives a real representation in ℝ^{4D} (standard). |
| CS41-SU2-Quaternionic (2) Klein-four averaging = Re(M) | **C** | Checked componentwise. Unitary similarities preserve ℍ-PSD. |
| CS41-SU2-Quaternionic (3) H_f^ℍ = H_f^ℂ | **C-P (A41-20)** | The ι: ℍ → M₂(ℂ) argument is correct for the blow-up-minrank form inf_b minrk(G[K̄_b])/b, and quaternionic rank is well defined over a division ring. For the Bukh–Cox subspace-representation definition the same embedding works (t-dim ℍ-subspaces become 2t-dim ℂ-subspaces), but this must be written out. |
| CS41-SU2-Quaternionic (4) tangent-jet collapse | **R/O (A41-21)** | No functional is defined. "Collapses whenever K(β) ⪰ 0 by H4" is not a proof. Label it heuristic. |

---

## 4. Move 4 — `M4_DENSEV_FMAX6_AND_U_DUAL.md`

| Claim | Verdict | Reason / fix |
|---|---|---|
| **M4-1(1)** M_Opus audit (BUT = 0, \|Z\| = 260, m₃ = 2, ϑ′ = 5.489122, ϑ = 5.689401, island gaps) | **C / NUM** | Consistent with my Phase-0 data. |
| **M4-1(2)** th_219 ϑ′ ∈ [13.286402, 13.324720], ϑ ≥ 14.919876 | **C (structure) / NUM (LP)** | Independently verified: M = M₀ + uvᵀ exactly, edge-free over T⁶, det ≡ 4, \|Z\| = 12,950, and the weight distribution {3: 18, 5: 18, 6: 468, …, 12: 18,300} matches exactly. The signed-g primal shift certificate is valid for ϑ as well as ϑ′. |
| M4-1 floors: c ≥ 0.978739 (ϑ′) and c_ϑ ≥ 0.997838 for universal bounds | **C** | Supermultiplicativity under ⊕ holds, and ϑ is multiplicative. The arithmetic was rechecked. |
| M4-1 "(even restricted to dense rank-1 shears inside the 11.76% island!)"; "right inside DenseV" | **R/O (A41-22)** | th_219^{⊕k} is a rank-k shear with s/r = 1/6 > 0.0993. DenseV is s < 0.0993r with r ≥ 22, and island membership of direct sums is unverified. **No floor on DenseV-restricted bounds follows.** The same correction applies to my own S41-11 (M_Opus: s/r = 1/4). |
| M4-1(3) [1,1,2] orbit diagnosis | **C** | 18 weight-3 words = 3 projective × 6 scalars; zero weight-4 words. |
| "Pure 2-block Lovász ϑ effectively dead" | **C-P (A41-23)** | Heuristic. c_ϑ ≥ 0.99784 does not exclude c_ϑ < 1; it bounds the possible gain by 0.22% per coordinate. |
| **M4-2(1)** Bochner zero-gap duality (any edge-free abelian quotient) | **C** | Re-verified: the dual constraints g ≥ 1 on L∖0, plus Bochner, force g ≡ 1 on L, hence L-periodicity. The Slater point is valid. |
| **M4-2(2)** gauge W + c(δ₀ − \|L\|⁻¹1_L) | **C** | Checked: L∖0 ⊆ holes; Ŵ_c = Ŵ + c·1[χ ∉ L^⊥]; Σ_L W_c is invariant. |
| **Consequence for S41-12** | **C-P (A41-24, self-correction)** | My S41-12's "⇔" is too strong. Correct form: decay c^r ⇒ there exist near-Γ-optimal duals (B_W ≈ 7^s F₀^r) with 1 − ν_W ≤ c^r(1+o(1)). That is necessary only. The intrinsic object is the canonical minimum-B_W frontier. |
| M4-2 table: "1 − ν_W ~ 0.40^t / 0.52^t"; "7^{−t} LU-share delocalization"; "B_W-sacrifice wall" | **R/O (A41-25)** | These are read off FFT-ADMM duals with B_W/7 = 3.0–6.8 F₀^r, i.e. far from Γ-optimal. By M4-2(2), 1 − ν can be scaled arbitrarily along the gauge, so these numbers are gauge artefacts. They must be recomputed on the canonical min-B_W frontier (as was done exactly at r = 2) before any structural reading. |
| M4-2(3) ϑ-vs-ϑ′ lifting dichotomy | **C** | This is S41-10(iii). |
| **M4-3** Tool 4 "exact m₃ ≤ 2 (r=4), ≤ 3 (r=6) with ZERO LP" as a "decisive rescue" | **R/O (A41-26)** | Bochner: ϑ̄^{m₃} ≤ ϑ′(G(M)) already gives m₃ ≤ ⌊log_ϑ̄ ϑ′⌋. The values are th_219 3.468 → 3; M_Opus 2.281 → 2; u2466 1.265 → 1; trkB 3.425, evo 3.423, trkC1 3.399, trkC2 3.325 → 3. Tool 4 adds information only on reg1_rk1_166 (3.238 → 2). "Rate 3.2141 < 3.3177" for a specific finite code is automatic. Integer rounding at r ≤ 6 hides the asymptotic question entirely. |
| M4-3 Tool 1 (A2-Blade, lifted ϑ′·ϑ̄^k → ϑ̄³/F₀⁶) | **C-P (A41-27)** | Evaluated with the instance's *own* B₃ columns. Peeling k = m₃ − 1 of them necessarily lands on the Bochner floor ϑ̄^{m₃}. This is instance-level tightness, not a worst-case bound over admissible peeled columns. |
| M4-3 Tool 2 (Prop R32-6 zero-LP 0.9771 F₀⁶) | **NUM / C** | Valid instance bound. |
| M4-3 Tool 3 (Edmonds re-pairing → 0.72823 F₀^r); "proving 2-block extremizers are bad-cut basis artifacts" | **NUM / C-P (A41-28)** | The minimum over systematic bases of the same code is a valid bound, and the numbers are striking. But this is shown on 9 instances, so it is evidence, not proof. The Stage-42 pivot (an all-r basis-minimisation bound) is a sound **direction**. |

---

## 5. Self-Corrections to My Phase-0 Lemmas

- **S41-6:** superseded by CS41-Class1-2x (already noted in §7 of my Beat-0A file).
- **S41-11:** the floor binds universal ϑ′ bounds only (A41-22).
- **S41-12:** necessary condition only (A41-24).

---

## 6. What Stage 41 Means for Exact Θ(C₇)

- **Upper-bound side.**
  - The entire ⊠-sound tensor / partition-rank / crossing-sum lineage is now closed at ≥ H_f = 3.5 on C₇, at every order and in every characteristic. It is conditional only on Stage 34 T2.1 and T2.2(1).
  - Fixed-level Las₂ is quantitatively capped below by 3.2721 on C₇ (A41-4), and its normalised values climb toward ϑ on both C₇ and G₂₇ (certified at n = 4).
  - Surviving Class-A-capable shapes:
    - non-complement-symmetric spectrum points inside the W32.3 window;
    - sub-partition-rank tensor invariants;
    - genuinely non-univariate proportional-degree SOS (with A41-18's scope);
    - 3-block linear invariants for the Θ_lin landmark.
- **Θ_lin landmark.**
  - A pure 2-block ϑ′ universal decay constant must be ≥ 0.978739, and a pure 2-block ϑ constant ≥ 0.997838.
  - DenseV itself (s < 0.0993r) is **not** constrained by these floors (A41-22).
  - The most promising new direction is basis-minimisation over the systematic splits of [I | M | B₃].
- **Primal side.** Unchanged. Law M3-D1 is downgraded to a weak, causal sub-glass nudge. C23 is a two-frame Dual-Bohr gluing on the tested boxes (A41-10 scope).

## 7. Recommended Stage-42 Moves (Audit A)

1. **Write up CS41-All-s-PR and Cross-All-s for Lean.** Re-audit S34 T2.1 / T2.2(1) Step 4 for general s, since it is the sole remaining dependency.
2. **Θ_lin.** Prove an all-r bound on min over systematic bases M′ ~ H of ϑ′(G(M′)), and compute the **canonical** min-B_W lattice-cancellation frontier at r = 4, 6 (A41-25).
3. **Las₂.** Close A41-1 rigorously (δ_b bounds). Treat A41-4 (L∞(C₇) ≥ 3.2721) as the final word on fixed-level-2 SOS for C₇ upper bounds.
4. **Clean slate.** A W32.3-window, non-complement-symmetric spectrum point is the only mechanism shape no Stage 34–41 theorem excludes.
