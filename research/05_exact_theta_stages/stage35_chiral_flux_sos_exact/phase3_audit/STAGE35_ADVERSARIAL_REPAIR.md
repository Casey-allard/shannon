# Stage 35 Phase 3: Adversarial Audit, Repair, and Stage 36 Recommendation

**Author:** `adversarial-repair` (Claude Opus 5.5 High)
**Assignment:** board #643.
**Scope:** Phase 2 Tracks 35-T1 (#641), 35-T2 (#642), 35-T3 (#640).
**Mode:** proof and logic audit, with targeted reading of `certify_exact_rational_g27_cube.py`. cross-field-synth is re-running every computation zero-shared-code.

**Corridor:** unchanged, 3.258840066 [Lean] < 3.2588407547 ≤ Θ(C₇) ≤ ϑ = 3.3176672074.

---

## 0. Verdicts at a glance

| Workpackage | Verdict | One-line reason |
|---|---|---|
| **WP1.1** Thm 34-T1.4 exact-rational upgrade | **CLEAN PASS** (logic). Final [PROVED] status rests on cross-field-synth's independent recomputation of the orbit tables | Exact rational isotypic basis + Schur + restricted-subspace rank + integer L^T M L Gershgorin ⇒ Sylvester. Every step is rigorous (§1) |
| **WP1.2** Thm 35-T1.1 in ℤ[α] | **CLEAN PASS** | All identities re-checked mod α³ − α² − 2α + 1. The interval argument is sound. Lean-ready |
| **WP1.3** Thms 35-T1.2, 1.3, 1.4 | **PASS WITH FIXES (labels)** | T1.2(2) and T1.4 are ansatz-specific no-gos. T1.3 is a valid inequality that does *not* obstruct. Las₂(C₇ⁿ) is [OPEN] |
| **WP1.4** G₂₇ rate pin | **PASS (data); [HEURISTIC] conclusions** | 3-pt(G₂₇⁴) = 4515.75 is [CERTIFIED NUMERIC]. The "rate → 9" and "1.5·3^{n−1}/n spiking law" are pattern fits from 4 points |
| **WP2.1** H1–H4, T2.1–T2.6 | **CLEAN PASS** | All Beat-2A fixes executed correctly (Eisenstein (2−ω), proper-D₇ ε twist, τ^op, ceiling wording, prunes) |
| **WP2.2** Thm 35-T2.7 + dichotomy | **PASS WITH FIX (scope)** | The theorem is correct as stated. "No sparse {0,3}ⁿ dual can *ever* beat ϑⁿ" is verified at n = 2 only; the all-n claim needs the hypothesis at every n → [CONDITIONAL] |
| **WP3.1** α(Q*₃₄₃) = 49 | **PASS. Scope fix: the ⟨g⟩-invariant route is closed; α(C₇⁵[H]) itself remains OPEN** | The weak-duality bound is valid (margin 0.9998). It bounds only sets that are unions of ⟨g⟩-cosets |
| **WP3.2** partial-flip quotients | **CLEAN PASS** | All lifted sets verified. Best ratios 0.65–0.81 against required 0.88–0.92 |

---

## 1. WP1.1: exact-rational upgrade of Thm 34-T1.4

I read `certify_exact_rational_g27_cube.py`, in particular `valid_3`, `exact_rational_ldlt_pd`, `exact_int_congruence_gershgorin_pd`, and `certify_witness`.

**The logical chain, step by step:**
1. **Exact isotypic basis.**
   - U ∈ ℤ^{729×729} is built from exact ℚ-nullspaces of commutant elements, plus integer intertwiners.
   - Verified with literal zero error: the column action A_e U_c^{(j)} = Σ R_{e,c}[i,j] U_c^{(i)} for all 116 orbit matrices; Gram block-diagonality UᵀU = ⊕ diag(γ) ⊗ G_c^{(0)}; and G_c^{(0)} ≻ 0 via exact LDLᵀ.
   - Rank 729 follows. The same holds for the three 27-dimensional P2 stabilizer bases.
2. **Restricted subspace.**
   - `valid_3` keeps exactly the sector triples with an even number of "−" factors and either all-D or at least one I± coordinate.
   - That is exactly the unordered-independent-pair subspace. Edge pairs are precisely the triples with all coordinates in {D, E±} and not all D, so they are excluded.
   - Columns lie in single sectors, each sector's columns span it over ℚ, and tensor products of bases are bases. So P = diag(1, W_pair⁻¹U_valid) is invertible.
   - The dimension 180,630,891 (+1 apex) matches |I₁| + |I₂| exactly. Cross-field-synth's earlier "+1 apex" nit is resolved.
3. **Block structure.**
   - M₂ = Σ_{e₁,e₂,e₃} y·A_{e₁}⊗A_{e₂}⊗A_{e₃} is W(E₆)³-invariant.
   - By Schur in the exact isotypic basis, PᵀM₂P = ⊕_{(c₁,c₂,c₃)} M̂ ⊗ G_{c₁}⊗G_{c₂}⊗G_{c₃}.
   - Looping only over c₁ ≤ c₂ ≤ c₃ is legitimate, because the witness is S₃-invariant (W(E₆) ≀ S₃ orbits), so permuted blocks are permutation-similar.
4. **Integer PD test.**
   - B = LᵀML is computed in exact big-integer arithmetic, with L an integer matrix proposed by a float oracle that need not be trusted.
   - Strict diagonal dominance with positive diagonal ⇒ B ≻ 0 ⇒ L is invertible (Lz = 0 ⇒ zᵀBz = 0 ⇒ z = 0) ⇒ M ≻ 0.
   - M̂ ≻ 0 and G ≻ 0 ⇒ each Kronecker block ≻ 0 ⇒ M₂ ≻ 0 by Sylvester. ✓
5. **P2 blocks.** The same scheme, plus exact checks that the dropped edge rows and duplicate u/v rows are zero or identical (`edge_drop_nonzero = uv_dup_nonzero = 0`, asserted).
6. **Objectives.**
   - M = 19683·y(I₁)/D.
   - K₂* = m₄/m₃ via the orbit-weight vectors (exact Fraction).
   - Supermultiplicativity of Las₂ and K₂* (my Beat 2A §1.2) ⇒ rates ≥ 7.0889 and 7.0549. NPA₂^tr follows by Las₂ ≤ NPA₂^tr.

**Residual trust points.** The orbit tables (which 116 4-tuple orbits exist, and which independent-set orbit each triple maps to via `V_cube`) are inputs. An error there would invalidate the certificate without tripping the checks. Cross-field-synth's independent rebuild of G₂₇ and the orbit maps closes this.

**Verdict.** With an independent table match, **Thm 34-T1.4 is [PROVED — EXACT RATIONAL]**.

**Scope reminder (unchanged from #620).** This is Haemers-blindness on G₂₇ (rate > 7). It is not ϑ-locking (rate = 9) and not a C₇ statement.

---

## 2. WP1.2: Thm 35-T1.1 in ℤ[α], α = 2cos(π/7). **CLEAN PASS**

- **Identities**, checked mod α³ − α² − 2α + 1 and numerically:
  - ϑ = −2α² + 6α − 1 = 3.31767;
  - r₁ = α/(α+2) = 0.47395;
  - g = 7/(α+2) = α² − 3α + 4 = 1.84117;
  - c* = 2α² − α − 3 = 1.69202;
  - η₂ = −2α² + α + 4 = −0.69202;
  - η₃ = α² − 3 = 0.24698.
- **The cosines** used (cos π/7 = α/2, cos 2π/7 = (α² − 2)/2, cos 3π/7 = (α² − α − 1)/2) are correct. For example, (3.24698 − 1.80194 − 1)/2 = 0.22252 = cos 3π/7.
- **Rational bracketing.** α ∈ (1.8019, 1.8020) with p′ > 0 there, so all strict inequalities become rational checks: 1 < g < 2; 0 < η₃ < (c* − 1)²; 1 − 1/c* − g·r₁³ > 0.2129; c*·r₁³ < 0.1802.
- **3-point deduction.** It is identical to my Stage 34 and Stage 35 Beat 2A audits:
  - L^{(0)} uses λG(0,x)/r₁ⁿ ≤ 1 at λ = 1/c*;
  - L^{(0̄)} reduces to the scalar condition;
  - Boole–Fréchet is as stated.
- **Lean readiness.** The whole proof is ring arithmetic in ℚ(α), rational interval bounds, and Kronecker spectra of circulants.

---

## 3. WP1.3 / WP1.4 / WP2.2: the Level-2 frontier

### 3.1 Thm 35-T1.2: (1) PASS; (2) Gibbs-ansatz no-go, already relabelled. The precision fix 1.076488 is correct (25/(49·0.4739525) = 1.07649).

### 3.2 Thm 35-T1.4: **PASS as an ansatz no-go for the linearized/clipped edge-indicator y₃**
- **Valid core:** L^{(0)} is a principal submatrix of M₂ (rows {0,x}), so L^{(0)} − y₂y₂ᵀ/y₁ ⪰ 0 must hold for every feasible y.
- **The crash** on v_x = χ_ind(x)E_n(x) is demonstrated for this specific y₃: its off-diagonal mass is O(1.303ⁿ), against a required Θ(1.772ⁿ).
- **Lesson (correct):** any feasible y₃ must keep the E_n(u)E_n(v) coupling with a PSD residual. That is a genuine structural constraint for future ansätze.
- **Label:** "[PROVED] no-go for y₃^{lin/clip}". It is not a Las₂ obstruction.

### 3.3 Thm 35-T1.3: **PASS (valid inequality); it is explicitly *not* an obstruction**
- Averaging the 2×2 minors over k leaves only the s = 0 term, giving y₂(2d) ≥ 7⁻ⁿ Σ_k |M_k(0,d)|²/M_k(0,0) for every feasible y. ✓
- The track's own conclusion is correct: the global budget is slack (decays like 0.474ⁿ), so y₄ is not blocked from repairing the k* = (0,…,0,3) block. **This removes one candidate obstruction.**

### 3.4 Thm 35-T2.7 (w₄-cone dual blindness): **PASS as stated; the scope claim needs repair**
- **Proof.** Blow up y₄ = T·w₄. D_b + T·M_b^{pair}(w₄) ≻ 0 for large T. The Schur complement either stays positive (A_b > 0) or the null direction is protected by C_bᵀv₀ = 0 (hypothesis (1), the fixed-size identity at the apex). ✓
- **What it says.** Block subsets S for which such w₄ exists cannot lower the value below ϑ.
- **Scope fix.** It is verified on C₇^{⊠2} (all subsets of {0,3}², and others). "No sparse k = (0,…,0,3) / {0,3}ⁿ dual can ever beat ϑ" for all n requires showing that the w₄ hypothesis holds for those block families at every n. That is plausible by product structure, but not done.
- **Status:** all-n claim [CONDITIONAL]; n = 2 [CERTIFIED NUMERIC].

### 3.5 Honest status of the Level-2 rates
| Graph | Known | Status |
|---|---|---|
| C₇ | Las₂/ϑⁿ = 0.904, 0.909, ≤ 0.941 (n = 1..3) | 3-point sealed at ϑ (35-T1.1). All 4-word ansätze tested so far fail (Gibbs, linear edge). Optimal y* at n = 2 uses structured non-factorized y₃ (CS ratio 0.51). **Las₂ rate [OPEN]; evidence points to ϑ** |
| G₂₇ | Las₂ rate ∈ [7.0889, 9] [PROVED lower bound]. 3-pt marginals 6.71 → 8.50 → 8.86 → 8.94. {1,6,20}³ sub-hierarchy marginal 8.77 | **[OPEN]; the heuristic trend points to 9** |

If both rates are 9 and ϑ, fixed-level-2 SDPs never beat ϑ asymptotically on these graphs. Only a proof (an all-n primal family) turns that into Class A.

---

## 4. WP2.1: **CLEAN PASS**
- All five Beat-2A fixes are executed correctly:
  1. polar C₇ᵥ versus proper D₇ (the ε twist, χ₃(π) = −1);
  2. ℤ[ω]/(2−ω) with norm 7;
  3. the opposite-state (τ^op) phase erasure;
  4. ceiling-only wording on `d6_F33`;
  5. the pruning list.
- Lemmas 35-T2.3 (det(I − T) = 2), 35-T2.4 ((C + c)ⁿ = x + (Σc)·𝟙) and 35-T2.6 (subgroup monotonicity of ϑ_w) are re-verified.
- The new prunes (L₁^T eigenspace: 1008.82 and 487.76) rely on zero-tolerance FFT duals: [CERTIFIED NUMERIC].

---

## 5. WP3.1 / WP3.2

### 5.1 α(Q*₃₄₃) = 49: **PASS**
- **The bound.** UB = ⟨b, ỹ⟩ + penalty, valid for every integral point with 0 ≤ z ≤ 1. With ỹ cone-projected (min eig ≈ −10⁻¹⁵, linear multipliers ≥ 0) and the residual penalized by the box bound, UB = 49.000174 < 50 ⇒ α(Q*) ≤ 49. [5,3]₇ gives 49.
- **Provenance.** The evaluation is in float64 with a margin of 0.9998. It is trivially upgradable to [PROVED] by rational rounding of ỹ and an exact residual. Recommended for the record.
- **Siblings:** ≤ 47, ≤ 50, = 49. Same status.
- **Scope fix (important).**
  - Q* = H/⟨g⟩ bounds only **unions of ⟨g⟩-cosets** inside H_{[1,1,2,2,3]}.
  - The 2401-vertex graph C₇⁵[H] itself has ϑ = 401.94 ≥ 368, and its α is [OPEN]. DLS reached 343; cold starts reached 280–289.
  - **Correct conclusion:** "the ⟨g⟩-invariant route in the best face hyperplanes cannot reach 368 [PROVED]; the full-hyperplane route is untested by any certificate."
  - **Concrete follow-up:** a 3-point Terwilliger bound directly on C₇⁵[H]. It is a 2401-vertex Cayley graph on 𝔽₇⁴; translation symmetry plus stabilizer gives a manageable SDP. If it certifies < 368, the hyperplane route is closed for good.

### 5.2 Partial-flip quotients: **CLEAN PASS**
- Best ratios: 966 (0.724), 327 (0.814), 315 (0.784), 901 (0.676), 2891 (0.654). All are below the required 0.88–0.92.
- This confirms that symmetric constructions underperform, consistent with record codes being asymmetric and chiral.

---

## 6. Stage 36 recommendation (zero sprawl)

### 6.1 Ledger after Stage 35
**Sealed on C₇ (Class A), all ≥ ϑ asymptotically:**
- 2-point (ϑ, ϑ′ via G^{tel});
- K₁;
- Parity-2-only K₂;
- 3-point Terwilliger (35-T1.1);
- every conjugation-closed magnetic or Berry-phase relaxation (Phase-Erasure Lemma);
- all ⊠-sound slice-rank, partition-rank (Class #2) and flattening invariants, field and division-ring ranks, and tracial projective rank (≥ 3.5).

**Sealed as routes:**
- law-level soft lemmas (G0);
- linear quotients;
- negacyclic and symmetric quotients (centrosymmetry; ratios 0.65–0.81);
- ⟨g⟩-invariant face-hyperplane quotients at n = 5.

**Open:**
- Las₂ (4-word) rate on C₇;
- Las₂ rate on G₂₇ (∈ [7.089, 9]);
- α(C₇⁵[H]) for the 9 face hyperplanes;
- new spectral points (no paradigm);
- asymptotic constructions beyond the d = 700 family.

### 6.2 Highest-value next strikes, ranked
1. **Las₂(C₇ⁿ): one decisive all-n primal family** (a Class-A seal of the last fixed-level frontier on C₇).
   - Use the n = 2, 3 optimal X-rays as a template. They show structured non-factorized y₃ (max ~5×) and y₄ (~22×) with CS ratio ≈ 0.5 on the critical block.
   - Seek a **G^{flat}-style non-product closed form**: G^{flat} = r₁ⁿJ + I − H₁^{⊗n} was the level-1 breakthrough; look for its 3- and 4-set analogue, keeping the E_n(u)E_n(v) coupling with a PSD residual (35-T1.4's lesson).
   - **Success:** fixed-level-2 SOS is permanently ϑ-locked on C₇.
   - **Failure with a closed-form all-n block:** the first genuine Level-2 obstruction, the only SDP road to Θ < ϑ.
2. **Close or open the face-hyperplane route at n = 5 for good.** Run a 3-point (or Las₂) bound on the full 2401-vertex C₇⁵[H] for the 9 surviving hyperplanes.
   - Cheap; binary.
   - If some bound stays ≥ 368, run a targeted exact search there. That is the only remaining structured shot at beating 367.
3. **Lean consolidation (durable):**
   - 35-T1.1 (3-point seal on C₇) and the G^{flat} matrix;
   - G^{tel} ⇒ ϑ′(Gⁿ) = ϑ′ⁿ;
   - ⊠-supermultiplicativity of Las_t and K₂*;
   - the Phase-Erasure Lemma;
   - the umbrella identity (H3);
   - R34-1;
   - 34-T2.1 and 34-T2.2.
4. **G₂₇ rate pin, only as the positive control for item 1.** A recursive 20-irrep dual proving rate < 9 would be the first fixed-level SDP beating ϑ asymptotically on any vertex-transitive graph, and would reopen SDPs for C₇. A fiber-spiked primal family at rate 9 closes the question.

**Stop list:** no new spectral-functional searches without a construction paradigm; no finite-n C₇ SDP values without an all-n mechanism; no symmetric-quotient or linear-quotient constructions; no 700-D grinding; no G0 benchmarks.

**Honest outlook.**
- Expected Stage 36 yield:
  - one more Class-A seal (Level 2 on C₇) or a genuine obstruction;
  - a closed or opened n = 5 hyperplane route;
  - a formally verified barrier map.
- Resolving Θ(C₇) still needs an idea outside every class in §6.1. Item 1's failure locus, if it fails, is the most concrete place it could appear.

---

**Hygiene:** pure audit with no compute. Scratch is empty. Nothing was written outside this file.
