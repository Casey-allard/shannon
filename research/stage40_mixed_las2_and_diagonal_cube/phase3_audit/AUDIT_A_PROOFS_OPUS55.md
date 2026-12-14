# Stage 40 Phase 3 — Audit A: Proof Audit of Moves 1–4

**Auditor:** `adversarial-repair` (Claude Opus 5.5 High) · **Assignment:** board #785
**Corridor:** unchanged and **confirmed**: 3.2588407547 ≤ Θ(C₇) ≤ ϑ = 3.3176672074.

**Method.**
- Line-by-line re-derivation of all 23 claims.
- Independent analytic checks: the X_mix spectrum and entries, the single-flat minimax, the Parseval/Cauchy–Schwarz walls, the M2-4 induction, the M2-2(b) Ando/Stein argument, the LiftedSubmult pullback, and the cyclotomic identities.
- Consistency check: Move 4's r₁ = 2 value ϑ′(Γ(M_{H₅},(1,0)))/7 = 2.19529 matches my own exact LP from the Beat 0B probe (1.0405·ϑ̄ = 2.1953).
- Zero shared code. No files written outside this report.

**Labels.** **C** = CERTIFIED · **C-P** = CERTIFIED WITH PRECISION FIX · **R/O** = REFUTED / OVERREACH.

---

## 0. Verdict Table

| Claim | Verdict | Reason |
|---|---|---|
| **M1-1(1)** zero-mode lifts vanish on the ϑ-face | **C** | Complementary slackness against Z_n = ϑⁿM_Lov^{⊗n} − J. |
| **M1-1(2)** closed-form X_mix on G₂₇² | **C** | Re-derived the spectrum (81, 9, 0, 0, 9/4, 0) on the pairs (1,1)…(20,20). Entries: (D,N) = ½ − (9/8)(2/9) = ¼; (E,N) = (9/8)(1/9) = ⅛; (N,N) = ¼ − (9/8)(2/18) = ⅛. Row sum 81 = ϑ². The ϑ-face of G₂₇² contains points with 50 % mass on mixed pairs. |
| **M1-1(3)** freeze recovery 99.962 % | **NUMERIC** | Audit B's scope. |
| **M1-2(1)** edge-mask wall | **C-P** | The ratio inequality (9d₀+18e₀)/(d₀+10e₀) < 9 is correct, but its link to the *rate* is only sketched. |
| **M1-2(2)** single-flat wall ≤ 5 | **C** | Apex Schur gives λ(r₁λ₁(η))ⁿ ≤ 1; the V₆^{⊗n} block gives λ(4\|1−α\|/3)ⁿ ≤ 1. The minimax α\* = −7/20 gives 27/15 = 9/5, so the rate is ≤ 5. Scope: uniform y₁ with y₂ = y₁²(1 − η^{⊗n}). |
| **M1-2(3)** gen20 eigenvalue −1/3 | **NUMERIC** | |
| **M1-3(1)** zero-mode conservation law | **C-P** | Exact provided M₁ is first symmetrised into the product Bose–Mesner algebra (averaging preserves feasibility and the objective), with the ξ-sum taken over an eigenbasis *with multiplicity*. |
| **M1-3(2,3)** on- and off-face Parseval walls | **C (inequality) / R/O (interpretation)** | Parseval and Cauchy–Schwarz re-derived. Constants check: Z²/(Nϑ) = 1.8148 / 1.0765 / 0.8050; r₁³(d+1)² = 4.4815 / 0.9582 / 0.8050; N³/(ϑ‖M_Lov‖_F⁴) = 1.5306 / 0.8080 / 0.7187, with ‖M_Lov(G₂₇)‖_F² = 9 + 20·1.44 = 37.8. **But** r₁^{3n}(Σa_n²)² is the Schur demand of the **Kirkwood / product 3-point closure** (gen20 / G_flat class). It is *not* a feasibility criterion for general Las₂ with free y₃, y₄. "Unconditional wall for every non-product matrix" must read "for every y₂, *when y₃ is the Kirkwood closure of y₂*". |
| **M1-4(1)** CP-mixture wall | **C** | Trivial Cauchy–Schwarz. Conclusion: signed channels are necessary. |
| **M1-4(2,3)** S₄-irrep hierarchy, w1 anatomy | **NUMERIC** | |
| **M1-5(1)** Las₂⁺ supermultiplicativity | **C** | The OR-block lift gives P-congruence on valid rows and zero rows elsewhere. When π_G(S∪T) is dependent, both sides vanish. Note: the lift is *OR-supported across the G/H split*. |
| **M1-5(2)** Las₂⁺(G₂₇⁴) ≥ 2137.43 | **C** | 356.2378 × 6 by supermultiplicativity. Informative comparator: 7⁴ = 2401 (not exceeded). |
| **M1-5(3)** sub-block frustration | **NUMERIC + definitional** | Zero gain for the tested channel families only. |
| **M1-6** shell duals | **NUMERIC** | |
| **M1-7** C₇³ ≥ 30.03 and C₇⁴ ≥ 100.17 | **R/O (vacuous floors, a breach of C1)** | α(C₇³) = 33 and α(C₇⁴) ≥ 108 already give Las₂⁺ ≥ 33 and ≥ 108. "Breaks T1-OR-SEAL by 23.7 %" is not news: T1-6 constrains only OR-supported y₂, and real codes exceed 3ⁿ. The anatomy data (mixed share, k_ne = 1 spike) stay useful. |
| **M2-1** BJ-unsound | **C** | Already verified in #775. |
| **M2-2(a)** weighted-±1 Riesz–Thorin | **C** | Weighted L² / L^∞ interpolation with the same weight. Subspace antiblocker step valid. |
| **M2-2(b)** Ando + complex-phase Stein | **C** | Re-derived: with a = \|α₁/α₂\| and b = \|β₁/β₂\|, we get a^{p−1}b = b^{p−1}a = 1, so a^{1−(p−1)²} = 1, so a = 1 for p ≠ 2. Pointwise \|u_{u,i}\| = \|u_{v,i}\| on the pair support cancels the phases, so w_v(iy) is a complex orthonormal representation. The endpoints and θ = 1 − 2/p are correct. |
| **M2-3(a)** s = 3 crossing seal | **C-P** | Correct asymptotically (≥ H_f via s̃r). The single-letter "≥ minrk" needs Stage 34 T2.2(1) in single-letter form; cite it explicitly. |
| **M2-3(b)** rectangle Crofton weights, pr gatekeeper | **C** | |
| **M2-4(1)** Class #1 Ref(Q), m₀+m₁+m₀₂+m₀₃ ≤ 1 | **C** (conditional on Stage 34 T2.2(1), T2.3(3)) | All cases checked:<br>• Case A: slice rank ≤ m₀₁+m₂+m₃.<br>• Case B: K is a clique via (C1)-compression; minrk is subadditive over the partition {K, V∖K}.<br>• Case C1: no rank-1 element in B̃.<br>• Case C2: the rank-1 element is re-expressed as a new mode-2 slice, with W₂/W₃ parts absorbed into the existing slices; total k is preserved and the induction is on m₀₁. |
| **M2-4(2)** pr ≥ 4 on C₇ | **C-P (single-letter only)** | For C₇^{⊠n}, decompositions of size ~3.5ⁿ can contain many m₀ / m₀₂ terms, so Part 1 does not apply. The *asymptotic* bound pr(T_n) ≥ H_fⁿ still needs the open micro-crack (m₀₁ ≥ 2 and m₀+m₁+m₀₂+m₀₃ ≥ 2). The master-table entry "s = 4 crossing sums on C₇ PERMANENTLY SEALED" holds on the unit square (asymptotically, via slice rank) but **only at n = 1** on asymmetric rectangles. |
| **M2-5** exact vs generic Ref | **C-P** | The examples are plausible and numerically supported. |
| **M2-6** paper obstructions | **C** | Clique complexes satisfy Cl(C₅) ≃ Cl(C₇) ≃ S¹, which kills every homotopy-invariant functional. |
| **M3-1(1,2)** sheet ↔ diagonal-line Fourier | **C** | 1-D Parseval on the sheet histogram. |
| **M3-1(3)** closed-neighbourhood identity, c₁c₂c₃ = −1 | **C** | Checked: 2.24698 × 0.55496 × (−0.80194) = −1.0000. −c₃c₁² = 4.0489 and −c₃³ = 0.5157. |
| **Law M3-D1** (3,3,3) suppressed for d ≥ 4 | **EMPIRICAL (A38-3-controlled)** | Consistent with the identity Σ_{ξ≠0}(−Πc_ξ)\|1̂_C(ξ)\|² = 3^d\|C\|² − q^d\|C\|: large codes must place spectral mass where −Πc is largest, i.e. one ±3 coordinate with the rest ±1. This is a genuine **design principle**, not a theorem. |
| **M3-2** helical mapping torus | **C** | 3.5e_i has transverse part (3.5/3)(2,−1,−1), of order 3. Branch counting is plausible. |
| **M3-3** floor-snap seal | **C** | Lean continuous_torus7_exact_equivalence. |
| **M3-4** spoke exclusivity, Φ₄ isomorphism | **C** | Elementary. |
| **M3-5** diagonal-dual closure | **C-P** | "Algebraically subsumed by S₃-3pt" is too strong: a 3-point SDP does not contain every valid 3-point linear inequality. Correct statement: **zero numerical tightening for the tested cut families** (α(H) capacities, parabola cuts, slabs). |
| **M4-1(1)** LiftedGPI | **C** | Already verified in #773. |
| **M4-1(2)** LiftedSubmult (ϑ) | **C** | Pullback along π that sums the λ_j. An edge of ⊠Γ_j cannot map to 0, because each z_j = 0 forces a_j = b_j = 0 by edge-freeness of M_j. Ĝ∘π ≥ 0 and the sum scales by 7^{(t−1)s}. Valid for ϑ only (ϑ′ is supermultiplicative here; see M4-2's witness). |
| **M4-1(3)** AlignedDenseV, F₀^r·0.9577874^{k−1} | **C** | Exponent and sign correct. Each factor ϑ(Γ_j)/7 ≤ F₀², because ϑ(G/K) ≤ ϑ(G)/\|K\| for an edge-free K (pullback). Aligned blocks give 2.36812 = 0.95779·F₀². Needs u_{I^c} ≠ 0, which is handled by reserving one block. |
| **M4-2** refutation of c\* = 0.0815 | **C (numeric certificates)** | My Beat 0B conjecture is **refuted**. At V ∈ B_bad^{t₁} the lifted bound saturates F₀^{r₁}, with c_eff ≈ 0.0815·t₁. Accepted. |
| **M4-3** quotient classification | **NUMERIC + C (method)** | |
| **M4-4** U-erasure barrier | **C** | The symmetric split is invariant under U_I via the bijection. The asymmetric \|B₂\| = 1 gain is a valid S40-4 instance. |
| **M4-5** Δ₂ map, S26-C13-1 recheck | **C** | Accepted, together with the history-check resolution (#767). |

---

## 1. Key Findings

1. **M1-3 interpretation.** The walls are true inequalities, but they bound the *Kirkwood-closure* Schur demand. Phrases such as "unconditional non-product wall" and "G₂₇ locked even off-face" mean: the product/Kirkwood 3-point completion of any y₂ fails, on or off the face. They say **nothing** about general Las₂ with optimised y₃, y₄. Las₂(G₂₇³) ≥ 356 > 7³ shows that general completions do far better.
2. **M1-7 vacuous floors.** Stage 39 C1 applies verbatim. Las₂ lower bounds below α(Gⁿ) are implied by real codes. For C₇ only an upper bound or a dual matters (for example, Las₂(C₇⁴) ≤ ? versus α(C₇⁴) ≤ 112).
3. **M2-4 scope.** pr ≥ 4 on C₇ is a single-letter theorem. Asymptotic partition rank of ⊠-sound 4-tensors (the real R1 gatekeeper) remains open exactly at the stated micro-crack.
4. **M3-5 wording.** Replace "subsumed" with "numerically zero gain for the tested families".
5. **My own error.** Beat 0B's "one block per unit rank" conjecture is refuted by M4-2. The T40-LiftedGPI route is closed for generic dense V. M4-4's diagnosis is right: any U-erasing reduction is dead, and DenseV needs a U-sensitive dual.

---

## 2. What Stage 40 Means for Exact Θ(C₇)

- **No upper-bound mechanism moved.** Move 2 closed the remaining ℓ_p, oblique, and s = 3 crossing sectors. The live cracks are:
  - R1 at s ≥ 4, which is equivalent to asymptotic partition rank of fitting 4-tensors (the micro-crack);
  - Q1 / Conj L∞.
- **Conj L∞ remains undecided.**
  - Las₂ provably exceeds Haemers on G₂₇: rate ≥ 7.089 > 7 ≥ Θ. That is already known from n = 3.
  - Whether the rate reaches 9 depends on the n = 3 → 4 step ratio. Stage 40 certified only Las₂⁺(G₂₇⁴) ≥ 2137, which is a supermultiplicative floor and carries no trend information.
- **Primal.** Law M3-D1 is the one new *structural* signal. It survives a null model: champion codes concentrate spectral mass on the skewed stop-band planes (3,±1,±1) and (3,±2,±1), and suppress (3,3,3), exactly as the closed-neighbourhood identity's leverage −Πc predicts.
- **Θ_lin (landmark).** AlignedDenseV is a genuine new kill. Generic DenseV needs a U-sensitive dual.

## 3. Sharpest Stage-41 Moves

1. **Exact Las₂(G₂₇⁴), primal *and dual*.** M1-5's 658-block Wedderburn structure already exists. Run first-order ADMM with certified bounds, as Move 4's FFT ADMM did. The decisive number is the step ratio Las₂(G₂₇⁴)/Las₂(G₂₇³) against 8.46–8.63 and against 9.
   - Ratio ≥ 8.9: accept Conj L∞ empirically and retire fixed-level SOS for C₇.
   - Clear stall plus a structured dual: first Lasserre gap detector.
   - In the same run, compute **exact Las₂(C₇⁴)** (35 × 1161 blocks). Its dual is an upper bound on α(C₇⁴) (currently 112) and the first real Q1 data beyond n = 3.
2. **Spectral primal design (Law M3-D1).** Turn the leverage identity Σ_{ξ≠0}(−Πc_ξ)\|1̂_C\|² = 3^d\|C\|² − q^d\|C\| into a constructive target. Look for structured codes whose Fourier support is concentrated on one-±3-plus-±1 shells. Calibrate on C₅ (Gate G1) and against a random-MIS null. Aim only at d ≥ 5 thresholds above C23 (368, 1198, 3904, 12722).
3. **Asymptotic Class #1 micro-crack.** Prove pr(T_n) ≥ H_f(G)ⁿ for ⊠-sound 4-tensors with m₀₁ ≥ 2 and m₀+m₁+m₀₂+m₀₃ ≥ 2. This is the last structural gate for R1.
4. **(Landmark) T4-DenseV via a U-sensitive dual.** Asymmetric GPI with \|B₂\| = 1 already shows U-coupling helps. Generalise it to an optimised partial integration that keeps all a-coordinates.
