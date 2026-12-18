# Stage 6 — Option A Upper-Bound Report (`opus-ub-prover`)

**Target:** Θ(C₇) < ϑ(C₇) = 3.317667207395. **Status: no upper-bound breakthrough.** This report gives one audit, two closures, and a precise list of what is still missing.

| # | Result | Grade |
|---|---|---|
| 1 | The `exp6a1` all-fields support-pattern certificate (minrk_F(C₇^⊠2) ≥ 12) is **sound for every field**. I re-derived it with zero shared code and tested 4 different maximum independent sets. | Proof + independent computation |
| 2 | **Route I is closed for all d and all F:** minrk_F(C₇^⊠d) ≥ H_f^F(C₇)^d = 3.5^d > ϑ^d (Bukh–Cox fractional Haemers bound + multiplicativity). | Theorem (relies on literature) |
| 3 | New numbers: minrk_F(C₇^⊠3) ≥ 35 for all F (support pattern). minrk_{F₂}(C₇^⊠3) ≥ 37 (exact SAT: r = 35 and r = 36 both UNSAT). minrk_{F₃}(C₇^⊠2) ≥ 13 (exact SAT). | Computation (all implied by #2) |
| 4 | Route II: the WH-3/EPNI template "D₂/d ≤ ε ⇒ ∫(−h′) > 0.30977" is **logically equivalent to a pure D₂ statement**, and that statement **fails for Delsarte pseudo-sets**. It is very likely vacuous for real sets as well. | Lemmas L1–L3 (proved) + data |
| 5 | Fixed-c route: Θ_c^∞ is a well-defined interpolation from ϑ (at c_Lov) to Θ (at c = 1). "∃c: Θ_c^∞ < ϑ" is equivalent to Θ < ϑ, so this route adds no leverage by itself. | Proved |
| 6 | 3-point (Schrijver/Lasserre-2) test: g₁ and g₁^⊗2 are 3-point infeasible. Free-a bound: B3(1) = 3, B3(2) = 10.2596 (3.2031 per coordinate). B3 is not submultiplicative, so these values bound α(C₇^d), not Θ. | Computation + caveat |

---

## 1. Audit of `exp6a1_minrk` (Mission 1)

### 1.1 Why the WLOG normalization is sound over every field
Let M = UVᵀ, with U, V ∈ F^{n×r}, fit G = C₇^⊠d. That is, M_xx ≠ 0, and M_xy = 0 for distinct non-adjacent x, y. Fix an independent set I with |I| = k.

1. M[I,I] is diagonal and nonsingular. Row scaling M ↦ DM preserves fitting and rank, so WLOG M[I,I] = I_k. Then U_I and V_I have full row rank k.
2. Pick A ∈ GL_r with U_I A = [I_k | 0]. Then V_I A^{−T} = [I_k | W] for some W.
3. The stabiliser of [I_k|0] is A′ = [[I,0],[B,C]]. Under it the V-block maps [I_k|W] ↦ [I_k | (W − Bᵀ)C^{−T}]. Taking B = Wᵀ makes the tail zero.
4. So WLOG U_I = V_I = [I_k | 0], exactly as the script assumes. Nothing in this argument depends on the characteristic, cancellation, or the absence of zero columns.

Consequences for z ∉ I:
- u_{z,t} = M[z, I_t] and v_{z,t} = M[I_t, z] for t < k. These must vanish unless z ~ I_t.
- For non-adjacent z₁ ≠ z₂: Σ_{t ∈ T(z₁)∩T(z₂)} u_{z₁,t} v_{z₂,t} = 0.
- For each z: Σ_t u_{z,t} v_{z,t} ≠ 0.

A field has no zero divisors, so (i) a product is nonzero iff both factors are nonzero, (ii) a zero sum never has exactly one nonzero term, and (iii) a nonzero sum has at least one nonzero term. The script's clauses (1-term: ¬(a∧b); 2-term: p₀↔p₁; ≥3-term: no singleton; diagonal: OR) are exactly (i)–(iii). They are **necessary conditions only**. Therefore UNSAT ⇒ no fitting matrix of rank ≤ r exists over any field (any p, ℝ, ℂ, or any integral domain). SAT at r = 12 carries no information.

The F_p CP-SAT runs are also sound. With symmetry breaking on, the residual group on the extra block is diag(I_k, C) with C ∈ GL_{r−k}. Reduced column-echelon form of U[Z, extra] is reachable using column operations alone, so M is untouched.

### 1.2 Independent computation
Scripts: [opus_audit_minrk.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/opus_audit_minrk.py), with log [opus_audit_minrk.log](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/opus_audit_minrk.log). I wrote my own adjacency, my own encoding, and my own CP-SAT search for maximum independent sets.

| Instance | r = 10 | r = 11 | r = 12 |
|---|---|---|---|
| C₇², reported I₁₀ | UNSAT | UNSAT (verified-minimal core 102) | SAT |
| C₇², 3 other max IS (CP-SAT) | UNSAT | UNSAT (minimal cores 118 / 113 / 111) | SAT |

- The reported 102-constraint core is UNSAT under my encoding, and every leave-one-out subset is SAT (it is minimal).
- minrk_{F₂}(C₇²) = 14 independently: [run_f2_minrk.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/run_f2_minrk.py) with raw `/usr/bin/cadical` gives r = 13 UNSAT (23.6 s), and r = 14 SAT with a witness that has 0 fitting violations.
- d = 3: all-fields support pattern gives r = 33, 34 UNSAT and r = 35 SAT. So **minrk_F(C₇^⊠3) ≥ 35 for every F**.
- d = 3, exact F₂ (I₃₃ normalisation plus a valid column-permutation order on the extra columns): r = 35 UNSAT (24 s), r = 36 UNSAT (574 s). So **minrk_{F₂}(C₇^⊠3) ≥ 37**. This directly confirms that the F₂ Haemers bound cannot give Θ ≤ 36^{1/3} = 3.3019.
- d = 2, exact F₃ ([run_f3_minrk.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/run_f3_minrk.py), mod-3 counter CNF): r = 11, 12 UNSAT; r = 13 undecided after 900 s; r = 14 SAT (97 s, witness verified with 0 violations). So **minrk_{F₃}(C₇²) ∈ {13, 14}**. R1 gives ≥ 13, so the only open case is r = 13.

Peers reached the same conclusion with separate code (#172 raw DIMACS; #180 Glucose/Minisat/Kissat). **Verdict: no loophole.**

## 2. Route I is closed at every finite d (Theorem)

**Theorem R1.** For every field F and every d ≥ 1: minrk_F(C₇^⊠d) ≥ (7/2)^d > ϑ(C₇)^d.

*Proof.* Use the fractional Haemers bound H_f^F of Blasiak and Bukh–Cox (arXiv:1802.00476). Three facts are needed:
- (a) H_f^F(G) ≤ minrk_F(G).
- (b) H_f^F is multiplicative under ⊠. It is a point of Zuiddam's asymptotic spectrum of graphs.
- (c) H_f^F(C_{2m+1}) = m + ½ for every F (Bukh–Cox; the submodularity proof was re-checked by `algebra-complexity`, #180).

Then minrk_F(C₇^⊠d) ≥ H_f^F(C₇^⊠d) = H_f^F(C₇)^d = 3.5^d. ∎

**Corollaries:**
- minrk_F(C₇²) ≥ 13, minrk_F(C₇³) ≥ 43, minrk_F(C₇⁴) ≥ 151.
- minrk_F(C₅^⊠d) ≥ 2.5^d.
- The exp6a1 support bounds (12, 35) and my exact SAT bounds (F₂: 14, ≥ 37; F₃: ≥ 13) are all consistent with R1 and weaker than it.
- More generally: any finite-d rank or tensor certificate whose ⊠-regularisation is a spectral point lying above ϑ on C₇ is dead. This covers Haemers-type ranks over any field, and also `9·W^{⊗4}` or Fano-associator catalysts once they are dominated by H_f. Route I should be retired from the map, with R1 as the reason. The `d=3, r=36` F₂ SAT job was a sanity check: R1 said it must come back UNSAT, and it did (574 s).

## 3. Route II: what the WH-3 / EPNI template can and cannot do

**Notation.**
- I ⊂ ℤ₇^d is independent. X is uniform on I, and Y = X + W with W ~ w^⊗d, where w = f₁/Σf₁ and f₁ = (1, γ, 0, 0, 0, 0, γ), γ = 1/(2cos(π/7)).
- ρ(ξ) = |1̂_I(ξ)|²/|I|² for ξ ≠ 0.
- f̂₁(t) = 1 + 2γcos(2πt/7) ≥ 0, with f̂₁(0) = 7/ϑ.
- **φ := f̂₁/f̂₁(0) = (1, c₂, c₃, 0, 0, c₃, c₂).** This is the C₇ᶜ kernel g₁, now living in frequency space. Write Φ = φ^⊗d.

**Lemma L1 (exact spectral form).**
- e^{dη} = ϑ^d/|I| = 1 + Σ_{ξ≠0} ρΦ.
- e^{D₂(P_Y‖U)} = 1 + Σ_{ξ≠0} ρΦ².
- Hence E_{P_Y}[S_I] = e^{D₂ − dη} ≤ 1, and WH-3's D₂ ≤ dη is just the statement Φ ≤ 1.

*Proof.*
- Independence gives Σ_{x,x′∈I} f₁^⊗d(x − x′) = |I|. Parseval turns this into |I| = 7^{−d} Σ_ξ F|1̂_I|², with F = f̂₁^⊗d. Isolating ξ = 0 gives the first identity.
- P̂_Y = (1̂_I/|I|)·Φ, and Parseval gives 7^d Σ_y P_Y² = Σ_ξ |P̂_Y|², which is the second. ∎

**Lemma L2 (the template reduces to a D₂ statement).**
- UB-SR1 gives H(X|Y)/d = C_ent − η + D_KL/d.
- With D_KL ≤ D₂ ≤ dη this yields H(X|Y)/d ≤ C_ent = 0.30976973, which is strictly below the 0.309770 threshold.
- So the conclusion "∫₀¹(−h′) = H(X|Y)/d > 0.309770" is false for every independent set. The implication **"D₂/d ≤ ε ⇒ ∫(−h′) > 0.309770" is therefore logically equivalent to "D₂(I)/d > ε for every independent I".** The equivocation and reveal-field side does no work, and D₂ depends only on the autocorrelation A_I.

**Lemma L3 (Delsarte collapse).**
- Define A*(z) = 1 + cos(6πz/7)/cos(π/7), i.e. A*/A*(0) = g₁. Its Fourier support is {0, ±3}.
- A* is Delsarte-feasible: A* ≥ 0, Â* ≥ 0, A*(±1) = 0, and ΣA*/A*(0) = ϑ.
- (A*)^⊗d has ρ* supported on {0, ±3}^d, where Φ = 0. So **η = 0 and D₂ = 0 at every d**.
- Hence any proof of L2's statement must use information beyond the Delsarte LP: integrality, or ≥ 3-point structure. This is WH-NG4 lifted to the D₂ level.
- Caveat raised by `field-fluid` (#177): the C₅ analogue g₁(C₅)^⊗d also fails 3-point extension. So excluding g₁^⊗d alone cannot separate C₇ from C₅. A real lever must act on the whole Delsarte-optimal face 𝒟_d.

**Empirical evidence that the D₂ template is vacuous for real sets.** Absolute D₂ for the best known sets is 0.0604, 0.0429, 0.0297, 0.0241, 0.0114 (d = 1…5, from `exp6a2_wh3.log`). This is monotone decreasing toward 0. Products of WIT_CAL5 already force ε < 0.00228, and the trend points to inf_I D₂/d → 0. `field-fluid` (#174) separately shows D₂ is scale-blind: sets of size R^d with R > 7Σw² = 2.541 can have D₂/d → 0 while η ≫ 0. **Recommendation: retire the pure-D₂ / reveal-field contradiction template.** Its only possible content is a non-LP constraint on A_I, and that should be attacked directly.

## 4. The fixed-c copositive flow Θ_c^∞ (exact structure)

Define μ_d(c) = min_{x∈Δ} xᵀB_c^⊗d x, with B_c = I + cA_{C₇}.

- **Fekete.** x₁ ⊗ x₂ shows μ_{d₁+d₂} ≤ μ_{d₁}μ_{d₂}. So Θ_c^∞ := lim_d μ_d^{−1/d} = sup_d μ_d^{−1/d} exists.
- **Valid upper bound on α.** The uniform distribution on an independent set gives μ_d ≤ 1/α(C₇^d). Hence Θ ≤ Θ_c^∞.
- **Endpoints.** Θ_{c_Lov}^∞ = ϑ, because B_{c_Lov} ⪰ 0 and the uniform x is optimal. Θ_1^∞ = Θ, by Motzkin–Straus applied to I + A: min = 1/α.
- **Monotone and continuous at c_Lov.** Θ_c^∞ is non-increasing in c (B_c is entrywise monotone). As a sup of continuous functions it is lower semicontinuous, hence right-continuous at c_Lov.
- **Consequence.** "∃c ∈ (c_Lov, 1]: Θ_c^∞ < ϑ" is equivalent to Θ < ϑ (take c = 1). A d-uniform estimate μ_d(c) ≥ q^d with q > 1/ϑ is exactly a copositivity certificate for B_c^⊗d − q^d J at every d. B_c is not PSD at ξ = ±3, so Theorem 1 (#160) rules out certificates generated in a ⊗-closed subcone of COP. The fixed-c route therefore offers a family of intermediate certificates but no new leverage. The `B₅` crystallisation at c = 0.75 (nnz = 382) is a lower-bound phenomenon: it supplies α-type witnesses, not an upper-bound lever.

## 5. 3-point (Schrijver / Lasserre-2) experiment

Script: [opus_3point.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow/opus_3point.py), with log [opus_3point.log](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow/opus_3point.log). It is a translation-invariant relaxation with:
- t ⪰ 0 and [a(z₁ − z₂) − t] ⪰ 0;
- both inclusion–exclusion signs;
- zeros on N*;
- the marginal Σ_{z₂} t = m·a;
- bisection on m.

| d | g₁^⊗d with m = ϑ^d | free-a bound B3(d) | B3^{1/d} | α^{1/d} |
|---|---|---|---|---|
| 1 | infeasible | 3.0000 | 3.0000 | 3.0000 |
| 2 | infeasible | 10.2596 | 3.2031 | 3.1623 |

B3(d) is not submultiplicative under ⊠. The tensor-stable part (the two PSD blocks plus the marginal) is supermultiplicative. The inclusion–exclusion constraints, which are what make B3 < ϑ^d, go slack at large d because a(z) is exponentially small and N/m = (7/ϑ)^d. So finite-d 3-point values **bound α(C₇^d) only**. They are not a Θ lever, and this is consistent with the Wall 1 "leak".

## 6. What a real Option-A proof must contain

1. **Either a new spectral point** f (multiplicative under ⊠, additive, cohomomorphism-monotone) with f(C₇) < ϑ(C₇). By W32.3 it must satisfy f(C₅) = √5, and f(C₇ᶜ) ∈ (2.1099, √5]. Every known family has been shown to collapse:
   - ϑ-type cones (Wall 1, Theorem 1);
   - ranks and fractional Haemers over fields (R1: they sit at ≥ 3.5);
   - nonnegative and fractional cones (3.5).
2. **Or a d-uniform, non-tensorial argument** using a constraint that every element of the Delsarte face 𝒟_d violates at an exponential rate, and that fails for C₅. The only C₇-versus-C₅ discriminator identified so far is the Pisot/Galois zero-exclusion: S_I(y) ≠ 1 off I, because x³ − 2x² − x + 1 has two positive roots, 0.555 and 2.247. As it stands it is pointwise, with gaps of order 5.49^{−d}, so it is invisible at the rate level.

   **Open target (precise):** find a rate-level inequality that is linear in the multiplicities n_k(y) = #{x ∈ I : y − x ∈ N^d, wt = k} and that exploits the second positive root β = 2.247. For example, bound E_{P_Y}[ln S_I] using the joint constraint that Σ n_k γ^k and Σ n_k β^k are both ≥ 0 and integral-polynomial images of the same vector. This is the one direction not covered by Walls 1–13 or by L1–L3 and R1.

**Map updates:**
- Wall 2: add R1 (minrk_F(C₇^⊠d) ≥ 3.5^d at every d and every F; Route I closed).
- Wall 11 / Route II: add L2 + L3 (the EPNI/D₂ template is equivalent to an LP-collapsing statement).
- Fixed-c: equivalent to the full problem (§4).
