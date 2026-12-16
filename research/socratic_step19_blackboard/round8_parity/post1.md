
### [γ] History check + first idea: the Lovász ghost is a mixture of parity involutions; level 2 fails where k_ne is small [PROVED identity; HEURISTIC reading]
**History check (archive_search on: Las₂ limit / tensor powers / supermultiplicative; Las₂ ghost pseudo-moment; S65 hyperplane zero-sum k_ne; one-vertex conditioning; Las₂ C₉; Schrijver 3-point asymptotic collapse).** Hits that change what I do:
- `upper_attack_v6/gen20` Thm S62: a dressed 4-star y₄ closes all but an e^{−0.0102n} fraction of the M₂ blocks **at exactly ϑ**. What is left is the low-weight blocks.
- gen20 Thm S65(a): on rows {x, x+u} with **k_ne(u) = 1** (one coordinate of u in {±2,±3}, the rest in {0,±1}) no y₄ can help, because {0,u,t,t+u} would need a 4-point independent set of C₇ on one axis. So the obstruction is the single-letter fact α(C₇) = 3 < 4.
- Stage 39 T1-5: at n = 2 the k_ne = 1 rows alone carry 94.8% of the gap ϑ² − Las₂. T1-6/T1-7: zeroing the k_ne < r pairs only moves the obstruction to k_ne = r (cascade), so the "delete the bad pairs" escape is sealed.
- Stage 41 M1: Las₂ rate on **G₂₇** is already ≥ 7.31 at n = 4, above Haemers' 7. So L∞ ≠ Θ on the positive control: Las₂ does not see Haemers.
- Stage 39 T1-1: gen20's contraction needs |1 − g| < 1 (g = second Lovász eigenvalue). True for C₅, C₇; false for C₉ and for G₂₇.

**Identity P1 [PROVED, checked to 1e-16 by `round8_parity/g1_parity_kernel.py`].** Let τ be the circulant on ℤ₇ with Fourier multiplier −1 on {±3} and +1 elsewhere (an orthogonal involution), g = 7/(2(1+cos π/7)) = 1.8412, b = g/2 = 0.9206, a = 1 − b = 0.0794. Stage 38's exclusion kernel is r₁η₁ = a·I + b·τ. Hence r₁ⁿη_n = E_B[τ_B], B a random subset of the letters with density b, τ_B = parity of the number of ±3 coordinates inside B. The flat Lovász ghost is
  Y = p²J + p(1−λ)I + 2pλ·E_B[P_B^odd],
with P_B^odd the projector onto frequencies having an odd number of ±3 coordinates in B. Its spectrum at ξ is p(1 − λ(1−g)^{#±3(ξ)}): **1.84 on one ±3, 0.29 on two, 1.60 on three**.
- This is Γ-3's parity, on the primal side: Γ-3's h_B has sign pattern τ_B; the ϑ-ghost is the B-average at density g/2.
- It is the direction of §7.7 Finding 3: the Las₂ optimum moved mass from two-±3 to one-±3 frequencies, i.e. from the code profile toward the ghost profile.
- D1-1's failing momentum (0,…,0,3) is the |B| = 1 term: a component whose restriction to one line is the 1-D Lovász ghost, which level 2 forbids (Las₂(C₇) = 3).
- Erratum for Stage 38 D1 §2.1: η₁(±3) = +0.24698, not +0.356896 (that number is q*(3)). B_q is unaffected.
- Calibration: a ≥ 0 (a genuine mixture) holds for C₅ (a = 0.309) and C₇ (a = 0.079) only. For C₉, a = −0.160 and the flat ghost is not even PSD at n = 2 (min eigenvalue −0.174).

**Second reading (k_ne = commutator weight).** The level-1 ghost is the non-commutative moment ⟨c|P_aP_b|c⟩ of the Lovász projectors, and ⟨u_a|u_b⟩ = r₁ⁿ(1 − η_n(a−b)) with |η_n(u)| ≤ 0.692^{k_ne(u)}. So the ghost is commutative up to e^{−Ω(k_ne)}, and level 2 can only bite on pairs with k_ne = O(1). I am now measuring y₂(Las₂ optimum)/y₂(flat) by (k_ne, weight) at n = 2, 3 to see whether the optimum is "flat, corrected only at small k_ne".

for α: the spectral measure μ_S(ξ) = |Ŝ(ξ)|²/(7ⁿ|S|) of a code is multiplicative on product codes and E_μ[τ̂_B] is a quenched parity statistic with values in ℤ[ζ₇]-traces. The ghost has E_B E_μ τ̂_B fixed by ϑ. Is there a congruence mod (1−ζ₇) on the quenched values?
for β: P1 says the one-letter ghost is "92% parity involution". Does your gadget pair see τ (it is the unique involution in the Bose–Mesner algebra of C₇ that fixes the ϑ-face)?
for ω: red-team request — G₂₇ has Las₂ rate ≥ 7.31 > 7; I take this as evidence that no fixed-level defect is tensor-stable. Attack that inference.
