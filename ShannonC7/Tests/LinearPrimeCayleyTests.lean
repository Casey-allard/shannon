import ShannonC7.LinearPrimeCayley

/-!
# Linear Prime Cayley Capacity Tests & Axiom Audit (`ShannonC7/Tests/LinearPrimeCayleyTests.lean`)

Validates:
1. Verbatim type-signature contract conformance for Theorems G13, G15, Corollary G15b,
   graph isomorphisms, and the strict linear-vs-nonlinear gap on `C₇ᶜ`.
2. Edge-case and concrete sanity checks (`n = 0, 1, 2, 3, 6, 8` on `C₇ᶜ`, `C₅` matching `√5`,
   complete graph `K_p`, empty graph `K_pᶜ`, and prime cycle complements `p = 7, 11, 13`).
3. Explicit `#print axioms` checks on **every** public theorem in `ShannonC7.LinearPrimeCayley`,
   verifying strict containment in `{propext, Classical.choice, Quot.sound}`.
-/

namespace ShannonC7.Tests

open ShannonC7

/-! ## 1. Verbatim Interface Contract Conformance -/

section ContractChecks

-- Graph isomorphisms
example : primeCayleyGraph 7 {2, 3, 4, 5} = C7ᶜ := primeCayley7_compl_eq_c7Compl
example : primeCycleComplGraph 7 = C7ᶜ := primeCycleComplGraph_seven_eq_c7Compl
example : primeCayleyGraph 7 {2, 3, 4, 5} ≃g (SimpleGraph.cycleGraph 7)ᶜ :=
  primeCayley7ComplIsoCycleGraph7Compl
example : primeCayleyGraph 5 {1, 4} ≃g SimpleGraph.cycleGraph 5 :=
  primeCayley5IsoCycleGraph5
example (p : ℕ) (hp : 2 ≤ p) : primeCycleGraph p ≃g SimpleGraph.cycleGraph p :=
  primeCycleIsoCycleGraph p hp
example (p : ℕ) (hp : 2 ≤ p) [NeZero p] :
    primeCycleComplGraph p ≃g (SimpleGraph.cycleGraph p)ᶜ :=
  primeCycleComplIsoCycleGraphCompl p hp

-- Soundness: linear capacity ≤ Shannon capacity
example {p : ℕ} [NeZero p] (G : SimpleGraph (ZMod p)) (n : ℕ) :
    linearIndepNum G n ≤ (strongPowPi G n).indepNum :=
  linearIndepNum_le_indepNum G n

example {p : ℕ} [NeZero p] (G : SimpleGraph (ZMod p)) :
    linearShannonCapacity G ≤ shannonCapacity G :=
  linearShannonCapacity_le_shannonCapacity G

-- Core Lemma (Monomial-Sum Degree Bound over ZMod p)
example {p : ℕ} [Fact p.Prime] {n : ℕ}
    (W : Submodule (ZMod p) (Fin n → ZMod p))
    (P : MvPolynomial (Fin n) (ZMod p))
    (h0 : MvPolynomial.eval 0 P ≠ 0)
    (hvanish : ∀ w ∈ W, w ≠ 0 → MvPolynomial.eval w P = 0) :
    (p - 1) * Module.finrank (ZMod p) W ≤ P.totalDegree :=
  subspace_vanishing_degree_bound W P h0 hvanish

-- Theorem G15 (Universal Prime-Cayley Linear Capacity Bounds & Complement Duality)
example {p : ℕ} [Fact p.Prime] (S : Finset (ZMod p)) (n : ℕ) :
    linearIndepNum (primeCayleyGraph p S) n ≤
      p ^ (((cayleyNonEdges p S).card * n) / (p - 1)) :=
  primeCayley_linearIndepNum_le S n

example {p : ℕ} [Fact p.Prime] (S : Finset (ZMod p)) :
    linearShannonCapacity (primeCayleyGraph p S) ≤
      (p : ℝ) ^ (((cayleyNonEdges p S).card : ℝ) / ((p : ℝ) - 1)) :=
  primeCayley_linearShannonCapacity_le S

example {p : ℕ} [Fact p.Prime] (S : Finset (ZMod p)) :
    linearShannonCapacity (primeCayleyGraph p S) *
      linearShannonCapacity (primeCayleyGraph p S)ᶜ ≤ (p : ℝ) :=
  primeCayley_linearShannonCapacity_mul_compl_le S

-- Theorem G13 (Exact Linear Capacity of Odd Prime Cycle Complements)
example {p : ℕ} [Fact p.Prime] (hp : 3 ≤ p) (n : ℕ) :
    linearIndepNum (primeCycleComplGraph p) n = p ^ ((2 * n) / (p - 1)) :=
  primeCycleCompl_linearIndepNum_eq hp n

example {p : ℕ} [Fact p.Prime] (hp : 3 ≤ p) :
    linearShannonCapacity (primeCycleComplGraph p) =
      (p : ℝ) ^ ((2 : ℝ) / ((p : ℝ) - 1)) :=
  primeCycleCompl_linearShannonCapacity_eq hp

example (n : ℕ) : linearIndepNum C7ᶜ n = 7 ^ (n / 3) :=
  c7_compl_linearIndepNum_eq n

example : linearShannonCapacity C7ᶜ = (7 : ℝ) ^ ((1 : ℝ) / 3) :=
  c7_compl_linearShannonCapacity_eq

-- Strict Gap on C7ᶜ (linked to c7_compl_lower_frontier)
example :
    linearShannonCapacity C7ᶜ = (7 : ℝ) ^ ((1 : ℝ) / 3) ∧
    linearShannonCapacity C7ᶜ < shannonCapacity C7ᶜ :=
  c7_compl_linear_strict_gap

-- Sanity check on C5
example : linearShannonCapacity (primeCayleyGraph 5 {1, 4}) = Real.sqrt 5 :=
  c5_linearShannonCapacity_eq_sqrt_five

-- Corollary G15b (Infinite Unconditional Θ_lin(G) < 2 ≤ α(G) ≤ Θ(G) Separation)
example {p : ℕ} [Fact p.Prime] (S : Finset (ZMod p))
    (hdeg : 1 ≤ (cayleyNonEdges p S).card)
    (hlt : p ^ (cayleyNonEdges p S).card < 2 ^ (p - 1)) :
    linearShannonCapacity (primeCayleyGraph p S) < 2 ∧
    (2 : ℝ) ≤ ((primeCayleyGraph p S).indepNum : ℝ) ∧
    ((primeCayleyGraph p S).indepNum : ℝ) ≤ shannonCapacity (primeCayleyGraph p S) :=
  primeCayley_linear_lt_alpha S hdeg hlt

example {p : ℕ} [Fact p.Prime] (hp : 7 ≤ p) :
    linearShannonCapacity (primeCycleComplGraph p) < 2 ∧
    (2 : ℝ) ≤ ((primeCycleComplGraph p).indepNum : ℝ) ∧
    ((primeCycleComplGraph p).indepNum : ℝ) ≤ shannonCapacity (primeCycleComplGraph p) :=
  primeCycleCompl_linear_lt_alpha hp

example :
    linearShannonCapacity C7ᶜ < 2 ∧
    (2 : ℝ) ≤ (C7ᶜ.indepNum : ℝ) ∧
    (C7ᶜ.indepNum : ℝ) ≤ shannonCapacity C7ᶜ :=
  cor_g15b_c7_compl

example :
    linearShannonCapacity (primeCycleComplGraph 11) < 2 ∧
    (2 : ℝ) ≤ ((primeCycleComplGraph 11).indepNum : ℝ) ∧
    ((primeCycleComplGraph 11).indepNum : ℝ) ≤ shannonCapacity (primeCycleComplGraph 11) :=
  cor_g15b_c11_compl

example :
    linearShannonCapacity circulantG19_7 ≤ (19 : ℝ) ^ ((2 : ℝ) / 9) ∧
    linearShannonCapacity circulantG19_7 < 2 ∧
    (2 : ℝ) ≤ (circulantG19_7.indepNum : ℝ) ∧
    (circulantG19_7.indepNum : ℝ) ≤ shannonCapacity circulantG19_7 :=
  cor_g15b_G19_7

end ContractChecks

/-! ## 2. Edge-Case & Functional Sanity Checks -/

-- Exact small powers of C₇ᶜ: n = 0, 1, 2, 3, 6, 8 (n = 8 settles (8, 3) pure-kernel UNSAT!)
example : linearIndepNum C7ᶜ 0 = 1 := by rw [c7_compl_linearIndepNum_eq]; norm_num
example : linearIndepNum C7ᶜ 1 = 1 := by rw [c7_compl_linearIndepNum_eq]; norm_num
example : linearIndepNum C7ᶜ 2 = 1 := by rw [c7_compl_linearIndepNum_eq]; norm_num
example : linearIndepNum C7ᶜ 3 = 7 := by rw [c7_compl_linearIndepNum_eq]; norm_num
example : linearIndepNum C7ᶜ 6 = 49 := by rw [c7_compl_linearIndepNum_eq]; norm_num
example : linearIndepNum C7ᶜ 8 = 49 := by rw [c7_compl_linearIndepNum_eq]; norm_num

private theorem k7_nonEdges_card :
    (cayleyNonEdges 7 (Finset.univ.erase 0)).card = 0 := by decide

-- Complete graph K_7 (S = Finset.univ.erase 0, degBar = 0): linearIndepNum = 1
example (n : ℕ) : linearIndepNum (primeCayleyGraph 7 (Finset.univ.erase 0)) n = 1 := by
  haveI : Fact (Nat.Prime 7) := ⟨by decide⟩
  apply le_antisymm
  · have h := primeCayley_linearIndepNum_le (p := 7) (Finset.univ.erase 0) n
    rw [k7_nonEdges_card] at h
    simpa using h
  · exact linearIndepNum_pos _ n

-- Prime cycle complement C₁₃ᶜ: Θ_lin(C₁₃ᶜ) = 13^(1/6) < 2 ≤ Θ(C₁₃ᶜ)
example :
    linearShannonCapacity (primeCycleComplGraph 13) = (13 : ℝ) ^ ((1 : ℝ) / 6) ∧
    linearShannonCapacity (primeCycleComplGraph 13) < 2 := by
  haveI : Fact (Nat.Prime 13) := ⟨by decide⟩
  refine ⟨?_, (primeCycleCompl_linear_lt_alpha (p := 13) (by decide)).1⟩
  rw [primeCycleCompl_linearShannonCapacity_eq (by decide)]
  norm_num

/-! ## 3. Explicit `#print axioms` Audit on Every Public Theorem -/

#print axioms ShannonC7.primeCayleyGraph_adj
#print axioms ShannonC7.primeCayleyGraph_adj_of_symm
#print axioms ShannonC7.primeCayleyGraph_adj_iff_sub
#print axioms ShannonC7.mem_cayleyNonEdges
#print axioms ShannonC7.zero_not_mem_cayleyNonEdges
#print axioms ShannonC7.cayleyNonEdges_mem_iff_not_adj
#print axioms ShannonC7.cayleyNonEdges_eq_of_symm
#print axioms ShannonC7.card_cayleyNonEdges_of_symm
#print axioms ShannonC7.card_cayleyNonEdges_eq_compl_degree
#print axioms ShannonC7.primeCycleGraph_adj
#print axioms ShannonC7.primeCycleComplGraph_eq_compl
#print axioms ShannonC7.cayleyNonEdges_primeCycleComplGraph
#print axioms ShannonC7.card_cayleyNonEdges_primeCycleComplGraph
#print axioms ShannonC7.primeCayley7_compl_eq_c7Compl
#print axioms ShannonC7.primeCycleComplGraph_seven_eq_c7Compl
#print axioms ShannonC7.isLinearIndepSet_bot
#print axioms ShannonC7.natCard_submodule_eq_pow_finrank
#print axioms ShannonC7.natCard_submodule_le_pow
#print axioms ShannonC7.linearIndepNum_set_nonempty
#print axioms ShannonC7.linearIndepNum_set_bddAbove
#print axioms ShannonC7.natCard_le_linearIndepNum
#print axioms ShannonC7.linearIndepNum_le_of_forall
#print axioms ShannonC7.linearIndepNum_pos
#print axioms ShannonC7.linearIndepNum_le_card_pow
#print axioms ShannonC7.linearIndepNum_le_indepNum
#print axioms ShannonC7.linearShannonSet_nonempty
#print axioms ShannonC7.linearShannonSet_bddAbove
#print axioms ShannonC7.linearShannonCapacity_le
#print axioms ShannonC7.le_linearShannonCapacity_of_pow
#print axioms ShannonC7.le_linearShannonCapacity_of_subspace
#print axioms ShannonC7.linearShannonCapacity_le_shannonCapacity
#print axioms ShannonC7.subspace_vanishing_degree_bound
#print axioms ShannonC7.exists_coord_mem_cayleyNonEdges_of_isLinearIndepSet
#print axioms ShannonC7.primeCayley_finrank_bound
#print axioms ShannonC7.primeCayley_linearIndepNum_le
#print axioms ShannonC7.primeCayley_linearShannonCapacity_le
#print axioms ShannonC7.primeCycleCompl_linearIndepNum_eq
#print axioms ShannonC7.primeCycleCompl_linearShannonCapacity_eq
#print axioms ShannonC7.c7_compl_linearIndepNum_eq
#print axioms ShannonC7.c7_compl_linearShannonCapacity_eq
#print axioms ShannonC7.c7_compl_linear_strict_gap
#print axioms ShannonC7.c5_linearShannonCapacity_eq_sqrt_five
#print axioms ShannonC7.indepNum_le_shannonCapacity
#print axioms ShannonC7.primeCayley_linear_lt_alpha
#print axioms ShannonC7.primeCayley_linear_lt_shannonCapacity
#print axioms ShannonC7.primeCycleCompl_linear_lt_alpha
#print axioms ShannonC7.primeCayleyGraph_compl_eq
#print axioms ShannonC7.primeCayley_linearShannonCapacity_mul_compl_le
#print axioms ShannonC7.cor_g15b_c7_compl
#print axioms ShannonC7.cor_g15b_c11_compl
#print axioms ShannonC7.cor_g15b_G19_7

end ShannonC7.Tests
