import ShannonC7.Defs

/-!
# StructuralScratch — small new structural lemmas for Pod 5 (p5-w03)

Standalone scratch module. Imports only `ShannonC7.Defs` (plus whatever
Mathlib modules `Defs` imports); it does NOT import `ShannonC7.StructuralBounds`,
so it can be compiled before the structural module is built.

The four public theorems below are small new facts related to the inventory of
`StructuralBounds.lean`, `ComplementDuality.lean`, and `AsymptoticSpectrumProbe.lean`:

* `indepNum_strongPowPi_bot`: the edgeless graph on `Fin d → V` has independence
  number `|V|^d`. This is the exact volume baseline behind the torus/packing
  bounds `2^d * α(C₇^⊠d) ≤ 7^d` and the fractional clique-cover calibration
  `χ̄_f(⊥_n) = n`.
* `shannonCapacity_le_card`: `Θ(G) ≤ |V|` for every finite graph `G` (the
  trivial clique-cover volume bound, stated directly from `Defs`).
* `shannonCapacity_bot_eq_card`: `Θ(⊥_V) = |V|`; the edgeless graph attains the
  cardinality bound, dual to the fractional clique-cover value `|V|`.
* `shannonCapacity_top_eq_one`: `Θ(⊤_V) = 1` for nonempty `V`; the complete graph
  is the `χ̄_f = 1` calibration endpoint and the `C₇`-free complement-duality
  boundary case (only `≤ 1` was recorded in test files).

Fully kernel-checked: no placeholders, no extra assumptions, no computation
shortcuts.
-/

namespace ShannonC7.Scratch

open scoped BigOperators

/-! ## Edgeless powers: independence-number volume baseline -/

/-- The `d`-th strong power of an edgeless graph is edgeless, so its independence
number equals the number of vertices `|V|^d`. -/
theorem indepNum_strongPowPi_bot {V : Type*} [Fintype V] (d : ℕ) :
    (strongPowPi (⊥ : SimpleGraph V) d).indepNum = Fintype.card V ^ d := by
  classical
  have hcard : Fintype.card (Fin d → V) = Fintype.card V ^ d := by
    rw [Fintype.card_fun, Fintype.card_fin]
  have hle : (strongPowPi (⊥ : SimpleGraph V) d).indepNum ≤ Fintype.card (Fin d → V) :=
    indepNum_le_card (strongPowPi (⊥ : SimpleGraph V) d)
  have hind : (strongPowPi (⊥ : SimpleGraph V) d).IsIndepSet
      ((Finset.univ : Finset (Fin d → V)) : Set (Fin d → V)) := by
    intro x _ y _ hxy hadj
    have h := (strongPowPi_adj (⊥ : SimpleGraph V) d x y).mp hadj
    apply hxy
    funext i
    exact (h.2 i).resolve_right (by simp)
  have hge : Fintype.card (Fin d → V) ≤ (strongPowPi (⊥ : SimpleGraph V) d).indepNum := by
    simpa using hind.card_le_indepNum
  rw [← hcard]
  exact le_antisymm hle hge

/-! ## Cardinality upper bound on the Shannon capacity -/

/-- Every finite graph satisfies `Θ(G) ≤ |V(G)|` (the d-th power has at most
`|V|^d` vertices, hence independence number at most `|V|^d`). -/
theorem shannonCapacity_le_card {V : Type*} [Fintype V] (G : SimpleGraph V) :
    shannonCapacity G ≤ (Fintype.card V : ℝ) := by
  refine shannonCapacity_le G (Nat.cast_nonneg _) fun d _hd => ?_
  exact_mod_cast strongPow_indepNum_le_card_pow G d

/-! ## Exact capacity of edgeless graphs -/

/-- The edgeless graph on a finite type has Shannon capacity equal to its number
of vertices: `Θ(⊥_V) = |V|`. -/
theorem shannonCapacity_bot_eq_card {V : Type*} [Fintype V] :
    shannonCapacity (⊥ : SimpleGraph V) = (Fintype.card V : ℝ) := by
  classical
  apply le_antisymm
  · exact shannonCapacity_le_card (⊥ : SimpleGraph V)
  · let s : Finset (Fin 1 → V) := Finset.univ
    have hind : (strongPowPi (⊥ : SimpleGraph V) 1).IsIndepSet (s : Set (Fin 1 → V)) := by
      intro x _ y _ hxy hadj
      have h := (strongPowPi_adj (⊥ : SimpleGraph V) 1 x y).mp hadj
      apply hxy
      funext i
      exact (h.2 i).resolve_right (by simp)
    have h := le_shannonCapacity_of_indepSet_pi (⊥ : SimpleGraph V) (d := 1)
      (by norm_num) hind
    have hcard : (s.card : ℝ) = (Fintype.card V : ℝ) := by
      simp [s]
    rw [hcard] at h
    simpa using h

/-! ## Exact capacity of complete graphs -/

/-- For `d ≥ 1`, the `d`-th strong power of a complete graph is complete. -/
private theorem strongPow_top_adj_succ {V : Type*} :
    ∀ m : ℕ, ∀ x y : StrongPowV V (m + 1),
      (strongPow (⊤ : SimpleGraph V) (m + 1)).Adj x y ↔ x ≠ y
  | 0 => by
      intro x y
      obtain ⟨a, u⟩ := x
      obtain ⟨b, v⟩ := y
      have huv : u = v :=
        Subsingleton.elim (show PUnit from u) (show PUnit from v)
      subst huv
      constructor
      · intro h; exact h.1
      · intro hne
        refine ⟨hne, ?_, Or.inl rfl⟩
        by_cases hab : a = b
        · exact Or.inl hab
        · exact Or.inr (by simpa [SimpleGraph.top_adj] using hab)
  | m + 1 => by
      intro x y
      obtain ⟨a, u⟩ := x
      obtain ⟨b, v⟩ := y
      have hstep : strongPow (⊤ : SimpleGraph V) (m + 1 + 1) =
          (⊤ : SimpleGraph V) ⊠ strongPow (⊤ : SimpleGraph V) (m + 1) := rfl
      rw [hstep, strongProd_adj]
      constructor
      · intro h; exact h.1
      · intro hne
        refine ⟨hne, ?_, ?_⟩
        · by_cases hab : a = b
          · exact Or.inl hab
          · exact Or.inr (by simpa [SimpleGraph.top_adj] using hab)
        · by_cases huv : u = v
          · exact Or.inl huv
          · exact Or.inr ((strongPow_top_adj_succ m u v).mpr huv)

/-- For `d ≥ 1`, the `d`-th strong power of a complete graph has independence number `1`. -/
private theorem indepNum_strongPow_top_le_one {V : Type*} [Fintype V] (m : ℕ) :
    (strongPow (⊤ : SimpleGraph V) (m + 1)).indepNum ≤ 1 := by
  classical
  obtain ⟨s, hs_indep, hs_card⟩ :=
    (strongPow (⊤ : SimpleGraph V) (m + 1)).exists_isNIndepSet_indepNum
  have hsub : s.card ≤ 1 := by
    by_contra h
    push Not at h
    obtain ⟨x, hx, y, hy, hxy⟩ := Finset.one_lt_card.mp h
    exact hs_indep hx hy hxy ((strongPow_top_adj_succ m x y).mpr hxy)
  rw [← hs_card]
  exact hsub

/-- The complete graph on a nonempty finite type has Shannon capacity `1`. -/
theorem shannonCapacity_top_eq_one {V : Type*} [Fintype V] [Nonempty V] :
    shannonCapacity (⊤ : SimpleGraph V) = 1 := by
  classical
  apply le_antisymm
  · refine shannonCapacity_le (⊤ : SimpleGraph V) zero_le_one fun d hd => ?_
    cases d with
    | zero => exact absurd hd (lt_irrefl 0)
    | succ m =>
        have h := indepNum_strongPow_top_le_one (V := V) m
        have h' : ((strongPow (⊤ : SimpleGraph V) (m + 1)).indepNum : ℝ) ≤ (1 : ℝ) := by
          exact_mod_cast h
        simpa using h'
  · obtain ⟨v⟩ := ‹Nonempty V›
    let s : Finset (Fin 1 → V) := {fun _ => v}
    have hind : (strongPowPi (⊤ : SimpleGraph V) 1).IsIndepSet (s : Set (Fin 1 → V)) := by
      intro x hx y hy hxy _
      have hx' : x = fun _ => v := by simpa [s] using hx
      have hy' : y = fun _ => v := by simpa [s] using hy
      exact hxy (hx'.trans hy'.symm)
    have h := le_shannonCapacity_of_indepSet_pi (⊤ : SimpleGraph V) (d := 1)
      (by norm_num) hind
    have hcard : (s.card : ℝ) = 1 := by simp [s]
    rw [hcard] at h
    simpa using h

end ShannonC7.Scratch

#print axioms ShannonC7.Scratch.indepNum_strongPowPi_bot
#print axioms ShannonC7.Scratch.shannonCapacity_le_card
#print axioms ShannonC7.Scratch.shannonCapacity_bot_eq_card
#print axioms ShannonC7.Scratch.shannonCapacity_top_eq_one
