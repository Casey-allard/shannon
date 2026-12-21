import ShannonC7.Defs
import Mathlib

/-!
# Independence-number and Shannon-capacity antitone monotonicity

Let `G H : SimpleGraph V` be two simple graphs on the **same** finite vertex type `V`.
If every edge of `G` is also an edge of `H` (i.e. `G ≤ H` in the pointwise edge
order), then:

* `H.indepNum ≤ G.indepNum` (`ShannonC7.indepNum_anti_mono`);
* `(strongPow H d).Adj ⊆ (strongPow G d).Adj` for every `d`
  (`ShannonC7.strongPow_anti_mono`);
* `(strongPow H d).indepNum ≤ (strongPow G d).indepNum` for every `d`
  (`ShannonC7.strongPow_indepNum_anti_mono`);
* `shannonCapacity H ≤ shannonCapacity G` (`ShannonC7.shannonCapacity_anti_mono`).

The last statement is the contrapositive direction of the usual upper-bound use:
a supergraph can only have smaller (or equal) Shannon capacity.  A weaker
hypothesis that only compares finite-power independence numbers
(`∀ d, (strongPow H d).indepNum ≤ (strongPow G d).indepNum`) is also packaged as
`ShannonC7.shannonCapacity_anti_mono_of_indepNum_le`.

All proofs are elementary and use only the definitions in `ShannonC7.Defs`
plus Mathlib's `Real.rpow_inv_le_iff_of_pos` / supremum API.
-/

namespace ShannonC7

universe u

/-- **Independent-set antitone monotonicity.** On a common finite vertex type,
adding edges can only decrease the independence number: if every edge of `G`
is an edge of `H`, then `α(H) ≤ α(G)`. -/
theorem indepNum_anti_mono {V : Type u} [Fintype V] {G H : SimpleGraph V}
    (hGH : ∀ x y : V, G.Adj x y → H.Adj x y) :
    H.indepNum ≤ G.indepNum := by
  obtain ⟨s, hs⟩ := H.exists_isNIndepSet_indepNum
  have hsG : G.IsIndepSet (s : Set V) := by
    intro x hx y hy hxy hGadj
    exact hs.isIndepSet hx hy hxy (hGH x y hGadj)
  calc H.indepNum = s.card := hs.card_eq.symm
    _ ≤ G.indepNum := hsG.card_le_indepNum

/-- **Strong-power edge antitone monotonicity.** If `G ≤ H` on the same vertex
type, then for every `d` the strong power `strongPow G d` is a subgraph of
`strongPow H d` on the common nested vertex type `StrongPowV V d`. -/
theorem strongPow_anti_mono {V : Type u} {G H : SimpleGraph V}
    (hGH : ∀ x y : V, G.Adj x y → H.Adj x y) :
    ∀ (d : ℕ) (x y : StrongPowV V d),
      (strongPow G d).Adj x y → (strongPow H d).Adj x y := by
  intro d
  induction d with
  | zero =>
      intro x y hxy
      exact hxy
  | succ d ih =>
      rintro ⟨a, u⟩ ⟨b, v⟩ hxy
      simp only [strongPow, strongProd_adj] at hxy ⊢
      rcases hxy with ⟨hne, h1, h2⟩
      refine ⟨hne, ?_, ?_⟩
      · rcases h1 with h | h
        · exact Or.inl h
        · exact Or.inr (hGH a b h)
      · rcases h2 with h | h
        · exact Or.inl h
        · exact Or.inr (ih u v h)

/-- Independence-number monotonicity for nested strong powers. -/
theorem strongPow_indepNum_anti_mono {V : Type u} [Fintype V] {G H : SimpleGraph V}
    (hGH : ∀ x y : V, G.Adj x y → H.Adj x y) (d : ℕ) :
    (strongPow H d).indepNum ≤ (strongPow G d).indepNum :=
  indepNum_anti_mono (strongPow_anti_mono hGH d)

/-- Edge antitone monotonicity for the textbook `Fin d → V` strong power. -/
theorem strongPowPi_anti_mono {V : Type u} {G H : SimpleGraph V}
    (hGH : ∀ x y : V, G.Adj x y → H.Adj x y) (d : ℕ) :
    ∀ x y : Fin d → V,
      (strongPowPi G d).Adj x y → (strongPowPi H d).Adj x y := by
  intro x y hxy
  simp only [strongPowPi_adj] at hxy ⊢
  refine ⟨hxy.1, fun i => ?_⟩
  rcases hxy.2 i with h | h
  · exact Or.inl h
  · exact Or.inr (hGH _ _ h)

/-- Independence-number monotonicity for the textbook `Fin d → V` strong power. -/
theorem strongPowPi_indepNum_anti_mono {V : Type u} [Fintype V] {G H : SimpleGraph V}
    (hGH : ∀ x y : V, G.Adj x y → H.Adj x y) (d : ℕ) :
    (strongPowPi H d).indepNum ≤ (strongPowPi G d).indepNum :=
  indepNum_anti_mono (strongPowPi_anti_mono hGH d)

/-- **Reduction lemma (finite-power form).** If the independence numbers of all
strong powers of `H` are dominated by those of `G`, then `Θ(H) ≤ Θ(G)`.
This avoids any direct edge-level hypothesis. -/
theorem shannonCapacity_anti_mono_of_indepNum_le {V : Type u} [Fintype V]
    {G H : SimpleGraph V}
    (h : ∀ d : ℕ, (strongPow H d).indepNum ≤ (strongPow G d).indepNum) :
    shannonCapacity H ≤ shannonCapacity G := by
  refine shannonCapacity_le H (shannonCapacity_nonneg G) fun d hd => ?_
  have hleR : ((strongPow H d).indepNum : ℝ) ≤ ((strongPow G d).indepNum : ℝ) := by
    exact_mod_cast h d
  have hmem : ((strongPow G d).indepNum : ℝ) ^ (1 / (d : ℝ)) ∈ shannonSet G :=
    ⟨d, hd, rfl⟩
  have hroot : ((strongPow G d).indepNum : ℝ) ^ (1 / (d : ℝ)) ≤ shannonCapacity G :=
    le_csSup (shannonSet_bddAbove G) hmem
  have hdpos : (0 : ℝ) < (d : ℝ) := Nat.cast_pos.mpr hd
  have hpowG : ((strongPow G d).indepNum : ℝ) ≤ (shannonCapacity G) ^ d := by
    rw [one_div, Real.rpow_inv_le_iff_of_pos (Nat.cast_nonneg _) (shannonCapacity_nonneg G)
      hdpos, Real.rpow_natCast] at hroot
    exact hroot
  exact hleR.trans hpowG

/-- **Shannon-capacity antitone monotonicity.** On a common finite vertex type,
if `G ≤ H` pointwise on edges, then `Θ(H) ≤ Θ(G)`. -/
theorem shannonCapacity_anti_mono {V : Type u} [Fintype V] {G H : SimpleGraph V}
    (hGH : ∀ x y : V, G.Adj x y → H.Adj x y) :
    shannonCapacity H ≤ shannonCapacity G :=
  shannonCapacity_anti_mono_of_indepNum_le (strongPow_indepNum_anti_mono hGH)

#print axioms ShannonC7.indepNum_anti_mono
#print axioms ShannonC7.strongPow_anti_mono
#print axioms ShannonC7.strongPow_indepNum_anti_mono
#print axioms ShannonC7.strongPowPi_anti_mono
#print axioms ShannonC7.strongPowPi_indepNum_anti_mono
#print axioms ShannonC7.shannonCapacity_anti_mono_of_indepNum_le
#print axioms ShannonC7.shannonCapacity_anti_mono

end ShannonC7
