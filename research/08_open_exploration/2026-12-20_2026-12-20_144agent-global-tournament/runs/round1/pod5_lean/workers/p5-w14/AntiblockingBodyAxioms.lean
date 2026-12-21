/-
# Clean finite consequence of the Vrana anti-blocking body axioms

This file formalizes, in a self-contained way (importing only Mathlib), the clean
finite consequence stated in §5 Target (b) of the obstruction map:

If a family `C(G) ⊆ ℝ_+^{V(G)}` of anti-blocking bodies satisfies

* **validity** (`b ∈ C G → G.IsIndepSet s → ∑ v ∈ s, b v ≤ 1` for every finset `s`,
  together with nonnegativity of `b`),
* **Kronecker closure** (`b ∈ C G → b' ∈ C H → (p ↦ b p.1 * b' p.2) ∈ C (G ⊠ H)`),
* **co-homomorphism contravariance** (`f : G → H` a graph homomorphism,
  `b ∈ C H → b ∘ f ∈ C G`),

then for `G = SimpleGraph.cycleGraph 7` and uniform vectors
`(fun _ => c) ∈ C G`, `(fun _ => c') ∈ C Gᶜ`, the diagonal
`Δ = {(i,i) : i : Fin 7}` is an independent set of `G ⊠ Gᶜ`, and validity gives

    ∑ p ∈ Δ, c * c' = 7 * c * c' ≤ 1.

Hence, for `0 < c`, `c' ≤ 1 / (7 * c)`.  In particular:

* `c > 1 / 7` implies `c' < 1`;
* `c ≥ 301417 / 1000000` implies `c' ≤ 1000000 / 2109919 < 474 / 1000`.

The last line is the exact rational form of the map's numeric statement
`c' ≤ 1/(7 * 0.301417) < 0.474`.

This is only the clean implication from the axioms: it does **not** assert that
such an anti-blocking body family exists (that is the open Target (b)).
-/
import Mathlib.Combinatorics.SimpleGraph.CycleGraph
import Mathlib.Combinatorics.SimpleGraph.Clique
import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

namespace Pod5W14

universe u v

/-! ## Local strong product -/

/-- The strong graph product `G ⊠ H` of two simple graphs.  Two pairs `(u₁, v₁)`
and `(u₂, v₂)` are adjacent iff they are distinct and in each coordinate the
vertices are equal or adjacent. -/
def strongProd {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) :
    SimpleGraph (V × W) where
  Adj x y := x ≠ y ∧ (x.1 = y.1 ∨ G.Adj x.1 y.1) ∧ (x.2 = y.2 ∨ H.Adj x.2 y.2)
  symm := ⟨by
    rintro ⟨u₁, v₁⟩ ⟨u₂, v₂⟩ ⟨hne, h1, h2⟩
    exact ⟨hne.symm, h1.imp Eq.symm SimpleGraph.Adj.symm,
      h2.imp Eq.symm SimpleGraph.Adj.symm⟩⟩
  loopless := ⟨by
    rintro ⟨u, v⟩ ⟨hne, _, _⟩
    exact hne rfl⟩

@[simp]
theorem strongProd_adj {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W)
    (x y : V × W) :
    (strongProd G H).Adj x y ↔
      x ≠ y ∧ (x.1 = y.1 ∨ G.Adj x.1 y.1) ∧ (x.2 = y.2 ∨ H.Adj x.2 y.2) :=
  Iff.rfl

/-! ## Anti-blocking body axioms -/

/-- A finite-graph encoding of the three Vrana anti-blocking body axioms used in
the uniform-radius complement inequality.

`C G` is the body of admissible nonnegative weight vectors on `G`. -/
structure AntiblockingBodyFamily where
  /-- `C G` is the anti-blocking body attached to `G` (for all finite vertex
  types in `Type 0`). -/
  C : ∀ {V : Type} [Fintype V], SimpleGraph V → Set (V → ℝ)
  /-- Nonnegativity part of the validity axiom: every `b ∈ C G` is `≥ 0`. -/
  nonneg : ∀ {V : Type} [Fintype V] {G : SimpleGraph V} {b : V → ℝ},
    b ∈ C G → ∀ v, 0 ≤ b v
  /-- Validity: `b ∈ C G` sums to at most `1` on every independent set of `G`. -/
  validity : ∀ {V : Type} [Fintype V] {G : SimpleGraph V} {b : V → ℝ},
    b ∈ C G → ∀ s : Finset V, G.IsIndepSet (s : Set V) → ∑ v ∈ s, b v ≤ 1
  /-- Kronecker closure: `C(G) ⊗ C(H) ⊆ C(G ⊠ H)`. -/
  kronecker : ∀ {V W : Type} [Fintype V] [Fintype W]
    {G : SimpleGraph V} {H : SimpleGraph W} {b : V → ℝ} {b' : W → ℝ},
    b ∈ C G → b' ∈ C H →
    (fun p : V × W => b p.1 * b' p.2) ∈ C (strongProd G H)
  /-- Co-homomorphism contravariance: a graph homomorphism `f : G → H` pulls
  `C(H)` back into `C(G)`. -/
  cohom : ∀ {V W : Type} [Fintype V] [Fintype W]
    {G : SimpleGraph V} {H : SimpleGraph W} (f : V → W),
    (∀ u v, G.Adj u v → H.Adj (f u) (f v)) →
    ∀ {b : W → ℝ}, b ∈ C H → (fun v => b (f v)) ∈ C G

/-! ## A general finite consequence of validity and Kronecker closure -/

/-- If the constant vectors `c` on `G` and `c'` on `H` belong to the bodies,
then for every independent set `s` of `G ⊠ H` we have
`(#s) * c * c' ≤ 1`. -/
theorem card_mul_le_one {V W : Type} [Fintype V] [Fintype W]
    (F : AntiblockingBodyFamily) {G : SimpleGraph V} {H : SimpleGraph W}
    {c c' : ℝ}
    (hc : (fun _ : V => c) ∈ F.C G)
    (hc' : (fun _ : W => c') ∈ F.C H)
    {s : Finset (V × W)}
    (hs : (strongProd G H).IsIndepSet (s : Set (V × W))) :
    (s.card : ℝ) * c * c' ≤ 1 := by
  have hmem : (fun _ : V × W => c * c') ∈ F.C (strongProd G H) := by
    have h := F.kronecker hc hc'
    simpa using h
  have h := F.validity hmem s hs
  have hsum : ∑ p ∈ s, (c * c') = (s.card : ℝ) * c * c' := by
    rw [Finset.sum_const, nsmul_eq_mul]
    ring
  rw [hsum] at h
  exact h

/-! ## The 7-cycle, its complement, and the diagonal -/

/-- The 7-cycle `C₇` on `Fin 7`. -/
abbrev C7 : SimpleGraph (Fin 7) := SimpleGraph.cycleGraph 7

/-- The anti-hole `C̄₇ = (C₇)ᶜ` on `Fin 7`. -/
abbrev C7bar : SimpleGraph (Fin 7) := C7ᶜ

/-- The diagonal `Δ = {(i,i) : i : Fin 7}` in `Fin 7 × Fin 7`. -/
def diag : Finset (Fin 7 × Fin 7) :=
  Finset.univ.image (fun i : Fin 7 => (i, i))

theorem diag_card : diag.card = 7 := by
  rw [diag, Finset.card_image_of_injective]
  · simp
  · intro i j h
    exact congrArg Prod.fst h

/-- Every two distinct diagonal vertices `(i,i)` and `(j,j)` are non-adjacent in
`G ⊠ Gᶜ`: in the first coordinate we would need `G.Adj i j`, in the second
`Gᶜ.Adj i j`, which are contradictory. -/
theorem diag_isIndepSet :
    (strongProd C7 C7bar).IsIndepSet (diag : Set (Fin 7 × Fin 7)) := by
  intro x hx y hy hxy hadj
  rw [diag, Finset.coe_image, Finset.coe_univ, Set.image_univ, Set.mem_range] at hx hy
  obtain ⟨i, rfl⟩ := hx
  obtain ⟨j, rfl⟩ := hy
  rcases hadj with ⟨hne, h1, h2⟩
  change i = j ∨ C7.Adj i j at h1
  change i = j ∨ C7bar.Adj i j at h2
  rcases h1 with hij | hG
  · exact hne (Prod.ext hij hij)
  · rcases h2 with hij | hH
    · exact hne (Prod.ext hij hij)
    · rw [SimpleGraph.compl_adj] at hH
      exact hH.2 hG

/-! ## Uniform-radius complement inequality on `C₇` -/

/-- **Main theorem.**  For `G = C₇`, if the constant vector `c` belongs to
`C(C₇)` and the constant vector `c'` belongs to `C(C̄₇)`, then
`7 * c * c' ≤ 1`. -/
theorem seven_mul_le_one (F : AntiblockingBodyFamily) {c c' : ℝ}
    (hc : (fun _ : Fin 7 => c) ∈ F.C C7)
    (hc' : (fun _ : Fin 7 => c') ∈ F.C C7bar) :
    7 * c * c' ≤ 1 := by
  have h := card_mul_le_one (G := C7) (H := C7bar) F hc hc' diag_isIndepSet
  have hcard : (diag.card : ℝ) = 7 := by exact_mod_cast diag_card
  rw [hcard] at h
  exact h

/-- If additionally `c > 0`, then `c' ≤ 1 / (7 * c)`. -/
theorem complement_uniform_le_inv (F : AntiblockingBodyFamily) {c c' : ℝ}
    (hc : (fun _ : Fin 7 => c) ∈ F.C C7)
    (hc' : (fun _ : Fin 7 => c') ∈ F.C C7bar)
    (hc_pos : 0 < c) :
    c' ≤ 1 / (7 * c) := by
  have h := seven_mul_le_one F hc hc'
  have h7c : 0 < 7 * c := by positivity
  rw [le_div_iff₀ h7c]
  linarith

/-- If `c > 1 / 7`, then `c' < 1`. -/
theorem complement_uniform_lt_one (F : AntiblockingBodyFamily) {c c' : ℝ}
    (hc : (fun _ : Fin 7 => c) ∈ F.C C7)
    (hc' : (fun _ : Fin 7 => c') ∈ F.C C7bar)
    (hc_gt : (1 : ℝ) / 7 < c) :
    c' < 1 := by
  have hc_pos : 0 < c := by linarith
  have h := complement_uniform_le_inv F hc hc' hc_pos
  have hden : 1 < 7 * c := by linarith
  have hlt : 1 / (7 * c) < 1 := by
    rw [div_lt_one (by positivity : (0 : ℝ) < 7 * c)]
    exact hden
  linarith

/-- If `c ≥ 301417 / 1000000`, then `c' ≤ 1000000 / 2109919`. -/
theorem complement_uniform_le_rational (F : AntiblockingBodyFamily) {c c' : ℝ}
    (hc : (fun _ : Fin 7 => c) ∈ F.C C7)
    (hc' : (fun _ : Fin 7 => c') ∈ F.C C7bar)
    (hc_ge : (301417 : ℝ) / 1000000 ≤ c) :
    c' ≤ (1000000 : ℝ) / 2109919 := by
  have hc_pos : 0 < c := by linarith
  have h := complement_uniform_le_inv F hc hc' hc_pos
  have hden_ge : 7 * ((301417 : ℝ) / 1000000) ≤ 7 * c := by linarith
  have hden_pos : (0 : ℝ) < 7 * ((301417 : ℝ) / 1000000) := by norm_num
  have hmono : 1 / (7 * c) ≤ 1 / (7 * ((301417 : ℝ) / 1000000)) :=
    one_div_le_one_div_of_le hden_pos hden_ge
  have heq : 1 / (7 * ((301417 : ℝ) / 1000000)) = (1000000 : ℝ) / 2109919 := by
    norm_num
  linarith

/-- **Map target (b) corollary.**  If `c ≥ 301417 / 1000000`, then
`c' < 474 / 1000`.  (Numerically `1/(7 * 0.301417) = 1000000/2109919 ≈ 0.4739518`.) -/
theorem complement_uniform_lt_474 (F : AntiblockingBodyFamily) {c c' : ℝ}
    (hc : (fun _ : Fin 7 => c) ∈ F.C C7)
    (hc' : (fun _ : Fin 7 => c') ∈ F.C C7bar)
    (hc_ge : (301417 : ℝ) / 1000000 ≤ c) :
    c' < (474 : ℝ) / 1000 := by
  have h1 := complement_uniform_le_rational F hc hc' hc_ge
  have h2 : (1000000 : ℝ) / 2109919 < (474 : ℝ) / 1000 := by norm_num
  linarith

#print axioms Pod5W14.AntiblockingBodyFamily
#print axioms Pod5W14.card_mul_le_one
#print axioms Pod5W14.diag_card
#print axioms Pod5W14.diag_isIndepSet
#print axioms Pod5W14.seven_mul_le_one
#print axioms Pod5W14.complement_uniform_le_inv
#print axioms Pod5W14.complement_uniform_lt_one
#print axioms Pod5W14.complement_uniform_le_rational
#print axioms Pod5W14.complement_uniform_lt_474

end Pod5W14
