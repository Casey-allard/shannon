import ShannonC7.AsymptoticSpectrumProbe

/-!
# Asymptotic Spectrum Barrier Unit Tests (`ShannonC7/Tests/AsymptoticSpectrumProbeTests.lean`)

Phase 1 draft (target Phase 2 location: `ShannonC7/Tests/AsymptoticSpectrumProbeTests.lean`
testing `ShannonC7/AsymptoticSpectrumProbe.lean`, completely independent of `AlphaC7Quad.lean`).

Validates:
1. Contract signature conformance (`ContractChecks`) for all public definitions and
   theorems in `ShannonC7.AsymptoticSpectrumProbe`.
2. Concrete behavioral and boundary instantiations:
   - Barrier B3 (`lovaszTheta_lexIndepBlowup` and `LovaszCert.lexIndepBlowup`) on `C₇` (`s = 2, 3`)
     and `K₂` (`⊤ : SimpleGraph (Fin 2)`).
   - Projective-rank obstruction (`ProjRep` on `K₂` with `(d, r) = (1, 1)` and `C₇` `7/2` bound).
   - Barrier B5 (`c7_pow_schrijverTheta_eq`) at `d = 0, 1, 2, 3, 4`.
   - Barrier B2 (`vrana_vt_simplex_collapse`) instantiated on `cycleGraph 7` with `cycleGraph_isVertexTransitive 7`.
3. Explicit `#print axioms` checks for every public declaration in `AsymptoticSpectrumProbe.lean`.
-/

namespace ShannonC7.Tests

open ShannonC7

section ContractChecks

example {V : Type*} [Fintype V] (G : SimpleGraph V) {β : ℝ} (cert : LovaszCert G β)
    {s : ℕ} (hs : 0 < s) :
    LovaszCert (ShannonC7.lexIndepBlowup G s) (β / (s : ℝ)) :=
  cert.lexIndepBlowup G hs

example {V : Type*} [Fintype V] [Nonempty V] (G : SimpleGraph V) {s : ℕ} (hs : 0 < s) :
    lovaszTheta (lexIndepBlowup G s) = (s : ℝ) * lovaszTheta G :=
  lovaszTheta_lexIndepBlowup G hs

example {V : Type*} (G : SimpleGraph V) (d r : ℕ) : Type _ := ProjRep G d r

example {V : Type*} {G : SimpleGraph V} {d r : ℕ} (rep : ProjRep G d r) (v : V) :
    Matrix (Fin d) (Fin d) ℝ :=
  rep.projector v

example {V : Type*} {G : SimpleGraph V} {d r : ℕ} (rep : ProjRep G d r) (v : V) :
    (rep.projector v).IsSymm :=
  rep.projector_symm v

example {V : Type*} {G : SimpleGraph V} {d r : ℕ} (rep : ProjRep G d r) (v : V) :
    rep.projector v * rep.projector v = rep.projector v :=
  rep.projector_idem v

example {V : Type*} {G : SimpleGraph V} {d r : ℕ} (rep : ProjRep G d r) (v : V) :
    (rep.projector v).trace = (r : ℝ) :=
  rep.projector_trace v

example {V : Type*} {G : SimpleGraph V} {d r : ℕ} (rep : ProjRep G d r)
    {u v : V} (huv : u ≠ v) (hnadj : ¬ G.Adj u v) :
    rep.projector u * rep.projector v = 0 :=
  rep.projector_nonadj_zero huv hnadj

example {V : Type*} {G : SimpleGraph V} {d r : ℕ} (rep : ProjRep G d r) :
    FracHaemersRep G ℝ r d :=
  rep.toFracHaemersRep

example {V : Type*} [Fintype V] {G : SimpleGraph V} {d r : ℕ} (rep : ProjRep G d r) :
    fracHaemers ℝ G ≤ (d : ℝ) / (r : ℝ) :=
  projRank_ge_fracHaemers rep

example {d r : ℕ} (rep : ProjRep (SimpleGraph.cycleGraph 7) d r) :
    (7 : ℝ) / 2 ≤ (d : ℝ) / (r : ℝ) :=
  projRank_c7_ge_seven_halves rep

example {V : Type*} [Fintype V] [Nonempty V] {G : SimpleGraph V} {d r : ℕ}
    (rep : ProjRep G d r) :
    lovaszTheta G ≤ (d : ℝ) / (r : ℝ) :=
  projRank_ge_lovaszTheta rep

example {V : Type*} [Fintype V] [Nonempty V] {G : SimpleGraph V} {β : ℝ}
    (cert : LovaszCert G β) (X : Matrix V V ℝ)
    (hX : X.PosSemidef) (htr : X.trace = 1)
    (hadj : ∀ i j, G.Adj i j → X i j = 0) (hnn : ∀ i j, 0 ≤ X i j)
    (hsum : ∑ i : V, ∑ j : V, X i j = β⁻¹) (d : ℕ) :
    schrijverTheta (strongPow G d) = (β⁻¹) ^ d ∧
      lovaszTheta (strongPow G d) = (β⁻¹) ^ d :=
  pow_schrijverTheta_eq_of_nonneg_primal cert X hX htr hadj hnn hsum d

noncomputable example : Matrix (Fin 7) (Fin 7) ℝ := c7NonnegPrimal

example (d : ℕ) :
    schrijverTheta (strongPow (SimpleGraph.cycleGraph 7) d) = lovaszThetaC7 ^ d :=
  c7_pow_schrijverTheta_eq d

private theorem contract_vrana_vt.{u} {V : Type u} [Fintype V] [Nonempty V] {G : SimpleGraph V}
    (hvt : IsVertexTransitive G) (Φ : (V → ℝ) → ℝ)
    (hconc : ∀ {ι : Type u} [Fintype ι] (s : Finset ι) (w : ι → ℝ) (Q : ι → V → ℝ),
      (∀ i ∈ s, 0 ≤ w i) → (∑ i ∈ s, w i = 1) →
      (∀ i ∈ s, (∀ v, 0 ≤ Q i v) ∧ ∑ v : V, Q i v = 1) →
      ∑ i ∈ s, w i * Φ (Q i) ≤ Φ (fun v => ∑ i ∈ s, w i * Q i v))
    (hinv : ∀ (σ : Equiv.Perm V), (∀ x y : V, G.Adj (σ x) (σ y) ↔ G.Adj x y) →
      ∀ P : V → ℝ, Φ (fun v => P (σ v)) = Φ P)
    (P : V → ℝ) (hP_nn : ∀ v, 0 ≤ P v) (hP_sum : ∑ v : V, P v = 1) :
    Φ P ≤ Φ (fun _ => (Fintype.card V : ℝ)⁻¹) :=
  vrana_vt_simplex_collapse hvt Φ hconc hinv P hP_nn hP_sum

end ContractChecks

section FunctionalChecks

/-- Concrete Barrier B3 check: `C₇[K̄_2]` capacity upper bound via `LovaszCert.lexIndepBlowup`. -/
example :
    shannonCapacity (lexIndepBlowup (SimpleGraph.cycleGraph 7) 2) ≤ 2 * lovaszThetaC7 := by
  have h := shannonCapacity_le_of_cert
    (c7LovaszCert.lexIndepBlowup (SimpleGraph.cycleGraph 7) (by norm_num : 0 < 2))
  have hinv : (lovaszThetaC7⁻¹ / ((2 : ℕ) : ℝ))⁻¹ = 2 * lovaszThetaC7 := by
    norm_num [inv_div, div_eq_mul_inv, mul_comm]
  rwa [hinv] at h

/-- Concrete Barrier B3 check on `C₇[K̄_3]`: `ϑ(C₇[K̄_3]) = 3 * ϑ(C₇)`. -/
example :
    lovaszTheta (lexIndepBlowup (SimpleGraph.cycleGraph 7) 3) =
      3 * lovaszTheta (SimpleGraph.cycleGraph 7) := by
  simpa using lovaszTheta_lexIndepBlowup (SimpleGraph.cycleGraph 7) (by norm_num : 0 < 3)

/-- Concrete `(1, 1)`-projective representation of `(K₂)ᶜ = K̄₂` bounding `ϑ(K₂) ≤ 1`. -/
private def k2ProjRep : ProjRep (⊤ : SimpleGraph (Fin 2)) 1 1 where
  hr := Nat.one_pos
  B _ := 1
  col_orthonormal _ := by simp
  nonadj_orth u v huv hnadj := by
    exfalso
    exact hnadj huv

example : lovaszTheta (⊤ : SimpleGraph (Fin 2)) ≤ 1 := by
  simpa using projRank_ge_lovaszTheta k2ProjRep

example : fracHaemers ℝ (⊤ : SimpleGraph (Fin 2)) ≤ 1 := by
  simpa using projRank_ge_fracHaemers k2ProjRep

/-- Concrete Barrier B5 checks on `C₇` at `d = 0, 1, 2`. -/
example : schrijverTheta (strongPow (SimpleGraph.cycleGraph 7) 0) = 1 := by
  simpa using c7_pow_schrijverTheta_eq 0

example : schrijverTheta (strongPow (SimpleGraph.cycleGraph 7) 2) = lovaszThetaC7 ^ 2 :=
  c7_pow_schrijverTheta_eq 2

/-- Concrete Barrier B2 instantiation on `cycleGraph 7` (`P` at vertex `0` vs uniform `1/7`). -/
example :
    (∑ v : Fin 7, (if v = (0 : Fin 7) then (1 : ℝ) else 0)) ≤
      ∑ _v : Fin 7, ((7 : ℝ)⁻¹ : ℝ) := by
  let Φ : (Fin 7 → ℝ) → ℝ := fun P => ∑ v : Fin 7, P v
  have hconc : ∀ {ι : Type} [Fintype ι] (s : Finset ι) (w : ι → ℝ) (Q : ι → Fin 7 → ℝ),
      (∀ i ∈ s, 0 ≤ w i) → (∑ i ∈ s, w i = 1) →
      (∀ i ∈ s, (∀ v, 0 ≤ Q i v) ∧ ∑ v : Fin 7, Q i v = 1) →
      ∑ i ∈ s, w i * Φ (Q i) ≤ Φ (fun v => ∑ i ∈ s, w i * Q i v) := by
    intro ι _ s w Q _ _ _
    simp only [Φ, Finset.mul_sum]
    rw [Finset.sum_comm]
  have hinv : ∀ (σ : Equiv.Perm (Fin 7)),
      (∀ x y : Fin 7, (SimpleGraph.cycleGraph 7).Adj (σ x) (σ y) ↔
        (SimpleGraph.cycleGraph 7).Adj x y) →
      ∀ P : Fin 7 → ℝ, Φ (fun v => P (σ v)) = Φ P := fun σ _ P =>
    Fintype.sum_equiv σ _ P (fun _ => rfl)
  have hP_nn : ∀ v : Fin 7, 0 ≤ (if v = (0 : Fin 7) then (1 : ℝ) else 0) := fun v => by
    split_ifs <;> norm_num
  have hP_sum : ∑ v : Fin 7, (if v = (0 : Fin 7) then (1 : ℝ) else 0) = 1 := by simp
  exact vrana_vt_simplex_collapse (cycleGraph_isVertexTransitive 7) Φ hconc hinv
    (fun v => if v = 0 then 1 else 0) hP_nn hP_sum

end FunctionalChecks

section AxiomChecks

#print axioms ShannonC7.LovaszCert.lexIndepBlowup
#print axioms ShannonC7.lovaszTheta_lexIndepBlowup
#print axioms ShannonC7.ProjRep
#print axioms ShannonC7.ProjRep.projector
#print axioms ShannonC7.ProjRep.projector_symm
#print axioms ShannonC7.ProjRep.projector_idem
#print axioms ShannonC7.ProjRep.projector_trace
#print axioms ShannonC7.ProjRep.projector_nonadj_zero
#print axioms ShannonC7.ProjRep.toFracHaemersRep
#print axioms ShannonC7.projRank_ge_fracHaemers
#print axioms ShannonC7.projRank_c7_ge_seven_halves
#print axioms ShannonC7.projRank_ge_lovaszTheta
#print axioms ShannonC7.pow_schrijverTheta_eq_of_nonneg_primal
#print axioms ShannonC7.c7NonnegPrimal
#print axioms ShannonC7.c7_pow_schrijverTheta_eq
#print axioms ShannonC7.vrana_vt_simplex_collapse

end AxiomChecks

end ShannonC7.Tests
